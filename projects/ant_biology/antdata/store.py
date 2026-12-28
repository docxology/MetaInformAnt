"""SQLite species registry and immutable, streaming snapshots with atomic activation."""

import hashlib
import json
import sqlite3
import uuid
from contextlib import contextmanager
from pathlib import Path

from .domains import BACKBONES
from .files import table
from .sources import SOURCES, Adapter, binomial

SCHEMA = """
CREATE TABLE IF NOT EXISTS species(
  species_id TEXT PRIMARY KEY, initial_name TEXT NOT NULL UNIQUE
);
CREATE TABLE IF NOT EXISTS releases(
  id INTEGER PRIMARY KEY, source TEXT NOT NULL, series TEXT NOT NULL, version TEXT NOT NULL,
  sha256 TEXT NOT NULL, recipe TEXT NOT NULL, citation TEXT NOT NULL, rights TEXT NOT NULL,
  imported_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP, n_rows INTEGER NOT NULL DEFAULT 0,
  active INTEGER NOT NULL CHECK(active IN (0,1)), UNIQUE(source,series,version)
);
CREATE UNIQUE INDEX IF NOT EXISTS one_active ON releases(source,series) WHERE active=1;
CREATE TABLE IF NOT EXISTS facts(
  release_id INTEGER NOT NULL REFERENCES releases, row_no INTEGER NOT NULL,
  native_id TEXT, raw_name TEXT NOT NULL, name_key TEXT, region TEXT, latitude REAL, longitude REAL,
  warning TEXT, trait TEXT, value TEXT, unit TEXT, status TEXT, event_date TEXT, payload TEXT NOT NULL,
  PRIMARY KEY(release_id,row_no)
) WITHOUT ROWID;
CREATE INDEX IF NOT EXISTS by_name ON facts(name_key,release_id);
CREATE INDEX IF NOT EXISTS by_native ON facts(release_id,native_id);
CREATE TABLE IF NOT EXISTS designations(
  release_id INTEGER NOT NULL REFERENCES releases, name TEXT NOT NULL,
  species_id TEXT NOT NULL REFERENCES species, PRIMARY KEY(release_id,name), UNIQUE(release_id,species_id)
);
CREATE INDEX IF NOT EXISTS history_by_name ON designations(name);
CREATE TABLE IF NOT EXISTS aliases(
  alias TEXT PRIMARY KEY, species_id TEXT NOT NULL REFERENCES species, reference TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS names(
  name TEXT PRIMARY KEY, species_id TEXT NOT NULL REFERENCES species,
  method TEXT NOT NULL CHECK(method IN ('exact','reviewed_alias'))
);
CREATE INDEX IF NOT EXISTS names_by_species ON names(species_id);
CREATE VIEW IF NOT EXISTS accepted AS SELECT species_id,name FROM names WHERE method='exact';
CREATE VIEW IF NOT EXISTS records AS
  SELECT n.species_id, r.source,r.series,r.version,f.*,
    COALESCE(n.method, CASE WHEN f.name_key IS NULL THEN 'check_rank_or_name' ELSE 'unmatched' END) AS match_method
  FROM releases r JOIN facts f ON r.id=f.release_id LEFT JOIN names n ON f.name_key=n.name
  WHERE r.active;
CREATE VIEW IF NOT EXISTS review AS SELECT * FROM records WHERE species_id IS NULL OR warning IS NOT NULL;
CREATE VIEW IF NOT EXISTS traits AS SELECT * FROM records WHERE source='globalants';
CREATE VIEW IF NOT EXISTS specimens AS SELECT * FROM records WHERE source='antweb';
CREATE VIEW IF NOT EXISTS ranges AS SELECT * FROM records WHERE source='antmaps';
CREATE VIEW IF NOT EXISTS assemblages AS SELECT * FROM records WHERE source='assemblages';
CREATE VIEW IF NOT EXISTS duplicate_ids AS
  SELECT source,series,native_id,count(*) AS rows_found FROM records WHERE native_id IS NOT NULL
  GROUP BY source,series,native_id HAVING count(*)>1;
CREATE VIEW IF NOT EXISTS coverage AS
  WITH totals AS (
    SELECT species_id,
      sum(source='antweb') AS specimen_rows,
      sum(source='antweb' AND latitude IS NOT NULL) AS georeferenced_rows,
      sum(source='antmaps') AS range_rows,
      sum(source='globalants') AS trait_rows,
      sum(source='assemblages') AS assemblage_rows,
      sum(source='atlas') AS literature_rows
    FROM records WHERE species_id IS NOT NULL GROUP BY species_id
  )
  SELECT a.species_id, a.name, coalesce(specimen_rows,0) AS specimen_rows,
    coalesce(georeferenced_rows,0) AS georeferenced_rows, coalesce(range_rows,0) AS range_rows,
    coalesce(trait_rows,0) AS trait_rows, coalesce(assemblage_rows,0) AS assemblage_rows,
    coalesce(literature_rows,0) AS literature_rows FROM accepted a LEFT JOIN totals USING(species_id);
CREATE VIEW IF NOT EXISTS observations AS
  SELECT species_id,release_id,row_no,series,version,native_id,raw_name,match_method,
    json_extract(payload,'$.domain') AS domain,trait,value,unit,
    json_extract(payload,'$.kind') AS kind,json_extract(payload,'$.grain') AS grain,
    json_extract(payload,'$.entity') AS entity,json_extract(payload,'$.context') AS context,
    json_extract(payload,'$.reference') AS reference
  FROM records WHERE source='observations';
PRAGMA user_version=3;
"""


def connect(path: Path):
    path.parent.mkdir(exist_ok=True, parents=True)
    db = sqlite3.connect(path, timeout=30)
    db.row_factory = sqlite3.Row
    db.execute("PRAGMA foreign_keys=ON")
    if db.execute("PRAGMA user_version").fetchone()[0] not in (0, 1, 2, 3):
        db.close()
        raise ValueError("Unsupported database version")
    if db.execute("PRAGMA user_version").fetchone()[0] < 3:
        db.executescript(SCHEMA)
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='module_inventory'").fetchone():
        db.execute("PRAGMA query_only=ON")
    return db


def fingerprint(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data, "sha256").hexdigest()


def designate(db, rid, key, explicit):
    if key is None:
        return
    previous = db.execute("SELECT species_id FROM accepted WHERE name=?", (key,)).fetchone()
    if not previous:
        previous = db.execute("SELECT species_id FROM designations WHERE name=? LIMIT 1", (key,)).fetchone()
    if explicit:
        sid = str(uuid.UUID(explicit))
        if previous and previous[0] != sid:
            raise ValueError(f"Conflicting identity for {key}")
    elif previous:
        sid = previous[0]
    else:
        sid = str(uuid.uuid5(uuid.NAMESPACE_URL, "urn:ant-biology:species:" + key))
    if db.execute("SELECT 1 FROM aliases WHERE alias=?", (key,)).fetchone():
        raise ValueError(f"Accepted name conflicts with reviewed alias: {key}")
    db.execute("INSERT INTO species VALUES(?,?) ON CONFLICT(species_id) DO NOTHING", (sid, key))
    db.execute("INSERT INTO designations VALUES(?,?,?)", (rid, key, sid))


def alias(db, name, species_id, reference):
    key = binomial(name)
    if not key or not reference.strip():
        raise ValueError("Reviewed binomial and supporting reference are required")
    with db:
        db.execute("BEGIN IMMEDIATE")
        if db.execute("SELECT 1 FROM accepted WHERE species_id=?", (species_id,)).fetchone() is None:
            raise ValueError("Expected an active species ID")
        if db.execute("SELECT 1 FROM accepted WHERE name=?", (key,)).fetchone():
            raise ValueError("Cannot override an accepted name")
        if db.execute("SELECT 1 FROM designations WHERE name=? AND species_id<>?", (key, species_id)).fetchone():
            raise ValueError("Alias conflicts with historical identity")
        db.execute("INSERT INTO aliases VALUES(?,?,?)", (key, species_id, reference))
        db.execute("INSERT INTO names VALUES(?,?,'reviewed_alias')", (key, species_id))


@contextmanager
def transaction(db):
    if db.in_transaction:
        with_savepoint = "registry_load"
        db.execute(f"SAVEPOINT {with_savepoint}")
        try:
            yield
        except BaseException:
            db.execute(f"ROLLBACK TO {with_savepoint}")
            raise
        finally:
            db.execute(f"RELEASE {with_savepoint}")
    else:
        with db:
            db.execute("BEGIN IMMEDIATE")
            yield


def ingest(
    db,
    source,
    path,
    version,
    *,
    series="default",
    mapping=None,
    member=None,
    separator=None,
    encoding=None,
    citation=None,
    rights=None,
    wide=None,
):
    """Keep all rows and releases. Only a completed load can replace a series."""
    info = SOURCES[source]
    if not version.strip() or not series.strip() or (source in BACKBONES and series != "default"):
        raise ValueError("Supply a version and series. Taxonomy uses one complete default backbone.")
    if source in {"globalants", "assemblages", "observations", "checklist", "candidates"} and not (
        rights and rights.strip()
    ):
        raise ValueError("Record your approved use and restrictions with --rights")
    mapping = mapping or {}
    if wide and (source != "globalants" or set(mapping).intersection({"trait", "value", "unit"})):
        raise ValueError("Wide columns are only for GlobalAnts trait files without other trait mappings")
    before = fingerprint(path)
    recipe = json.dumps(
        dict(
            wide=wide,
            mapping=mapping,
            member=member,
            separator=separator,
            encoding=encoding,
            citation=citation or info.citation,
            rights=rights or info.rights,
        ),
        sort_keys=True,
    )
    with transaction(db):
        if (
            source in BACKBONES
            and db.execute(
                "SELECT 1 FROM releases WHERE active AND source IN ('antwiki','checklist') AND source<>?", (source,)
            ).fetchone()
        ):
            raise ValueError("Use one taxonomy source per database")
        old = db.execute(
            "SELECT * FROM releases WHERE source=? AND series=? AND version=?", (source, series, version)
        ).fetchone()
        if old:
            if old["sha256"] != before or old["recipe"] != recipe:
                raise ValueError("Version already exists with different bytes or terms. Supply a new version.")
            return dict(old)
        rid = db.execute(
            """INSERT INTO releases(source,series,version,sha256,recipe,citation,rights,active)
                        VALUES(?,?,?,?,?,?,?,0)""",
            (source, series, version, before, recipe, citation or info.citation, rights or info.rights),
        ).lastrowid
        count = 0
        with table(path, member, separator, encoding) as (headers, rows):
            if wide:
                if not set(wide).issubset(headers):
                    raise ValueError("Unknown wide trait column")
                virtual = {f"project{key}": key for key in ("trait", "value", "unit")}
                headers = [*headers, *virtual]
                mapping = {**mapping, **{k: v for v, k in virtual.items()}}
            adapter = Adapter(source, headers, mapping)

            def items():
                nonlocal count
                for row in rows:
                    payload = json.dumps(row, ensure_ascii=False, separators=(",", ":"))
                    if wide:
                        for title, unit in sorted(wide.items()):
                            if not row[title].strip():
                                continue
                            fields = adapter.project(
                                {**row, "projecttrait": title, "projectvalue": row[title], "projectunit": unit}
                            )
                            count += 1
                            yield (rid, count, *fields, payload)
                        continue
                    count += 1
                    try:
                        fields = adapter.project(row)
                        if source in BACKBONES:
                            designate(db, rid, fields[2], row.get(adapter.cols["sid"]))
                    except (ValueError, sqlite3.IntegrityError) as error:
                        raise ValueError(f"{source} record {count}: {error}") from error
                    yield (rid, count, *fields, payload)

            db.executemany("INSERT INTO facts VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", items())
        if (
            source == "observations"
            and db.execute(
                "SELECT 1 FROM facts WHERE release_id=? GROUP BY native_id HAVING count(*)>1 LIMIT 1", (rid,)
            ).fetchone()
        ):
            raise ValueError("Duplicate observation ID within release")
        if count == 0 or fingerprint(path) != before:
            raise ValueError("Empty or changed input")
        if source in BACKBONES and not db.execute("SELECT 1 FROM designations WHERE release_id=?", (rid,)).fetchone():
            raise ValueError("No eligible binomials in taxonomy")
        if source in BACKBONES:
            db.execute("DELETE FROM names")
            db.execute("INSERT INTO names SELECT name,species_id,'exact' FROM designations WHERE release_id=?", (rid,))
            db.execute(
                "INSERT INTO names SELECT alias,species_id,'reviewed_alias' FROM aliases JOIN accepted USING(species_id)"
            )
        db.execute("UPDATE releases SET active=0 WHERE source=? AND series=?", (source, series))
        db.execute("UPDATE releases SET active=1,n_rows=? WHERE id=?", (count, rid))
    return dict(db.execute("SELECT * FROM releases WHERE id=?", (rid,)).fetchone())


def lookup(db, key):
    name = binomial(key)
    match = db.execute(
        "SELECT species_id,name FROM accepted WHERE species_id=? OR species_id IN (SELECT species_id FROM names WHERE name=?)",
        (key, name),
    ).fetchone()
    if not match:
        raise ValueError("No active match")
    # Drive point queries from the small names table into the indexed fact table.
    counts = db.execute(
        """SELECT r.source,count(*) AS n FROM names n CROSS JOIN facts f ON f.name_key=n.name
      JOIN releases r ON r.id=f.release_id AND r.active WHERE n.species_id=? GROUP BY r.source""",
        (match[0],),
    )
    return {**dict(match), "records": dict(counts)}


def summary(db):
    query = """SELECT source,series,version,count(*) AS records,count(species_id) AS matched,
             count(distinct species_id) AS species,count(warning) AS warnings
             FROM records GROUP BY source,series,version ORDER BY source,series"""
    return {
        "backbone": db.execute("SELECT count(*) FROM accepted").fetchone()[0],
        "sources": [dict(r) for r in db.execute(query)],
    }


def batch(db, plan: Path):
    """Activate all local snapshots together, or keep the last successful batch."""
    specs = json.loads(plan.read_text(encoding="utf-8"))
    if not isinstance(specs, list) or not specs:
        raise ValueError("Expected a nonempty JSON array of local releases")
    seen = set()
    results = []
    with transaction(db):
        for item in specs:
            source = item.pop("source")
            key = (source, item.get("series", "default"))
            if key in seen or source not in SOURCES:
                raise ValueError(f"Unknown source or duplicate series {key}")
            seen.add(key)
            path = plan.parent / item.pop("file")
            expected = item.pop("sha256", None)
            rows = item.pop("rows", None)
            result = ingest(db, source, path, **item)
            if not result["active"]:
                raise ValueError(f"{key} references an inactive release")
            if expected is not None and result["sha256"] != expected:
                raise ValueError(f"{key} digest mismatch")
            if rows is not None and result["n_rows"] != rows:
                raise ValueError(f"{key} unexpected record count")
            results.append(result)
    return results
