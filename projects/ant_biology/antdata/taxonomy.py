"""Cross-check names against pinned offline indexes without changing registry identity."""

import csv
import json
import re
from urllib.parse import urlsplit

from .ncbi_taxonomy import HEADERS
from .sources import binomial
from .store import fingerprint

FIELDS = ("name", "status", "senior", "subfamily", "year", "areas", "reference", "locator")
TABLES = (
    "taxonomy_inputs",
    "ncbi_nodes",
    "name_evidence",
    "area_mentions",
    "name_audit",
    "candidate_audit",
    "record_keys",
)
SCHEMA = """
CREATE TABLE taxonomy_inputs(file TEXT PRIMARY KEY,sha256 TEXT,rows INTEGER);
CREATE TABLE ncbi_nodes(tax_id INTEGER PRIMARY KEY,name TEXT,rank TEXT,parent_id INTEGER REFERENCES ncbi_nodes,
 subfamily TEXT,index_version TEXT);
CREATE TABLE name_evidence(
 id INTEGER PRIMARY KEY,name TEXT,status TEXT,senior TEXT,subfamily TEXT,year INTEGER,
 reference TEXT,locator TEXT,UNIQUE(reference,locator)
);
CREATE INDEX evidence_by_name ON name_evidence(name);
CREATE TABLE area_mentions(evidence_id INTEGER REFERENCES name_evidence,area TEXT,
 PRIMARY KEY(evidence_id,area));
CREATE TABLE name_audit(
 name TEXT PRIMARY KEY,species_id TEXT REFERENCES species,decision TEXT,subfamily TEXT,
 tax_id INTEGER REFERENCES ncbi_nodes,listed INTEGER,synonym INTEGER,fossil INTEGER,
 indexed INTEGER,reference_rows INTEGER
);
CREATE VIEW record_keys AS
 SELECT r.release_id,r.row_no,r.source,r.series,r.version,r.native_id,r.raw_name,r.name_key,
 r.species_id,r.match_method,r.warning,a.decision,n.tax_id,n.index_version
 FROM records r LEFT JOIN name_audit a ON r.name_key=a.name
 LEFT JOIN ncbi_nodes n ON a.tax_id=n.tax_id AND a.decision IN ('both','ncbi')
 ORDER BY r.release_id,r.row_no;
CREATE VIEW candidate_audit AS SELECT a.*,c.genus,c.evidence_rows,
 CASE WHEN a.tax_id IS NOT NULL THEN 'https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id='||a.tax_id END AS ncbi_url,
 (SELECT group_concat(e.senior,' | ') FROM name_evidence e WHERE e.name=a.name AND e.status='synonym') AS reported_senior,
 (SELECT group_concat(e.reference,' | ') FROM name_evidence e WHERE e.name=a.name) AS sources
 FROM name_audit a
 JOIN candidate_names c ON c.name=a.name ORDER BY c.genus,a.name;
"""


def rows(db, path, headers):
    digest = fingerprint(path)
    n = 0
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t", strict=True)
        if reader.fieldnames != list(headers):
            raise ValueError(f"Unexpected headers in {path.name}")
        for n, row in enumerate(reader, 1):
            if None in row or None in row.values():
                raise ValueError(f"Malformed row {n} in {path.name}")
            yield row
    if n == 0 or digest != fingerprint(path):
        raise ValueError(f"Empty or changing file {path.name}")
    db.execute("INSERT INTO taxonomy_inputs VALUES(?,?,?)", (path.name, digest, n))


def nodes(db, path):
    parents = {}
    version = None
    for r in rows(db, path, HEADERS):
        key = int(r["tax_id"])
        parent = int(r["parent_id"]) if r["parent_id"] else None
        name, rank = r["name"], r["rank"]
        if not name or not rank or key <= 0 or not r["index_version"]:
            raise ValueError("Incomplete taxon")
        version = version or r["index_version"]
        if r["index_version"] != version:
            raise ValueError("Mixed taxonomy versions")
        if not parents:
            if (key, name, rank, parent) != (36668, "Formicidae", "family", None):
                raise ValueError("Expected Formicidae root")
        elif parent not in parents:
            raise ValueError("Parent must precede child")
        subfamily = name if rank == "subfamily" else parents.get(parent, "")
        if r["subfamily"] != subfamily:
            raise ValueError("Inconsistent subfamily assignment")
        parents[key] = subfamily
        db.execute("INSERT INTO ncbi_nodes VALUES(?,?,?,?,?,?)", (key, name, rank, parent, subfamily, version))
    if len(parents) < 2:
        raise ValueError("Empty taxonomy")


def evidence(db, path):
    for r in rows(db, path, FIELDS):
        name, status, senior, subfamily, year, areas, ref, locator = (r[k] for k in FIELDS)
        url = urlsplit(ref)
        if url.scheme != "https" or not url.hostname or url.username is not None or not locator:
            raise ValueError("Expected HTTPS reference and source locator")
        if status not in {"listed", "synonym", "fossil", "ambiguous", "category", "page"} or binomial(name) != name:
            raise ValueError("Invalid checklist record")
        if status == "synonym":
            if binomial(senior) != senior or senior == name:
                raise ValueError("Invalid senior name")
        elif senior:
            raise ValueError("Only synonyms can have a senior name")
        if year and not re.fullmatch("[12][0-9]{3}", year):
            raise ValueError("Invalid year")
        labels = json.loads(areas)
        if (
            not isinstance(labels, list)
            or any(not isinstance(x, str) or not x.strip() for x in labels)
            or (labels and status != "listed")
        ):
            raise ValueError("Invalid geographic labels")
        key = db.execute(
            "INSERT INTO name_evidence VALUES(NULL,?,?,?,?,?,?,?)",
            (name, status, senior, subfamily, year or None, ref, locator),
        ).lastrowid
        db.executemany("INSERT INTO area_mentions VALUES(?,?)", ((key, x) for x in labels))
    if db.execute("""SELECT 1 FROM name_evidence e WHERE status='synonym' AND NOT EXISTS
        (SELECT 1 FROM name_evidence s WHERE s.name=e.senior AND s.status='listed'
        AND s.reference=e.reference) LIMIT 1""").fetchone():
        raise ValueError("Missing senior record in the same source")


def audit(db, directory):
    """One explicit decision per spelling. Never create species IDs or aliases."""
    nodes(db, directory / "nodes.tsv")
    evidence(db, directory / "references.tsv")
    # Keep provisional labels in ncbi_nodes without treating them as binomials.
    db.create_function("canonical_binomial", 1, binomial, deterministic=True)
    db.execute("""INSERT INTO name_audit
    WITH pool AS (
      SELECT name FROM candidate_names UNION SELECT name FROM names
      UNION SELECT name FROM name_evidence
      UNION SELECT name FROM ncbi_nodes WHERE rank='species' AND canonical_binomial(name)=name
      UNION SELECT name_key FROM records WHERE name_key IS NOT NULL
    ), hits AS (
      SELECT name,status,subfamily,NULL AS tax_id FROM name_evidence
      UNION ALL SELECT name,'ncbi',subfamily,tax_id FROM ncbi_nodes WHERE rank='species'
    ), scores AS (
      SELECT p.name,n.species_id,count(h.tax_id) AS ncbi,min(h.tax_id) AS tax_id,
        count(distinct nullif(h.subfamily,'')) AS families,max(nullif(h.subfamily,'')) AS sf,
        count(*) FILTER(WHERE h.status='listed') AS listed,
        count(*) FILTER(WHERE h.status='synonym') AS synonym,
        count(*) FILTER(WHERE h.status='fossil') AS fossil,
        count(*) FILTER(WHERE h.status='ambiguous') AS ambiguous,
        count(*) FILTER(WHERE h.status IN ('category','page')) AS indexed,count(h.status) AS total
      FROM pool p LEFT JOIN hits h ON p.name=h.name LEFT JOIN names n ON p.name=n.name
      GROUP BY p.name,n.species_id
    ), results AS (
      SELECT *, CASE
         WHEN families>1 OR ambiguous OR listed>1 OR ncbi>1 OR synonym>1 OR
            (synonym+fossil>0 AND (listed+ncbi>0 OR synonym*fossil>0)) THEN 'conflict'
         WHEN fossil THEN 'fossil_review'
         WHEN synonym THEN 'synonym_review'
         WHEN listed AND ncbi THEN 'both'
         WHEN listed THEN 'checklist'
         WHEN ncbi THEN 'ncbi'
         WHEN indexed THEN 'index_only'
         ELSE 'unresolved' END AS decision FROM scores
    ) SELECT name,species_id,decision,
        CASE WHEN decision IN ('both','checklist','ncbi') THEN sf END,
        CASE WHEN ncbi=1 THEN tax_id END,listed,synonym,fossil,indexed,total
        FROM results ORDER BY name""")
