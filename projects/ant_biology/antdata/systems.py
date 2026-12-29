"""Build a frozen local analysis database and interoperable audit tables."""

import csv
import sqlite3
import tempfile
from contextlib import closing
from pathlib import Path

import metainformant as mi
from metainformant.core import io
from metainformant.ecology import species_richness
from metainformant.networks.analysis.graph_core import create_network

from . import contrasts, evaluation, representation, support, taxonomy
from .domains import DOMAINS, SERVICES
from .learning import SCHEMA, compare, summarize
from .store import fingerprint
from .study_report import report

TABLES = (
    "within_genera",
    "domain_readiness",
    "domain_support",
    "genark_assemblies",
    "candidate_names",
    "candidate_genera",
    "module_inventory",
    "domain_coverage",
    "domain_overlap",
    "features",
    "categories",
    "values_by_species",
    "comparisons",
    "omissions",
    "species_profile",
    "strata",
    "paired_values",
    "observations",
)
CATALOG = """
CREATE TABLE genark_assemblies AS
 SELECT series,version,species_id,raw_name AS taxon,native_id AS record_id,value AS accession,
 json_extract(payload,'$.biosample') AS biosample,json_extract(payload,'$.bioproject') AS bioproject,
 json_extract(payload,'$.assembly_date') AS assembly_date,
 CAST(json_extract(payload,'$.selected') AS INTEGER) AS selected
 FROM records WHERE source='observations' AND trait='assembly'
 AND json_extract(payload,'$.context')='GenArk assembly metadata'
 ORDER BY raw_name,series,value;
CREATE UNIQUE INDEX genark_by_series ON genark_assemblies(series,accession);
CREATE UNIQUE INDEX genark_selection ON genark_assemblies(series,species_id) WHERE selected=1;
CREATE TABLE candidate_names AS
 WITH candidates AS (
   SELECT name_key, species_id,match_method,count(*) AS citations
   FROM records WHERE source='candidates' GROUP BY name_key,species_id,match_method
 ), evidence AS (
   SELECT name_key,count(*) AS evidence_rows FROM records
   WHERE source NOT IN ('candidates','antwiki','checklist') GROUP BY name_key
 )
 SELECT c.name_key AS name,substr(c.name_key,1,instr(c.name_key,' ')-1) AS genus,
        c.species_id,c.match_method,c.citations,coalesce(e.evidence_rows,0) AS evidence_rows
 FROM candidates c LEFT JOIN evidence e USING(name_key)
 ORDER BY c.species_id IS NULL DESC,evidence_rows DESC,c.name_key;
CREATE UNIQUE INDEX candidate_by_name ON candidate_names(name);
CREATE VIEW candidate_genera AS
 SELECT genus,count(*) AS names,count(species_id) AS linked,
 sum(species_id IS NULL AND evidence_rows>0) AS pending_with_evidence
 FROM candidate_names GROUP BY genus ORDER BY names DESC,genus;
CREATE TABLE domain_coverage AS
 SELECT domain,species_id,count(*) AS records,
   sum(kind='numeric') AS numeric_rows,sum(kind='category') AS categories,sum(kind='accession') AS accessions
 FROM observations WHERE species_id IS NOT NULL GROUP BY domain,species_id;
CREATE UNIQUE INDEX by_species_domain ON domain_coverage(species_id,domain);
CREATE TABLE species_profile AS
 SELECT c.*, coalesce(d.domains,0) AS domains,coalesce(d.observation_rows,0) AS observation_rows,
   coalesce(d.numeric_rows,0) AS numeric_rows,coalesce(d.category_rows,0) AS category_rows,
   coalesce(d.accession_rows,0) AS accession_rows
 FROM coverage c LEFT JOIN (
 SELECT species_id,count(*) AS domains,sum(records) AS observation_rows,sum(numeric_rows) AS numeric_rows,
 sum(categories) AS category_rows,sum(accessions) AS accession_rows FROM domain_coverage GROUP BY species_id
 ) d USING(species_id);
CREATE UNIQUE INDEX profile_species ON species_profile(species_id);
CREATE TABLE domain_overlap AS
 SELECT a.domain AS domain_a,b.domain AS domain_b,count(*) AS shared_species,
 sum(a.numeric_rows>0 AND b.numeric_rows>0) AS both_numeric
 FROM domain_coverage a JOIN domain_coverage b USING(species_id)
 WHERE a.domain<b.domain GROUP BY a.domain,b.domain;
CREATE TABLE module_inventory(
 module TEXT PRIMARY KEY,role TEXT,requirement TEXT,applied INTEGER,observation_rows INTEGER,
 unresolved_rows INTEGER,matched_species INTEGER,numeric_rows INTEGER,category_rows INTEGER,accession_rows INTEGER
);
"""


def inventory(db, used):
    public = {name for name in mi.__all__ if not name.startswith("_")}
    difference = public.symmetric_difference(DOMAINS | SERVICES)
    if difference:
        raise ValueError(f"Update the module contract for {sorted(difference)}")
    stats = {
        r["domain"]: r
        for r in db.execute("""SELECT domain,count(*) AS n,count(*)-count(species_id) AS missing,
        count(distinct species_id) AS n_species,sum(kind='numeric') AS numeric,sum(kind='category') AS categorical,
        sum(kind='accession') AS accession FROM observations GROUP BY domain""")
    }
    for key, description in sorted((DOMAINS | SERVICES).items()):
        row = stats.get(key)
        counts = tuple(row)[1:] if row else (0,) * 6
        role = "domain" if key in DOMAINS else ("out_of_scope" if key == "pharmacogenomics" else "service")
        db.execute(
            "INSERT INTO module_inventory VALUES(?,?,?,?,?,?,?,?,?,?)",
            (key, role, description, int(key in used), *counts),
        )


def readiness(db):
    """Count shared usable species and best numeric overlap for all domain pairs."""
    db.execute("""CREATE TABLE domain_readiness(
        domain_a TEXT,domain_b TEXT,shared_species INTEGER,shared_numeric INTEGER,
        best_numeric_overlap INTEGER,feature_a INTEGER,feature_b INTEGER,PRIMARY KEY(domain_a,domain_b))""")
    db.execute("""CREATE TEMP TABLE usable AS SELECT domain,species_id,feature_id,kind
            FROM features JOIN values_by_species USING(feature_id)""")
    db.execute("CREATE INDEX usable_idx ON usable(species_id,domain)")
    db.execute("""INSERT INTO domain_readiness
      WITH domain_species AS (
          SELECT domain,species_id,max(kind='numeric') AS numeric FROM usable GROUP BY domain,species_id
      ), shared AS (
          SELECT x.domain a,y.domain b,count(*) n,sum(x.numeric*y.numeric) both_num
          FROM domain_species x JOIN domain_species y USING(species_id) WHERE x.domain<y.domain GROUP BY 1,2
      ), hits AS (
          SELECT x.domain a,y.domain b,x.feature_id i,y.feature_id j,count(*) n
          FROM usable x JOIN usable y USING(species_id)
          WHERE x.domain<y.domain AND x.kind='numeric' AND y.kind='numeric' GROUP BY 1,2,3,4
      ), best AS (
          SELECT *,row_number() OVER(PARTITION BY a,b ORDER BY n DESC,i,j) AS position FROM hits
      )
      SELECT x.module,y.module,coalesce(s.n,0),coalesce(s.both_num,0),coalesce(h.n,0),h.i,h.j
      FROM module_inventory x JOIN module_inventory y ON x.module<y.module
      LEFT JOIN shared s ON x.module=s.a AND y.module=s.b
      LEFT JOIN best h ON x.module=h.a AND y.module=h.b AND h.position=1
      WHERE x.role='domain' AND y.role='domain' ORDER BY x.module,y.module""")
    db.execute("DROP TABLE temp.usable")


def build(db, destination, pairs=None, models=None, *, taxonomy_directory=None, coverage_models=False):
    """Copy the registry first so analytical results cannot race a refresh."""
    if coverage_models and taxonomy_directory is None:
        raise ValueError("Coverage models require taxonomy inputs")
    coverage_status = "not_requested"
    if models is None:
        models = []
    if not isinstance(models, list):
        raise ValueError("Expected a list of model experiments")
    if destination.exists():
        raise FileExistsError("Choose a new analysis directory")
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='module_inventory'").fetchone():
        raise ValueError("Build from the live registry, not an analytical snapshot")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as folder:
        stage = Path(folder) / "result"
        stage.mkdir()
        with closing(sqlite3.connect(stage / "systems.sqlite")) as out:
            out.row_factory = sqlite3.Row
            db.backup(out)
            out.execute("PRAGMA foreign_keys=ON")
            out.executescript(
                SCHEMA + CATALOG + evaluation.SCHEMA + contrasts.SCHEMA + taxonomy.SCHEMA + representation.SCHEMA
            )
            used = {"core"}
            with out:
                if taxonomy_directory is not None:
                    taxonomy.audit(out, taxonomy_directory)
                    if coverage_models:
                        coverage_status = representation.evaluate(out, used)
                summarize(out, used)
                compare(out, [] if pairs is None else pairs, used)
                contrasts.screen(out)
                for spec in models:
                    evaluation.evaluate(out, spec, used)
                edges = [
                    ("species:" + r["species_id"], "domain:" + r["domain"])
                    for r in out.execute("SELECT * FROM domain_coverage")
                ]
                species = 0
                if edges:
                    graph = create_network(edges)
                    if graph.num_edges() != len(edges):
                        raise ValueError("Coverage network lost an edge")
                    species = int(
                        species_richness(
                            [r[0] for r in out.execute("SELECT count(*) FROM domain_coverage GROUP BY species_id")]
                        )
                    )
                    used.update(["networks", "ecology"])
                inventory(out, used)
                readiness(out)
                support.evaluate(out)
            if (
                out.execute("PRAGMA integrity_check").fetchone()[0] != "ok"
                or out.execute("PRAGMA foreign_key_check").fetchone()
            ):
                raise ValueError("Invalid database")
            for table in (
                TABLES
                + evaluation.TABLES
                + (taxonomy.TABLES + representation.TABLES if taxonomy_directory is not None else ())
            ):
                cur = out.execute(f"SELECT * FROM {table}")
                with (stage / (table + ".csv")).open("w", encoding="utf-8", newline="") as handle:
                    writer = csv.writer(handle)
                    writer.writerow([d[0] for d in cur.description])
                    writer.writerows(cur)
            summary = {
                "species_with_observations": species,
                "species_domain_links": len(edges),
                "methods": sorted(used),
                "catalog_names": out.execute("SELECT count(*) FROM name_audit").fetchone()[0],
                "coverage_models": coverage_status,
                "taxonomy_checked": out.execute("SELECT count(*) FROM candidate_audit").fetchone()[0],
                "within_genus_pairs": out.execute(
                    "SELECT count(*) FROM within_genera WHERE status='screened'"
                ).fetchone()[0],
                "metainformant": mi.__version__,
                "genark_assemblies": out.execute("SELECT count(*) FROM genark_assemblies").fetchone()[0],
                "selected_species": out.execute(
                    "SELECT count(distinct species_id) FROM genark_assemblies WHERE selected=1"
                ).fetchone()[0],
                "candidate_names": out.execute("SELECT count(*) FROM candidate_names").fetchone()[0],
                "linked_candidates": out.execute("SELECT count(species_id) FROM candidate_names").fetchone()[0],
                "registered_species": out.execute("SELECT count(*) FROM accepted").fetchone()[0],
                "domains_with_rows": out.execute("SELECT count(distinct domain) FROM domain_coverage").fetchone()[0],
                "domains_with_species_features": out.execute(
                    "SELECT count(distinct domain) FROM features WHERE usable_species>0"
                ).fetchone()[0],
                "observations": out.execute("SELECT count(*) FROM observations").fetchone()[0],
                "unresolved": out.execute("SELECT count(*) FROM observations WHERE species_id IS NULL").fetchone()[0],
                "features": out.execute("SELECT count(*) FROM features").fetchone()[0],
                "experiments": len(models),
                "evaluated_experiments": out.execute(
                    "SELECT count(*) FROM experiments WHERE status='evaluated'"
                ).fetchone()[0],
                "tree_models": out.execute("SELECT count(*) FROM tree_fits").fetchone()[0],
                "comparisons": out.execute("SELECT count(*) FROM comparisons").fetchone()[0],
            }
            (stage / "index.html").write_text(report(out, summary), encoding="utf-8")
        io.dump_json([] if pairs is None else pairs, stage / "plan.json", indent=2)
        io.dump_json(models, stage / "models.json", indent=2)
        files = {f.name: fingerprint(f) for f in sorted(stage.iterdir())}
        io.dump_json(
            {
                "summary": summary,
                "files": files,
                "scope": "Private comparative snapshot. Includes historical releases. Review rights before sharing.",
            },
            stage / "manifest.json",
            indent=2,
        )
        stage.rename(destination)
    return summary
