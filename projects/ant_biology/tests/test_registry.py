"""Exercise real delimited files, archives, SQLite transactions and exports offline."""

import gzip
import json
import sys
import zipfile
from contextlib import closing
from pathlib import Path

import pyarrow.parquet as pq
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from antdata.__main__ import parser, run
from antdata.benchmark import benchmark
from antdata.export import export
from antdata.fetch import URLS, archive_url
from antdata.sources import GBIF_DATASET, binomial
from antdata.store import alias, batch, connect, fingerprint, ingest, lookup, summary


@pytest.fixture
def db(tmp_path):
    with closing(connect(tmp_path / "test.sqlite")) as conn:
        yield conn
        assert conn.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
        assert not conn.execute("PRAGMA foreign_key_check").fetchall()


def file(tmp_path, body, name="input.tsv", encoding="utf-8"):
    path = tmp_path / name
    path.write_text(body, encoding=encoding)
    return path


def seed(db, tmp_path):
    path = file(tmp_path, "Genus\tSpecies\nLasius\tniger\nFormica\trufa\n", "names.tsv", "utf-16")
    ingest(db, "antwiki", path, "v1")
    return lookup(db, "lasius  NIGER")["species_id"]


def test_species_identity_across_revisions(db, tmp_path):
    sid = seed(db, tmp_path)
    path = file(tmp_path, f"canonicalName,species_id\nExample renamed,{sid}\nFormica rufa,\n")
    ingest(db, "antwiki", path, "v2", mapping={"sid": "species_id"})
    assert lookup(db, sid)["name"] == "Example renamed"
    with pytest.raises(ValueError, match="No active"):
        lookup(db, "Lasius niger")
    with pytest.raises(ValueError, match="historical"):
        alias(db, "Lasius niger", lookup(db, "Formica rufa")["species_id"], "test")
    alias(db, "Lasius niger", sid, "Hypothetical revision for test")
    assert lookup(db, "Lasius niger") == lookup(db, sid)
    with pytest.raises(ValueError, match="override"):
        alias(db, "Formica rufa", sid, "test")
    ingest(db, "antwiki", file(tmp_path, "canonicalName,id\nFormica rufa,F\n"), "v3")
    with pytest.raises(ValueError):
        lookup(db, "Lasius niger")
    ingest(db, "antwiki", file(tmp_path, "canonicalName,id\nExample renamed,X\n"), "v4")
    assert lookup(db, "Lasius niger")["species_id"] == sid
    assert db.execute("SELECT count(*) FROM species").fetchone()[0] == 2


@pytest.mark.parametrize(
    "bad", ["Formica sp.", "Lasius niger sub", "Lasius cf niger", "Lasius", "cf rufa", "Lasius niger (L.)"]
)
def test_reject_ambiguous(bad):
    assert binomial(bad) is None


def test_idempotence_and_atomic_replace(db, tmp_path):
    seed(db, tmp_path)
    p = file(tmp_path, "species,polygon,status\nLasius niger,A,native\nLasius niger minor,B,native\n")
    first = ingest(db, "antmaps", p, "1")
    assert ingest(db, "antmaps", p, "1") == first
    assert db.execute("SELECT match_method FROM review").fetchone()[0] == "check_rank_or_name"
    with pytest.raises(ValueError, match="different"):
        ingest(db, "antmaps", p, "1", rights="changed")
    bad = file(tmp_path, "species,polygon\nFormica rufa,X\nLasius niger,\n", "bad")
    with pytest.raises(ValueError, match="record 2"):
        ingest(db, "antmaps", bad, "2")
    with pytest.raises(ValueError, match="record 2"):
        ingest(
            db,
            "antwiki",
            file(tmp_path, "nameX,id\nLasius niger,1\nlasius NIGER,2\n", "bad2"),
            "v2",
            mapping={"name": "nameX"},
        )
    assert db.execute("SELECT count(*) FROM releases").fetchone()[0] == 2
    ingest(db, "antmaps", file(tmp_path, "species,polygon\nFormica rufa,X\n", "new"), "2")
    assert not ingest(db, "antmaps", p, "1")["active"]
    assert db.execute("SELECT region FROM ranges").fetchall()[0][0] == "X"
    assert lookup(db, "Lasius niger")["records"] == {"antwiki": 1}


def test_globalants(db, tmp_path):
    sid = seed(db, tmp_path)
    p = file(tmp_path, "Taxon label,Head length,Mass\nLasius niger,0,1\nFormica rufa,,3\n")
    opts = {"mapping": {"name": "Taxon label"}, "wide": {"Mass": "mg", "Head length": "mm"}}
    with pytest.raises(ValueError, match="rights"):
        ingest(db, "globalants", p, "1", **opts)
    ingest(db, "globalants", p, "1", rights="test only", **opts)
    assert db.execute("SELECT count(*) FROM traits").fetchone()[0] == 3
    assert tuple(db.execute("SELECT value,unit FROM traits WHERE trait='Head length'").fetchone()) == ("0", "mm")
    p = file(tmp_path, "binomial;trait;value;units\nLasius niger;Size;1;mm\n")
    ingest(db, "globalants", p, "1", series="other", separator=";", rights="test only")
    p = file(tmp_path, "species,siteID,abundance\nLasius niger,Test,0\n")
    ingest(db, "assemblages", p, "1", rights="test only")
    assert tuple(
        db.execute("SELECT trait_rows,assemblage_rows FROM coverage WHERE species_id=?", (sid,)).fetchone()
    ) == (3, 1)


def test_darwin_core(tmp_path, db):
    seed(db, tmp_path)
    p = tmp_path / "antweb.zip"
    terms = "scientificName occurrenceID genus specificEpithet taxonRank decimalLatitude decimalLongitude datasetKey".split()
    fields = "".join(
        f'<field index="{i}" term="http://rs.tdwg.org/dwc/terms/{term}"/>' for i, term in enumerate(terms, 1)
    )
    with zipfile.ZipFile(p, "w") as z:
        z.writestr(
            "data/meta.xml",
            f"""<archive xmlns="http://rs.tdwg.org/dwc/text/"><core fieldsTerminatedBy="\\t" fieldsEnclosedBy="" ignoreHeaderLines="0">
        <files><location>occ.txt</location></files><id index="0"/>{fields}</core></archive>""",
        )
        z.writestr(
            "data/occ.txt",
            f"A\tLasius niger (L.)\t\tLasius\tniger\tspecies\t0\t10\t{GBIF_DATASET}\n"
            f"B\tLasius niger\tA\tLasius\tniger\tsubspecies\tNaN\t90\t{GBIF_DATASET}\n"
            f"C\tOther species\tC\tOther\tspecies\tspecies\t1\t\t{GBIF_DATASET}\n",
        )
        z.writestr("data/images.txt", "irrelevant")
    ingest(db, "antweb", p, "v1")
    assert db.execute("SELECT georeferenced_rows FROM coverage WHERE name='Lasius niger'").fetchone()[0] == 1
    assert db.execute("SELECT rows_found FROM duplicate_ids").fetchone()[0] == 2
    assert {tuple(r) for r in db.execute("SELECT match_method,warning,latitude FROM review")} == {
        ("check_rank_or_name", "invalid_coordinates", None),
        ("unmatched", "invalid_coordinates", None),
    }
    with pytest.raises(ValueError, match="Foreign"):
        ingest(db, "antweb", file(tmp_path, "id,taxon,datasetKey\nx,Lasius niger,other\n"), "v2")


def test_batch_rolls_back_all(db, tmp_path):
    p = tmp_path / "zip"
    with zipfile.ZipFile(p, "w") as z:
        z.writestr("names.tsv", "species\tid\nLasius niger\tA\n")
        z.writestr("other.csv", "x,y")
    with pytest.raises(ValueError, match="member"):
        ingest(db, "antwiki", p, "1")
    with gzip.open(tmp_path / "test.csv.gz", "wt") as handle:
        handle.write("species,id\nLasius niger,W\n")
    specs = [
        dict(file="zip", source="antwiki", member="names.tsv", version="1", sha256=fingerprint(p)),
        dict(file="test.csv.gz", source="antweb", version="1", rows=2),
    ]
    plan = file(tmp_path, json.dumps(specs), "plan.json")
    with pytest.raises(ValueError, match="count"):
        batch(db, plan)
    assert summary(db) == {"backbone": 0, "sources": []}
    specs[1]["rows"] = 1
    plan.write_text(json.dumps(specs))
    assert len(batch(db, plan)) == 2
    assert lookup(db, "Lasius niger")["records"] == {"antwiki": 1, "antweb": 1}


@pytest.mark.parametrize("fmt", ["csv", "parquet"])
def test_export(db, tmp_path, fmt):
    seed(db, tmp_path)
    dest = tmp_path / "out"
    files = export(db, dest, fmt)
    assert json.loads((dest / "manifest.json").read_text())["files"] == files
    assert all(fingerprint(dest / name) == digest for name, digest in files.items())
    if fmt == "parquet":
        assert pq.read_table(dest / "records.parquet").num_rows == 2
        assert pq.read_table(dest / "review.parquet").num_rows == 0
        assert pq.read_table(dest / "coverage.parquet").column("trait_rows").to_pylist() == [0, 0]
    else:
        assert "Formica rufa" in (dest / "records.csv").read_text()
    with pytest.raises(FileExistsError):
        export(db, dest, fmt)


def test_cli_and_source_contract(tmp_path):
    def cli(*args):
        return run(parser().parse_args(["--db", str(tmp_path / "db"), *args]))

    cli("load", "atlas", str(ROOT / "data/evidence.tsv"), "--version", "pilot")
    assert cli("summary")["sources"][0]["records"] == 24
    assert len(cli("review", "--limit", "2")) == 2
    assert "globalants" not in URLS
    with pytest.raises(ValueError):
        archive_url({"key": GBIF_DATASET, "endpoints": []})
    assert archive_url({"key": GBIF_DATASET, "endpoints": [{"type": "DWC_ARCHIVE", "url": "example"}]}) == "example"
    assert benchmark(25, 100)["integrity"] == "ok"


def test_unresolved_qualifiers_and_zero_coordinates(db, tmp_path):
    seed(db, tmp_path)
    rows = "id,scientificName,genus,specificEpithet,taxonRank,identificationQualifier,latitude,longitude\n"
    rows += "A,Lasius niger,Lasius,niger,species,cf.,5,6\n"
    rows += "B,Lasius niger minor,Lasius,niger,species,,5,6\n"
    rows += "C,Lasius niger,Lasius,niger,species,,0,0\n"
    ingest(db, "antweb", file(tmp_path, rows), "1")
    assert db.execute("SELECT count(*) FROM review").fetchone()[0] == 3
    assert tuple(
        db.execute("SELECT specimen_rows,georeferenced_rows FROM coverage WHERE name='Lasius niger'").fetchone()
    ) == (1, 0)
