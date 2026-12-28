"""Test provenance, isolation and atomic failure with synthetic records."""

import csv
import sys
from contextlib import closing
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from antdata.__main__ import parser, run
from antdata.genark import convert
from antdata.store import connect, ingest
from antdata.systems import build

ROW = dict(
    taxon="Atta alba",
    assembly="GCF_000000001.1",
    sequences="10",
    span_bp="1000",
    gaps="2",
    unknown_bp="30",
    masked_percent="20",
    biosample="SAMN101",
    bioproject="PRJNA20",
    assembly_date="2024-01-01",
    refseq_items="100",
    gc_percent="40",
    gc_coverage="97",
    repeat_percent="10",
    selected="1",
)


def source(tmp_path, *rows):
    path = tmp_path / "test.tsv"
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ROW.keys(), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return path


def test_inventory_and_review(tmp_path):
    previous = {**ROW, "assembly": "GCF_000000001.2", "selected": "0", "span_bp": "902", "refseq_items": "n/a"}
    other = {**ROW, "assembly": "GCA_000000002.1", "taxon": "Atta rubra", "biosample": "SAMN102", "selected": "0"}
    path = source(tmp_path, previous, ROW, other)
    target = tmp_path / "generated"
    assert run(parser().parse_args(["genark", str(path), str(target)])) == dict(assemblies=3, selected=1, rows=44)
    with pytest.raises(FileExistsError):
        convert(path, target)
    with closing(connect(tmp_path / "study.sqlite")) as db:
        path.write_text("taxon\tid\nAtta alba\ta\n")
        ingest(db, "checklist", path, "1", rights="synthetic")
        ident = db.execute("SELECT species_id FROM accepted").fetchone()[0]
        path.write_text("taxon\treference\nAtta rubra\thttps://example.org/r\nAtta alba\thttps://example.org/a\n")
        with pytest.raises(ValueError, match="rights"):
            ingest(db, "candidates", path, "1")
        ingest(db, "candidates", path, "1", rights="synthetic")
        ingest(db, "observations", target / "observations.tsv", "1", series="test", rights="synthetic")
        assert db.execute("SELECT count(*) FROM species").fetchone()[0] == 1
        out = tmp_path / "result"
        info = build(db, out)
        assert info["genark_assemblies"] == 3 and info["selected_species"] == 1
        assert info["candidate_names"] == 2 and info["linked_candidates"] == 1
        assert info["features"] == 9 and info["unresolved"] == 12
        assert "Atta rubra" in (out / "index.html").read_text()
        with closing(connect(out / "systems.sqlite")) as result:
            assert tuple(result.execute("SELECT * FROM candidate_genera").fetchone()) == ("Atta", 2, 1, 1)
            assert tuple(
                result.execute("SELECT accession,species_id FROM genark_assemblies WHERE selected").fetchone()
            ) == (ROW["assembly"], ident)
            assert (
                result.execute(
                    "SELECT numeric_value FROM values_by_species JOIN features USING(feature_id) WHERE trait='span_bp'"
                ).fetchone()[0]
                == 1000
            )
            assert result.execute("SELECT count(*) FROM observations WHERE trait='refseq_items'").fetchone()[0] == 3
        path.write_text("taxon\treference\nAtta sp.\thttps://example.org/r\n")
        with pytest.raises(ValueError, match="candidate"):
            ingest(db, "candidates", path, "2", rights="synthetic")
        assert db.execute("SELECT count(*) FROM records WHERE source='candidates'").fetchone()[0] == 2


@pytest.mark.parametrize(
    "change",
    [
        {},
        {"assembly": "GCF_000000001.3"},
        {"assembly": "GCF_000000001.3", "taxon": "Atta rubra", "selected": "0"},
        {"assembly": "GCF_000000001"},
        {"gaps": "34"},
        {"gc_percent": "nan"},
        {"gc_coverage": "101.13"},
        {"gc_percent": "n/a"},
        {"assembly_date": "2024-02-30"},
        {"sequences": "0"},
        {"refseq_items": "10.1"},
        {"selected": "yes"},
        {"bioproject": "bad"},
        {"taxon": "Atta cf. alba"},
    ],
)
def test_no_partial_release(tmp_path, change):
    target = tmp_path / "products"
    path = source(tmp_path, ROW, {**ROW, **change})
    with pytest.raises(ValueError):
        convert(path, target)
    assert not target.exists()
