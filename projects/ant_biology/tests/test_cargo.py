"""Exercise historical page conversion and real registry ingestion."""

import json
import sys
from contextlib import closing
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from antdata.__main__ import parser, run
from antdata.cargo import convert
from antdata.store import connect, ingest, fingerprint


def test_cargo_archive(tmp_path):
    raw = tmp_path / "pages.json"
    dest = tmp_path / "out"
    page = dict(
        Page="Atta alba",
        TaxonName_Species="Atta alba",
        TaxonName_Genus="Atta",
        FlightMonth_Month=["Feb", ["Jan", "Feb"]],
        Karyotype_Haploid=[12, ["", 12]],
        Karyotype_Diploid=[24, 26],
        Associate_AssociateTaxon=["unknown", "Atta beta", "Atta beta", "Atta sp."],
    )
    other = dict(page, Page="Atta beta", TaxonName_Species="Atta beta", TaxonName_ClassificationStatus="unresolved")
    raw.write_text(json.dumps({"antwiki": [page, other, {"Page": "Atta"}]}))
    args = parser().parse_args(["cargo", str(raw), str(dest), "--reference", "https://example.org/archive"])
    report = run(args)
    assert report["traits"] == {"associate_labels": 1, "flight_months": 1, "haploid_count": 1}
    assert report["eligible"] == 1 and report["pages"] == 3
    assert report["source_sha256"] == fingerprint(raw)
    with closing(connect(tmp_path / "live.sqlite")) as db:
        ingest(db, "observations", dest / "observations.tsv", "1", rights="test data")
        assert dict(db.execute("SELECT trait,value FROM observations")) == {
            "associate_labels": "1",
            "flight_months": "2",
            "haploid_count": "12",
        }
        assert not db.execute("SELECT 1 FROM species").fetchone()
    with pytest.raises(FileExistsError):
        run(args)


def test_bad_archive(tmp_path):
    path = tmp_path / "bad"
    dest = tmp_path / "private"
    for rows in [[], [None], [{"Page": "A"}] * 2]:
        path.write_text(json.dumps(dict(antwiki=rows)))
        with pytest.raises(ValueError):
            convert(path, dest, "https://example.org/edition")
        assert not dest.exists()
    with pytest.raises(ValueError, match="HTTPS"):
        convert(path, dest, "https://example.org/?token=private")


def test_optional_documentation_counts(tmp_path):
    raw = tmp_path / "pages.json"
    page = dict(
        Page="Atta alba",
        TaxonName_Species="Atta alba",
        TaxonName_Genus="Atta",
        Associate_Source=["X &amp; Y", ["X  & Y", "Z; W", "&nbsp;"]],
        TypeSpecimen_Institution="Museum",
        TypeSpecimen_PublishedName=["Atta beta", "Atta beta"],
        TypeSpecimen_Country=[None, " "],
    )
    raw.write_text(json.dumps({"antwiki": [page, dict(page, TaxonName_Species="", Page="Atta")]}))
    ref = "https://example.org/archive"
    default = convert(raw, tmp_path / "default", ref)
    assert default["rows"] == 0
    dest = tmp_path / "with"
    args = parser().parse_args(["cargo", str(raw), str(dest), "--reference", ref, "--documentation"])
    report = run(args)
    assert report["include_documentation"] and report["rows"] == 3
    with closing(connect(tmp_path / "study.sqlite")) as db:
        ingest(db, "observations", dest / "observations.tsv", "1", rights="test only")
        assert dict(db.execute("SELECT trait,value FROM observations")) == {
            "associate_sources": "2",
            "type_institutions": "1",
            "type_names": "1",
        }
        assert not db.execute("SELECT 1 FROM species").fetchone()
