"""Catalogue expansion, blocked representation analysis and provider file checks."""

import csv
import json
import sys
import zipfile
from contextlib import closing
from pathlib import Path

import numpy as np
import pytest
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from antdata.fetch import acquire, failure_reason, validate_payload
from antdata.ncbi_taxonomy import HEADERS
from antdata.store import connect
from antdata.systems import build
from antdata.taxonomy import FIELDS


def fixture_tables(path, all_positive=False):
    with (path / "nodes.tsv").open("w") as f, (path / "references.tsv").open("w") as g:
        nodes = csv.writer(f, delimiter="\t")
        refs = csv.writer(g, delimiter="\t")
        nodes.writerow(HEADERS)
        refs.writerow(FIELDS)
        nodes.writerow([36668, "Formicidae", "family", "", "", "test"])
        nodes.writerow([20, "Alpha sp. specimen", "species", 36668, "", "test"])
        nodes.writerow([21, "Alpha extra", "species", 36668, "", "test"])
        for i, genus in enumerate(("Alpha", "Beta", "Gamma", "Delta", "Epsilon", "Zeta")):
            for j, epithet in enumerate(("alba", "nigra", "rubra", "magna", "parva", "sola")):
                num = 100 + 10 * i + j
                name = genus + " " + epithet
                if j < 3 or all_positive:
                    nodes.writerow([num, name, "species", 36668, "", "test"])
                labels = ["A", "B"][: 1 + j % 2] if j < 5 else []
                refs.writerow(
                    [name, "listed", "", "", 1900 + 10 * j + i, json.dumps(labels), "https://example.org/list", num]
                )


def test_held_out_catalogue(tmp_path):
    fixture_tables(tmp_path)
    out = tmp_path / "snapshot"
    with closing(connect(tmp_path / "source.sqlite")) as db:
        result = build(db, out, taxonomy_directory=tmp_path, coverage_models=True)
        assert result["catalog_names"] == 37 and result["coverage_models"] == "evaluated"
        assert result["registered_species"] == 0 and "ml" in result["methods"]
        assert not db.execute("SELECT 1 FROM species").fetchone()
    with closing(connect(out / "systems.sqlite")) as db:
        assert db.execute("SELECT count(*) FROM ncbi_nodes").fetchone()[0] == 21
        assert db.execute("SELECT count(*) FROM catalog_inventory WHERE name LIKE '%sp.%'").fetchone()[0] == 0
        assert db.execute("SELECT count(*) FROM coverage_predictions").fetchone()[0] == 120
        assert (
            db.execute("SELECT count(*) FROM catalog_inventory WHERE eligibility='missing_area_labels'").fetchone()[0]
            == 6
        )
        assert db.execute("SELECT listed_names FROM area_inventory WHERE area='A'").fetchone()[0] == 30
        assert not db.execute(
            "SELECT genus FROM coverage_predictions GROUP BY genus HAVING count(distinct fold)>1"
        ).fetchall()
        assert (
            db.execute(
                "SELECT count(*) FROM coverage_predictions WHERE model='prevalence' AND abs(probability-0.6)>1e-9"
            ).fetchone()[0]
            == 0
        )
        assert db.execute("SELECT brier FROM coverage_scores WHERE model='prevalence'").fetchone()[0] == pytest.approx(
            0.24
        )
        for row in db.execute("""SELECT year_values.description_year,year_values.area_labels,f.parameters,p.probability
          FROM coverage_predictions p JOIN coverage_folds f USING(model,fold)
          JOIN catalog_inventory year_values USING(name) WHERE p.model='combined'"""):
            year, areas, raw, prob = row
            params = json.loads(raw)
            z = (np.array([year, np.log10(areas)]) - params["center"]) / params["scale"]
            expected = 1 / (1 + np.exp(-params["intercept"] - z @ params["coef"]))
            assert expected == pytest.approx(prob)


def test_no_taxonomy_or_outcome_variation(tmp_path):
    fixture_tables(tmp_path, True)
    with closing(connect(tmp_path / "source.sqlite")) as db:
        with pytest.raises(ValueError, match="taxonomy"):
            build(db, tmp_path / "bad", coverage_models=True)
        summary = build(db, tmp_path / "snapshot", coverage_models=True, taxonomy_directory=tmp_path)
        assert summary["coverage_models"] == "insufficient_classes"
        assert "ml" not in summary["methods"]


def test_file_screen_and_receipt_safety(tmp_path):
    path = tmp_path / "table"
    path.write_text("name\ttaxon\n1\tAlpha alba\n", encoding="utf-16")
    validate_payload("antwiki", path)
    for text in ("", "<html>\tbad\n", '{"error":"invalid"}', "Failure"):
        path.write_text(text)
        with pytest.raises(ValueError):
            validate_payload("antwiki", path)
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("documentation.pdf", "unused")
    with pytest.raises(ValueError):
        validate_payload("antweb", path)
    with zipfile.ZipFile(path, "a") as z:
        z.writestr("records.csv", "id,taxon\n1,Alpha alba\n")
    validate_payload("antweb", path)
    with pytest.raises(FileExistsError):
        acquire(tmp_path)
    assert failure_reason(requests.exceptions.ProxyError("403 confidential")) == "proxy_denied"
    assert failure_reason(requests.exceptions.Timeout("private")) == "timeout"


def test_record_keys_preserve_unmatched_and_suppress_conflicts(tmp_path):
    from antdata.store import ingest

    fixture_tables(tmp_path)
    with (tmp_path / "references.tsv").open("a") as f:
        csv.writer(f, delimiter="\t").writerow(
            ["Alpha nigra", "fossil", "", "", "", "[]", "https://example.org/other", 42]
        )
    checklist = tmp_path / "study.tsv"
    checklist.write_text("taxon\tid\nAlpha alba\t1\nAlpha nigra\t2\n")
    candidates = tmp_path / "candidates.tsv"
    candidates.write_text(
        "taxon\treference\n"
        "Alpha extra\thttps://example.org/list\n"
        "Alpha magna\thttps://example.org/list\n"
        "Alpha ignota\thttps://example.org/list\n"
    )
    out = tmp_path / "snapshot"
    with closing(connect(tmp_path / "source.sqlite")) as db:
        ingest(db, "checklist", checklist, "1", rights="test data")
        ingest(db, "candidates", candidates, "1", rights="test data")
        build(db, out, taxonomy_directory=tmp_path)
    with closing(connect(out / "systems.sqlite")) as db:
        rows = db.execute("""SELECT raw_name,species_id IS NOT NULL,decision,tax_id,index_version
          FROM record_keys ORDER BY release_id,row_no""").fetchall()
        assert [tuple(r) for r in rows] == [
            ("Alpha alba", 1, "both", 100, "test"),
            ("Alpha nigra", 1, "conflict", None, None),
            ("Alpha extra", 0, "ncbi", 21, "test"),
            ("Alpha magna", 0, "checklist", None, None),
            ("Alpha ignota", 0, "unresolved", None, None),
        ]
        assert len(rows) == db.execute("SELECT count(*) FROM records").fetchone()[0]
