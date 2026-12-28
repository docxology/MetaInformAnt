"""Check held-out estimates and Brownian GLS on known synthetic data."""

import csv
import json
import sys
from contextlib import closing
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from antdata.domains import HEADERS
from antdata.phylogeny import covariance
from antdata.store import connect, ingest
from antdata.systems import build

GENERA = ["Alpha", "Bravo", "Charlie", "Delta", "Echo", "Foxtrot"]
NAMES = [g + " " + s for g in GENERA for s in ["alba", "magna", "parva", "nigra"]]
X = np.arange(24, dtype=float)
Y = 1 + X / 10 + (X % 3) / 20
TREE = dict(
    rooted=True,
    reference="https://example.org/synthetic",
    newick="("
    + ",".join("(" + ",".join(n.replace(" ", "_") + ":1" for n in NAMES if n.startswith(g)) + "):2" for g in GENERA)
    + ");",
)


def feature(trait, domain="phenotype"):
    return dict(series="default", trait=trait, domain=domain)


def plan(**options):
    return {
        "name": "Example",
        "target": feature("area", "spatial"),
        "predictors": {"length": feature("length")},
        "models": {"simple": ["length"]},
        "log10": ["target"],
        **options,
    }


@pytest.fixture
def study(tmp_path):
    path = tmp_path / "input.tsv"
    path.write_text("taxon\tid\n" + "".join(f"{n}\t{i}\n" for i, n in enumerate(NAMES)))
    with closing(connect(tmp_path / "db.sqlite")) as db:
        ingest(db, "checklist", path, "1", rights="synthetic")
        with path.open("w", newline="") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(HEADERS)
            for i, n in enumerate(NAMES):

                def row(trait, value, unit="mm", domain="phenotype", suffix=""):
                    writer.writerow(
                        [
                            f"{trait}-{i}{suffix}",
                            n,
                            domain,
                            trait,
                            value,
                            unit,
                            "category" if unit == "1" else "numeric",
                            "species",
                            n,
                            "synthetic",
                            "https://example.org/test",
                        ]
                    )

                row("area", 10 ** Y[i], "km2", "spatial")
                row("length", X[i])
                row("constant", 1)
                row("group", "A" if i < 20 else "B", "1")
                if i < 19:
                    row("partial", X[i])
                if i == 0:
                    row("partial", X[i], suffix="duplicate")
        ingest(db, "observations", path, "1", rights="synthetic")
        yield db


def test_out_of_genus_predictions_and_gls(study, tmp_path):
    output = tmp_path / "snapshot"
    summary = build(study, output, models=[plan(tree=TREE)])
    assert summary["tree_models"] == summary["evaluated_experiments"] == 1
    assert "ml" in summary["methods"]
    assert "Prediction across genera" in (output / "index.html").read_text()
    with closing(connect(output / "systems.sqlite")) as db:
        assert not db.execute("PRAGMA foreign_key_check").fetchall()
        rows = db.execute("""SELECT name,genus,fold,model,actual,predicted FROM predictions
        JOIN eligibility USING(experiment,species_id) JOIN accepted USING(species_id)""").fetchall()
        assert len(rows) == 48
        assert db.execute("SELECT count(*) FROM genus_errors WHERE gain>0 AND model='simple'").fetchone()[0] == 6
        assert (output / "genus_errors.csv").is_file()
        assert len({(r["genus"], r["fold"]) for r in rows}) == 6
        for name, genus, fold, model, actual, predicted in rows:
            i = NAMES.index(name)
            keep = np.array([not n.startswith(genus + " ") for n in NAMES])
            assert actual == pytest.approx(Y[i])
            expected = Y[keep].mean()
            if model == "simple":
                z = (X - X[keep].mean()) / X[keep].std()
                expected += z[i] * (z[keep] @ Y[keep]) / (1 + z[keep] @ z[keep])
            assert predicted == pytest.approx(expected)
        assert db.execute("SELECT skill FROM scores WHERE model='simple'").fetchone()[0] > 0.95
        matrix, _ = covariance(TREE, NAMES)
        np.testing.assert_equal(matrix, np.eye(24) + 2 * np.kron(np.eye(6), np.ones((4, 4))))
        design = np.column_stack((np.ones(len(X)), X))
        weighted = design.T @ np.linalg.inv(matrix)
        expected = np.linalg.solve(weighted @ design, weighted @ Y)
        signal, a, b = db.execute("SELECT target_k,intercept,coefficients FROM tree_fits").fetchone()
        assert np.isfinite(signal) and signal > 0
        np.testing.assert_allclose([a, json.loads(b)["length"]], expected)


def test_support_and_filter(study, tmp_path):
    out = tmp_path / "snapshot"
    plans = [
        plan(where=dict(feature=feature("group"), equals="A")),
        plan(name="partial", predictors={"length": feature("partial")}),
        plan(name="constant", target=feature("constant")),
    ]
    build(study, out, models=plans)
    with closing(connect(out / "systems.sqlite")) as db:
        rows = db.execute("SELECT experiment,status,included FROM experiments ORDER BY rowid")
        assert list(map(tuple, rows)) == [
            ("Example", "evaluated", 20),
            ("partial", "insufficient_support", 18),
            ("constant", "constant_target", 24),
        ]
        assert db.execute("SELECT count(*) FROM eligibility WHERE reason='outside_filter'").fetchone()[0] == 4
        assert db.execute("SELECT count(*) FROM predictions").fetchone()[0] == 40


@pytest.mark.parametrize(
    ("spec", "message"),
    [
        (plan(target=feature("length")), "distinct"),
        (plan(log10=["length"]), "positive"),
        (plan(target=feature("group")), "numeric"),
        (plan(models={"baseline": ["length"]}), "Reserved"),
        (plan(tree={**TREE, "rooted": False}), "rooted"),
        (plan(tree={**TREE, "newick": TREE["newick"].replace("Alpha_alba", "Other_alba")}), "lacks cohort"),
    ],
)
def test_bad_plan_does_not_publish(study, tmp_path, spec, message):
    out = tmp_path / "snapshot"
    with pytest.raises(ValueError, match=message):
        build(study, out, models=[spec])
    assert not out.exists()


@pytest.mark.parametrize("tree", ["(a:1,b:1);", "((a:1,a:1):2,b:1);", "((a:0,b:1):2,c:1);", "((a:1,b):2,c:1);"])
def test_tree_requires_shared_paths_and_valid_tips(tree):
    with pytest.raises(ValueError):
        covariance({**TREE, "newick": tree}, ["a", "b"])
