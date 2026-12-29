"""End-to-end release, feature and evidence checks with real SQLite and local files."""

import csv
import json
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

import pyarrow.parquet as pq
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from antdata.domains import DOMAINS, HEADERS, SERVICES
from antdata.export import export
from antdata.store import connect, fingerprint, ingest
from antdata.systems import build

ROOT = Path(__file__).resolve().parents[1]

NAMES = ["Lasius niger", "Formica rufa", "Atta cephalotes", "Atta colombica", "Lasius flavus", "Formica fusca"]


def row(i, trait="width", value="1", domain="phenotype", unit="mm", kind="numeric", grain="species"):
    return [
        f"{trait}-{i}",
        NAMES[i],
        domain,
        trait,
        str(value),
        unit,
        kind,
        grain,
        "entity",
        "example",
        "https://example.org/study",
    ]


def load(db, tmp_path, rows, version="1"):
    path = tmp_path / "values.tsv"
    with path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(HEADERS)
        w.writerows(rows)
    ingest(db, "observations", path, version, rights="test data")


@pytest.fixture
def db(tmp_path):
    with closing(connect(tmp_path / "live.sqlite")) as db:
        p = tmp_path / "checklist.tsv"
        p.write_text("taxon\tid\n" + "".join(f"{n}\t{i}\n" for i, n in enumerate(NAMES)))
        ingest(db, "checklist", p, "1", rights="test data")
        yield db


def selector(trait, domain="phenotype", **kwargs):
    return dict(domain=domain, series="default", trait=trait, **kwargs)


def test_paired_snapshots(db, tmp_path):
    rows = []
    for i, n in enumerate([1, 1, 2, 3, 4, 90]):
        rows += [
            row(i, value=n),
            row(i, "span", -n, "dna", "Mb"),
            row(i, "group", "<A>" if i % 2 else "B", "ecology", "1", "category"),
        ]
    rows += [row(0, "survey", "A123", "epigenome", "1", "accession", "study"), row(0, "body", 3, grain="individual")]
    unknown = row(0, "body", 4)
    unknown[0] = "unresolved"
    unknown[1] = "Formica sp."
    load(db, tmp_path, rows + [unknown])
    result = tmp_path / "snapshot"
    width = selector("width")
    summary = build(db, result, [[width, selector("span", "dna")], [selector("group", "ecology"), width]])
    assert summary["unresolved"] == 1 and summary["species_with_observations"] == 6
    assert set(summary["methods"]) == {
        "core",
        "ecology",
        "information",
        "math",
        "multiomics",
        "networks",
        "phenotype",
        "quality",
    }
    with closing(connect(result / "systems.sqlite")) as read:
        assert read.execute("PRAGMA query_only").fetchone()[0] == 1
        assert {r[0] for r in read.execute("SELECT module FROM module_inventory")} == set(DOMAINS | SERVICES)
        assert tuple(
            read.execute(
                "SELECT shared_species,spearman,omissions_defined FROM comparisons WHERE status='descriptive'"
            ).fetchone()
        ) == pytest.approx((6, -1, 6))
        assert read.execute("SELECT count(*) FROM omissions").fetchone()[0] == 6
        assert read.execute("SELECT sum(n_species) FROM strata").fetchone()[0] == 6
        assert read.execute("SELECT count(*) FROM paired_values").fetchone()[0] == 12
        assert read.execute("SELECT sum(iqr_flag) FROM values_by_species").fetchone()[0] == 2
        assert read.execute("SELECT count(*) FROM values_by_species").fetchone()[0] == 18
        assert read.execute("SELECT entropy_bits FROM features WHERE trait='group'").fetchone()[0] == pytest.approx(1)
        assert read.execute("SELECT count(*) FROM features WHERE domain='epigenome'").fetchone()[0] == 0
        assert read.execute("SELECT count(*) FROM species_profile").fetchone()[0] == 6
        with pytest.raises(sqlite3.OperationalError):
            read.execute("DELETE FROM comparisons")
    assert "&lt;A&gt;" in (result / "index.html").read_text()
    manifest = json.loads((result / "manifest.json").read_text())
    assert all(fingerprint(result / file) == sha for file, sha in manifest["files"].items())
    with pytest.raises(FileExistsError):
        build(db, result)
    load(db, tmp_path, [row(0, value=0)], "2")
    export(db, tmp_path / "exchange", "parquet")
    table = pq.read_table(tmp_path / "exchange/observations.parquet")
    assert table.column("value").to_pylist() == ["0"]
    assert table.column("version").to_pylist() == ["2"]


def test_uncertainty_and_units(db, tmp_path):
    rows = [row(i, value=i) for i in range(6)] + [row(i, "length", 10) for i in range(6)]
    rows += [row(0, unit="cm"), row(1, "mass", 22, unit="g")]
    rows[-2][0] = "extra"
    duplicate = row(0, value=100)
    duplicate[0] = "second"
    load(db, tmp_path, rows + [duplicate])
    result = tmp_path / "report"
    with pytest.raises(ValueError, match="Expected one"):
        build(db, result, [[selector("width"), selector("length")]])
    assert not result.exists()
    width = selector("width", unit="mm")
    build(db, result, [[width, selector("length")], [width, selector("mass")]])
    with closing(connect(result / "systems.sqlite")) as read:
        assert tuple(
            read.execute(
                "SELECT usable_species,ambiguous_species FROM features WHERE trait='width' AND unit='mm'"
            ).fetchone()
        ) == (5, 1)
        assert {r[0] for r in read.execute("SELECT status FROM comparisons")} == {"insufficient_overlap", "constant"}
        assert read.execute("SELECT count(spearman) FROM comparisons").fetchone()[0] == 0


@pytest.mark.parametrize(
    ("column", "bad"),
    [
        ("domain", "ml"),
        ("grain", "unknown"),
        ("value", "NaN"),
        ("value", "1_000"),
        ("unit", ""),
        ("reference", "file:///tmp/file"),
        ("kind", "maybe"),
    ],
)
def test_reject_bad_rows(db, tmp_path, column, bad):
    invalid = row(1)
    invalid[HEADERS.index(column)] = bad
    with pytest.raises(ValueError, match="record 2"):
        load(db, tmp_path, [row(0), invalid])
    assert not db.execute("SELECT * FROM observations").fetchall()


def test_identity_and_migration(db, tmp_path):
    with pytest.raises(ValueError, match="Duplicate observation"):
        load(db, tmp_path, [row(0), row(0)])
    with pytest.raises(ValueError, match="one taxonomy"):
        ingest(db, "antwiki", tmp_path / "checklist.tsv", "1")
    db.executescript("DROP VIEW observations; PRAGMA user_version=2;")
    with closing(connect(tmp_path / "live.sqlite")) as reopened:
        assert reopened.execute("SELECT count(*) FROM accepted").fetchone()[0] == 6
        assert reopened.execute("SELECT count(*) FROM observations").fetchone()[0] == 0


def test_scale_cli_and_format():
    from antdata.__main__ import parser, run

    summary = run(parser().parse_args(["benchmark-systems", "--species", "12"]))
    assert summary["observations"] == 48 and summary["comparisons"] == 1
    assert summary["synthetic"] is True
    with (ROOT / "data/observations_header.tsv").open() as stream:
        assert tuple(next(csv.reader(stream, delimiter="\t"))) == HEADERS


def test_domain_support_across_series_and_genera(db, tmp_path):
    # In each of three genera, one of two species is measured in both domains.
    for series, entries in {
        "a": [(0, "dna"), (0, "phenotype"), (1, "dna"), (2, "phenotype"), (2, "dna")],
        "b": [(1, "phenotype"), (2, "phenotype"), (2, "dna")],
    }.items():
        path = tmp_path / (series + ".tsv")
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(HEADERS)
            writer.writerows(row(i, trait=domain, domain=domain) for i, domain in entries)
        ingest(db, "observations", path, "1", series=series, rights="test data")
    out = tmp_path / "support"
    build(db, out)
    with closing(connect(out / "systems.sqlite")) as read:
        assert tuple(
            read.execute("""SELECT shared_species,shared_genera,distinct_series_species,
            min_after_series_drop,limiting_series,min_after_genus_drop,largest_genus,expected_within_genera
            FROM domain_support WHERE domain_a='dna' AND domain_b='phenotype'""").fetchone()
        ) == (3, 3, 2, 1, "a", 2, "Atta", 1.5)
        assert (
            read.execute("SELECT count(*) FROM domain_support").fetchone()[0] == len(DOMAINS) * (len(DOMAINS) - 1) // 2
        )
        assert not read.execute(
            "SELECT 1 FROM domain_support WHERE shared_species=0 AND limiting_series IS NOT NULL"
        ).fetchone()
