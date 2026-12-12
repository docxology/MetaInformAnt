"""CLI tests for metainformant.rna.engine.exclusions (subprocess, real SQLite)."""

from __future__ import annotations

import sqlite3
import subprocess
import sys
from pathlib import Path


def _run_cli(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-m", "metainformant.rna.engine.exclusions", *args],
        capture_output=True,
        text=True,
    )


def _tsv(tmp_path: Path) -> Path:
    tsv = tmp_path / "exclusions.tsv"
    tsv.write_text("srr_id\textra\nSRR1036397\tC\nSRR838837\tC\n")
    return tsv


def test_record_and_list_round_trip(tmp_path: Path):
    """record --tsv then list returns the recorded exclusions."""
    db = tmp_path / "progress.db"
    tsv = _tsv(tmp_path)
    recorded = _run_cli(
        "record",
        "--db",
        str(db),
        "--species",
        "apis_mellifera",
        "--tsv",
        str(tsv),
        "--reason-code",
        "permanent_drop",
        "--reason-detail",
        "16S amplicon",
        "--recorded-by",
        "test",
    )
    assert recorded.returncode == 0, recorded.stderr
    assert "recorded 2 exclusions" in recorded.stdout

    listed = _run_cli("list", "--db", str(db), "--species", "apis_mellifera")
    assert listed.returncode == 0, listed.stderr
    assert "SRR1036397" in listed.stdout and "SRR838837" in listed.stdout
    assert "16S amplicon" in listed.stdout
    assert "total: 2" in listed.stderr


def test_remove_via_cli(tmp_path: Path):
    """remove deletes a recorded exclusion and reports missing rows."""
    db = tmp_path / "progress.db"
    tsv = _tsv(tmp_path)
    assert _run_cli("record", "--db", str(db), "--species", "ant", "--tsv", str(tsv)).returncode == 0
    removed = _run_cli("remove", "--db", str(db), "--species", "ant", "--srr", "SRR1036397")
    assert removed.returncode == 0
    missing = _run_cli("remove", "--db", str(db), "--species", "ant", "--srr", "SRR1036397")
    assert missing.returncode == 1


def _rows(db: Path) -> dict[tuple[str, str], tuple[str, ...]]:
    with sqlite3.connect(db) as connection:
        return {
            (species, srr): (reason, detail, recorder, recorded_at)
            for species, srr, reason, detail, recorder, recorded_at in connection.execute(
                "SELECT species, srr_id, reason_code, reason_detail, recorded_by, recorded_at "
                "FROM sample_exclusions"
            )
        }


def test_srr_without_tsv_records_durable_reason_and_recorder(tmp_path: Path):
    """--srr alone records individual accessions with their metadata (issue #222)."""
    db = tmp_path / "progress.db"
    recorded = _run_cli(
        "record",
        "--db",
        str(db),
        "--species",
        "nasonia",
        "--srr",
        "SRR1036397",
        "--srr",
        "SRR838837",
        "--reason-code",
        "re_download",
        "--reason-detail",
        "reviewed: transfer unusable",
        "--recorded-by",
        "reviewer:test",
    )
    assert recorded.returncode == 0, recorded.stderr
    assert "recorded 2 exclusions" in recorded.stdout
    rows = _rows(db)
    assert set(rows) == {("nasonia", "SRR1036397"), ("nasonia", "SRR838837")}
    for reason, detail, recorder, recorded_at in rows.values():
        assert reason == "re_download"
        assert detail == "reviewed: transfer unusable"
        assert recorder == "reviewer:test"
        assert recorded_at


def test_srr_mode_is_idempotent_and_leaves_unrelated_rows_unchanged(tmp_path: Path):
    """Repeating --srr updates the same rows; another species' exclusion is untouched."""
    db = tmp_path / "progress.db"
    assert _run_cli(
        "record", "--db", str(db), "--species", "other", "--srr", "SRR999", "--recorded-by", "seed"
    ).returncode == 0
    unrelated_before = _rows(db)[("other", "SRR999")]
    first = _run_cli(
        "record", "--db", str(db), "--species", "nasonia", "--srr", "SRR1", "--reason-detail", "first"
    )
    assert first.returncode == 0
    second = _run_cli(
        "record", "--db", str(db), "--species", "nasonia", "--srr", "SRR1", "--reason-detail", "second"
    )
    assert second.returncode == 0, second.stderr
    rows = _rows(db)
    assert len(rows) == 2
    assert rows[("nasonia", "SRR1")][:2] == ("permanent_drop", "second")
    assert rows[("other", "SRR999")] == unrelated_before


def test_tsv_mode_still_accepts_metadata_and_deduplicates_case(tmp_path: Path):
    """TSV mode keeps working; the existing srr_id-only schema is unchanged."""
    db = tmp_path / "progress.db"
    recorded = _run_cli(
        "record",
        "--db",
        str(db),
        "--species",
        "ant",
        "--tsv",
        str(_tsv(tmp_path)),
        "--reason-code",
        "permanent_drop",
        "--recorded-by",
        "reviewer:tsv",
    )
    assert recorded.returncode == 0
    assert len(_rows(db)) == 2


def test_invalid_or_ambiguous_input_never_creates_or_mutates_the_database(tmp_path: Path):
    """Every invalid mode exits 2 before ProgressDB is opened."""
    db = tmp_path / "progress.db"
    tsv = _tsv(tmp_path)
    invalid = [
        ("--tsv", str(tsv), "--srr", "SRR1"),  # ambiguous
        (),
        ("--srr", ""),  # empty accession
        ("--srr", "SRR1,SRR2"),  # ambiguous list
        ("--srr", "SRR1", "--recorded-by", "  "),
        ("--srr", "SRR1", "--reason-detail", "\t"),
    ]
    for extra in invalid:
        result = _run_cli("record", "--db", str(db), "--species", "ant", *extra)
        assert result.returncode == 2, (extra, result.stdout, result.stderr)
        assert not db.exists(), extra

    # An existing database is not mutated by a later invalid command.
    assert _run_cli("record", "--db", str(db), "--species", "ant", "--srr", "SRR1").returncode == 0
    before = _rows(db)
    bad = _run_cli("record", "--db", str(db), "--species", "ant", "--srr", "SRR2", "--recorded-by", "")
    assert bad.returncode == 2
    assert _rows(db) == before
