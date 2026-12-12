"""Exercise the technology audit against real synthetic frozen tables and the CLI."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from metainformant.rna.engine.cohort import CohortError, audit_cohort_technology, install_cohort, load_frozen_cohort
from metainformant.rna.engine.cohort_technology import check_technology_metadata
from tests.rna.frozen_cohort_support import COHORT_ID, ROWS, SPECIES, build_frozen_source


def _install(tmp_path: Path, technology: dict[str, tuple[str, str, str]] | None) -> Path:
    source = build_frozen_source(tmp_path / "source", technology=technology)
    target = tmp_path / "cohort"
    source.root.chmod(0o555)
    install_cohort(source.root, target, cohort_id=COHORT_ID)
    return target


@pytest.fixture
def mixed(tmp_path: Path) -> Path:
    return _install(
        tmp_path,
        {
            "SRR103": ("Illumina", "Illumina NovaSeq 6000", "RNA-Seq"),
            "SRR101": ("ILLUMINA", "HiSeq 2500", "RNA-Seq"),
            "SRR102": ("OXFORD_NANOPORE", "MinION", "RNA-Seq"),
            "SRR105": ("unknown", "", "RNA-Seq"),
            "SRR104": ("PACBIO_SMRT", "Sequel II", "RNA-Seq"),  # Frozen exclusion.
        },
    )


def test_audit_binds_frozen_rows_and_keeps_field_findings(tmp_path: Path, mixed: Path) -> None:
    before = {path: path.read_bytes() for path in mixed.rglob("*") if path.is_file()}
    cohort = load_frozen_cohort(mixed)
    report = audit_cohort_technology(cohort, [SPECIES])
    assert report["cohort_id"] == COHORT_ID
    assert report["definition_sha256"] == cohort.definition_sha256
    assert report["ok"] is False and report["frozen_exclusions"] == 1
    assert report["counts"] == {"supported": 2, "unsupported": 1, "unknown": 1, "missing": 0, "inactive": 0}
    records = {row["accession"]: row for row in report["records"]}
    assert list(records) == ["SRR103", "SRR101", "SRR102", "SRR105"]
    assert records["SRR103"]["fields"]["lib_layout"]["value"] == "PAIRED"
    assert records["SRR101"]["fields"]["lib_layout"]["value"] == "SINGLE"
    assert records["SRR102"]["fields"]["platform"]["status"] == "unsupported"
    assert records["SRR102"]["fields"]["instrument"]["status"] == "unsupported"
    assert records["SRR105"]["fields"]["platform"]["status"] == "unknown"
    assert records["SRR105"]["fields"]["instrument"]["status"] == "missing"
    assert {path: path.read_bytes() for path in mixed.rglob("*") if path.is_file()} == before
    assert not (tmp_path / "pipeline_progress.db").exists()


def test_explicit_inactive_tasks_are_still_reported(mixed: Path) -> None:
    cohort = load_frozen_cohort(mixed)
    report = audit_cohort_technology(cohort, inactive_tasks=((SPECIES, "SRR102"), (SPECIES, "SRR105")))
    assert report["ok"] is True and report["counts"]["inactive"] == 2
    inactive = {row["accession"]: row for row in report["records"] if row["status"] == "inactive"}
    assert inactive["SRR102"]["fields"]["platform"]["status"] == "unsupported"
    assert inactive["SRR105"]["fields"]["platform"]["status"] == "unknown"
    with pytest.raises(CohortError, match="inactive identity is not a selected frozen task"):
        audit_cohort_technology(cohort, inactive_tasks=((SPECIES, "SRR104"),))
    with pytest.raises(CohortError, match="species not in cohort"):
        audit_cohort_technology(cohort, ["unassigned_species"])


def test_missing_metadata_columns_remain_missing(tmp_path: Path) -> None:
    cohort = load_frozen_cohort(_install(tmp_path, None))
    report = audit_cohort_technology(cohort)
    assert report["counts"]["missing"] == 4 and report["ok"] is False
    assert {f for f, result in report["records"][0]["fields"].items() if result["status"] == "missing"} == {
        "platform",
        "instrument",
        "lib_strategy",
    }


def test_metadata_tamper_after_cohort_load_refuses(mixed: Path) -> None:
    cohort = load_frozen_cohort(mixed)
    path = cohort.metadata_path(SPECIES)
    path.chmod(0o644)
    path.write_bytes(path.read_bytes().replace(b"MinION", b"NovaSeq"))
    with pytest.raises(CohortError, match="changed before technology audit"):
        audit_cohort_technology(cohort)


@pytest.mark.parametrize(
    ("field", "value", "status"),
    [
        ("platform", "BGISEQ", "unsupported"),
        ("instrument", "Illumina MiSeq; Oxford Nanopore", "unsupported"),
        ("instrument", "unrecognized sequencer", "unknown"),
        ("lib_strategy", "AMPLICON", "unsupported"),
        ("lib_layout", "SINGLE", "unsupported"),  # Conflicts with manifest paired state.
        ("lib_layout", "NOT PROVIDED", "missing"),
        ("lib_layout", "other", "unknown"),
    ],
)
def test_unapproved_unknown_and_conflicting_fields(field: str, value: str, status: str) -> None:
    metadata = {"platform": "Illumina", "instrument": "MiSeq", "lib_strategy": "RNA-Seq", "lib_layout": "PAIRED"}
    metadata[field] = value
    assert check_technology_metadata(metadata, expected_paired=True)[field]["status"] == status


def _cli(path: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-m", "metainformant.rna.engine.cohort", "audit-technology", "--cohort", str(path), *args],
        check=False,
        capture_output=True,
        text=True,
        timeout=15,
    )


def test_cli_exit_status_and_named_species(mixed: Path, tmp_path: Path) -> None:
    output = _cli(mixed, "--species", SPECIES)
    assert output.returncode == 3 and not output.stderr
    assert json.loads(output.stdout)["counts"]["unsupported"] == 1
    problems = _cli(mixed, "--species", SPECIES, "--problems-only")
    assert problems.returncode == output.returncode
    report = json.loads(problems.stdout)
    assert report["counts"] == json.loads(output.stdout)["counts"]
    assert {record["accession"] for record in report["records"]} == {"SRR102", "SRR105"}
    invalid = _cli(mixed, "--cohort-definition-sha256", "0" * 64)
    assert invalid.returncode == 2 and not invalid.stdout and "differs from the pinned" in invalid.stderr
    supported = _install(tmp_path / "supported", {run: ("ILLUMINA", "MiSeq", "RNA-Seq") for run, _, _ in ROWS})
    output = _cli(supported)
    assert output.returncode == 0 and json.loads(output.stdout)["ok"] is True
