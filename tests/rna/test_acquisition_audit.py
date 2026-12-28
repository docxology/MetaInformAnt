"""Regression tests for verified-output sequencing technology reuse."""

from __future__ import annotations


import pytest

from metainformant.rna.engine.acquisition_audit import audit_verified_reuse
from metainformant.rna.engine.cohort import (
    CohortError,
    audit_cohort_technology,
    install_cohort,
    load_frozen_cohort,
)
from metainformant.rna.engine.streaming_orchestrator import (
    StreamingPipelineOrchestrator,
)
from tests.rna.frozen_cohort_support import (
    COHORT_ID,
    CONFIG_NAME,
    ROWS,
    SPECIES,
    DataRoot,
    build_frozen_source,
    write_species_yaml,
)

FLAGGED = "SRR101"
PENDING = {"SRR102", "SRR103", "SRR105"}


@pytest.fixture
def campaign(tmp_path, monkeypatch):
    data = DataRoot(tmp_path / "data")
    config = write_species_yaml(data.config_dir, data.index_dir)

    technology = {
        run: ("ILLUMINA", "MiSeq", "RNA-Seq")
        for run, _, _ in ROWS
    }
    technology[FLAGGED] = ("LS454", "", "RNA-Seq")

    build_frozen_source(
        tmp_path / "source",
        config_bytes=config.read_bytes(),
        technology=technology,
    )

    install_cohort(
        tmp_path / "source",
        tmp_path / "cohort",
        cohort_id=COHORT_ID,
    )

    cohort = load_frozen_cohort(tmp_path / "cohort")

    sample = data.write_sample(FLAGGED, config=config)

    monkeypatch.setenv("AMALGKIT_DATA_ROOT", str(data.base))
    monkeypatch.setenv("AMALGKIT_REQUANTIFICATION_POLICY", "preserve")

    return data, cohort, sample


def audit(campaign, policy="preserve"):
    data, cohort, _ = campaign

    return audit_verified_reuse(
        cohort,
        data.config_dir,
        data.base,
        [SPECIES],
        requantification_policy=policy,
    )


def test_verified_output_allows_reuse(campaign):
    data, cohort, _ = campaign

    original = audit_cohort_technology(cohort, [SPECIES])

    assert original["ok"] is False
    assert original["counts"]["unsupported"] == 1

    result = audit(campaign)

    assert result["ok"] is True
    assert result["counts"]["inactive"] == 1
    assert result["counts"]["unsupported"] == 0

    record = next(
        row for row in result["records"]
        if row["accession"] == FLAGGED
    )

    assert record["fields"]["platform"]["status"] == "unsupported"
    assert original["frozen_exclusions"] == 1
    assert result["frozen_exclusions"] == 1

    assert not (data.base / "pipeline_progress.db").exists()


@pytest.mark.parametrize("failure", ["missing", "corrupted"])
def test_missing_or_corrupted_output_remains_blocked(
    campaign, tmp_path, failure
):
    _, _, sample = campaign

    if failure == "missing":
        sample.rename(tmp_path / "removed_sample")
    else:
        (sample / f"{FLAGGED}_abundance.tsv").write_text(
            "corrupted abundance output"
        )

    result = audit(campaign)

    assert result["ok"] is False
    assert result["counts"]["unsupported"] == 1
    assert result["counts"]["inactive"] == 0


def test_non_preserve_policy_remains_strict(campaign):
    result = audit(campaign, policy="all")

    assert result["ok"] is False
    assert result["counts"]["unsupported"] == 1
    assert result["counts"]["inactive"] == 0


def test_discovery_never_schedules_verified_flagged_output(
    campaign, tmp_path
):
    data, cohort, sample = campaign

    orchestrator = StreamingPipelineOrchestrator(
        data.config_dir,
        tmp_path / "logs",
        db_path=tmp_path / "progress.db",
        cohort=cohort,
        allow_verified_technology_reuse=True,
    )

    try:
        tasks = orchestrator.discover_species_tasks(
            CONFIG_NAME,
            max_gb=10000.0,
            threads=1,
        )

        assert {task["srr"] for task in tasks} == PENDING
        assert orchestrator.db.get_state(
            SPECIES, FLAGGED
        ) == "quantified"

        # A stale quantified database row must not grant reuse.
        removed = tmp_path / "removed_sample"
        sample.rename(removed)

        with pytest.raises(
            CohortError, match="acquisition technology audit failed"
        ):
            orchestrator.discover_species_tasks(
                CONFIG_NAME,
                max_gb=10000.0,
                threads=1,
            )

        # Restoring the verified output restores normal scheduling.
        removed.rename(sample)

        tasks = orchestrator.discover_species_tasks(
            CONFIG_NAME,
            max_gb=10000.0,
            threads=1,
        )

        assert {task["srr"] for task in tasks} == PENDING

    finally:
        orchestrator.db.close()
