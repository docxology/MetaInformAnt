"""Ledger admission and publication projection using disposable Git and cohort data."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from metainformant.rna.engine.cohort import load_frozen_cohort
from metainformant.rna.engine.quant_snapshot import EXIT_CONFLICT, main as export
from metainformant.rna.engine.reviewed_exclusions import (
    SCHEMA,
    ReviewedExclusionError,
    load_reviewed_exclusions,
    reconcile_reviewed_exclusions,
    require_append_only,
)
from tests.rna.frozen_cohort_support import SPECIES, sha
from tests.rna.test_quant_snapshot import Campaign, _git, _tree

LEDGER = "reviews/exclusions.jsonl"


def decision(run: str = "SRR102", *, rationale: str = "Incompatible fixture category") -> dict[str, str]:
    return {
        "species": SPECIES,
        "accession": run,
        "reason_code": "permanent_drop",
        "rationale": rationale,
        "evidence_ref": "fixture-review-evidence",
        "reviewer": "fixture-maintainer",
        "review_ref": "https://github.com/fixture/project/pull/2#pullrequestreview-123",
    }


def write_ledger(campaign: Campaign, *rows: dict[str, str], **header_changes: str) -> tuple[str, str]:
    cohort = load_frozen_cohort(campaign.cohort)
    header = {"schema": SCHEMA, "cohort_id": cohort.cohort_id, "cohort_definition_sha256": cohort.definition_sha256}
    header.update(header_changes)
    return commit_ledger(campaign, "".join(json.dumps(record) + "\n" for record in (header, *rows)).encode())


def commit_ledger(campaign: Campaign, content: bytes) -> tuple[str, str]:
    if not (campaign.repo / ".git").exists():
        campaign.repo.mkdir()
        _git(campaign.repo, "init", "-q")
        _git(campaign.repo, "config", "commit.gpgsign", "false")
    path = campaign.repo / LEDGER
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(content)
    _git(campaign.repo, "add", "--", LEDGER)
    _git(campaign.repo, "commit", "--allow-empty", "-qm", "fixture ledger")
    return _git(campaign.repo, "rev-parse", "HEAD").strip(), sha(content)


def approved_args(campaign: Campaign, commit: str, digest: str) -> list[str]:
    return [
        "--git-tree", f"{campaign.repo}:HEAD", "--reviewed-exclusions", LEDGER,
        "--reviewed-exclusions-commit", commit, "--reviewed-exclusions-sha256", digest,
    ]


@pytest.fixture
def reviewed_campaign(tmp_path: Path) -> Campaign:
    return Campaign(tmp_path)


def test_reads_approved_git_bytes_without_using_working_copy(reviewed_campaign: Campaign) -> None:
    cohort = load_frozen_cohort(reviewed_campaign.cohort)
    commit, digest = write_ledger(reviewed_campaign, decision())
    (reviewed_campaign.repo / LEDGER).write_text("wrong working bytes")
    ledger = load_reviewed_exclusions(cohort, repo=reviewed_campaign.repo, path=LEDGER, commit=commit, sha256=digest)
    projection = reconcile_reviewed_exclusions(cohort, ledger, selected=[SPECIES], quantified={(SPECIES, "SRR101")})
    assert projection["totals"] == {"quantified": 1, "approved_excluded": 1, "outstanding": 2}
    assert projection["approved_exclusions"] == [{"species": SPECIES, "accession": "SRR102"}]
    assert projection["by_species"][SPECIES]["frozen_excluded"] == 1
    assert (reviewed_campaign.repo / LEDGER).read_text() == "wrong working bytes"
    with pytest.raises(ReviewedExclusionError, match="Git commit"):
        load_reviewed_exclusions(cohort, repo=reviewed_campaign.repo, path=LEDGER, commit="HEAD", sha256=digest)
    with pytest.raises(ReviewedExclusionError, match="differs from the approved digest"):
        load_reviewed_exclusions(cohort, repo=reviewed_campaign.repo, path=LEDGER, commit=commit, sha256="0" * 64)


@pytest.mark.parametrize(("rows", "diagnosis"), [
    ([decision(), decision()], "duplicate decision"),
    ([decision("SRR105"), decision("SRR102")], "unordered"),
    ([decision("SRR104")], "active frozen task"),
    ([decision("SRR999")], "active frozen task"),
    ([dict(decision(), reason_code="temporary")], "permanent_drop"),
    ([dict(decision(), review_ref="https://github.com/fixture/project/pull/2")], "immutable GitHub"),
])
def test_refuses_unqualified_records(reviewed_campaign: Campaign, rows: list[dict[str, str]], diagnosis: str) -> None:
    cohort = load_frozen_cohort(reviewed_campaign.cohort)
    commit, digest = write_ledger(reviewed_campaign, *rows)
    with pytest.raises(ReviewedExclusionError, match=diagnosis):
        load_reviewed_exclusions(cohort, repo=reviewed_campaign.repo, path=LEDGER, commit=commit, sha256=digest)


def test_refuses_changed_predecessor_and_accepts_idempotent_append(reviewed_campaign: Campaign) -> None:
    cohort = load_frozen_cohort(reviewed_campaign.cohort)

    def load(*records: dict[str, str]):
        commit, digest = write_ledger(reviewed_campaign, *records)
        return load_reviewed_exclusions(cohort, repo=reviewed_campaign.repo, path=LEDGER, commit=commit, sha256=digest)

    first = load(decision())
    require_append_only(first, first)
    require_append_only(first, load(decision(), decision("SRR105")))
    with pytest.raises(ReviewedExclusionError, match="changed or removed"):
        require_append_only(first, load(decision(rationale="revised")))
    with pytest.raises(ReviewedExclusionError, match="changed or removed"):
        require_append_only(first, load())


def test_invalid_frozen_definition_hash_and_duplicate_json_members_fail(reviewed_campaign: Campaign) -> None:
    cohort = load_frozen_cohort(reviewed_campaign.cohort)
    commit, digest = write_ledger(reviewed_campaign, decision(), cohort_definition_sha256="1" * 64)
    with pytest.raises(ReviewedExclusionError, match="definition digest differs"):
        load_reviewed_exclusions(cohort, repo=reviewed_campaign.repo, path=LEDGER, commit=commit, sha256=digest)
    commit, digest = commit_ledger(reviewed_campaign, b'{"schema": "x", "schema": "y"}\n')
    with pytest.raises(ReviewedExclusionError, match="duplicate JSON member"):
        load_reviewed_exclusions(cohort, repo=reviewed_campaign.repo, path=LEDGER, commit=commit, sha256=digest)


def test_execution_refuses_overlapping_verified_quant_before_writing(
    reviewed_campaign: Campaign, capsys: pytest.CaptureFixture[str],
) -> None:
    campaign = reviewed_campaign
    commit, digest = write_ledger(campaign, decision("SRR101"))
    before = _tree(campaign.root.base)
    assert export(campaign.args(*approved_args(campaign, commit, digest), "--execute", "--inventory-dir", str(campaign.inventory))) == EXIT_CONFLICT
    report = json.loads(capsys.readouterr().out)
    assert report["reviewed_publication"] is None
    assert report["reviewed_conflicts"]["tasks"][0]["run"] == "SRR101"
    assert not campaign.dest.exists() and not campaign.inventory.exists()
    assert _tree(campaign.root.base) == before


def test_valid_projection_and_inventory_are_idempotent(
    reviewed_campaign: Campaign, capsys: pytest.CaptureFixture[str],
) -> None:
    campaign = reviewed_campaign
    commit, digest = write_ledger(campaign, decision())
    params = approved_args(campaign, commit, digest)
    before = _tree(campaign.root.base), _tree(campaign.cohort)
    assert export(campaign.args(*params)) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["task_states"] == {"approved_excluded": 1, "not_reusable": 1, "pending": 1, "present": 1}
    assert not campaign.inventory.exists() and not campaign.dest.exists()
    execution = campaign.args(*params, "--execute", "--inventory-dir", str(campaign.inventory))
    assert export(execution) == 0
    saved = json.loads(capsys.readouterr().out)
    assert saved["reviewed_publication"] == plan["reviewed_publication"]
    tasks = campaign.inventory / f"{SPECIES}.tasks.tsv"
    assert "SRR102\ttask\tapproved_excluded\n" in tasks.read_text()
    assert export(execution) == 0
    assert json.loads(capsys.readouterr().out)["inventory_changed"] == []
    saved_bytes = _tree(campaign.inventory)
    assert export(campaign.args("--execute", "--inventory-dir", str(campaign.inventory))) == EXIT_CONFLICT
    assert "previously approved" in json.loads(capsys.readouterr().out)["inventory_error"]
    assert _tree(campaign.inventory) == saved_bytes
    assert (_tree(campaign.root.base), _tree(campaign.cohort)) == before
