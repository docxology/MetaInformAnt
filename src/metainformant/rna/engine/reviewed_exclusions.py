"""Verify the immutable, maintainer-approved ledger for a frozen cohort.

Both schemas use a commit and ledger SHA-256 verified independently against
the maintainer's review. Version 1 also records each underlying decision's
prior review. Version 2 lets the maintainer approve the decisions together in
the exact ledger revision. The offline loader verifies the supplied pin and
does not establish that a GitHub review occurred.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass, replace
from pathlib import Path, PurePosixPath
from typing import Any

from metainformant.rna.engine.cohort import PERMANENT_DROP, FrozenCohort, select_cohort_species

SCHEMA = "metainformant.rna.reviewed_exclusions.v1"
SCHEMA_V2 = "metainformant.rna.reviewed_exclusions.v2"
_GIT_OID = re.compile(r"[0-9a-f]{40}(?:[0-9a-f]{24})?")
_SHA256 = re.compile(r"[0-9a-f]{64}")
_LOGIN = re.compile(r"[A-Za-z0-9](?:[A-Za-z0-9-]{0,37}[A-Za-z0-9])?")
_REVIEW = re.compile(
    r"https://github\.com/[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+/pull/[1-9][0-9]*#pullrequestreview-[1-9][0-9]*"
)
_HEADER_FIELDS = frozenset({"schema", "cohort_id", "cohort_definition_sha256"})
_DECISION_FIELDS_V2 = frozenset({"species", "accession", "reason_code", "rationale", "evidence_ref"})
_DECISION_FIELDS_V1 = _DECISION_FIELDS_V2 | {"reviewer", "review_ref"}
_MAX_LEDGER_BYTES = 16 * 1024 * 1024


class ReviewedExclusionError(ValueError):
    """The ledger cannot establish a valid reviewed exclusion."""


class ReviewedExclusionConflict(ReviewedExclusionError):
    """An approved exclusion conflicts with an existing quantification."""

    def __init__(self, keys: Iterable[tuple[str, str]]) -> None:
        self.keys = tuple(sorted(keys))
        examples = ", ".join(f"{species}/{run}" for species, run in self.keys[:8])
        super().__init__(f"reviewed exclusion overlaps quantification evidence for {len(self.keys)} task(s): {examples}")


@dataclass(frozen=True, slots=True)
class ExclusionDecision:
    species: str
    accession: str
    reason_code: str
    rationale: str
    evidence_ref: str
    reviewer: str | None = None
    review_ref: str | None = None

    @property
    def key(self) -> tuple[str, str]:
        return self.species, self.accession


@dataclass(frozen=True, slots=True)
class ReviewedExclusions:
    commit: str
    path: str
    sha256: str
    cohort_id: str
    cohort_definition_sha256: str
    decisions: tuple[ExclusionDecision, ...]
    predecessor_commit: str | None = None
    predecessor_sha256: str | None = None
    schema: str = SCHEMA


def _objects(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ReviewedExclusionError("duplicate JSON member")
    return result


def _record(line: str, number: int, fields: frozenset[str]) -> dict[str, str]:
    try:
        value = json.loads(line, object_pairs_hook=_objects)
    except (ValueError, RecursionError) as error:
        raise ReviewedExclusionError(f"ledger line {number}: invalid JSON ({error})") from None
    if not isinstance(value, dict) or value.keys() != fields:
        raise ReviewedExclusionError(f"ledger line {number}: unexpected record fields")
    if any(not isinstance(item, str) or not item.strip() or item.strip() != item for item in value.values()):
        raise ReviewedExclusionError(f"ledger line {number}: every field needs a nonempty trimmed string")
    if any(any(ord(char) < 32 or ord(char) == 127 for char in item) for item in value.values()):
        raise ReviewedExclusionError(f"ledger line {number}: control characters are unavailable")
    return value


def _git(repo: Path, *arguments: str) -> bytes:
    environment = {key: value for key, value in os.environ.items() if not key.startswith("GIT_")}
    environment.update(GIT_NO_LAZY_FETCH="1", GIT_OPTIONAL_LOCKS="0", GIT_TERMINAL_PROMPT="0")
    try:
        result = subprocess.run(
            ["git", "--no-replace-objects", "-C", str(repo), *arguments],
            env=environment, stdin=subprocess.DEVNULL, capture_output=True, check=False, timeout=15,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        raise ReviewedExclusionError(f"cannot read the local Git ledger ({error})") from None
    if result.returncode:
        raise ReviewedExclusionError("cannot read the approved ledger from local Git; fetch its exact reviewed objects separately")
    return result.stdout


def load_reviewed_exclusions(
    cohort: FrozenCohort, *, repo: Path, path: str, commit: str, sha256: str,
) -> ReviewedExclusions:
    """Read the exact local Git blob and check the independently approved pin."""
    label = f"{commit}:{path}"
    if _GIT_OID.fullmatch(commit) is None or _SHA256.fullmatch(sha256) is None:
        raise ReviewedExclusionError("approved ledger requires an exact Git commit and full SHA-256")
    parts = PurePosixPath(path)
    if (
        parts.is_absolute() or not parts.parts or parts.as_posix() != path
        or any(part in {".", ".."} for part in parts.parts)
        or any(ord(char) < 32 or ord(char) == 127 for char in path)
    ):
        raise ReviewedExclusionError("approved ledger needs a normalized repository-relative path")
    if (
        _git(repo, "rev-parse", "--verify", "--end-of-options", commit) != commit.encode("ascii") + b"\n"
        or _git(repo, "cat-file", "-t", commit) != b"commit\n"
    ):
        raise ReviewedExclusionError(f"{label}: the approved object must be an exact commit")
    tree = _git(repo, "ls-tree", "-z", "--full-tree", commit, "--", f":(literal){path}")
    entry, _, found = tree.partition(b"\t")
    fields = entry.split()
    if found != os.fsencode(path) + b"\0" or len(fields) != 3 or fields[:2] != [b"100644", b"blob"]:
        raise ReviewedExclusionError(f"{label}: expected a single regular ledger blob in the approved tree")
    blob = fields[2].decode("ascii")
    size = _git(repo, "cat-file", "-s", blob)
    if not size.strip().isdigit() or not 0 < int(size) <= _MAX_LEDGER_BYTES:
        raise ReviewedExclusionError(f"{label}: ledger blob is empty or exceeds the supported size")
    raw = _git(repo, "cat-file", "blob", blob)
    if len(raw) != int(size) or hashlib.sha256(raw).hexdigest() != sha256:
        raise ReviewedExclusionError(f"{label}: ledger SHA-256 differs from the approved digest")
    try:
        header, *lines = raw.decode("utf-8").splitlines()
    except (UnicodeError, ValueError):
        raise ReviewedExclusionError(f"{label}: expected UTF-8 JSON Lines") from None
    try:
        header_record = _record(header, 1, _HEADER_FIELDS)
        schema = header_record["schema"]
        if schema not in (SCHEMA, SCHEMA_V2):
            raise ReviewedExclusionError(f"unsupported ledger schema {schema}")
        if (header_record["cohort_id"], header_record["cohort_definition_sha256"]) != (
            cohort.cohort_id, cohort.definition_sha256
        ):
            raise ReviewedExclusionError("ledger cohort ID or frozen definition digest differs")
        fields = _DECISION_FIELDS_V1 if schema == SCHEMA else _DECISION_FIELDS_V2
        decisions = []
        for number, line in enumerate(lines, start=2):
            record = _record(line, number, fields)
            decision = ExclusionDecision(**record)
            if decisions and decision.key <= decisions[-1].key:
                raise ReviewedExclusionError(f"ledger line {number}: unordered or duplicate decision for {decision.key}")
            if cohort.task(*decision.key) is None or cohort.is_excluded(*decision.key):
                raise ReviewedExclusionError(f"ledger line {number}: {decision.key} is not an active frozen task")
            if decision.reason_code != PERMANENT_DROP:
                raise ReviewedExclusionError(f"ledger line {number}: only {PERMANENT_DROP} is supported by this schema")
            if schema == SCHEMA and not (
                _LOGIN.fullmatch(record["reviewer"]) and _REVIEW.fullmatch(record["review_ref"])
            ):
                raise ReviewedExclusionError(f"ledger line {number}: needs a reviewer login and immutable GitHub PR review reference")
            decisions.append(decision)
    except ReviewedExclusionError as error:
        raise ReviewedExclusionError(f"{label}: {error}") from None
    return ReviewedExclusions(
        commit, path, sha256, cohort.cohort_id, cohort.definition_sha256, tuple(decisions), schema=schema,
    )


def require_append_only(previous: ReviewedExclusions, current: ReviewedExclusions) -> None:
    """Keep every decision from the independently pinned predecessor unchanged."""
    if (previous.path, previous.cohort_id, previous.cohort_definition_sha256) != (
        current.path, current.cohort_id, current.cohort_definition_sha256,
    ):
        raise ReviewedExclusionError("ledger predecessor belongs to a different path or frozen cohort")
    if previous.schema == SCHEMA_V2 and current.schema == SCHEMA:
        raise ReviewedExclusionError("a version 2 reviewed ledger cannot revert to version 1")
    current_decisions = {decision.key: decision for decision in current.decisions}
    for decision in previous.decisions:
        expected = replace(decision, reviewer=None, review_ref=None) if previous.schema != current.schema else decision
        if current_decisions.get(decision.key) != expected:
            species, run = decision.key
            raise ReviewedExclusionError(f"reviewed decision was changed or removed for {species}/{run}")


def reconcile_reviewed_exclusions(
    cohort: FrozenCohort,
    ledger: ReviewedExclusions,
    *,
    selected: Iterable[str],
    quantified: Iterable[tuple[str, str]],
    occupied: Iterable[tuple[str, str]] = (),
) -> dict[str, Any]:
    """Project completion from verified outputs and reviewed decisions without updating state."""
    if (ledger.cohort_id, ledger.cohort_definition_sha256) != (cohort.cohort_id, cohort.definition_sha256):
        raise ReviewedExclusionError("reviewed exclusions belong to a different frozen cohort")
    species = select_cohort_species(cohort, tuple(selected))
    selected_set = set(species)
    approved = {item.key for item in ledger.decisions if item.species in selected_set}
    present = set(quantified)
    overlap = approved & present.union(occupied)
    if overlap:
        raise ReviewedExclusionConflict(overlap)
    by_species = {}
    totals: Counter[str] = Counter()
    for name in species:
        counts: Counter[str] = Counter(quantified=0, approved_excluded=0, outstanding=0)
        for task in cohort.tasks_for(name):
            key = name, task.accession
            if key in present:
                counts["quantified"] += 1
            elif key in approved:
                counts["approved_excluded"] += 1
            else:
                counts["outstanding"] += 1
        by_species[name] = dict(counts, frozen_excluded=len(cohort.exclusions_for(name)), complete=not counts["outstanding"])
        totals.update(counts)
    return {
        "schema": ledger.schema, "commit": ledger.commit, "path": ledger.path, "sha256": ledger.sha256,
        "cohort_id": ledger.cohort_id, "cohort_definition_sha256": ledger.cohort_definition_sha256,
        "predecessor_commit": ledger.predecessor_commit, "predecessor_sha256": ledger.predecessor_sha256,
        "totals": dict(totals), "by_species": by_species,
        "approved_exclusions": [{"species": name, "accession": run} for name, run in sorted(approved)],
        "complete": totals["outstanding"] == 0,
    }


def add_reviewed_exclusion_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--reviewed-exclusions", metavar="PATH", help="Ledger path in the independently approved commit")
    parser.add_argument("--reviewed-exclusions-commit", metavar="OID", help="Exact maintainer-approved Git commit")
    parser.add_argument("--reviewed-exclusions-sha256", metavar="HEX", help="Maintainer-approved ledger file SHA-256")
    parser.add_argument("--reviewed-exclusions-previous-commit", metavar="OID", help="Earlier approved commit for an append-only check")
    parser.add_argument("--reviewed-exclusions-previous-sha256", metavar="HEX", help="Earlier approved ledger file SHA-256")


def reviewed_exclusions_from_args(
    args: argparse.Namespace, cohort: FrozenCohort, repo: Path | None,
) -> ReviewedExclusions | None:
    current = args.reviewed_exclusions, args.reviewed_exclusions_commit, args.reviewed_exclusions_sha256
    previous = args.reviewed_exclusions_previous_commit, args.reviewed_exclusions_previous_sha256
    if all(value is None for value in current + previous):
        return None
    if repo is None or not all(current) or (any(previous) and not all(previous)):
        raise ReviewedExclusionError("supply a local Git snapshot repository and all ledger approval pins together")
    path, commit, sha256 = current
    ledger = load_reviewed_exclusions(cohort, repo=repo, path=path, commit=commit, sha256=sha256)
    if all(previous):
        prior_commit, prior_sha256 = previous
        prior = load_reviewed_exclusions(cohort, repo=repo, path=path, commit=prior_commit, sha256=prior_sha256)
        require_append_only(prior, ledger)
        ledger = replace(ledger, predecessor_commit=prior_commit, predecessor_sha256=prior_sha256)
    return ledger
