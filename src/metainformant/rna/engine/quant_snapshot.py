"""Export verified, reusable quantification outputs to a portable, versionable snapshot.

A snapshot is ``<dest>/<species>/<run>/`` holding a sample's quantification
payload and its witnesses, plus a deterministic inventory under
``<inventory-dir>``. Each sample is classified with the content-addressed reuse
contract (:func:`metainformant.rna.engine.provenance.build_species_reuse_context`,
``verify_content=True``) against the frozen cohort's configuration and kallisto
index digests; progress-table state is never evidence. Only ``current`` and
``version_drift_compatible`` outputs of non-excluded cohort tasks are exported,
and only an allowlist of files (abundance table and HDF5, run info, provenance
sidecar, reference-binding and restored-input witnesses) is copied. Kallisto
indexes, raw reads and logs are never part of a snapshot.

Idempotent and conservative:

* A sample whose destination already holds identical payload bytes is
  ``present`` and is not copied again; a witness file the destination already
  has is kept even when its bytes differ (it binds the same payload). A
  destination whose payload differs is a ``conflict`` and is never overwritten
  (exit 65). A destination that matches but lacks witness files the
  source now has (a reference binding, restored inputs) is ``extend``: only the
  missing witness files are added.
* ``--git-tree REPO:TREEISH`` takes presence from a Git tree as well as the
  working tree (blob ids; files matching ``--lfs-glob`` compare as Git LFS
  pointers), so a sparse checkout that does not materialize the snapshot can
  still be compared and extended. Copied but uncommitted samples are ``staged``.
* New samples are copied to a hidden staging directory, re-hashed, and
  published with one rename; added witness files are published one rename each.
  Source files are only read. Leftover staging from an interrupted run is
  removed at the start of the next ``--execute``.
* The inventory is per species, so hosts that export different species never
  touch the same files: ``<species>.tsv`` lists every file (size, sha256, Git
  blob id) backed by verified source or retained inventory evidence, and
  ``<species>.tasks.tsv`` lists each cohort
  task's state (``present`` when exported here or already in the Git tree).
  Reconcile each run and file against the selected tree. Keep valid original
  rows even when the source omits or differs on a witness. Missing evidence
  and duplicate keys block publication before any copies.
  No timestamps: re-running on unchanged inputs rewrites identical bytes.

The default is a read-only plan printed as JSON; ``--execute`` copies and
writes the inventory. Exit codes: 0 consistent, 65 conflicts need an owner
decision, 2 usage or cohort errors.
"""

from __future__ import annotations

import argparse
import fnmatch
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from collections.abc import Iterable, Mapping
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from functools import partial
from pathlib import Path
from typing import Any

from metainformant.rna.engine.cohort import (
    CohortError,
    FrozenCohort,
    load_frozen_cohort,
)
from metainformant.rna.engine.provenance import (
    QUANT_PROVENANCE_FILENAME,
    REFERENCE_BINDING_FILENAME,
    RESTORED_INPUTS_DIR,
    REUSABLE_QUANT_STATUSES,
    SpeciesReuseContext,
    build_species_reuse_context,
)
from metainformant.rna.engine.reviewed_exclusions import (
    ReviewedExclusionConflict,
    ReviewedExclusionError,
    add_reviewed_exclusion_arguments,
    reconcile_reviewed_exclusions,
    reviewed_exclusions_from_args,
)
from metainformant.rna.engine.species import configured_data_root
from metainformant.rna.engine.streaming_orchestrator import _species_work_dir

SCHEMA = "metainformant.rna.quant_snapshot.v1"
EXIT_OK = 0
EXIT_CONFLICT = 65
EXIT_USAGE = 2
LFS_POINTER_TEMPLATE = "version https://git-lfs.github.com/spec/v1\noid sha256:{sha256}\nsize {size}\n"
RESTORED_INPUT_FILES = ("config.yaml", "manifest.json", "reference_manifest.json")
WITNESS_RELPATHS = frozenset(
    {REFERENCE_BINDING_FILENAME, *(f"{RESTORED_INPUTS_DIR}/{name}" for name in RESTORED_INPUT_FILES)}
)
EXPORTED_STATES = frozenset({"present", "staged", "new", "extend"})
INVENTORY_COLUMNS = ("run", "status", "file", "size", "sha256", "git_oid")
TASK_COLUMNS = ("run", "cohort", "snapshot")
STAGING_SUFFIX = ".snapshot-staging"
TEMPORARY_SUFFIX = ".snapshot-tmp"
_CHUNK = 1 << 20
_RUN_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")
_SIZE = re.compile(r"[0-9]{1,20}")
_SHA256 = re.compile(r"[0-9a-f]{64}")
_GIT_OID = re.compile(r"[0-9a-f]{40}")


def payload_relpaths(run: str) -> tuple[str, ...]:
    """The files a sample snapshot may carry, relative to its directory (an allowlist)."""

    return (
        f"{run}_abundance.tsv",
        f"{run}_abundance.h5",
        f"{run}_run_info.json",
        QUANT_PROVENANCE_FILENAME,
        *sorted(WITNESS_RELPATHS),
    )


def required_relpaths(run: str) -> tuple[str, ...]:
    return (f"{run}_abundance.tsv", f"{run}_run_info.json", QUANT_PROVENANCE_FILENAME)


@dataclass(frozen=True)
class FileDigest:
    relpath: str
    size: int
    sha256: str
    git_oid: str


class InventoryError(ValueError):
    """The inventory cannot account for the snapshot's exact file keys."""


@dataclass(frozen=True)
class InventoryRow:
    run: str
    status: str
    digest: FileDigest
    line: str


def parse_inventory(text: str, *, source: str = "inventory") -> dict[tuple[str, str], InventoryRow]:
    """Read the per-file snapshot TSV while retaining each original row."""

    lines = text.splitlines()
    if not lines or lines[0] != "\t".join(INVENTORY_COLUMNS):
        raise InventoryError(f"{source} is not a {SCHEMA} species inventory")
    rows: dict[tuple[str, str], InventoryRow] = {}
    for number, line in enumerate(lines[1:], start=2):
        fields = line.split("\t")
        if len(fields) != len(INVENTORY_COLUMNS):
            raise InventoryError(f"{source}:{number} has the wrong inventory column count")
        run, status, relpath, size, sha256, oid = fields
        if (
            not _RUN_NAME.fullmatch(run)
            or status not in REUSABLE_QUANT_STATUSES
            or relpath not in payload_relpaths(run)
            or not (_SIZE.fullmatch(size) and _SHA256.fullmatch(sha256) and _GIT_OID.fullmatch(oid))
        ):
            raise InventoryError(f"{source}:{number} has an invalid inventory row for {run}/{relpath}")
        key = run, relpath
        if key in rows:
            raise InventoryError(f"{source}:{number} has a duplicate inventory key {run}/{relpath}")
        rows[key] = InventoryRow(run, status, FileDigest(relpath, int(size), sha256, oid), line)
    return rows


def lfs_pointer(sha256: str, size: int) -> bytes:
    """The Git LFS pointer file that stands for content with this digest and size."""

    return LFS_POINTER_TEMPLATE.format(sha256=sha256, size=size).encode()


def git_blob_oid(data: bytes) -> str:
    """The Git blob id of ``data``."""

    return hashlib.sha1(f"blob {len(data)}\0".encode() + data, usedforsecurity=False).hexdigest()


def _is_lfs(relpath: str, lfs_globs: tuple[str, ...]) -> bool:
    name = relpath.rsplit("/", 1)[-1]
    return any(fnmatch.fnmatch(name, pattern) for pattern in lfs_globs)


def digest_file(path: Path, relpath: str, lfs_globs: tuple[str, ...]) -> FileDigest:
    """SHA-256 of a file and the blob id it has in a Git tree (its LFS pointer's id for LFS files)."""

    size = path.stat().st_size
    sha256 = hashlib.sha256()
    blob = hashlib.sha1(f"blob {size}\0".encode(), usedforsecurity=False)
    read = 0
    with path.open("rb") as handle:
        while chunk := handle.read(_CHUNK):
            sha256.update(chunk)
            blob.update(chunk)
            read += len(chunk)
    if read != size:
        raise OSError(f"{path} changed size while it was hashed ({size} -> {read} bytes)")
    content_sha256 = sha256.hexdigest()
    oid = git_blob_oid(lfs_pointer(content_sha256, size)) if _is_lfs(relpath, lfs_globs) else blob.hexdigest()
    return FileDigest(relpath=relpath, size=size, sha256=content_sha256, git_oid=oid)


@dataclass
class SampleExport:
    species: str
    run: str
    source: Path
    status: str = "missing"  # reuse classification of the source output
    files: list[FileDigest] = field(default_factory=list)
    snapshot: str = ""  # present | staged | new | extend | conflict | not_reusable | missing_payload
    reason: str = ""
    to_copy: list[FileDigest] = field(default_factory=list)
    destination_oids: dict[str, str] = field(default_factory=dict)


def read_git_tree(repo: Path, treeish: str, prefix: str) -> dict[tuple[str, str], dict[str, str]]:
    """Blob ids under ``prefix`` of a Git tree, grouped by ``(species, run)``.

    Only tree metadata is read (``git ls-tree``), so a partial or sparse clone
    fetches no file contents.
    """

    prefix = prefix.strip("/")
    result = subprocess.run(
        ["git", "-C", str(repo), "ls-tree", "-r", "-z", "--full-tree", treeish, "--", prefix],
        check=False,
        capture_output=True,
    )
    if result.returncode != 0:
        raise SystemExit(f"git ls-tree {treeish} in {repo} failed: {result.stderr.decode(errors='replace').strip()}")
    grouped: dict[tuple[str, str], dict[str, str]] = {}
    base = f"{prefix}/"
    for record in result.stdout.split(b"\0"):
        meta, _, raw_path = record.partition(b"\t")
        fields = meta.split()
        if len(fields) != 3 or fields[1] != b"blob":
            continue
        path = raw_path.decode()
        if not path.startswith(base):
            continue
        parts = path[len(base) :].split("/", 2)
        if len(parts) == 3:
            grouped.setdefault((parts[0], parts[1]), {})[parts[2]] = fields[2].decode()
    return grouped


def working_tree_oids(sample_dir: Path, run: str, lfs_globs: tuple[str, ...]) -> dict[str, str]:
    """Blob ids of the allowlisted files present in a destination sample directory."""

    found: dict[str, str] = {}
    for relpath in payload_relpaths(run):
        path = sample_dir / relpath
        if path.is_file() and not path.is_symlink():
            found[relpath] = digest_file(path, relpath, lfs_globs).git_oid
    return found


def compare_destination(
    expected: list[FileDigest],
    committed: Mapping[str, str],
    on_disk: Mapping[str, str],
    *,
    tree_mode: bool,
) -> tuple[str, str, list[FileDigest]]:
    """``(state, reason, files to copy)`` of one sample against its destination.

    ``committed`` and ``on_disk`` map relative paths to Git blob ids, from the
    tree and from the working tree. Existing destination bytes are never
    replaced: any difference is a conflict, and only witness files may be added
    next to an otherwise identical payload.
    """

    for relpath, oid in on_disk.items():
        if relpath in committed and committed[relpath] != oid:
            return "conflict", f"working tree differs from the tree: {relpath}", []
    combined = {**on_disk, **committed}
    if not combined:
        return "new", "", list(expected)
    changed = [d.relpath for d in expected if d.relpath in combined and combined[d.relpath] != d.git_oid]
    payload_changed = [relpath for relpath in changed if relpath not in WITNESS_RELPATHS]
    if payload_changed:
        return "conflict", f"different bytes: {', '.join(payload_changed)}", []
    # A witness the destination already has stays as it is: it binds the same,
    # byte-identical payload (for example a re-serialized portable copy).
    kept = f"destination keeps its own {', '.join(changed)}" if changed else ""
    missing = [d for d in expected if d.relpath not in combined]
    if missing:
        names = [d.relpath for d in missing]
        if all(name in WITNESS_RELPATHS for name in names):
            return "extend", "; ".join(filter(None, (f"adds witnesses: {', '.join(names)}", kept))), missing
        return "conflict", f"destination lacks payload files: {', '.join(names)}", []
    if tree_mode and any(d.relpath not in committed for d in expected if d.relpath not in changed):
        return "staged", kept, []
    return "present", kept, []


def classify_sample(
    context: SpeciesReuseContext,
    species: str,
    run: str,
    sample_dir: Path,
    lfs_globs: tuple[str, ...],
) -> SampleExport:
    """Classify a source output and, when reusable, hash its allowlisted files."""

    item = SampleExport(species=species, run=run, source=sample_dir)
    try:
        verdict = context.classify(sample_dir, run, verify_content=True)
    except OSError as error:
        item.status, item.snapshot, item.reason = "unreadable", "not_reusable", str(error)
        return item
    item.status = str(verdict.get("status"))
    if item.status not in REUSABLE_QUANT_STATUSES:
        item.snapshot, item.reason = "not_reusable", str(verdict.get("reason") or "")
        return item
    missing = [relpath for relpath in required_relpaths(run) if not (sample_dir / relpath).is_file()]
    if missing:
        item.snapshot, item.reason = "missing_payload", f"missing: {', '.join(missing)}"
        return item
    try:
        item.files = [
            digest_file(sample_dir / relpath, relpath, lfs_globs)
            for relpath in payload_relpaths(run)
            if (sample_dir / relpath).is_file() and not (sample_dir / relpath).is_symlink()
        ]
    except OSError as error:
        item.status, item.snapshot, item.reason = "unreadable", "not_reusable", str(error)
    return item


def _fsync_path(path: Path) -> None:
    descriptor = os.open(path, os.O_RDONLY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def _copy_verified(source: Path, destination: Path, digest: FileDigest, lfs_globs: tuple[str, ...]) -> None:
    shutil.copyfile(source, destination)
    if digest_file(destination, digest.relpath, lfs_globs) != digest:
        raise OSError(f"{source} changed while it was exported")
    _fsync_path(destination)


def remove_stale_staging(dest: Path) -> list[str]:
    """Remove staging left by an interrupted ``--execute`` (only this module's own names)."""

    removed: list[str] = []
    if not dest.is_dir():
        return removed
    for path in sorted(dest.glob(f"*/.*{STAGING_SUFFIX}")):
        shutil.rmtree(path)
        removed.append(str(path.relative_to(dest)))
    for pattern in (f"*/*/.*{TEMPORARY_SUFFIX}", f"*/*/{RESTORED_INPUTS_DIR}/.*{TEMPORARY_SUFFIX}"):
        for path in sorted(dest.glob(pattern)):
            path.unlink()
            removed.append(str(path.relative_to(dest)))
    return removed


def publish_sample(item: SampleExport, dest: Path, lfs_globs: tuple[str, ...]) -> None:
    """Publish a ``new`` sample with one rename, or add an ``extend`` sample's witness files."""

    species_dir = dest / item.species
    species_dir.mkdir(parents=True, exist_ok=True)
    target = species_dir / item.run
    if item.snapshot == "extend":
        for digest in item.to_copy:
            final = target / digest.relpath
            final.parent.mkdir(parents=True, exist_ok=True)
            temporary = final.with_name(f".{final.name}{TEMPORARY_SUFFIX}")
            try:
                _copy_verified(item.source / digest.relpath, temporary, digest, lfs_globs)
                if final.exists():
                    raise FileExistsError(f"{final} appeared while it was staged")
                os.rename(temporary, final)
            finally:
                temporary.unlink(missing_ok=True)
            _fsync_path(final.parent)
        return
    if item.snapshot != "new":
        raise ValueError(f"nothing to publish for a {item.snapshot!r} sample")
    if target.exists():
        if any(target.iterdir()):
            raise FileExistsError(f"{target} holds unrecognized files; refusing to publish into it")
        target.rmdir()
    staging = species_dir / f".{item.run}{STAGING_SUFFIX}"
    if staging.exists():
        shutil.rmtree(staging)
    try:
        staging.mkdir()
        for digest in item.to_copy:
            copied = staging / digest.relpath
            copied.parent.mkdir(parents=True, exist_ok=True)
            _copy_verified(item.source / digest.relpath, copied, digest, lfs_globs)
        for directory in sorted({p.parent for p in staging.rglob("*") if p.is_file()}, reverse=True):
            _fsync_path(directory)
        os.rename(staging, target)
        _fsync_path(species_dir)
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise


def _write_text_if_changed(path: Path, text: str) -> bool:
    path.parent.mkdir(parents=True, exist_ok=True)
    data = text.encode()
    if path.is_file() and path.read_bytes() == data:
        return False
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        temporary.write_bytes(data)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
    return True


def _inventory_text(path: Path, git_tree: tuple[Path, str] | None, *, working_tree: bool = True) -> str | None:
    if working_tree and path.is_file():
        return path.read_text(encoding="utf-8")
    if git_tree is None or not path.is_relative_to(git_tree[0]):
        return None
    repo, tree = git_tree
    relative = path.relative_to(repo).as_posix()
    git = ["git", "-C", str(repo)]
    tracked = subprocess.run(
        [*git, "ls-tree", "-z", tree, "--", f":(literal){relative}"], capture_output=True, check=False
    )
    if tracked.returncode:
        raise InventoryError(f"cannot inspect {relative} in the selected Git tree")
    if not tracked.stdout:
        return None
    result = subprocess.run([*git, "cat-file", "blob", f"{tree}:{relative}"], capture_output=True, check=False)
    if result.returncode:
        raise InventoryError(f"cannot read {relative} from the selected Git tree")
    return result.stdout.decode("utf-8")


def _previous_rows(path: Path, git_tree: tuple[Path, str] | None) -> dict[tuple[str, str], InventoryRow]:
    prior = _inventory_text(path, git_tree)
    if prior is not None:
        return parse_inventory(prior, source=path.name)
    return {}


def _inventory_lines(
    expected: Mapping[tuple[str, str], str],
    fresh: Mapping[tuple[str, str], tuple[str, FileDigest]],
    previous: Mapping[tuple[str, str], InventoryRow],
    lfs_globs: tuple[str, ...],
) -> list[str]:
    lines = ["\t".join(INVENTORY_COLUMNS)]
    for key, expected_oid in sorted(expected.items()):
        run, relpath = key
        prior = previous.get(key)
        source = fresh.get(key)
        if prior is not None and prior.digest.git_oid == expected_oid:
            digest = prior.digest
            matches_lfs = not _is_lfs(relpath, lfs_globs) or (
                git_blob_oid(lfs_pointer(digest.sha256, digest.size)) == expected_oid
            )
            if matches_lfs and (source is None or digest == source[1]):
                lines.append(prior.line)
                continue
        if source is None or source[1].git_oid != expected_oid:
            raise InventoryError(f"no matching inventory evidence for {run}/{relpath}")
        status, digest = source
        lines.append("\t".join((run, status, relpath, str(digest.size), digest.sha256, digest.git_oid)))
    return lines


def task_state(
    cohort: FrozenCohort,
    items: Mapping[tuple[str, str], SampleExport],
    tree: Mapping[tuple[str, str], Mapping[str, str]],
    species: str,
    run: str,
    *,
    approved_exclusions: frozenset[tuple[str, str]] = frozenset(),
) -> str:
    """The snapshot state of one cohort task, as recorded in ``<species>.tasks.tsv``.

    ``present`` when this data root exports it or the Git tree already holds
    it (another host may have produced it); otherwise the reason it is not in
    the snapshot, or ``pending`` when this data root has no output for it.
    """

    if cohort.is_excluded(species, run):
        return "excluded"
    if (species, run) in approved_exclusions:
        return "approved_excluded"
    item = items.get((species, run))
    if item is not None and (item.snapshot in EXPORTED_STATES or item.snapshot == "conflict"):
        return "present" if item.snapshot != "conflict" else "conflict"
    if (species, run) in tree:
        return "present"
    return "pending" if item is None else item.snapshot


def _prepare_inventory(
    inventory_dir: Path,
    cohort: FrozenCohort,
    items: Mapping[tuple[str, str], SampleExport],
    tree: Mapping[tuple[str, str], Mapping[str, str]],
    species_names: Iterable[str],
    lfs_globs: tuple[str, ...],
    git_tree: tuple[Path, str] | None,
    *,
    approved_exclusions: frozenset[tuple[str, str]] = frozenset(),
) -> dict[Path, str]:
    """Reconcile all selected inventories before updating payloads or TSVs."""

    updates: dict[Path, str] = {}
    for species in sorted(species_names):
        inventory = inventory_dir / f"{species}.tsv"
        previous = _previous_rows(inventory, git_tree)
        expected = {
            (run, relpath): oid
            for (owner, run), files in tree.items()
            if owner == species
            for relpath, oid in files.items()
        }
        fresh: dict[tuple[str, str], tuple[str, FileDigest]] = {}
        for (owner, run), item in items.items():
            if owner != species or item.snapshot not in EXPORTED_STATES:
                continue
            expected.update({(run, relpath): oid for relpath, oid in item.destination_oids.items()})
            for digest in item.files:
                key = run, digest.relpath
                expected.setdefault(key, digest.git_oid)
                fresh[key] = item.status, digest
        rows = _inventory_lines(expected, fresh, previous, lfs_globs)
        updates[inventory] = "\n".join(rows) + "\n"
        tasks = inventory_dir / f"{species}.tasks.tsv"
        task_ledgers = (_inventory_text(tasks, git_tree, working_tree=False), _inventory_text(tasks, None))
        for prior_tasks in task_ledgers:
            for line in (prior_tasks or "").splitlines()[1:]:
                fields = line.split("\t")
                if len(fields) == 3 and fields[2] == "approved_excluded" and (species, fields[0]) not in approved_exclusions:
                    raise InventoryError(f"previously approved exclusion lacks current review evidence for {species}/{fields[0]}")
        task_rows = ["\t".join(TASK_COLUMNS)]
        for task in sorted(cohort.tasks_for(species), key=lambda entry: entry.accession):
            cohort_state = "excluded" if cohort.is_excluded(species, task.accession) else "task"
            state = task_state(
                cohort, items, tree, species, task.accession, approved_exclusions=approved_exclusions
            )
            task_rows.append("\t".join((task.accession, cohort_state, state)))
        updates[tasks] = "\n".join(task_rows) + "\n"
    return updates


def _write_inventories(updates: Mapping[Path, str]) -> list[str]:
    return [path.name for path, value in updates.items() if _write_text_if_changed(path, value)]


def write_inventory(
    inventory_dir: Path,
    cohort: FrozenCohort,
    items: Mapping[tuple[str, str], SampleExport],
    tree: Mapping[tuple[str, str], Mapping[str, str]],
    species_names: Iterable[str],
) -> list[str]:
    """Write the reconciled inventories and return the filenames that changed."""
    return _write_inventories(_prepare_inventory(inventory_dir, cohort, items, tree, species_names, ("*.h5",), None))


def build_summary(
    cohort: FrozenCohort,
    items: Mapping[tuple[str, str], SampleExport],
    tree: Mapping[tuple[str, str], Mapping[str, str]],
    species_names: Iterable[str],
    *,
    approved_exclusions: frozenset[tuple[str, str]] = frozenset(),
) -> dict[str, Any]:
    """Counts of the snapshot after this export (task states as ``<species>.tasks.tsv`` records them)."""

    by_species: dict[str, dict[str, int]] = {}
    totals: Counter[str] = Counter()
    for species in species_names:
        counts: Counter[str] = Counter(
            task_state(cohort, items, tree, species, task.accession, approved_exclusions=approved_exclusions)
            for task in cohort.tasks_for(species)
        )
        totals.update(counts)
        by_species[species] = dict(sorted(counts.items()))
    exported = [item for item in items.values() if item.snapshot in EXPORTED_STATES]
    return {
        "schema": SCHEMA,
        "cohort_id": cohort.cohort_id,
        "cohort_definition_sha256": cohort.definition_sha256,
        "task_states": dict(sorted(totals.items())),
        "by_species": by_species,
        "exported_samples": len(exported),
        "exported_files": sum(len(item.files) for item in exported),
        "exported_bytes": sum(digest.size for item in exported for digest in item.files),
        "reuse_statuses": dict(sorted(Counter(item.status for item in exported).items())),
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", type=Path, help="Amalgkit data root (default: AMALGKIT_DATA_ROOT)")
    parser.add_argument("--config-dir", type=Path, required=True, help="Species YAML directory bound by the cohort")
    parser.add_argument("--cohort", type=Path, required=True, help="Installed frozen cohort directory")
    parser.add_argument("--cohort-definition", type=Path, help="Pinned definition (default: <cohort>/COHORT.json)")
    parser.add_argument("--cohort-definition-sha256", help="Refuse unless COHORT.json has this sha256")
    parser.add_argument("--dest", type=Path, required=True, help="Snapshot directory: <dest>/<species>/<run>/")
    parser.add_argument("--inventory-dir", type=Path, help="Check per-species inventories and write them on --execute")
    parser.add_argument(
        "--git-tree",
        metavar="REPO:TREEISH",
        help="Also take presence from this Git tree; --dest must lie inside REPO's working tree",
    )
    parser.add_argument(
        "--lfs-glob",
        action="append",
        help="File-name glob stored as Git LFS pointers in --git-tree (repeatable; default *.h5)",
    )
    parser.add_argument("--species", action="append", help="Restrict to these species")
    parser.add_argument("--workers", type=int, default=8, help="Parallel sample classifications (default 8)")
    parser.add_argument("--execute", action="store_true", help="Copy new samples and write the inventory")
    add_reviewed_exclusion_arguments(parser)
    return parser


def main(argv: list[str] | None = None) -> int:
    """Run the snapshot CLI; ``--data-root`` is exported only for the duration of the call."""

    args = _parser().parse_args(argv)
    previous = os.environ.get("AMALGKIT_DATA_ROOT")
    try:
        return _run(args)
    except ReviewedExclusionError as error:
        print(f"reviewed exclusions: {error}", file=sys.stderr)
        return EXIT_USAGE
    except CohortError as error:
        print(f"cohort error: {error}")
        return EXIT_USAGE
    finally:
        if previous is None:
            os.environ.pop("AMALGKIT_DATA_ROOT", None)
        else:
            os.environ["AMALGKIT_DATA_ROOT"] = previous


def _run(args: argparse.Namespace) -> int:
    if args.data_root:
        os.environ["AMALGKIT_DATA_ROOT"] = str(args.data_root.expanduser().resolve())
    data_root = configured_data_root().expanduser().resolve()
    config_dir = args.config_dir.expanduser().resolve()
    dest = args.dest.expanduser().resolve()
    if dest == data_root or data_root in dest.parents:
        raise SystemExit(f"--dest {dest} lies inside the data root; refusing to write into it")
    cohort = load_frozen_cohort(
        args.cohort.expanduser(),
        definition_path=args.cohort_definition,
        expected_definition_sha256=args.cohort_definition_sha256,
    )
    lfs_globs = tuple(args.lfs_glob or ["*.h5"])
    requested = set(args.species or [])
    unknown = requested - set(cohort.species_names)
    if unknown:
        raise SystemExit(f"unknown species: {', '.join(sorted(unknown))}")
    species_names = [name for name in cohort.species_names if not requested or name in requested]

    tree: dict[tuple[str, str], dict[str, str]] = {}
    git_tree: tuple[Path, str] | None = None
    tree_mode = bool(args.git_tree)
    if args.git_tree:
        repo_text, _, treeish = args.git_tree.rpartition(":")
        if not repo_text or not treeish:
            raise SystemExit("--git-tree needs REPO:TREEISH")
        repo = Path(repo_text).expanduser().resolve()
        try:
            prefix = dest.relative_to(repo).as_posix()
        except ValueError:
            raise SystemExit(f"--dest {dest} is not inside {repo}") from None
        result = subprocess.run(
            ["git", "-C", str(repo), "rev-parse", "--verify", "--end-of-options", f"{treeish}^{{tree}}"],
            capture_output=True,
            text=True,
            check=False,
        )
        if result.returncode:
            raise SystemExit(f"cannot resolve Git snapshot tree {treeish} in {repo}")
        tree_oid = result.stdout.strip()
        git_tree = repo, tree_oid
        tree = read_git_tree(repo, tree_oid, prefix)

    ledger = reviewed_exclusions_from_args(args, cohort, git_tree[0] if git_tree is not None else None)

    def examine(species: str, context: SpeciesReuseContext, run: str, quant_root: Path) -> SampleExport:
        item = classify_sample(context, species, run, quant_root / run, lfs_globs)
        if item.snapshot:
            return item
        on_disk = working_tree_oids(dest / species / run, run, lfs_globs)
        committed = tree.get((species, run), {})
        item.snapshot, item.reason, item.to_copy = compare_destination(
            item.files, committed, on_disk, tree_mode=tree_mode
        )
        if item.snapshot in EXPORTED_STATES:
            combined = {**on_disk, **committed}
            item.destination_oids = combined
            item.files = [d for d in item.files if combined.get(d.relpath, d.git_oid) == d.git_oid]
        return item

    items: dict[tuple[str, str], SampleExport] = {}
    for species in species_names:
        entry = cohort.entry(species)
        context = build_species_reuse_context(
            species,
            config_dir / entry.config_name,
            cohort_id=cohort.cohort_id,
            reference_index_sha256=entry.index_sha256,
            reference_index_name=entry.index_name,
        )
        if context.config_sha256 != entry.config_sha256:
            raise SystemExit(f"{config_dir / entry.config_name} does not hash to the cohort digest for {species}")
        quant_root = _species_work_dir(species) / "quant"
        runs = [
            task.accession
            for task in cohort.tasks_for(species)
            if not cohort.is_excluded(species, task.accession) and (quant_root / task.accession).is_dir()
        ]
        with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
            for item in pool.map(partial(examine, species, context, quant_root=quant_root), runs):
                items[(species, item.run)] = item

    to_publish = sorted(
        (item for item in items.values() if item.snapshot in {"new", "extend"}),
        key=lambda entry: (entry.species, entry.run),
    )
    approved_exclusions: frozenset[tuple[str, str]] = frozenset()
    projection = None
    review_conflicts: list[dict[str, str]] = []
    if ledger is not None:
        occupied = set(tree)
        quantified = {key for key, item in items.items() if item.snapshot in EXPORTED_STATES}
        quantified.update(key for key, files in tree.items() if set(required_relpaths(key[1])) <= files.keys())
        for entry in ledger.decisions:
            if entry.species not in species_names:
                continue
            directory = dest / entry.species / entry.accession
            if (
                directory.parent.is_symlink() or directory.is_symlink()
                or directory.exists() and (not directory.is_dir() or any(directory.iterdir()))
            ):
                occupied.add(entry.key)
            item = items.get(entry.key)
            if item is not None and item.snapshot == "conflict":
                occupied.add(entry.key)
        try:
            projection = reconcile_reviewed_exclusions(
                cohort, ledger, selected=species_names, quantified=quantified, occupied=occupied,
            )
            if git_tree is not None:
                projection["snapshot_tree_oid"] = git_tree[1]
        except ReviewedExclusionConflict as error:
            review_conflicts = [
                {"species": species, "run": run, "reason": "reviewed exclusion overlaps quantification evidence"}
                for species, run in error.keys
            ]
        approved_exclusions = frozenset(
            entry.key for entry in ledger.decisions if projection is not None and entry.species in species_names
        )
    summary = build_summary(cohort, items, tree, species_names, approved_exclusions=approved_exclusions)
    report: dict[str, Any] = {
        **summary,
        "mode": "execute" if args.execute else "plan",
        "dest": str(dest),
        "snapshot_states": dict(sorted(Counter(item.snapshot for item in items.values()).items())),
        "to_publish": {
            "new": sum(1 for item in to_publish if item.snapshot == "new"),
            "extend": sum(1 for item in to_publish if item.snapshot == "extend"),
            "bytes": sum(digest.size for item in to_publish for digest in item.to_copy),
        },
        "witnesses_kept": sum(1 for item in items.values() if "keeps its own" in item.reason),
        "conflicts": review_conflicts + [
            {"species": item.species, "run": item.run, "reason": item.reason}
            for item in sorted(items.values(), key=lambda entry: (entry.species, entry.run))
            if item.snapshot == "conflict"
        ],
        "not_exported": [
            {"species": item.species, "run": item.run, "status": item.status, "reason": item.reason}
            for item in sorted(items.values(), key=lambda entry: (entry.species, entry.run))
            if item.snapshot in {"not_reusable", "missing_payload"}
        ],
    }
    if ledger is not None:
        report["reviewed_publication"] = projection
        if report["conflicts"]:
            report["reviewed_conflicts"] = {
                "commit": ledger.commit, "path": ledger.path, "sha256": ledger.sha256, "tasks": report["conflicts"],
            }
            print(json.dumps(report, indent=2, sort_keys=True))
            return EXIT_CONFLICT
    updates: dict[Path, str] = {}
    if args.inventory_dir is not None:
        try:
            updates = _prepare_inventory(
                args.inventory_dir.expanduser().resolve(), cohort, items, tree, species_names, lfs_globs, git_tree,
                approved_exclusions=approved_exclusions,
            )
        except (InventoryError, OSError, UnicodeError) as error:
            report["inventory_error"] = str(error)
            print(json.dumps(report, indent=2, sort_keys=True))
            return EXIT_CONFLICT
    if args.execute:
        report["removed_stale_staging"] = remove_stale_staging(dest)
        for item in to_publish:
            publish_sample(item, dest, lfs_globs)
        report["published"] = len(to_publish)
        if args.inventory_dir is not None:
            report["inventory_changed"] = _write_inventories(updates)
    print(json.dumps(report, indent=2, sort_keys=True))
    return EXIT_CONFLICT if report["conflicts"] else EXIT_OK
