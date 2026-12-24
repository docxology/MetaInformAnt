"""Run required Amalgkit downstream stages from verified local campaign inputs."""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
import shlex
import shutil
import sqlite3
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, TextIO

import yaml

from metainformant.rna.amalgkit import REQUIRED_AMALGKIT_VERSION, build_amalgkit_command, verify_installed_amalgkit
from metainformant.rna.engine.campaign_lock import CampaignLock, CampaignLockBusy, acquire_writer
from metainformant.rna.engine.cohort import (
    FrozenCohort,
    cohort_task_table_bytes,
    cohort_task_table_name,
    load_frozen_cohort,
    materialize_frozen_selection,
    verify_cohort_configs,
    write_cohort_task_table,
)
from metainformant.rna.engine.progress_db import completion_message, progress_snapshot
from metainformant.rna.engine.provenance import (
    DOWNSTREAM_STEPS,
    REUSABLE_QUANT_STATUSES,
    _atomic_write_bytes,
    build_species_reuse_context,
    digest_file,
    downstream_freshness,
    write_downstream_provenance,
)
from metainformant.rna.engine.species import configured_species, resolve_species_work_dir, species_directory_candidates

NORMALIZATIONS = {
    f"{log}-{unit}" for log in ("logn", "log2", "lognp1", "log2p1", "none") for unit in ("fpkm", "tpm", "cpm", "none")
}
BATCH_ALGORITHMS = {"no", "sva", "ruvseq", "combatseq", "latent_loglinear", "latent_glm"}
DEFAULT_NORM = "log2p1-fpkm"
# Amalgkit 0.16.108's WSFilter parser accepts percentages on the 0–100 scale.
DEFAULT_MAPPING_RATE_PCT = 0.20
SELECTED_METADATA = "metadata_selected.tsv"
STAGE_PATH_SETTINGS = {"out_dir", "input_dir"}


class IncompleteFinalization(ValueError):
    """A required species does not have the inputs to complete finalization."""


class _PolicyLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        values = super().construct_mapping(node, deep)
        if len(values) != len(node.value):
            raise ValueError(f"Duplicate setting in species YAML at line {node.start_mark.line + 1}")
        return values


def _stage_yaml(steps: dict[str, Any], stage: str, supported: set[str]) -> dict[str, Any]:
    values = steps.get(stage, {})
    if not isinstance(values, dict):
        raise ValueError(f"steps.{stage} must be a mapping")
    unknown = set(values) - supported - STAGE_PATH_SETTINGS
    if unknown:
        raise ValueError(f"Unsupported steps.{stage} setting(s): {', '.join(sorted(map(str, unknown)))}")
    return values


def _choice(value: Any, allowed: set[str], setting: str) -> str:
    if not isinstance(value, str) or value not in allowed:
        raise ValueError(f"{setting} must be one of {', '.join(sorted(allowed))}")
    return value


def _yes_no(value: Any, setting: str) -> bool:
    if type(value) is bool:
        return value
    return _choice(value, {"yes", "no"}, setting) == "yes"


def resolve_stage_settings(config: Path, overrides: argparse.Namespace) -> dict[str, dict[str, Any]]:
    """Read independent WSFilter/Finalize policy with command-line precedence."""

    document = yaml.load(config.read_text(encoding="utf-8"), Loader=_PolicyLoader)
    if not isinstance(document, dict) or not isinstance(steps := document.get("steps", {}), dict):
        raise ValueError("Species YAML and its steps must be mappings")
    wsfilter = _stage_yaml(steps, "wsfilter", {"norm", "mapping_rate"})
    finalize = _stage_yaml(steps, "finalize", {"norm", "batch_effect_alg", "clip_negative"})
    _stage_yaml(steps, "merge", set())
    _stage_yaml(steps, "sanity", set())
    raw_rate = overrides.wsfilter_mapping_rate_pct
    if raw_rate is None:
        raw_rate = wsfilter.get("mapping_rate", DEFAULT_MAPPING_RATE_PCT)
    try:
        rate = float(raw_rate) if type(raw_rate) in {str, int, float} else math.nan
    except ValueError, OverflowError:
        rate = math.nan
    if not math.isfinite(rate) or not 0 <= rate <= 100:
        raise ValueError("WSFilter mapping rate must be finite on the 0–100 percentage-point scale")
    batch_alg = overrides.batch_effect_alg
    if batch_alg is None:
        batch_alg = finalize.get("batch_effect_alg", "no")
    # YAML 1.1 parses the unquoted scalar 'no' as False.
    if batch_alg is False:
        batch_alg = "no"
    clip_negative = overrides.finalize_clip_negative
    if clip_negative is None:
        clip_negative = finalize.get("clip_negative", True)
    return {
        "merge": {},
        "wsfilter": {
            "norm": _choice(
                overrides.wsfilter_norm if overrides.wsfilter_norm is not None else wsfilter.get("norm", DEFAULT_NORM),
                NORMALIZATIONS,
                "WSFilter norm",
            ),
            "mapping_rate_percentage_points": rate,
        },
        "finalize": {
            "norm": _choice(
                overrides.finalize_norm if overrides.finalize_norm is not None else finalize.get("norm", DEFAULT_NORM),
                NORMALIZATIONS,
                "Finalize norm",
            ),
            "batch_effect_alg": _choice(batch_alg, BATCH_ALGORITHMS, "Finalize batch effect algorithm"),
            "clip_negative": _yes_no(clip_negative, "Finalize clip_negative"),
        },
        "sanity": {"check": "quant,merge,finalize", "strict": True, "strict_level": "error", "quiet": True},
    }


def stage_command(stage: str, work: Path, metadata: Path, threads: int, settings: dict[str, Any]) -> list[str]:
    """Build the pinned CLI invocation for one stage. Paths belong to the selected work tree."""

    options: dict[str, Any] = {"out_dir": work, "metadata": metadata, "threads": threads}
    options.update(settings)
    if stage in {"wsfilter", "finalize"}:
        options.update(input_dir=work / "merge", redo=True)
    if stage == "wsfilter":
        options["mapping_rate"] = options.pop("mapping_rate_percentage_points")
    return build_amalgkit_command(
        stage, {key: str(value) if isinstance(value, Path) else value for key, value in options.items()}
    )


_SANITY_SUMMARY_COLUMNS = (
    "check",
    "target_type",
    "checked_count",
    "available_count",
    "unavailable_count",
    "warning_count",
    "issue_count",
    "status",
    "scanned_path",
    "missing_report_path",
    "rerun_manifest_path",
    "example_targets",
)
_SANITY_ISSUE_COLUMNS = (
    "check",
    "severity",
    "issue_type",
    "target_type",
    "target_id",
    "path",
    "message",
    "suggested_action",
)


def _sanity_scopes(settings: dict[str, Any]) -> list[tuple[str, str]]:
    """Split the configured sanity checks by metadata scope."""

    requested = [
        check.strip() for check in str(settings.get("check", "quant,merge,finalize")).split(",") if check.strip()
    ]
    scopes: list[tuple[str, str]] = []
    quant_checks = [check for check in requested if check == "quant"]
    downstream_checks = [check for check in requested if check != "quant"]
    if quant_checks:
        scopes.append(("quant", ",".join(quant_checks)))
    if downstream_checks:
        scopes.append(("downstream", ",".join(downstream_checks)))
    return scopes


def sanity_commands(
    work: Path,
    stage_metadata: Path,
    quant_metadata: Path,
    threads: int,
    settings: dict[str, Any],
) -> list[tuple[str, Path, Path, list[str]]]:
    """Build per-scope sanity invocations.

    Amalgkit 0.16.108 evaluates all selected checks from one ``--metadata``
    table after dropping rows whose ``exclusion`` is not ``no``.  A run
    excluded during wsfilter/finalize is still a legitimate cohort
    quantification, so quantification membership is evaluated against the
    frozen eligible cohort, while merge/finalize coverage uses the
    stage-specific filtered metadata.  Returns ``(scope, metadata, root,
    command)`` tuples.
    """

    commands: list[tuple[str, Path, Path, list[str]]] = []
    for scope, checks in _sanity_scopes(settings):
        scope_root = work / "sanity" / scope
        metadata = quant_metadata if scope == "quant" else stage_metadata
        options: dict[str, Any] = {**settings, "check": checks}
        if scope == "quant":
            options["quant_dir"] = work / "quant"
        else:
            options["merge_dir"] = work / "merge"
            options["finalize_dir"] = work / "finalize"
        command = stage_command("sanity", scope_root, metadata, threads, options)
        commands.append((scope, metadata, scope_root, command))
    return commands


def _write_sanity_tsv(path: Path, rows: list[dict[str, Any]], columns: tuple[str, ...]) -> None:
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=columns, delimiter="\t", extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({column: row.get(column, "") for column in columns})
    _atomic_write_bytes(path, buffer.getvalue().encode("utf-8"))


def _merge_sanity_reports(
    destination: Path,
    scopes: list[tuple[str, Path, Path]],
    stage_metadata: Path,
) -> None:
    """Collect per-scope upstream sanity artifacts beneath one directory.

    ``scopes`` holds ``(scope, metadata, upstream_sanity_directory)`` tuples.
    The per-check run manifests are copied to the top-level sanity directory
    so their documented locations stay stable.
    """

    summary: list[dict[str, Any]] = []
    issues: list[dict[str, Any]] = []
    requested: list[str] = []
    metadata_scopes: dict[str, str] = {}
    schema_version: Any = 1
    for scope, metadata, directory in scopes:
        report_path = directory / "sanity_report.json"
        if report_path.is_file():
            payload = json.loads(report_path.read_text(encoding="utf-8"))
            if isinstance(payload, dict):
                schema_version = payload.get("schema_version", schema_version)
                for row in payload.get("summary", []):
                    if isinstance(row, dict):
                        summary.append(row)
                        check = str(row.get("check", "")).strip()
                        if check and check not in requested:
                            requested.append(check)
                issues.extend(issue for issue in payload.get("issues", []) if isinstance(issue, dict))
                metadata_scopes[scope] = str(metadata)
        for pattern in ("SRA_IDs_without_*.txt", "species_without_index.txt", "rerun_*_*.txt"):
            for artifact in sorted(directory.glob(pattern)):
                if artifact.is_file() and not artifact.is_symlink():
                    _atomic_write_bytes(destination / artifact.name, artifact.read_bytes())
    _write_sanity_tsv(destination / "sanity_summary.tsv", summary, _SANITY_SUMMARY_COLUMNS)
    _write_sanity_tsv(destination / "sanity_issues.tsv", issues, _SANITY_ISSUE_COLUMNS)
    report = {
        "schema_version": schema_version,
        "out_dir": str(destination.parent),
        "metadata_path": str(stage_metadata),
        "metadata_scopes": metadata_scopes,
        "requested_checks": requested,
        "summary": summary,
        "issues": issues,
        "summary_path": str(destination / "sanity_summary.tsv"),
        "issues_path": str(destination / "sanity_issues.tsv"),
    }
    _atomic_write_bytes(
        destination / "sanity_report.json",
        (json.dumps(report, indent=2, sort_keys=True) + "\n").encode("utf-8"),
    )


def _amalgkit_executable(environment: dict[str, str] | None = None) -> str:
    """Locate the amalgkit console script, preferring PATH over the venv sibling."""

    located = shutil.which("amalgkit", path=(environment or os.environ).get("PATH"))
    return located or str(Path(sys.executable).with_name("amalgkit"))


def _run_sanity(
    work: Path,
    stage_metadata: Path,
    quant_metadata: Path,
    threads: int,
    settings: dict[str, Any],
    log: TextIO,
    subprocess_options: dict[str, Any],
) -> bytes:
    """Run the scoped sanity invocations and combine their results."""

    outputs: list[bytes] = []
    scopes: list[tuple[str, Path, Path]] = []
    environment = subprocess_options.get("env")
    for scope, metadata, scope_root, command in sanity_commands(
        work, stage_metadata, quant_metadata, threads, settings
    ):
        command[0] = _amalgkit_executable(environment)
        log.write(shlex.join(command) + "\n")
        log.flush()
        process = subprocess.run(
            command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False, **subprocess_options
        )
        log.write(process.stdout.decode("utf-8", errors="replace"))
        log.flush()
        if process.returncode or not process.stdout.strip():
            raise RuntimeError(f"SANITY ({scope}) failed or produced no summary")
        outputs.append(process.stdout.strip())
        scopes.append((scope, metadata, scope_root / "sanity"))
    destination = work / "sanity"
    destination.mkdir(exist_ok=True)
    _merge_sanity_reports(destination, scopes, stage_metadata)
    return b"\n".join(outputs) + b"\n"


def _expected_runs(cohort: FrozenCohort, species: str, snapshot: dict[str, Any]) -> tuple[set[str], set[str]]:
    binding = snapshot["cohort_binding"]
    if (
        binding.get("cohort_id") != cohort.cohort_id
        or binding.get("cohort_definition_sha256") != cohort.definition_sha256
    ):
        raise IncompleteFinalization("progress database is not bound to the selected cohort definition")
    drops = set(snapshot["permanent_drops"][species]) | set(cohort.exclusions_for(species))
    runs = {task.accession for task in cohort.tasks_for(species)} - drops
    if not runs:
        raise IncompleteFinalization("no eligible cohort runs remain")
    states = snapshot["run_states"][species]
    waiting = sum(states.get(run) != "quantified" for run in runs)
    if waiting:
        raise IncompleteFinalization(f"{waiting} of {len(runs)} required cohort runs lack a quantified progress row")
    return runs, drops


def _prepare_metadata(work: Path, species: str, cohort: FrozenCohort, drops: set[str], *, write: bool) -> Path:
    directory = work / "metadata"
    if directory.is_symlink():
        raise IncompleteFinalization("metadata directory may not be a symbolic link")
    selected = directory / SELECTED_METADATA
    eligible = directory / cohort_task_table_name(cohort.cohort_id)
    selected_digest = cohort.entry(species).metadata_sha256
    if selected.is_symlink() or (selected.exists() and digest_file(selected) != selected_digest):
        raise IncompleteFinalization(f"{SELECTED_METADATA} differs from frozen selection; preserve and reconcile it")
    expected, _ = cohort_task_table_bytes(cohort, species, excluded=drops)
    if eligible.is_symlink() or (eligible.exists() and (not eligible.is_file() or eligible.read_bytes() != expected)):
        raise IncompleteFinalization(
            f"{eligible.name} differs from the selected eligible runs; reconcile producer inputs"
        )
    if write:
        materialize_frozen_selection(cohort, species, selected)
        write_cohort_task_table(cohort, species, eligible, excluded=drops)
    return eligible


def _qualify_quantification(
    work: Path, species: str, config: Path, cohort: FrozenCohort | None, runs: set[str] | None
) -> int:
    entry = cohort.entry(species) if cohort else None
    context = build_species_reuse_context(
        species,
        config,
        cohort_id=cohort.cohort_id if cohort else None,
        reference_index_sha256=entry.index_sha256 if entry else None,
        reference_index_name=entry.index_name if entry else None,
    )
    quant = work / "quant"
    accessions = sorted(runs) if runs is not None else sorted(path.name for path in quant.iterdir() if path.is_dir())
    qualified = {
        run
        for run in accessions
        if (quant / run).is_dir()
        and not (quant / run).is_symlink()
        and context.classify(quant / run, verify_content=True)["status"] in REUSABLE_QUANT_STATUSES
    }
    if runs is not None and qualified != runs:
        raise IncompleteFinalization(f"{len(runs - qualified)} eligible cohort runs lack reusable quantification")
    if not qualified:
        raise IncompleteFinalization("no reusable quantification inputs could be verified")
    return len(qualified)


def _report(message: str, log: TextIO, *, error: bool = False) -> None:
    print(message, file=sys.stderr if error else sys.stdout, flush=True)
    print(message, file=log, flush=True)


def _run_species(
    root: Path,
    work: Path,
    species: str,
    config: Path,
    metadata: Path,
    count: int,
    runs: set[str] | None,
    settings: dict[str, dict[str, Any]],
    threads: int,
    log: TextIO,
    lock: CampaignLock,
) -> bool:
    prior: dict[str, dict[str, Any]] = {}
    rebuilt = False
    working_metadata = metadata.name
    quant_metadata = metadata
    descriptor = lock.child_fd
    subprocess_options = {
        "cwd": root,
        "env": lock.child_environment(),
        "pass_fds": (descriptor,) if descriptor is not None else (),
    }
    for step in DOWNSTREAM_STEPS:
        prior[step] = settings[step]
        required = set(prior)
        evidence = {
            "metadata_file": working_metadata,
            "eligible_runs": runs,
            "stage_settings": prior,
        }
        freshness = downstream_freshness(work, required, species=species, config_path=config, **evidence)
        if not rebuilt and freshness["current"]:
            _report(f"  {step.upper()} current; reusing checkpoint.", log)
        else:
            if not rebuilt and freshness["reason"]:
                _report(f"  {step.upper()} will rerun: {freshness['reason']}", log)
            _report(f"  {step.upper()} effective settings: {json.dumps(settings[step], sort_keys=True)}", log)
            if step == "sanity":
                directory = work / "sanity"
                directory.mkdir(exist_ok=True)
                summary = _run_sanity(work, metadata, quant_metadata, threads, settings[step], log, subprocess_options)
                _atomic_write_bytes(directory / "summary.txt", summary)
            else:
                command = stage_command(step, work, metadata, threads, settings[step])
                command[0] = _amalgkit_executable(subprocess_options.get("env"))
                log.write(shlex.join(command) + "\n")
                log.flush()
                process = subprocess.run(
                    command, stdout=log, stderr=subprocess.STDOUT, check=False, **subprocess_options
                )
                if process.returncode:
                    raise RuntimeError(f"{step.upper()} failed with exit {process.returncode}")
                output_metadata = work / step / "metadata.tsv"
                if not output_metadata.is_file() or output_metadata.stat().st_size == 0:
                    raise RuntimeError(f"{step.upper()} did not produce metadata.tsv")
            write_downstream_provenance(
                work,
                species=species,
                config_path=config,
                quantified_samples=count,
                steps=list(prior),
                strict=True,
                **evidence,
            )
            rebuilt = True
        if step != "sanity":
            metadata = work / step / "metadata.tsv"
            if not metadata.is_file() or metadata.stat().st_size == 0:
                raise RuntimeError(f"{step.upper()} checkpoint lacks its required metadata.tsv")
    return rebuilt


def _args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", required=True, type=Path)
    parser.add_argument("--config-dir", required=True, type=Path)
    parser.add_argument("--results-dir", type=Path)
    parser.add_argument("--log-file", type=Path)
    parser.add_argument("--species", action="append")
    parser.add_argument("--cohort", type=Path)
    parser.add_argument("--cohort-definition", type=Path)
    parser.add_argument("--cohort-definition-sha256")
    parser.add_argument("--wsfilter-mapping-rate-pct", help="WSFilter cutoff in percentage points (0–100)")
    parser.add_argument("--wsfilter-norm")
    parser.add_argument("--finalize-norm")
    parser.add_argument("--finalize-clip-negative", choices=("yes", "no"))
    parser.add_argument("--batch-effect-alg", default=os.environ.get("AMALGKIT_BATCH_EFFECT_ALG"))
    parser.add_argument("--threads", type=int, default=os.environ.get("AMALGKIT_THREADS", "4"))
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be positive")
    if (args.cohort_definition or args.cohort_definition_sha256) and not args.cohort:
        parser.error("A definition and expected digest require --cohort")
    if args.cohort and not args.cohort_definition_sha256:
        parser.error("--cohort requires --cohort-definition-sha256")
    return args


def _run(args: argparse.Namespace, lock: CampaignLock | None = None) -> int:
    root = args.data_root.resolve(strict=True)
    config_dir = args.config_dir.resolve(strict=True)
    cohort = (
        load_frozen_cohort(
            args.cohort,
            definition_path=args.cohort_definition,
            expected_definition_sha256=args.cohort_definition_sha256,
        )
        if args.cohort
        else None
    )
    records = configured_species(config_dir)
    if cohort:
        records = [record for record in records if record.slug in cohort.species]
    if args.species:
        aliases = {alias: record.slug for record in records for alias in species_directory_candidates(record.slug)}
        if any(name not in aliases for name in args.species):
            raise ValueError("One or more requested species have no matching configuration in the selected scope")
        requested = {aliases[name] for name in args.species}
        records = [record for record in records if record.slug in requested]
    elif cohort and {record.slug for record in records} != set(cohort.species_names):
        raise ValueError("Configured species do not cover the frozen cohort")
    if not records:
        raise IncompleteFinalization("no configured finalization targets")
    if cohort:
        verify_cohort_configs(cohort, config_dir, [record.slug for record in records])
    policies = {record.slug: resolve_stage_settings(record.config_path, args) for record in records}
    db_path = root / "pipeline_progress.db"
    snapshot = (
        progress_snapshot(db_path, species=policies, include_runs=cohort is not None) if db_path.is_file() else None
    )
    results = args.results_dir or (root / "results")
    log_path = args.log_file or results / f"finalization_{datetime.now(UTC):%Y%m%d_%H%M%S}_{os.getpid()}.log"
    if not args.dry_run:
        log_path.parent.mkdir(parents=True, exist_ok=True)
    processed = reused = incomplete = failed = 0
    with (Path(os.devnull) if args.dry_run else log_path).open("a", encoding="utf-8") as log:
        if lock is not None:
            log.write(f"Amalgkit required: {REQUIRED_AMALGKIT_VERSION}\n")
            log.write(f"Amalgkit observed: amalgkit version {REQUIRED_AMALGKIT_VERSION}\n")
        for record in records:
            species = record.slug
            settings = policies[species]
            work = resolve_species_work_dir(root, species)
            try:
                if not work.parent.is_dir():
                    raise IncompleteFinalization(f"No configured data directory found below {root}")
                if work.is_symlink() or work.parent.is_symlink():
                    raise IncompleteFinalization("species and work directories must be ordinary directories")
                if snapshot is None:
                    raise IncompleteFinalization("progress database is missing; cannot prove completion")
                runs = None
                if cohort:
                    runs, drops = _expected_runs(cohort, species, snapshot)
                    metadata = _prepare_metadata(work, species, cohort, drops, write=False)
                else:
                    entry = snapshot["species"][species]
                    if not entry["complete"]:
                        raise IncompleteFinalization(completion_message(species, entry))
                    metadata = work / "metadata" / "metadata.tsv"
                    if not metadata.is_file() or metadata.stat().st_size == 0:
                        raise IncompleteFinalization("missing work/metadata/metadata.tsv")
                if not (work / "quant").is_dir() or (work / "quant").is_symlink():
                    raise IncompleteFinalization("missing ordinary work/quant directory")
                if any((work / step).is_symlink() for step in DOWNSTREAM_STEPS):
                    raise IncompleteFinalization("downstream stage directories must be ordinary directories")
                if args.dry_run:
                    print(f"Would process {species}: metadata={metadata}")
                    print(f"  Effective settings: {json.dumps(settings, sort_keys=True)}")
                    processed += 1
                    continue
                count = _qualify_quantification(work, species, record.config_path, cohort, runs)
                if cohort:
                    _prepare_metadata(work, species, cohort, drops, write=True)
                elif not (work / "metadata" / SELECTED_METADATA).is_file():
                    raise IncompleteFinalization(f"missing work/metadata/{SELECTED_METADATA}")
                _report(f"Processing {species}", log)
                assert lock is not None
                if _run_species(
                    root, work, species, record.config_path, metadata, count, runs, settings, args.threads, log, lock
                ):
                    processed += 1
                    _report(f"  SUCCESS: {species} completed.", log)
                else:
                    reused += 1
                    _report(f"  CURRENT: {species} previously completed.", log)
            except IncompleteFinalization as error:
                message = f"{'Would skip' if args.dry_run else 'Incomplete'} {species}: {error}"
                _report(message, log)
                incomplete += 1
            except (OSError, ValueError, RuntimeError) as error:
                message = f"FAILED {species}: {error}"
                _report(message, log, error=True)
                failed += 1
        _report(f"Processed: {processed}; skipped: {incomplete}; incomplete: {incomplete}; failed: {failed}", log)
        _report(f"Verified existing completion: {reused}", log)
    if failed:
        return 1
    return 3 if incomplete and not args.dry_run else 0


def main(argv: list[str] | None = None) -> int:
    args = _args(argv)
    try:
        if args.dry_run:
            return _run(args)
        if not args.data_root.is_dir():
            raise ValueError(f"Data root not found: {args.data_root}")
        with acquire_writer(args.data_root, "finalization") as lock:
            verified, message = verify_installed_amalgkit()
            if not verified:
                raise ValueError(message)
            return _run(args, lock)
    except CampaignLockBusy as error:
        kind = error.holder.get("kind", "unknown")
        print(f"Another writer holds {args.data_root} (kind {kind}): {error}", file=sys.stderr)
        return 73
    except IncompleteFinalization as error:
        print(f"Incomplete finalization: {error}", file=sys.stderr)
        return 3
    except (OSError, ValueError, sqlite3.Error, yaml.YAMLError) as error:
        print(f"Cannot prepare finalization: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
