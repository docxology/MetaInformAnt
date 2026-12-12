"""Record and inspect sample exclusions in the RNA-seq progress database.

Exclusions are the durable record backing campaign-level cohort decisions:

- ``permanent_drop`` — the accession can never produce a current
  quantification (for example 16S amplicon submissions in an mRNA cohort).
  The streaming orchestrator skips these during task building.
- ``re_download`` — the local transfer is unusable but the accession itself
  is valid; it is marked for a fresh ENA transfer and stays eligible.

Usage::

    python -m metainformant.rna.engine.exclusions record \\
        --species apis_mellifera --tsv exclusions.tsv --reason-code permanent_drop
    python -m metainformant.rna.engine.exclusions list --species apis_mellifera
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

from metainformant.core.utils.logging import get_logger
from metainformant.rna.engine.progress_db import EXCLUSION_REASON_CODES, ProgressDB

logger = get_logger(__name__)


def _resolve_db_path(data_root: Path | None, db_path: Path | None) -> Path:
    """Resolve the progress database path from explicit args or the data root."""
    if db_path is not None:
        return db_path
    if data_root is not None:
        return Path(data_root) / "pipeline_progress.db"
    from metainformant.rna.engine.species import configured_data_root

    return configured_data_root() / "pipeline_progress.db"


def _load_tsv_entries(tsv_path: Path) -> list[dict[str, str]]:
    """Load exclusion entries from a TSV with an ``srr_id`` column."""
    entries: list[dict[str, str]] = []
    with open(tsv_path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            srr_id = (row.get("srr_id") or "").strip()
            if not srr_id:
                continue
            entries.append({"srr_id": srr_id})
    if not entries:
        raise ValueError(f"No srr_id column values found in {tsv_path}")
    return entries


def _validated_text(value: str | None, option: str) -> str | None:
    """A nonempty, single-line metadata value, or ``None`` when the option was omitted."""
    if value is None:
        return None
    text = value.strip()
    if not text:
        raise ValueError(f"{option} must be a nonempty string")
    if any(ord(character) < 32 or ord(character) == 127 for character in text):
        raise ValueError(f"{option} must not contain control characters")
    return text


_ACCESSION = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:-]*")


def _individual_srr_entries(values: list[str]) -> list[dict[str, str]]:
    """Validate and deduplicate explicit ``--srr`` accessions in their original order."""
    entries: list[dict[str, str]] = []
    seen: set[str] = set()
    for value in values:
        accession = value.strip()
        if not accession:
            raise ValueError("--srr accessions must be nonempty")
        if "," in accession or ";" in accession:
            raise ValueError("--srr takes one accession per flag; commas are ambiguous")
        if _ACCESSION.fullmatch(accession) is None:
            raise ValueError(f"--srr accession has unsupported characters: {accession!r}")
        if accession in seen:
            continue
        seen.add(accession)
        entries.append({"srr_id": accession})
    if not entries:
        raise ValueError("Provide at least one --srr accession")
    return entries


def _record_entries(args: argparse.Namespace) -> list[dict[str, str]]:
    """Resolve exactly one record input mode and validate its metadata before the DB is opened."""
    has_tsv = args.tsv is not None
    has_srr = bool(args.srr)
    if has_tsv and has_srr:
        raise ValueError("Provide exactly one of --tsv or --srr, not both")
    if not has_tsv and not has_srr:
        raise ValueError("Provide exactly one of --tsv or --srr")
    entries = _load_tsv_entries(args.tsv) if has_tsv else _individual_srr_entries(args.srr)
    reason_code = _validated_text(args.reason_code, "--reason-code") or "permanent_drop"
    if reason_code not in EXCLUSION_REASON_CODES:
        raise ValueError(
            f"Invalid exclusion reason code '{reason_code}'. Must be one of {sorted(EXCLUSION_REASON_CODES)}"
        )
    reason_detail = _validated_text(args.reason_detail, "--reason-detail")
    recorded_by = _validated_text(args.recorded_by, "--recorded-by")
    for entry in entries:
        entry["reason_code"] = reason_code
        entry["reason_detail"] = reason_detail
        entry["recorded_by"] = recorded_by
    return entries


def _parser() -> argparse.ArgumentParser:
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument(
        "--data-root",
        type=Path,
        help="External Amalgkit data root (default: configured data root)",
    )
    common.add_argument(
        "--db",
        type=Path,
        help="Explicit progress database path (overrides --data-root)",
    )

    parser = argparse.ArgumentParser(
        prog="metainformant.rna.engine.exclusions",
        description="Record and inspect sample exclusions in the progress database",
    )

    subparsers = parser.add_subparsers(dest="command", required=True)

    record = subparsers.add_parser(
        "record",
        parents=[common],
        help="Record exclusions from a TSV or explicit SRR list",
    )
    record.add_argument("--species", required=True)
    record.add_argument("--tsv", type=Path, help="TSV file with an srr_id column")
    record.add_argument("--srr", action="append", default=[], help="Accession; repeatable")
    record.add_argument(
        "--reason-code",
        choices=sorted(EXCLUSION_REASON_CODES),
        default="permanent_drop",
    )
    record.add_argument("--reason-detail", default=None)
    record.add_argument("--recorded-by", default=None)

    listing = subparsers.add_parser("list", parents=[common], help="List recorded exclusions")
    listing.add_argument("--species", default=None)

    remove = subparsers.add_parser("remove", parents=[common], help="Delete one recorded exclusion")
    remove.add_argument("--species", required=True)
    remove.add_argument("--srr", required=True)

    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entry point for exclusion recording and inspection."""
    args = _parser().parse_args(argv)
    # Input and metadata validation happens before ProgressDB is constructed:
    # an invalid or ambiguous command must not create or mutate the database.
    entries: list[dict[str, str]] | None = None
    if args.command == "record":
        try:
            entries = _record_entries(args)
        except (OSError, UnicodeError, csv.Error, ValueError) as exc:
            logger.error(str(exc))
            return 2
    db = ProgressDB(_resolve_db_path(args.data_root, args.db))
    try:
        if args.command == "record":
            assert entries is not None
            recorded = db.record_exclusions(args.species, entries)
            print(f"recorded {recorded} exclusions for {args.species} ({entries[0]['reason_code']})")
        elif args.command == "list":
            rows = db.get_exclusions(args.species)
            for row in rows:
                print(
                    "\t".join(
                        [
                            row["species"],
                            row["srr_id"],
                            row["reason_code"],
                            row["reason_detail"] or "",
                            row["recorded_at"],
                        ]
                    )
                )
            print(f"total: {len(rows)}", file=sys.stderr)
        elif args.command == "remove":
            if db.remove_exclusion(args.species, args.srr):
                print(f"removed exclusion {args.species}/{args.srr}")
            else:
                print(f"no exclusion recorded for {args.species}/{args.srr}")
                return 1
    finally:
        db.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
