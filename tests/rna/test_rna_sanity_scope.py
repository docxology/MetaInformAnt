"""Sanity membership uses the cohort metadata for quant and stage metadata downstream (issue #228)."""

from __future__ import annotations

import csv
import json
import sys
from io import StringIO
from pathlib import Path

from metainformant.rna.engine import finalization
from metainformant.rna.engine.finalization import _run_sanity, sanity_commands

SETTINGS = {"check": "quant,merge,finalize", "strict": True, "strict_level": "error", "quiet": True}

STUB_AMALGKIT = r"""#!{python}
import csv
import json
import os
import sys

arguments = sys.argv[2:]
options = {{}}
position = 0
while position < len(arguments):
    key = arguments[position].lstrip("-").replace("-", "_")
    value = arguments[position + 1]
    options[key] = value
    position += 2

with open(options["metadata"], newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

expected = {{
    row["run"].strip()
    for row in rows
    if (row.get("exclusion") or "").strip().lower() in ("", "no")
}}
checks = [piece.strip() for piece in options.get("check", "").split(",") if piece.strip()]
summary = []
issues = []
for check in checks:
    if check == "quant":
        quant_dir = options["quant_dir"]
        orphans = sorted(
            name
            for name in os.listdir(quant_dir)
            if os.path.isdir(os.path.join(quant_dir, name)) and name not in expected
        )
        for orphan in orphans:
            issues.append({{
                "check": "quant",
                "severity": "warning",
                "issue_type": "orphan_output",
                "target_type": "run",
                "target_id": orphan,
                "path": os.path.join(quant_dir, orphan),
                "message": "Output exists under quant but is not expected from the filtered metadata.",
                "suggested_action": "review_or_cleanup",
            }})
        summary.append({{
            "check": "quant",
            "target_type": "run",
            "checked_count": len(expected),
            "available_count": len(expected),
            "unavailable_count": 0,
            "warning_count": len(orphans),
            "issue_count": len(orphans),
            "status": "warning" if orphans else "ok",
            "scanned_path": quant_dir,
            "missing_report_path": "",
            "rerun_manifest_path": "",
            "example_targets": ",".join(orphans),
        }})
    else:
        summary.append({{
            "check": check,
            "target_type": "species",
            "checked_count": 1,
            "available_count": 1,
            "unavailable_count": 0,
            "warning_count": 0,
            "issue_count": 0,
            "status": "ok",
            "scanned_path": options.get(f"{{check}}_dir", ""),
            "missing_report_path": "",
            "rerun_manifest_path": "",
            "example_targets": "",
        }})

directory = os.path.join(options["out_dir"], "sanity")
os.makedirs(directory, exist_ok=True)
report = {{
    "schema_version": "test",
    "out_dir": options["out_dir"],
    "metadata_path": os.path.realpath(options["metadata"]),
    "requested_checks": checks,
    "summary": summary,
    "issues": issues,
}}
with open(os.path.join(directory, "sanity_report.json"), "w", encoding="utf-8") as handle:
    json.dump(report, handle, indent=2, sort_keys=True)
print("Sanity summary:")
for row in summary:
    print("{{}}: {{}}/{{}} available (status={{}}; warnings={{}})".format(
        row["check"], row["available_count"], row["checked_count"], row["status"], row["warning_count"]
    ))
"""


def _write_metadata(path: Path, rows: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["scientific_name", "run", "is_sampled", "exclusion"])
        for run, exclusion in rows:
            writer.writerow(["Test species", run, "yes", exclusion])


def _options(command: list[str]) -> dict[str, str]:
    values = command[2:]
    return dict(zip(values[0::2], values[1::2], strict=True))


def test_sanity_commands_scope_quant_and_downstream_metadata(tmp_path: Path) -> None:
    work = tmp_path / "work"
    quant_metadata = work / "metadata" / "metadata_cohort_test.tsv"
    stage_metadata = work / "finalize" / "metadata.tsv"
    commands = sanity_commands(work, stage_metadata, quant_metadata, threads=2, settings=SETTINGS)
    assert [scope for scope, _, _, _ in commands] == ["quant", "downstream"]
    quant = _options(commands[0][3])
    downstream = _options(commands[1][3])
    assert quant["--metadata"] == str(quant_metadata)
    assert quant["--check"] == "quant"
    assert quant["--quant_dir"] == str(work / "quant")
    assert quant["--out_dir"] == str(work / "sanity" / "quant")
    assert downstream["--metadata"] == str(stage_metadata)
    assert downstream["--check"] == "merge,finalize"
    assert downstream["--merge_dir"] == str(work / "merge")
    assert downstream["--finalize_dir"] == str(work / "finalize")
    assert downstream["--out_dir"] == str(work / "sanity" / "downstream")
    for options in (quant, downstream):
        assert options["--strict"] == "yes"
        assert options["--strict_level"] == "error"
        assert options["--quiet"] == "yes"


def test_sanity_fixture_retains_downstream_filtered_run_and_flags_genuine_orphan(tmp_path: Path, monkeypatch) -> None:
    work = tmp_path / "work"
    cohort_metadata = work / "metadata" / "metadata_cohort_test.tsv"
    stage_metadata = work / "finalize" / "metadata.tsv"
    _write_metadata(cohort_metadata, [("SRR101", "no"), ("SRR102", "no")])
    # SRR102 was filtered during wsfilter/finalize but remains a legitimate cohort quantification.
    _write_metadata(stage_metadata, [("SRR101", "no"), ("SRR102", "low_within_sample_group_correlation")])
    quant = work / "quant"
    for accession in ("SRR101", "SRR102", "SRR999"):
        (quant / accession).mkdir(parents=True)
    (work / "merge").mkdir()
    (work / "finalize").mkdir(exist_ok=True)

    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    stub = bin_dir / "amalgkit"
    stub.write_text(STUB_AMALGKIT.format(python=sys.executable))
    stub.chmod(0o755)
    monkeypatch.setattr(finalization.sys, "executable", str(bin_dir / "python"))

    log = StringIO()
    summary = _run_sanity(
        work,
        stage_metadata,
        cohort_metadata,
        1,
        SETTINGS,
        log,
        {"cwd": tmp_path},
    )

    assert b"quant: 2/2" in summary
    assert b"merge: 1/1" in summary and b"finalize: 1/1" in summary
    report = json.loads((work / "sanity" / "sanity_report.json").read_text())
    assert report["metadata_scopes"] == {
        "quant": str(cohort_metadata),
        "downstream": str(stage_metadata),
    }
    assert report["requested_checks"] == ["quant", "merge", "finalize"]
    orphan_ids = [issue["target_id"] for issue in report["issues"] if issue["issue_type"] == "orphan_output"]
    assert orphan_ids == ["SRR999"]
    assert "SRR102" not in (work / "sanity" / "sanity_issues.tsv").read_text()
    assert "SRR999" in (work / "sanity" / "sanity_issues.tsv").read_text()
    assert json.loads((work / "sanity" / "quant" / "sanity" / "sanity_report.json").read_text())[
        "metadata_path"
    ] == str(cohort_metadata.resolve())
    assert json.loads((work / "sanity" / "downstream" / "sanity" / "sanity_report.json").read_text())[
        "metadata_path"
    ] == str(stage_metadata.resolve())
