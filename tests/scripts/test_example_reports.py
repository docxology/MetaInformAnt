"""Check example and audit reports using real input files and command-line runs."""

from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from scripts.test_examples.reporting import print_summary
from scripts.validate.project_completeness_audit import generate_report

ROOT = Path(__file__).resolve().parents[2]


def run_script(cwd: Path, script: str, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(ROOT / script), *args],
        env={**os.environ, "PYTHONPATH": str(ROOT / "src")},
        cwd=cwd,
        capture_output=True,
        text=True,
        timeout=60,
    )


def test_console_summary_reports_fraction_as_percentage(capsys: pytest.CaptureFixture[str]) -> None:
    summary = {"total": 4, "passed": 3, "failed": 1, "error": 0, "timeout": 0}
    print_summary({"summary": {**summary, "success_rate": 0.75, "total_execution_time": 2.54}})
    text = capsys.readouterr().out
    assert "Success rate: 75.0%" in text
    assert "Execution time: 2.5s" in text
    assert ".1f" not in text


def test_empty_discovery_fails_with_reports(tmp_path: Path) -> None:
    run = run_script(
        tmp_path, "scripts/test_examples/test_examples.py", "--domain", "missing-examples", "--junit-xml", "--html"
    )
    assert run.returncode == 1
    assert "No examples found for domain missing-examples" in run.stderr
    assert "All examples passed" not in run.stdout
    directory = tmp_path / "output/examples"
    report = json.loads((directory / "test_results.json").read_text())
    assert report["summary"]["total"] == 0
    assert report["error"] in (directory / "test_report.html").read_text()
    xml = ET.parse(directory / "junit_report.xml")
    assert xml.find(".//testcase/error").attrib["message"] == report["error"]


def test_inventory_report_is_derived_from_example_files(tmp_path: Path) -> None:
    run = run_script(tmp_path, "examples/integration/example_complete_workflow.py")
    assert run.returncode == 0, run.stderr
    output = tmp_path / "output/examples/integration"
    report = json.loads((output / "complete_workflow.json").read_text())["results"]
    assert report["scope"] == "example file inventory only"
    inventory = output / report["inventory"]
    assert inventory.stat().st_size == report["inventory_bytes"]
    with gzip.open(inventory, "rt", encoding="utf-8") as stream:
        scripts = [json.loads(line)["script"] for line in stream]
    examples = ROOT / "examples"
    assert scripts == sorted(p.relative_to(examples).as_posix() for p in examples.rglob("example_*.py") if p.is_file())
    assert len(scripts) == report["script_count"]
    manifest = json.loads((examples / "dependencies.json").read_text())["example_dependencies"]
    assert report["missing_scripts"] == sorted(set(manifest) - set(scripts))
    assert report["unlisted_scripts"] == sorted(set(scripts) - set(manifest))


def test_core_examples_report_their_observations(tmp_path: Path) -> None:
    directory = tmp_path / "output/examples/core"
    run = run_script(tmp_path, "examples/core/example_io.py")
    assert run.returncode == 0, run.stderr
    sizes = json.loads((directory / "io_operations_summary.json").read_text())["io_operations_demo"]["file_sizes_bytes"]
    assert f"Compressed JSON size: {sizes['JSON.gz'] / sizes['JSON']:.1%} of the original" in run.stdout
    run = run_script(tmp_path, "examples/core/example_logging.py")
    assert run.returncode == 0, run.stderr
    summary = json.loads((directory / "logging_demo_summary.json").read_text())["logging_demo"]["workflow_simulation"]
    log = (directory / "logging_example.log").read_text()
    assert f"Total workflow time: {summary['total_workflow_time']:.2f} seconds" in log
    assert f"Timed operations took {sum(summary['performance_operations'].values()):.6f} seconds" in log


def test_generated_ml_example_reports_held_out_predictions(tmp_path: Path) -> None:
    template = Path("examples/templates/ml_template.py.j2")
    (tmp_path / template.parent).mkdir(parents=True)
    shutil.copyfile(ROOT / template, tmp_path / template)
    generated = run_script(tmp_path, "scripts/test_examples/generate_example.py", "ml", "points")
    assert generated.returncode == 0, generated.stdout + generated.stderr
    script = tmp_path / "examples/ml/example_points.py"
    assert "{{" not in script.read_text()
    run = run_script(tmp_path, str(script))
    assert run.returncode == 0, run.stdout + run.stderr

    report = json.loads((tmp_path / "output/examples/ml/points_results.json").read_text())
    assert report["description"] == "Machine learning analysis example"
    results = report["results"]
    predictions = results["predictions"]
    actual = predictions["true_labels"]
    predicted = predictions["predicted_labels"]
    confidence = predictions["confidences"]
    assert len(actual) == len(predicted) == len(confidence) == results["dataset_info"]["test_samples"] == 20
    assert all(0.5 <= value <= 1 for value in confidence)
    accuracy = sum(a == p for a, p in zip(actual, predicted, strict=True)) / len(actual)
    assert results["model_performance"]["accuracy"] == pytest.approx(accuracy)
    assert f"Accuracy: {accuracy:.3f}" in run.stdout


def test_completeness_markdown_has_real_section_breaks(tmp_path: Path) -> None:
    docs = {"core": {"AGENTS.md": True, "README.md": True, "SPEC.md": True}}
    output = "exit=0\nstdout:\nOK\nstderr:\n"
    report = generate_report(tmp_path, ["core"], docs, {"core": 1}, 100, {}, {"check.py": output}, True)
    assert "## Summary\n\n**Overall completeness: 100%**" in report
    assert "## Documentation Coverage\n\n| Module" in report
    assert "## Validation Scripts\n\n### check.py\n\n" in report
    assert r"\n" not in report
