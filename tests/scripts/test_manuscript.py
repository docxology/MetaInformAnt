"""Exercise both offline exports and reject incomplete evidence."""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / "docs/manuscript"


def validate(project: Path, expected_error: str = "") -> None:
    result = subprocess.run(
        [sys.executable, ROOT / "scripts/check_manuscript.py", "--root", project],
        capture_output=True,
        text=True,
        timeout=60,
    )
    if expected_error:
        assert result.returncode == 1 and f"[FAIL] manuscript.{expected_error}" in result.stdout, result
    else:
        assert result.returncode == 0, result


@pytest.mark.parametrize("exporter", ["export_methods.py", "reader/export.py"])
def test_export_contract(tmp_path: Path, exporter: str) -> None:
    project = tmp_path / "export"
    command = [sys.executable, PAPER / exporter, project]
    subprocess.run(command, check=True, timeout=120)
    validate(project)
    assert subprocess.run(command, capture_output=True, timeout=60).returncode == 2
    data = project / "output/data"
    if exporter == "reader/export.py":
        summary = json.loads((data / "synthetic_count_summary.json").read_text())
        assert summary == {"A": 4, "B": 7, "C": 2}
    else:
        receipt = json.loads((data / "table_contract.json").read_text())
        assert (receipt["valid_tables"], receipt["rejected_tables"]) == (3, 12)
        assert len(receipt["cases"]) == 15
        totals = {32: 241, 256: 2040, 2048: 16348}
        results = (project / "docs/manuscript/04_results.md").read_text(encoding="utf-8")
        for rows, total in totals.items():
            assert f"| {rows:,} | {total:,} | {total:,} | 4 of 4 |" in results
        for case in receipt["cases"]:
            payload = (data / case["artifact"]).read_bytes()
            assert len(payload) == case["bytes"]
            assert sha256(payload).hexdigest() == case["sha256"]
            assert case["observed"] == case["expected"]
            if case["observed"] == "valid":
                assert case["observed_total"] == totals[case["rows"]]


def test_section_and_citation_drift(tmp_path: Path) -> None:
    source = tmp_path / "docs/manuscript"
    shutil.copytree(PAPER, source)
    config = source / "config.yaml"
    original = yaml.safe_load(config.read_text())
    original["front_matter"]["files"].reverse()
    config.write_text(yaml.safe_dump(original))
    validate(tmp_path, "front_matter")
    shutil.copyfile(PAPER / "config.yaml", config)
    (source / "00_abstract.md").write_text("# Abstract\n\nSee [@unknown].\n")
    validate(tmp_path, "citations")
    (source / "09_missing.md").write_text("# Unlisted\n")
    validate(tmp_path, "order")


@pytest.mark.parametrize(("profile", "references"), [(".", 3), ("reader", 2)], ids=["methods", "reader"])
def test_render_receipt(tmp_path: Path, profile: str, references: int) -> None:
    if not all(shutil.which(program) for program in ["pandoc", "xelatex"]):
        pytest.skip("Local preview requires Pandoc and XeLaTeX")
    source = tmp_path / "docs/manuscript"
    shutil.copytree(PAPER / profile, source)
    config = yaml.safe_load((source / "config.yaml").read_text(encoding="utf-8"))
    subprocess.run([sys.executable, PAPER / "render_preview.py", tmp_path], check=True, timeout=180)
    validate(tmp_path)
    output = tmp_path / "output/manuscript"
    assert (output / "preview.pdf").read_bytes().startswith(b"%PDF-")
    html = (output / "preview.html").read_text(encoding="utf-8")
    assert "data:image/png;base64," in html
    assert html.count('class="csl-entry"') == references
    headings = [
        (source / name).read_text(encoding="utf-8").splitlines()[0].removeprefix("# ") for name in config["files"]
    ]
    expected = [config["paper"]["title"], *headings, "References"]
    if profile == ".":
        expected.append("16,348")
        assert "<table" in html
    assert all(term in " ".join(html.split()) for term in expected)
    if shutil.which("pdftotext"):
        text = subprocess.check_output(["pdftotext", output / "preview.pdf", "-"], text=True, timeout=30)
        assert "??" not in text
        assert all(term in " ".join(text.split()) for term in expected)
    receipt = output / "render_manifest.json"
    original = receipt.read_bytes()
    receipt.write_text("{}")
    validate(tmp_path, "render.manifest")
    receipt.write_bytes(original)
    figure = next(iter(json.loads(original)["figures"]))
    (source / "figures" / figure).write_bytes(b"changed")
    validate(tmp_path, "render.manifest")


def test_cross_references_are_not_bibliography_entries(tmp_path: Path) -> None:
    source = tmp_path / "docs/manuscript"
    shutil.copytree(PAPER, source)
    chapter = source / "02_architecture.md"
    chapter.write_text("# Architecture {#sec:design}\n\nSee @sec:design and @eq:total.\n\n$$x$$ {#eq:total}\n")
    validate(tmp_path)
    chapter.write_text("# Architecture\n\nSee @fig:missing.\n")
    validate(tmp_path, "cross_references")
    chapter.write_text("# Architecture {#sec:design}\n\n## Details {#sec:design}\n")
    validate(tmp_path, "cross_references")
