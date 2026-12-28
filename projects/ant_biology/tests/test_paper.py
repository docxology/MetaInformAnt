"""Recompute source claims and verify live Pandoc output when available."""

import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from atlas import records
from paper import DATA, SOURCE, check_text, export, inputs
from study import analyze


def test_scope_and_deletion_results():
    _, study = inputs()
    assert study["lost_without_broader_records"] == ["Abundance", "Biogeography", "Evolution"]
    assert len(study["lost_by_record_removed"]) == 24
    assert {k: v for k, v in study["lost_by_record_removed"].items() if v} == {
        "description": ["Taxonomy"],
        "wood": ["Thermoregulation"],
    }
    assert study["tags_per_record"] == {"2": 23, "3": 1}
    for scope in study["scopes"].values():
        total = scope["topic_links"]
        expected = sum(n * math.log2(total / n) for n in scope["by_topic"].values()) / total
        assert scope["topic_entropy_bits"] == pytest.approx(expected)


@pytest.mark.parametrize(
    ("before", "after"),
    [
        ("@world-count", "@nonexistent"),
        ("@eq:coverage", "@eq:lost"),
        ("{#tbl:scope}", "{#eq:coverage}"),
        ("| 3.962 |", "| 3.960 |"),
        ("# Discussion", "# Summary"),
    ],
)
def test_source_drift(before, after):
    config, study = inputs()
    text = "\n".join((SOURCE / name).read_text() for name in config["files"])
    assert before in text
    with pytest.raises(ValueError):
        check_text(
            text.replace(before, after),
            (SOURCE / "references.bib").read_text(),
            {row["id"] for row in records(DATA)},
            study,
        )


def test_export_preserves_canonical_sources(tmp_path):
    config, study = inputs()
    dest = tmp_path / "ant_biology"
    export(dest, config, study)
    for name in (*config["files"], "config.yaml", "references.bib", "figures/scope.png"):
        assert (dest / "docs/manuscript" / name).read_bytes() == (SOURCE / name).read_bytes()
    assert json.loads((dest / "output/data/coverage.json").read_text()) == study
    with pytest.raises(FileExistsError):
        export(dest, config, study)
    with pytest.raises(ValueError):
        analyze([r for r in records(DATA) if r["rank"] == "species"])


def test_live_editions_and_tampering(tmp_path):
    if not all(shutil.which(cmd) for cmd in ("pandoc", "xelatex", "pdftotext")):
        pytest.skip("Pandoc, XeLaTeX and Poppler required")
    for name in ("docs", "data"):
        shutil.copytree(ROOT / name, tmp_path / name)
    for name in ("atlas.py", "report.py", "paper.py", "study.py", "uv.lock", "pyproject.toml"):
        shutil.copyfile(ROOT / name, tmp_path / name)
    command = [sys.executable, "paper.py"]
    subprocess.run(command, cwd=tmp_path, check=True, timeout=180)
    out = tmp_path / "output/manuscript"
    html = (out / "preview.html").read_text()
    pdf = subprocess.check_output(["pdftotext", out / "preview.pdf", "-"], text=True)
    assert html.count('class="csl-entry"') == 27
    assert "data:image/png;base64," in html and "<math" in html
    for anchor in ("eq:coverage", "eq:entropy", "fig:scope", "tbl:scope"):
        assert f'id="{anchor}"' in html and f'href="#{anchor}"' in html
    for term in ("Table 1", "Equation 1", "Equation 2", "Figure 1", "References", "3.962"):
        assert term in " ".join(pdf.split())
    assert "??" not in pdf
    (out / "preview.html").write_text("stale")
    result = subprocess.run(command + ["--verify"], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode and "Stale manuscript" in result.stderr
    (tmp_path / "data/evidence.tsv").write_text("changed")
    result = subprocess.run(command + ["--check"], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode and "evidence changed" in result.stderr


def test_source_register_matches_evidence():
    register = (ROOT / "docs/sources.md").read_text(encoding="utf-8")
    for row in records(DATA):
        assert f"| `{row['id']}` | {row['taxon']} | {row['evidence']} | [Publication]({row['source']}) |" in register
