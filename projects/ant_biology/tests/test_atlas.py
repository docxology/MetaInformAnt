"""Real exports, graph invariants and negative controls on local files."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

import metainformant as mi

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from atlas import build, records, summarize
from report import render

SOURCE = ROOT / "data/evidence.tsv"


def test_export(tmp_path):
    target = tmp_path / "report"
    subprocess.run([sys.executable, ROOT / "main.py", "--output", target], check=True, cwd=tmp_path, timeout=120)
    manifest = json.loads((target / "manifest.json").read_text())
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == manifest["input_sha256"]
    assert set(manifest["outputs"]) == {
        "records.jsonl",
        "summary.json",
        "index.html",
        "modules.json",
        "topics.png",
        "links.tsv",
    }
    for name, expected in manifest["outputs"].items():
        assert hashlib.sha256((target / name).read_bytes()).hexdigest() == expected
    items = [json.loads(line) for line in (target / "records.jsonl").read_text().splitlines()]
    modules = json.loads((target / "modules.json").read_text())
    assert {row["module"] for row in modules} == {n for n in mi.__all__ if not n.startswith("_")}
    assert {row["module"] for row in modules if row["status"] == "applied"} == {
        "core",
        "ecology",
        "ontology",
        "information",
        "networks",
        "visualization",
    }
    page = (target / "index.html").read_text()
    assert all(f'id="{item["id"]}"' in page and item["themes"] for item in items)
    assert (target / "topics.png").read_bytes().startswith(b"\x89PNG")
    assert len((target / "links.tsv").read_text().splitlines()) == 1 + sum(len(r["topics"]) for r in items)


def test_rank_and_edges():
    rows = records(SOURCE)
    summary, edges = summarize(rows)
    assert summary["represented_species"] == len({r["taxon"] for r in rows if r["rank"] == "species"})
    assert summary["graph_nodes"] == len(rows) + len(summary["by_topic"])
    assert len(edges) == summary["topic_links"] == sum(summary["by_topic"].values())
    assert 0 < summary["topic_entropy_bits"] < 5
    assert summarize([r for r in rows if r["rank"] == "family"])[0]["represented_species"] == 0


@pytest.mark.parametrize("change", ["duplicate", "unknown", "url", "rank", "blank", "repeat", "missing"])
def test_bad_evidence(tmp_path, change):
    header, first, *_ = SOURCE.read_text().splitlines()
    bad = {
        "duplicate": first + "\n" + first,
        "unknown": first.replace("Abundance", "Unknown"),
        "url": first.replace("https:", "javascript:"),
        "rank": first.replace("family", "species"),
        "blank": first.replace("Formicidae", " "),
        "repeat": first.replace("Biogeography", "Abundance"),
        "missing": first.rsplit("\t", 1)[0],
    }
    source = tmp_path / "evidence.tsv"
    source.write_text(header + "\n" + bad[change] + "\n")
    with pytest.raises(ValueError):
        build(source, tmp_path / "out")
    assert not (tmp_path / "out").exists()


def test_escaped_output():
    row = records(SOURCE)[0]
    row["finding"] = "<script>bad()</script>"
    summary, _ = summarize([row])
    page = render([row], summary, [])
    assert "<script>bad()" not in page and "&lt;script&gt;" in page


def test_preserve_source():
    with pytest.raises(ValueError, match="outside"):
        build(SOURCE, SOURCE.parent)
