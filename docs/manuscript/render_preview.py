"""Render an exported paper locally with Pandoc, independently of Template."""

from __future__ import annotations

import argparse
import json
import subprocess
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import yaml


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def render(root: Path) -> Path:
    """Render the ordered sources and publish the manifest only after both builds."""
    source = root / "docs/manuscript"
    config_path = source / "config.yaml"
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    sections = config["front_matter"]["files"]
    numbered = sorted(path.name for path in source.glob("[0-9][0-9]_*.md"))
    if not numbered or sections != numbered or config["files"] != sections:
        raise ValueError("Expected matching, ordered lists of numbered sections")
    bibliography = source / "references.bib"
    metadata = {
        "title": config["paper"]["title"],
        "subtitle": config["paper"]["subtitle"],
        "author": [author["name"] for author in config["authors"]],
        "lang": config["metadata"]["language"],
        "reference-section-title": "References",
    }
    figures = sorted((source / "figures").glob("*.png"))
    if not figures:
        raise ValueError("Export the manuscript and its figure first")
    manifest = {
        "config": digest(config_path),
        "bibliography": digest(bibliography),
        "sources": {name: digest(source / name) for name in sections},
        "figures": {path.name: digest(path) for path in figures},
        "renderer": subprocess.check_output(["pandoc", "--version"], text=True).splitlines()[0],
    }
    output = root / "output/manuscript"
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp).resolve()
        meta = stage / "metadata.yaml"
        meta.write_text(yaml.safe_dump(metadata), encoding="utf-8")
        command = [
            "pandoc",
            "--standalone",
            "--fail-if-warnings",
            "--citeproc",
            "--bibliography=references.bib",
            f"--metadata-file={meta}",
            *sections,
        ]
        outputs = {}
        for name, options in (
            ("preview.html", ["--embed-resources"]),
            ("preview.pdf", ["--pdf-engine=xelatex", "-V", "geometry:margin=25mm"]),
        ):
            path = stage / name
            subprocess.run([*command, *options, "-o", str(path)], cwd=source, check=True)
            outputs[name] = digest(path)
        manifest["outputs"] = outputs
        receipt = "render_manifest.json"
        (stage / receipt).write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        for name in (*outputs, receipt):
            (stage / name).replace(output / name)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path, help="Root of a fresh methods or reader export")
    print(render(parser.parse_args().project.resolve()))
