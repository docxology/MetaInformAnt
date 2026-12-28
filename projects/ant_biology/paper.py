"""Check the ant reading atlas against its manuscript and build local editions."""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import yaml
from atlas import digest, records
from study import analyze, figure, table_rows

from metainformant.core import io

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "docs/manuscript"
DATA = ROOT / "data/evidence.tsv"
SUPPORT = (
    "atlas.py",
    "study.py",
    "paper.py",
    "report.py",
    "uv.lock",
    "pyproject.toml",
    "data/evidence.tsv",
    "docs/manuscript/numbering.lua",
)


def check_text(text: str, bib: str, ids: set[str], study: dict) -> None:
    keys = re.findall(r"^@\w+\s*\{([^,]+),", bib, re.M)
    cited = set(re.findall(r"@([\w:-]+)", text))
    targets = re.findall(r"\{#((?:fig|tbl|eq):[\w-]+)\}", text)
    if len(targets) != len(set(targets)) or not set(targets).issubset(cited):
        raise ValueError("Repeated or unreferenced cross-reference label")
    if len(keys) != len(set(keys)) or set(keys) != ids | {"software", "shannon", "correction"}:
        raise ValueError("Bibliography must cover the evidence and three supporting works exactly once")
    if set(keys) | set(targets) != cited:
        raise ValueError(f"Citation or label mismatch: {cited ^ (set(keys) | set(targets))}")
    if [line for line in text.splitlines() if re.match(r"^\| [^|]+ \| [0-9]+ \|", line)] != table_rows(study):
        raise ValueError("Results table differs from the evidence")
    if re.findall(r"^# (.+)$", text, re.M) != [
        "Abstract {.unnumbered}",
        "Introduction",
        "Methods",
        "Results",
        "Discussion",
        "Data and software availability {.unnumbered}",
    ]:
        raise ValueError("Unexpected IMRAD section order")


def inputs() -> tuple[dict, dict]:
    config = yaml.safe_load((SOURCE / "config.yaml").read_text(encoding="utf-8"))
    sections = config["files"]
    if sections != config["front_matter"]["files"] or sections != sorted(
        p.name for p in SOURCE.glob("[0-9][0-9]_*.md")
    ):
        raise ValueError("Section lists must match numbered chapters")
    if digest(DATA) != config["study"]["evidence_sha256"]:
        raise ValueError("The evidence changed. Review the numbers and claims before updating the edition digest.")
    rows = records(DATA)
    study = analyze(rows)
    text = "\n".join((SOURCE / name).read_text(encoding="utf-8") for name in sections)
    check_text(text, (SOURCE / "references.bib").read_text(encoding="utf-8"), {r["id"] for r in rows}, study)
    return config, study


def snapshot(config: dict) -> dict:
    return {
        "config": digest(SOURCE / "config.yaml"),
        "bibliography": digest(SOURCE / "references.bib"),
        "sources": {name: digest(SOURCE / name) for name in config["files"]},
        "figures": {"scope.png": digest(SOURCE / "figures/scope.png")},
        "dependencies": {name: digest(ROOT / name) for name in SUPPORT},
    }


def verify(config: dict, study: dict) -> None:
    out = ROOT / "output/manuscript"
    manifest = io.load_json(out / "render_manifest.json")
    expected = snapshot(config)
    expected["outputs"] = {name: digest(out / name) for name in ("preview.html", "preview.pdf")}
    expected["dependencies"]["output/manuscript/coverage.json"] = digest(out / "coverage.json")
    if any(manifest.get(k) != v for k, v in expected.items()):
        raise ValueError("Stale manuscript inputs, analysis or rendered files")
    if io.load_json(out / "coverage.json") != study:
        raise ValueError("Coverage analysis differs from recomputation")


def render(config: dict, study: dict) -> None:
    out = ROOT / "output/manuscript"
    out.mkdir(parents=True, exist_ok=True)
    receipt = snapshot(config)
    receipt["renderer"] = subprocess.check_output(["pandoc", "--version"], text=True).splitlines()[0]
    receipt["pdf_engine"] = subprocess.check_output(["xelatex", "--version"], text=True).splitlines()[0]
    metadata = {
        "title": config["paper"]["title"],
        "subtitle": config["paper"]["subtitle"],
        "author": [a["name"] for a in config["authors"]],
        "lang": config["metadata"]["language"],
        "reference-section-title": "References",
        "link-citations": True,
        "colorlinks": True,
        "linkcolor": "teal",
        "citecolor": "teal",
        "urlcolor": "teal",
    }
    with TemporaryDirectory(dir=out) as temp:
        stage = Path(temp)
        meta = stage / "meta.yaml"
        meta.write_text(yaml.safe_dump(metadata), encoding="utf-8")
        header = stage / "layout.tex"
        header.write_text(
            r"""\usepackage{float}
\floatplacement{figure}{H}
\setlength{\emergencystretch}{2em}
""",
            encoding="utf-8",
        )
        command = [
            "pandoc",
            "--standalone",
            "--fail-if-warnings",
            "--number-sections",
            "--lua-filter=numbering.lua",
            "--citeproc",
            "--bibliography=references.bib",
            f"--metadata-file={meta}",
            *config["files"],
        ]
        outputs = {}
        for name, options in (
            ("preview.html", ["--embed-resources", "--mathml"]),
            (
                "preview.pdf",
                [
                    "--pdf-engine=xelatex",
                    "--include-in-header",
                    str(header),
                    "-V",
                    "geometry:margin=24mm",
                    "-V",
                    "papersize:a4",
                ],
            ),
        ):
            path = stage / name
            subprocess.run([*command, *options, "-o", str(path)], cwd=SOURCE, check=True)
            outputs[name] = digest(path)
        io.dump_json(study, stage / "coverage.json", indent=2)
        receipt["dependencies"]["output/manuscript/coverage.json"] = digest(stage / "coverage.json")
        receipt["outputs"] = outputs
        io.dump_json(receipt, stage / "render_manifest.json", indent=2)
        for name in (*outputs, "coverage.json", "render_manifest.json"):
            (stage / name).replace(out / name)
    verify(config, study)
    print(out)


def export(destination: Path, config: dict, study: dict) -> None:
    """Write an independent Template project, without copying any local preview receipt."""
    destination.mkdir(parents=True, exist_ok=False)
    manuscript = destination / "docs/manuscript"
    (manuscript / "figures").mkdir(parents=True)
    for name in (*config["files"], "references.bib", "config.yaml", "figures/scope.png"):
        shutil.copyfile(SOURCE / name, manuscript / name)
    data = destination / "output/data"
    data.mkdir(parents=True)
    shutil.copyfile(DATA, data / DATA.name)
    io.dump_json(study, data / "coverage.json", indent=2)
    (destination / "output/figures").mkdir()
    shutil.copyfile(manuscript / "figures/scope.png", destination / "output/figures/scope.png")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="Validate sources and recompute results")
    mode.add_argument("--verify", action="store_true", help="Recompute and verify the local render manifest")
    mode.add_argument("--figure", action="store_true", help="Regenerate the tracked scope plot")
    mode.add_argument("--export", type=Path, help="Create a fresh Template project directory")
    args = cli.parse_args()
    config, study = inputs()
    if args.figure:
        figure(study, SOURCE / "figures/scope.png")
    elif args.export:
        export(args.export, config, study)
    elif args.verify:
        verify(config, study)
    elif args.check:
        snapshot(config)
    else:
        render(config, study)
    print("Manuscript checks passed")
