#!/usr/bin/env python3
"""Validate docs/manuscript sources for the docxology public-repository standard.

Checks `docs/manuscript/config.yaml`, every listed section, `references.bib`,
unresolved placeholders, and source SHA-256 digests. When
`output/manuscript/render_manifest.json` exists, verifies its recorded hashes.
Uses only the Python standard library so it can run in any repository CI.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

PLACEHOLDER = re.compile(r"\{\{[^{}]+\}\}|<<[A-Z][A-Z0-9_]+>>")
TOP_KEY = re.compile(r"^([A-Za-z_][A-Za-z0-9_-]*)\s*:(.*)$")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_scalar(raw: str) -> str:
    value = raw.strip()
    if not value:
        return ""
    if value[0] in "\"'":
        quote = value[0]
        out: list[str] = []
        escaped = False
        for char in value[1:]:
            if escaped:
                out.append(char)
                escaped = False
                continue
            if char == "\\" and quote == '"':
                escaped = True
                continue
            if char == quote:
                break
            out.append(char)
        return "".join(out)
    comment = re.search(r"\s+#", value)
    if comment:
        value = value[: comment.start()]
    return value.strip()


def split_flow_list(inner: str) -> list[str]:
    items: list[str] = []
    current: list[str] = []
    quote: str | None = None
    escaped = False
    for char in inner:
        if quote:
            current.append(char)
            if escaped:
                escaped = False
            elif char == "\\" and quote == '"':
                escaped = True
            elif char == quote:
                quote = None
            continue
        if char in "\"'":
            quote = char
            current.append(char)
        elif char == ",":
            items.append(parse_scalar("".join(current)))
            current = []
        else:
            current.append(char)
    if quote:
        raise ValueError("unterminated quoted string in files list")
    if "".join(current).strip():
        items.append(parse_scalar("".join(current)))
    return items


def parse_minimal_yaml(text: str) -> dict[str, object]:
    lines = text.splitlines()
    files: object = None
    paper: dict[str, str] = {}
    index = 0
    while index < len(lines):
        line = lines[index]
        match = TOP_KEY.match(line)
        if match and match.group(1) == "files":
            rest = match.group(2).strip()
            if rest:
                if rest.startswith("[") and rest.rstrip().endswith("]"):
                    files = split_flow_list(rest[rest.find("[") + 1 : rest.rfind("]")])
                else:
                    raise ValueError("files must be a YAML block or flow list")
                index += 1
                continue
            items: list[str] = []
            index += 1
            while index < len(lines):
                item_line = lines[index]
                if not item_line.strip() or item_line.lstrip().startswith("#"):
                    index += 1
                    continue
                stripped = item_line.lstrip()
                if stripped.startswith("-") and (len(stripped) == 1 or stripped[1] in " \t"):
                    value = parse_scalar(stripped[1:].strip())
                    if value:
                        items.append(value)
                    index += 1
                    continue
                if not item_line[0].isspace():
                    break
                index += 1
            files = items
            continue
        if match and match.group(1) == "paper":
            index += 1
            while index < len(lines):
                paper_line = lines[index]
                if not paper_line.strip() or paper_line.lstrip().startswith("#"):
                    index += 1
                    continue
                if not paper_line[0].isspace():
                    break
                field = re.match(r"^\s+([A-Za-z_][A-Za-z0-9_-]*)\s*:(.*)$", paper_line)
                if field and field.group(1) in {"title", "version"}:
                    paper[field.group(1)] = parse_scalar(field.group(2))
                index += 1
            continue
        index += 1
    return {"files": files, "paper": paper}


def load_config(path: Path) -> dict[str, object]:
    text = path.read_text(encoding="utf-8")
    if text.lstrip().startswith("{"):
        data = json.loads(text)
        if not isinstance(data, dict):
            raise ValueError("config must be a mapping")
        return data
    try:
        import yaml  # type: ignore[import-not-found]
    except Exception:
        return parse_minimal_yaml(text)
    data = yaml.safe_load(text)
    if not isinstance(data, dict):
        raise ValueError("config must be a mapping")
    return data


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args(argv)
    root = args.root.resolve()
    base = root / "docs" / "manuscript"
    failures: list[str] = []

    def check(name: str, condition: bool, detail: str) -> None:
        print(f"[{'PASS' if condition else 'FAIL'}] {name}: {detail}")
        if not condition:
            failures.append(name)

    check("manuscript.dir", base.is_dir(), str(base))
    config_path = base / "config.yaml"
    check("manuscript.config", config_path.is_file(), str(config_path))
    if not config_path.is_file() or not base.is_dir():
        print(f"Manuscript validation failed: {', '.join(failures)}", file=sys.stderr)
        return 1
    try:
        config = load_config(config_path)
    except Exception as error:
        check("manuscript.config.parse", False, str(error))
        print(f"Manuscript validation failed: {', '.join(failures)}", file=sys.stderr)
        return 1
    check("manuscript.config.parse", True, f"sha256={sha256(config_path)}")

    paper = config.get("paper")
    paper = paper if isinstance(paper, dict) else {}
    title = paper.get("title")
    version = paper.get("version")
    check(
        "manuscript.metadata",
        isinstance(title, str) and bool(title.strip()) and isinstance(version, str) and bool(version.strip()),
        f"title={title!r} version={version!r}",
    )

    files = config.get("files")
    names: list[str] = []
    if not isinstance(files, list) or not files:
        check("manuscript.files", False, "config.yaml: files must be a non-empty list")
    else:
        bad_entries = [repr(item) for item in files if not isinstance(item, str) or not item.strip()]
        if bad_entries:
            check("manuscript.files", False, f"invalid entries: {', '.join(bad_entries)}")
        else:
            names = list(files)
            check("manuscript.files", True, f"{len(names)} section(s)")

    numbered = sorted(path.name for path in base.glob("[0-9][0-9]_*.md"))
    check(
        "manuscript.order",
        bool(numbered) and names == numbered,
        "files must list every numbered section once, in order",
    )
    # The dependency-free parser only knows the top-level files list.
    if "front_matter" in config:
        front = config["front_matter"]
        check(
            "manuscript.front_matter",
            isinstance(front, dict) and front.get("files") == names,
            "front_matter.files must match files",
        )
    citations: set[str] = set()
    cross_references: set[str] = set()
    labels: list[str] = []
    figures: set[str] = set()
    base_resolved = base.resolve()
    missing: list[str] = []
    placeholders: list[str] = []
    escaping: list[str] = []
    hashes: dict[str, str] = {}
    for name in names:
        candidate = (base / name).resolve()
        try:
            candidate.relative_to(base_resolved)
        except ValueError:
            escaping.append(name)
            continue
        if not candidate.is_file() or candidate.stat().st_size == 0:
            missing.append(name)
            continue
        text = candidate.read_text(encoding="utf-8", errors="replace")
        if PLACEHOLDER.search(text):
            placeholders.append(name)
        # Pandoc-crossref consumes object references before Citeproc reads citations.
        for key in re.findall(r"(?<![\w.])@([\w:-]+)", text):
            if key.startswith(("fig:", "eq:", "tbl:", "sec:")):
                cross_references.add(key)
            else:
                citations.add(key)
        labels.extend(re.findall(r"\{#((?:fig|eq|tbl|sec):[\w-]+)(?=\s|\})", text))
        figures.update(re.findall(r"!\[[^\]]*\]\(figures/([^\s)]+)", text))
        hashes[name] = sha256(candidate)
    unresolved = sorted(cross_references.difference(labels))
    check(
        "manuscript.cross_references",
        not unresolved and len(set(labels)) == len(labels),
        f"unresolved={unresolved}, duplicate labels={len(labels) - len(set(labels))}",
    )
    invalid_figures = sorted(
        name for name in figures if Path(name).name != name or not (base / "figures" / name).is_file()
    )
    check("manuscript.figures", not invalid_figures, ", ".join(invalid_figures) or f"{len(figures)} figures")
    check("manuscript.files.inside", not escaping, ", ".join(escaping) or "all sections stay inside docs/manuscript/")
    check("manuscript.files.exist", not missing, ", ".join(missing) or "all listed sections exist and are non-empty")
    check("manuscript.placeholders", not placeholders, ", ".join(placeholders) or "no unresolved placeholders")

    bib_path = base / "references.bib"
    if not bib_path.is_file() or bib_path.stat().st_size == 0:
        check("manuscript.references", False, str(bib_path))
    else:
        bib_text = bib_path.read_text(encoding="utf-8", errors="replace")
        keys = re.findall(r"^@\w+\s*\{\s*([^,\s]+)", bib_text, re.M)
        entries = len(keys)
        unknown = sorted(citations.difference(keys))
        check(
            "manuscript.citations",
            not unknown and len(set(keys)) == entries,
            f"unresolved={unknown}, duplicate keys={entries - len(set(keys))}",
        )
        check(
            "manuscript.references",
            entries > 0,
            f"{entries} bibliography entr{'y' if entries == 1 else 'ies'}; sha256={sha256(bib_path)}",
        )

    if hashes:
        print(f"[PASS] manuscript.hashes: {len(hashes)} section digest(s) computed")
        for name, digest in sorted(hashes.items()):
            print(f"  {name}: {digest}")

    manifest_path = root / "output" / "manuscript" / "render_manifest.json"
    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            stale: list[str] = []
            if manifest.get("sources") != hashes:
                stale.append("sources")
            if not bib_path.is_file() or sha256(bib_path) != manifest.get("bibliography"):
                stale.append("bibliography")
            if sha256(config_path) != manifest.get("config"):
                stale.append("config")
            outputs = manifest.get("outputs")
            if not isinstance(outputs, dict) or not outputs:
                stale.append("outputs")
            else:
                if manifest.get("renderer") and set(outputs) != {"preview.pdf", "preview.html"}:
                    stale.append("preview formats")
                for name, expected in outputs.items():
                    candidate = (manifest_path.parent / name).resolve()
                    if (
                        not candidate.is_relative_to(manifest_path.parent.resolve())
                        or not candidate.is_file()
                        or sha256(candidate) != expected
                    ):
                        stale.append(f"output:{name}")
            for name, expected in manifest.get("dependencies", {}).items():
                candidate = (root / name).resolve()
                if not candidate.is_relative_to(root) or not candidate.is_file() or sha256(candidate) != expected:
                    stale.append(f"dependency:{name}")
            if "figures" in manifest or manifest.get("renderer"):
                recorded = manifest.get("figures", {})
                if not figures.issubset(recorded):
                    stale.append("missing figure digests")
                for name, expected in recorded.items():
                    candidate = base / "figures" / name
                    if Path(name).name != name or not candidate.is_file() or sha256(candidate) != expected:
                        stale.append(f"figure:{name}")
            check("manuscript.render.manifest", not stale, ", ".join(stale) or "manifest hashes match")
        except Exception as error:
            check("manuscript.render.manifest", False, f"invalid manifest: {error}")
    else:
        print("[INFO] manuscript.render.manifest: not present; source validation only")

    if failures:
        print(f"Manuscript validation failed: {', '.join(failures)}", file=sys.stderr)
        return 1
    print(f"Manuscript validation passed: {len(names)} section(s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
