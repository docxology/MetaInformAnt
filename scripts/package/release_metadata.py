"""Prepare consistent release metadata and select the publication target."""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import tempfile
import tomllib
from datetime import date
from pathlib import Path
from typing import Any

from packaging.version import Version


def project_version(root: Path) -> str:
    """Read the package version without importing the package."""
    version = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    if not isinstance(version, str):
        raise ValueError("Expected a string project version in pyproject.toml")
    return version


def _release_version(value: str) -> Version:
    """Require three release components so a plain CFF version stays a YAML string."""
    if "!" in value:
        raise ValueError("Release versions cannot include an epoch")
    parsed = Version(value)
    if len(parsed.release) != 3:
        raise ValueError("Expected MAJOR.MINOR.PATCH with an optional release suffix")
    return parsed


def release_target(version: str, event: str, payload: dict[str, Any]) -> str:
    """Require matching tag, GitHub status and package metadata before publishing."""
    parsed = _release_version(version)
    if parsed.local is not None:
        raise ValueError("A local version cannot be published to a package index")
    if event == "workflow_dispatch":
        if (payload.get("inputs") or {}).get("release_type", "test") != "test":
            raise ValueError("Manual dispatch supports TestPyPI only")
        return "test"
    if event != "release" or payload.get("action") != "published":
        raise ValueError("Expected a published release or manual test dispatch")
    release = payload["release"]
    if _release_version(release["tag_name"]) != parsed:
        raise ValueError("Release tag differs from the package version")
    if release["prerelease"] is not parsed.is_prerelease:
        raise ValueError("GitHub prerelease flag disagrees with the package version")
    return "test" if parsed.is_prerelease else "production"


def metadata_edits(root: Path, new: str, today: date) -> dict[Path, str]:
    """Validate every source before preparing a release, preserving existing notes."""
    current = project_version(root)
    parsed = _release_version(new)
    if str(parsed) != new or parsed.local is not None or parsed <= _release_version(current):
        raise ValueError(f"Expected a newer canonical public version than {current}")

    edits: dict[Path, str] = {}

    def replace_line(name: str, pattern: str, replacement: str) -> None:
        path = root / name
        text = path.read_text(encoding="utf-8")
        updated, count = re.subn(pattern, replacement, text, flags=re.MULTILINE)
        if count != 1:
            raise ValueError(f"Expected exactly one matching line in {name}, found {count}")
        edits[path] = updated

    changelog = root / "CHANGELOG.md"
    headings = re.findall(r"^## \[([^\]]+)\]", changelog.read_text(encoding="utf-8"), re.MULTILINE)
    if headings[:2] != ["Unreleased", current] or new in headings:
        raise ValueError("CHANGELOG.md must start with Unreleased and the current release")
    replace_line("CHANGELOG.md", r"^## \[Unreleased\]$", f"## [Unreleased]\n\n## [{new}] - {today}")
    old = re.escape(current)
    replace_line("src/metainformant/__init__.py", rf'^__version__ = "{old}"(?=\s|$)', f'__version__ = "{new}"')
    replace_line("CITATION.cff", rf"^version: {old}$", f"version: {new}")
    citation = root / "CITATION.cff"
    edits[citation] = re.sub(r"^date-released: .+$", f"date-released: '{today}'", edits[citation], flags=re.MULTILINE)
    codemeta = root / "codemeta.json"
    metadata = json.loads(codemeta.read_text(encoding="utf-8"))
    if metadata["version"] != current:
        raise ValueError("codemeta.json version differs from the package version")
    metadata["version"] = new
    edits[codemeta] = json.dumps(metadata, ensure_ascii=False, indent=2) + "\n"
    replace_line("pyproject.toml", rf'^version = "{old}"$', f'version = "{new}"')
    return edits


def prepare_release(root: Path, new: str, *, dry_run: bool = False) -> None:
    """Stage complete files and restore the originals if replacement or locking fails."""
    edits = metadata_edits(root, new, date.today())
    if dry_run:
        return
    lock = root / "uv.lock"
    with tempfile.TemporaryDirectory(dir=root) as temporary:
        staging = Path(temporary)
        for path, text in edits.items():
            candidate = staging / path.name
            candidate.write_text(text, encoding="utf-8")
            shutil.copymode(path, candidate)
        originals = {path: staging / f"{path.name}.original" for path in [*edits, lock]}
        for path, backup in originals.items():
            shutil.copy2(path, backup)
        try:
            for path in edits:
                (staging / path.name).replace(path)
            subprocess.run(["uv", "lock", "--offline"], cwd=root, check=True)
        except BaseException:
            for path, backup in originals.items():
                backup.replace(path)
            raise


def main() -> None:
    """Prepare a local bump or provide the validated outputs used by the release workflow."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("prepare")
    prepare.add_argument("version")
    prepare.add_argument("--dry-run", action="store_true")
    commands.add_parser("route")
    args = parser.parse_args()
    root = Path.cwd()
    if args.command == "prepare":
        prepare_release(root, args.version, dry_run=args.dry_run)
    else:
        version = project_version(root)
        payload = json.loads(Path(os.environ["GITHUB_EVENT_PATH"]).read_text(encoding="utf-8"))
        target = release_target(version, os.environ["GITHUB_EVENT_NAME"], payload)
        with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as output:
            print(f"version={Version(version)}", file=output)
            print(f"target={target}", file=output)


if __name__ == "__main__":
    main()
