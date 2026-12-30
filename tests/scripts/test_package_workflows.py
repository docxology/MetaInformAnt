"""Exercise package and CI decisions offline, without publishing any artifacts."""

from __future__ import annotations

import json
import os
import pstats
import shutil
import subprocess
import sys
import tomllib
from datetime import date
from pathlib import Path

import pytest
import yaml

from scripts.package.release_metadata import metadata_edits, prepare_release, project_version, release_target
from scripts.test.ci_matrix import select_matrix

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / "scripts/package"


def offline_env() -> dict[str, str]:
    return {
        **os.environ,
        "PATH": f"{Path(sys.executable).parent}{os.pathsep}{os.environ['PATH']}",
        "PYTHONPATH": str(ROOT / "src"),
        "PYTHONDONTWRITEBYTECODE": "1",
        "UV_OFFLINE": "1",
        "UV_NO_SYNC": "1",
        "UV_PYTHON": sys.executable,
        "UV_PROJECT_ENVIRONMENT": sys.prefix,
    }


@pytest.mark.parametrize(
    ("mode", "formats", "expected"),
    [
        ("wheel-only", ["whl"], "whl"),
        ("sdist-only", ["tar.gz"], "tar.gz"),
        ("sdist-only", ["whl", "tar.gz"], "tar.gz"),
        ("all", ["whl", "tar.gz"], "whl"),
        ("check-only", ["whl", "tar.gz"], "whl"),
        ("wheel-only", ["tar.gz"], None),
        ("sdist-only", ["whl"], None),
        ("all", ["whl"], None),
        ("all", ["tar.gz"], None),
        ("check-only", [], None),
    ],
)
def test_distribution_selection(tmp_path: Path, mode: str, formats: list[str], expected: str | None) -> None:
    for suffix in formats:
        (tmp_path / f"package.{suffix}").touch()
    result = subprocess.run(
        [
            "bash",
            "-c",
            'source "$1"; select_distribution "$2" "$3"',
            "test",
            str(PACKAGE / "build_utils.sh"),
            mode,
            str(tmp_path),
        ],
        capture_output=True,
        text=True,
        timeout=10,
    )
    if expected is None:
        assert result.returncode != 0
    else:
        assert result.returncode == 0, result.stderr
        assert Path(result.stdout.strip()) == tmp_path / f"package.{expected}"


def test_release_wheel_selection_ignores_stale_versions_and_rejects_ambiguity(tmp_path: Path) -> None:
    def select() -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [
                "bash",
                "-c",
                'source "$1"; select_release_wheel "$2" "$3"',
                "test",
                str(PACKAGE / "build_utils.sh"),
                "0.5.0",
                str(tmp_path),
            ],
            capture_output=True,
            text=True,
            timeout=10,
        )

    for version in ("0.4.0", "0.5.0rc1", "0.5.0.post1"):
        (tmp_path / f"metainformant-{version}-py3-none-any.whl").touch()
    assert select().returncode != 0
    expected = tmp_path / "metainformant-0.5.0-py3-none-any.whl"
    expected.touch()
    result = select()
    assert result.returncode == 0, result.stderr
    assert Path(result.stdout.strip()) == expected
    (tmp_path / "metainformant-0.5.0-2-py3-none-any.whl").touch()
    assert select().returncode != 0


@pytest.mark.parametrize("selection", ["fast", "network", "external", "all"])
def test_manual_selection_matches_test_matrix(selection: str) -> None:
    fast = {(os_name, version, "fast") for os_name in ("ubuntu-latest", "macos-latest") for version in ("3.14", "3.15")}
    extended = {("ubuntu-latest", "3.14", kind) for kind in ("network", "external", "all")}
    rows = select_matrix(selection)["include"]
    expected = fast | extended
    if selection != "all":
        expected = {entry for entry in expected if entry[2] == selection}
    assert len(rows) == len(expected)
    assert {(row["os"], row["python-version"], row["test-type"]) for row in rows} == expected


@pytest.mark.parametrize("version", ["0.5.0a1", "0.5.0b1", "0.5.0rc1", "0.5.0.dev1", "0.5.0"])
def test_release_routing_requires_consistent_metadata(version: str) -> None:
    prerelease = version != "0.5.0"
    event = {"action": "published", "release": {"tag_name": f"v{version}", "prerelease": prerelease}}
    assert release_target(version, "release", event) == ("test" if prerelease else "production")
    assert release_target(version, "workflow_dispatch", {}) == "test"
    event["release"]["prerelease"] = not prerelease
    with pytest.raises(ValueError, match="prerelease"):
        release_target(version, "release", event)


def test_invalid_publication_requests_fail_closed() -> None:
    with pytest.raises(ValueError, match="tag"):
        release_target("0.5.0", "release", {"action": "published", "release": {"tag_name": "v0.5.1"}})
    with pytest.raises(ValueError, match="TestPyPI"):
        release_target("0.5.0", "workflow_dispatch", {"inputs": {"release_type": "production"}})
    with pytest.raises(ValueError):
        release_target("invalid", "workflow_dispatch", {})


def test_release_plan_covers_current_metadata_without_writes() -> None:
    current = project_version(ROOT)
    new = "9999.0.0"
    changelog = ROOT / "CHANGELOG.md"
    before = changelog.read_bytes()
    edits = metadata_edits(ROOT, new, date(2030, 1, 2))
    assert "## [Unreleased]\n\n## [9999.0.0] - 2030-01-02\n" in edits[changelog]
    assert f"## [{current}]" in edits[changelog]
    assert tomllib.loads(edits[ROOT / "pyproject.toml"])["project"]["version"] == new
    assert f'__version__ = "{new}"' in edits[ROOT / "src/metainformant/__init__.py"]
    assert yaml.safe_load(edits[ROOT / "CITATION.cff"])["version"] == new
    assert json.loads(edits[ROOT / "codemeta.json"])["version"] == new
    assert project_version(ROOT) == current
    assert changelog.read_bytes() == before


@pytest.fixture
def release_project(tmp_path: Path) -> Path:
    (tmp_path / "src/metainformant").mkdir(parents=True)
    (tmp_path / "src/metainformant/__init__.py").write_text('__version__ = "0.4.0"\n')
    (tmp_path / "pyproject.toml").write_text(
        '[project]\nname = "release-check"\nversion = "0.4.0"\nrequires-python = ">=3.14"\n'
    )
    (tmp_path / "codemeta.json").write_text('{"version": "0.4.0"}\n')
    (tmp_path / "CITATION.cff").write_text("version: 0.4.0\n")
    (tmp_path / "CHANGELOG.md").write_text("# Changes\n\n## [Unreleased]\n\n- A fix\n\n## [0.4.0] - 2026-01-01\n")
    return tmp_path


@pytest.mark.parametrize(("short", "full"), [("1", "1.0.0"), ("1.10", "1.10.0")])
def test_short_release_versions_fail_before_writes_or_publication(release_project: Path, short: str, full: str) -> None:
    before = {p: p.read_bytes() for p in release_project.rglob("*") if p.is_file()}
    with pytest.raises(ValueError, match=r"MAJOR\.MINOR\.PATCH"):
        prepare_release(release_project, short)
    assert {p: p.read_bytes() for p in release_project.rglob("*") if p.is_file()} == before

    event = {"action": "published", "release": {"tag_name": f"v{short}", "prerelease": False}}
    with pytest.raises(ValueError, match=r"MAJOR\.MINOR\.PATCH"):
        release_target(short, "workflow_dispatch", {})
    with pytest.raises(ValueError, match=r"MAJOR\.MINOR\.PATCH"):
        release_target(short, "release", event)
    # Version equality alone pads missing components with zeros.
    with pytest.raises(ValueError, match=r"MAJOR\.MINOR\.PATCH"):
        release_target(full, "release", event)


@pytest.mark.parametrize("version", ["0!0.5.0", "1!0.5.0"])
def test_release_rejects_epochs_before_writes_or_publication(release_project: Path, version: str) -> None:
    before = {p: p.read_bytes() for p in release_project.rglob("*") if p.is_file()}
    with pytest.raises(ValueError, match="epoch"):
        prepare_release(release_project, version)
    assert {p: p.read_bytes() for p in release_project.rglob("*") if p.is_file()} == before

    event = {"action": "published", "release": {"tag_name": f"v{version}", "prerelease": False}}
    with pytest.raises(ValueError, match="epoch"):
        release_target(version, "workflow_dispatch", {})
    with pytest.raises(ValueError, match="epoch"):
        release_target(version, "release", event)
    with pytest.raises(ValueError, match="epoch"):
        release_target("0.5.0", "release", event)


def test_invalid_changelog_leaves_all_version_files_untouched(release_project: Path) -> None:
    (release_project / "CHANGELOG.md").write_text("# No unreleased section\n")
    before = {p: p.read_bytes() for p in release_project.rglob("*") if p.is_file()}
    with pytest.raises(ValueError, match="CHANGELOG"):
        prepare_release(release_project, "1.0.1")
    assert all(p.read_bytes() == content for p, content in before.items())


@pytest.mark.skipif(shutil.which("uv") is None, reason="uv is required for the offline lockfile check")
@pytest.mark.parametrize("versions", [("0.5.0",), ("0.5.0rc1", "0.5.0")])
def test_release_updates_lock_and_preserves_notes(release_project: Path, versions: tuple[str, ...]) -> None:
    subprocess.run(["uv", "lock", "--offline", "--python", sys.executable], cwd=release_project, check=True, timeout=30)
    previous = "0.4.0"
    for new in versions:
        prepare_release(release_project, new, dry_run=True)
        assert project_version(release_project) == previous
        prepare_release(release_project, new)
        assert project_version(release_project) == new
        assert (release_project / "src/metainformant/__init__.py").read_text() == f'__version__ = "{new}"\n'
        assert yaml.safe_load((release_project / "CITATION.cff").read_text())["version"] == new
        assert json.loads((release_project / "codemeta.json").read_text())["version"] == new
        assert tomllib.loads((release_project / "uv.lock").read_text())["package"][0]["version"] == new
        text = (release_project / "CHANGELOG.md").read_text()
        assert text.index("[Unreleased]") < text.index(f"[{new}]") < text.index(f"[{previous}]")
        assert text.index(f"[{versions[0]}]") < text.index("- A fix") < text.index("[0.4.0]")
        assert text.count("- A fix") == 1
        previous = new


@pytest.mark.skipif(shutil.which("uv") is None, reason="requires uv to create temporary environments")
def test_validation_cleans_both_environments_when_artifacts_are_missing(tmp_path: Path) -> None:
    scratch = tmp_path / "temporary files"
    scratch.mkdir()
    result = subprocess.run(
        ["bash", str(PACKAGE / "validate_build.sh"), "--no-package-check", "--no-install-check", str(tmp_path)],
        cwd=ROOT,
        env={**offline_env(), "TMPDIR": str(scratch)},
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode != 0
    assert "functionality validation cannot be skipped" in result.stdout
    assert "metadata validation cannot be skipped" in result.stdout
    assert not list(scratch.iterdir())


@pytest.mark.skipif(shutil.which("uv") is None, reason="uv is required for the offline lockfile check")
def test_release_restores_files_on_lock_failure(release_project: Path) -> None:
    subprocess.run(["uv", "lock", "--offline", "--python", sys.executable], cwd=release_project, check=True, timeout=30)
    with (release_project / "pyproject.toml").open("a") as manifest:
        manifest.write('dependencies = ["invalid requirement !!!"]\n')
    before = {p: p.read_bytes() for p in release_project.rglob("*") if p.is_file()}
    with pytest.raises(subprocess.CalledProcessError):
        prepare_release(release_project, "1.0.1")
    assert {p: p.read_bytes() for p in release_project.rglob("*") if p.is_file()} == before


@pytest.mark.skipif(shutil.which("uv") is None, reason="menu discovery uses uv")
@pytest.mark.parametrize(
    ("arguments", "expected"),
    [
        (["--list"], "PACKAGE:"),
        (["--category", "package"], "Package Scripts"),
        (["package", "build", "--help"], "METAINFORMANT Package Builder"),
    ],
)
def test_menu_resolves_checkout_from_another_directory(tmp_path: Path, arguments: list[str], expected: str) -> None:
    result = subprocess.run(
        ["bash", str(ROOT / "scripts/menu/metainformant.sh"), *arguments],
        cwd=tmp_path,
        env=offline_env(),
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr
    assert expected in result.stdout


@pytest.mark.skipif(shutil.which("uv") is None, reason="CPU profiling uses uv")
@pytest.mark.parametrize(
    ("legacy", "arguments"), [(False, []), (False, ["python", "-m", "metainformant", "--version"]), (True, [])]
)
def test_profile_cpu_produces_readable_statistics(tmp_path: Path, legacy: bool, arguments: list[str]) -> None:
    package = tmp_path / "scripts/package"
    package.mkdir(parents=True)
    for script in ("_common.sh", "uv_profile.sh"):
        shutil.copy2(PACKAGE / script, package / script)
    entry = package / "uv_profile.sh"
    if legacy:
        # Materialize just the launcher produced by setup, without installing development dependencies.
        setup = (PACKAGE / "uv_dev_setup.sh").read_text()
        launcher = setup.split("cat > scripts/uv_profile.sh << 'EOF'\n", 1)[1].split("\nEOF\n", 1)[0]
        entry = tmp_path / "scripts/uv_profile.sh"
        entry.write_text(launcher + "\n")
    result = subprocess.run(
        ["bash", str(entry), "cpu", *arguments],
        cwd=tmp_path,
        env=offline_env(),
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr
    assert f"METAINFORMANT {project_version(ROOT)}" in result.stdout
    assert pstats.Stats(str(tmp_path / "output/profiles/cpu_profile.stats")).total_calls > 0
