"""Exercise the real cohort and process boundaries with disposable files."""

from __future__ import annotations

import os
import shlex
import struct
import subprocess
import sys
from pathlib import Path

import pytest

from metainformant.rna.engine.cohort import install_cohort, load_frozen_cohort
from metainformant.rna.engine.cohort_host import main as prepare_host
from metainformant.rna.engine.preflight import (
    PRODUCER_TOOLS,
    PreflightError,
    inspect_frozen_indexes,
)
from metainformant.rna.engine.preflight import main as preflight
from tests.rna.frozen_cohort_support import (
    COHORT_ID,
    CONFIG_BYTES,
    CONFIG_NAME,
    INDEX_NAME,
    SPECIES,
    build_frozen_source,
)

INDEX_BYTES = struct.pack("<Q", 13) + b"synthetic non-sequence evidence\n"


@pytest.fixture
def host(tmp_path: Path) -> tuple[Path, Path, Path]:
    frozen = tmp_path / "frozen"
    build_frozen_source(frozen, index_bytes=INDEX_BYTES)
    cohort = tmp_path / "cohort"
    install_cohort(frozen, cohort, cohort_id=COHORT_ID)
    config_dir = tmp_path / "configs"
    config_dir.mkdir()
    (config_dir / CONFIG_NAME).write_bytes(CONFIG_BYTES)
    data_root = tmp_path / "data"
    assert prepare_host([
        "--cohort", str(cohort), "--config-dir", str(config_dir), "--data-root", str(data_root), "--execute"
    ]) == 0
    return cohort, config_dir, data_root


def _staged_index(data_root: Path) -> Path:
    return data_root / SPECIES / "work" / "index" / INDEX_NAME


def _tool(directory: Path, body: str) -> tuple[Path, Path]:
    binary = directory / "bin"
    binary.mkdir()
    executable = binary / "kallisto"
    call_log = directory / "inspect.log"
    executable.write_text(
        '#!/bin/sh\n'
        'ulimit -c 0\n'
        'case "$1" in\n'
        '  version) printf "kallisto, version 0.52.0\\n"; exit 0 ;;\n'
        f'  inspect) printf "%s\\n" "$2" >> {shlex.quote(str(call_log))} ;;\n'
        '  *) exit 99 ;;\n'
        'esac\n'
        f'{body}\n'
    )
    executable.chmod(0o700)
    return executable, call_log


def _arguments(host: tuple[Path, Path, Path], binary: Path) -> list[str]:
    cohort, configs, data_root = host
    pin = load_frozen_cohort(cohort).definition_sha256
    return [
        "--cohort", str(cohort), "--cohort-definition-sha256", pin,
        "--config-dir", str(configs), "--data-root", str(data_root),
        "--species", SPECIES, "--search-path", str(binary), "--inspect-only",
    ]


def _directory_bytes(root: Path) -> dict[str, bytes]:
    return {str(path.relative_to(root)): path.read_bytes() for path in root.rglob("*") if path.is_file()}


def test_inspection_cli_uses_staged_frozen_bytes_without_writes(
    host: tuple[Path, Path, Path], tmp_path: Path, capsys: pytest.CaptureFixture[str],
) -> None:
    executable, log = _tool(tmp_path, 'test -f "$2"')
    cohort, _, data_root = host
    before = _directory_bytes(data_root)
    assert preflight(_arguments(host, executable.parent)) == 0
    assert log.read_text().splitlines() == [str(_staged_index(data_root))]
    out = capsys.readouterr().out
    assert "kallisto_version: 0.52.0" in out
    assert "format 13" in out
    assert load_frozen_cohort(cohort).entry(SPECIES).index_sha256 in out
    assert _directory_bytes(data_root) == before


@pytest.mark.parametrize(("body", "detail"), [
    ('printf "cannot open index\\n" >&2; exit 12', "exit 12"),
    ('kill -ABRT "$$"', "SIGABRT"),
    ('kill -SEGV "$$"', "SIGSEGV"),
])
def test_inspection_refuses_failed_subprocesses_even_with_version_drift_allowed(
    host: tuple[Path, Path, Path], tmp_path: Path, capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch, body: str, detail: str,
) -> None:
    executable, log = _tool(tmp_path, body)
    monkeypatch.setenv("AMALGKIT_ALLOW_KALLISTO_DRIFT", "1")
    assert preflight(_arguments(host, executable.parent)) == 1
    assert log.is_file()
    error = capsys.readouterr().err
    assert detail in error and SPECIES in error and str(_staged_index(host[2])) in error


def test_inspection_never_loads_unverified_index(
    host: tuple[Path, Path, Path], tmp_path: Path, capsys: pytest.CaptureFixture[str],
) -> None:
    executable, log = _tool(tmp_path, "exit 0")
    _staged_index(host[2]).write_bytes(b"not frozen")
    assert preflight(_arguments(host, executable.parent)) == 1
    assert not log.exists()
    assert "differ" in capsys.readouterr().err


def test_inspection_requires_resolved_executable(
    host: tuple[Path, Path, Path], tmp_path: Path, capsys: pytest.CaptureFixture[str],
) -> None:
    empty = tmp_path / "empty"
    empty.mkdir()
    assert preflight(_arguments(host, empty)) == 1
    assert "not on the effective PATH: kallisto" in capsys.readouterr().err


def test_inspection_times_out_on_real_stalled_process(
    host: tuple[Path, Path, Path], tmp_path: Path,
) -> None:
    executable, log = _tool(tmp_path, f"exec {shlex.quote(sys.executable)} -c 'import time; time.sleep(30)'")
    cohort = load_frozen_cohort(host[0])
    expected = {SPECIES: (_staged_index(host[2]), cohort.entry(SPECIES).index_sha256)}
    with pytest.raises(PreflightError, match="timed out after 0.2 seconds"):
        inspect_frozen_indexes(str(executable), expected, timeout=0.2)
    assert log.read_text().splitlines() == [str(_staged_index(host[2]))]


def test_wrong_definition_pin_has_distinct_usage_error(
    host: tuple[Path, Path, Path], tmp_path: Path, capsys: pytest.CaptureFixture[str],
) -> None:
    executable, log = _tool(tmp_path, 'exit 0')
    args = _arguments(host, executable.parent)
    args[args.index("--cohort-definition-sha256") + 1] = "0" * 64
    assert preflight(args) == 2
    assert "definition digest" in capsys.readouterr().err
    assert not log.exists()


def test_dry_preflight_keeps_other_checks_without_writing(
    host: tuple[Path, Path, Path], tmp_path: Path, capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    executable, log = _tool(tmp_path, 'test -f "$2"')
    for name in PRODUCER_TOOLS:
        if name != "kallisto":
            tool = executable.parent / name
            tool.write_text("#!/bin/sh\nexit 0\n")
            tool.chmod(0o700)
    monkeypatch.setenv("AMALGKIT_MIN_EXTERNAL_FREE_GB", "0")
    monkeypatch.setenv("AMALGKIT_MIN_SYSTEM_FREE_GB", "0")
    data_root = host[2]
    args = _arguments(host, executable.parent)
    args[-1] = "--no-write-probe"
    data_root.chmod(0o500)
    before = data_root.stat().st_mtime_ns
    try:
        assert preflight(args) == 0
        assert data_root.stat().st_mtime_ns == before
    finally:
        data_root.chmod(0o700)
    assert log.read_text().splitlines() == [str(_staged_index(data_root))]
    out = capsys.readouterr().out
    assert "write_probe: skipped" in out and "tool_pigz:" in out and "kallisto_inspected: 1" in out


@pytest.mark.parametrize("script", ["run_all_species.py", "process_species.py"])
def test_producer_refuses_before_log_or_progress_open(
    host: tuple[Path, Path, Path], tmp_path: Path, script: str,
) -> None:
    executable, calls = _tool(tmp_path, 'exit 9')
    cohort, configs, data_root = host
    launch = Path(__file__).resolve().parents[2] / "scripts/rna" / script
    command = [
        sys.executable, str(launch), "--cohort", str(cohort),
        "--cohort-definition-sha256", load_frozen_cohort(cohort).definition_sha256,
        "--config-dir", str(configs), "--data-root", str(data_root), "--species", SPECIES,
        "--workers", "1", "--threads", "1",
    ]
    env = {**os.environ, "PATH": str(executable.parent), "AMALGKIT_ALLOW_KALLISTO_DRIFT": "1"}
    result = subprocess.run(command, env=env, capture_output=True, text=True, timeout=15, check=False)
    assert result.returncode == 69 and "exit 9" in result.stderr, result.stderr
    assert calls.read_text().splitlines() == [str(_staged_index(data_root))]
    assert not (data_root / "logs").exists()
    assert not (data_root / "pipeline_progress.db").exists()
