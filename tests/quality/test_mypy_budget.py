"""Regression tests for the mypy error-budget gate (issue #241)."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = REPO_ROOT / "scripts" / "quality" / "check_mypy_budget.py"


def _run_gate(tmp_path: Path, body: str, budget: int = 0) -> subprocess.CompletedProcess[str]:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    mypy = bin_dir / "mypy"
    mypy.write_text("#!/usr/bin/env python3\n" + body, encoding="utf-8")
    mypy.chmod(0o755)
    budget_path = tmp_path / "budget.txt"
    budget_path.write_text(f"{budget}\n", encoding="utf-8")
    environment = {**os.environ, "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}"}
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--budget", str(budget_path), "src/metainformant"],
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )


def test_crashing_mypy_fails_the_gate(tmp_path: Path) -> None:
    result = _run_gate(
        tmp_path,
        "import sys\n"
        "sys.stderr.write('Traceback (most recent call last):\\n"
        "  File \"mypy\", line 1, in <module>\\n"
        "ModuleNotFoundError: No module named typing_extensions\\n')\n"
        "sys.exit(1)\n",
    )
    assert result.returncode != 0
    assert "did not complete normally" in result.stderr


def test_missing_summary_with_clean_error_exit_fails_the_gate(tmp_path: Path) -> None:
    result = _run_gate(tmp_path, "import sys\nsys.exit(1)\n")
    assert result.returncode != 0
    assert "recognized summary line" in result.stderr


def test_internal_error_marker_fails_the_gate(tmp_path: Path) -> None:
    result = _run_gate(
        tmp_path,
        "import sys\nprint('INTERNAL ERROR: mypy crashed')\nsys.exit(1)\n",
    )
    assert result.returncode != 0
    assert "did not complete normally" in result.stderr


def test_clean_run_with_zero_errors_passes(tmp_path: Path) -> None:
    result = _run_gate(
        tmp_path,
        "print('Success: no issues found in 3 source files')\n",
    )
    assert result.returncode == 0
    assert "observed=0 allowed=0" in result.stdout


def test_errors_within_budget_pass(tmp_path: Path) -> None:
    result = _run_gate(
        tmp_path,
        "import sys\n"
        "print('src/x.py:1: error: bad [assignment]')\n"
        "print('Found 1 error in 1 file (checked 1 source file)')\n"
        "sys.exit(1)\n",
        budget=1,
    )
    assert result.returncode == 0
    assert "observed=1 allowed=1" in result.stdout


def test_errors_over_budget_fail(tmp_path: Path) -> None:
    result = _run_gate(
        tmp_path,
        "import sys\n"
        "print('src/x.py:1: error: bad [assignment]')\n"
        "print('Found 1 error in 1 file (checked 1 source file)')\n"
        "sys.exit(1)\n",
        budget=0,
    )
    assert result.returncode != 0
    assert "budget increased" in result.stderr
