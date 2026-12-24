#!/usr/bin/env python3
"""Run mypy and fail when the documented error budget increases."""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

_SUCCESS_PATTERN = re.compile(r"^Success: no issues found in \d+ source files?$", re.MULTILINE)
_ERROR_SUMMARY_PATTERN = re.compile(
    r"^Found (\d+) errors? in \d+ files? \(checked \d+ source files?\)$",
    re.MULTILINE,
)
_CRASH_MARKERS = ("Traceback (most recent call last)", "INTERNAL ERROR")


def _summary_error_count(output: str) -> int | None:
    """Return mypy's reported error count, or None when no summary was produced."""

    if _SUCCESS_PATTERN.search(output):
        return 0
    match = _ERROR_SUMMARY_PATTERN.search(output)
    return int(match.group(1)) if match else None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--budget", type=Path, default=Path("config/quality/mypy_error_budget.txt"))
    parser.add_argument("paths", nargs="*", default=["src/metainformant"])
    args = parser.parse_args()

    budget = int(args.budget.read_text(encoding="utf-8").strip())
    try:
        result = subprocess.run(
            ["mypy", "--show-error-codes", *args.paths],
            text=True,
            capture_output=True,
            check=False,
        )
    except FileNotFoundError:
        print("mypy invocation failed: mypy executable not found on PATH", file=sys.stderr)
        return 1

    output = result.stdout + result.stderr
    print(output, end="")

    if any(marker in output for marker in _CRASH_MARKERS):
        print(f"mypy did not complete normally (exit {result.returncode}).", file=sys.stderr)
        if result.stderr.strip():
            print(result.stderr, file=sys.stderr)
        return 1

    if result.returncode not in (0, 1):
        print(f"mypy exited with unexpected status {result.returncode}.", file=sys.stderr)
        return result.returncode if result.returncode > 0 else 1

    errors = _summary_error_count(output)
    if errors is None:
        print(
            "mypy exited without a recognized summary line; treating the run as failed.",
            file=sys.stderr,
        )
        if result.stderr.strip():
            print(result.stderr, file=sys.stderr)
        return 1

    print(f"mypy error budget: observed={errors} allowed={budget}")
    if errors > budget:
        print("mypy error budget increased; fix or explicitly lower the baseline with a review.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
