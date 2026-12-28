"""Opt-in process benchmarks. Run with scripts/package/uv_profile.sh benchmark."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from metainformant import __version__

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize(
    ("args", "expected"),
    [
        (("-m", "metainformant", "--version"), f"METAINFORMANT {__version__}"),
        (("scripts/package/generate_core_api_reference.py", "--check"), "is current"),
        (("scripts/check_manuscript.py",), "Manuscript validation passed"),
    ],
    ids=["version", "core-api", "manuscript"],
)
def test_process(benchmark, args: tuple[str, ...], expected: str) -> None:
    result = benchmark.pedantic(
        subprocess.check_output,
        args=([sys.executable, *args],),
        kwargs={"cwd": ROOT, "text": True, "timeout": 60},
        rounds=7,
        warmup_rounds=1,
    )
    assert expected in result
