import json
import subprocess
import sys
from pathlib import Path

import pytest

ENTRY = Path(__file__).resolve().parents[1] / "main.py"


def test_example(tmp_path):
    target = tmp_path / "summary.json"
    subprocess.run([sys.executable, ENTRY, "--output", target], cwd=tmp_path, check=True)
    assert json.loads(target.read_text()) == {"labels": 3, "total": 13}


@pytest.mark.parametrize("rows", ["", "a\t1\na\t2", "a\t-1", "a\ttwo", "\t3"])
def test_reject_invalid(tmp_path, rows):
    table = tmp_path / "counts.tsv"
    table.write_text(f"label\tcount\n{rows}")
    target = tmp_path / "summary.json"
    result = subprocess.run([sys.executable, ENTRY, "--input", table, "--output", target], capture_output=True)
    assert result.returncode and not target.exists()
