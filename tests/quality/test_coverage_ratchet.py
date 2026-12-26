"""Contract test for the measured coverage-ratchet receipt and blocking floor."""

from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RECEIPT = ROOT / "docs" / "reports" / "coverage_ratchet_2026-10-27.json"


def test_floor_matches_recorded_ratchet_receipt() -> None:
    receipt = json.loads(RECEIPT.read_text(encoding="utf-8"))
    script = (ROOT / "scripts" / "package" / "test.sh").read_text(encoding="utf-8")
    match = re.search(r'COVERAGE_MINIMUM=\$\{COVERAGE_MINIMUM:-([0-9.]+)\}', script)
    assert match is not None
    floor = float(match.group(1))
    assert floor == receipt["floor_percent"]
    assert receipt["previous_floor_percent"] < receipt["floor_percent"] < receipt["next_floor_percent"]
    assert receipt["receipt"]["measured_percent"] >= floor
    assert receipt["receipt"]["run_id"] == 40594851520


def test_ratchet_docs_and_workflow_point_at_the_same_floor() -> None:
    receipt = json.loads(RECEIPT.read_text(encoding="utf-8"))
    floor = f"{receipt['floor_percent']:.2f}%"
    run_id = str(receipt["receipt"]["run_id"])
    for relative in (
        "docs/COVERAGE_RATCHET.md",
        "docs/testing.md",
        "tests/README.md",
        ".github/workflows/README.md",
    ):
        text = (ROOT / relative).read_text(encoding="utf-8")
        assert floor in text, relative
        if relative == "docs/COVERAGE_RATCHET.md":
            assert run_id in text
    assert "40594851520" in (ROOT / "TODO.md").read_text(encoding="utf-8")
