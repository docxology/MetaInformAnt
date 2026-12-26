"""Release-readiness contract for documented scientific-accuracy limits."""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MATRIX = ROOT / "docs" / "SCIENTIFIC_ACCURACY_LIMITS.md"


def test_every_documented_scientific_gap_is_in_the_readiness_matrix() -> None:
    matrix = MATRIX.read_text(encoding="utf-8")
    rows = [line for line in matrix.splitlines() if re.match(r"^\| SAL-\d+ \|", line)]
    assert len(rows) == 8
    for row in rows:
        cells = [cell.strip() for cell in row.strip("|").split("|")]
        assert len(cells) == 6, row
        assert cells[2] in {"Blocked / provenance incomplete", "Blocked / unverified short motifs", "Partial / scaling review pending", "Blocked for inferential DMR tests", "Blocked / unsupported accessions raise", "Blocked / explicitly scoped approximations", "Blocked for clinical use", "Review pending"}, row
    for token in ("LSK110", "BEDgraph", "Slingshot", "ArrayExpress", "CYP1A2", "pseudotime", "secondary structure", "RNG"):
        assert token.lower() in matrix.lower(), token


def test_matrix_source_and_evidence_paths_exist() -> None:
    for line in MATRIX.read_text(encoding="utf-8").splitlines():
        if not re.match(r"^\| SAL-\d+ \|", line):
            continue
        cells = [cell.strip() for cell in line.strip("|").split("|")]
        for path in re.findall(r"`([^`]+)`", cells[3]):
            assert (ROOT / path).exists(), path
        for path in re.findall(r"`([^`]+)`", cells[4]):
            if "/" not in path and "." not in path:
                continue  # symbol name, not a filesystem path
            assert (ROOT / path).exists(), path


def test_capability_matrix_and_module_cards_expose_blocked_limits() -> None:
    capability = (ROOT / "docs" / "CAPABILITY_MATRIX.md").read_text(encoding="utf-8")
    for token in ("LSK110 ONT adapter motifs", "BEDgraph methylation levels", "Slingshot-style trajectories", "Pharmacogenomic CNV"):
        assert token in capability, token
    assert "SCIENTIFIC_ACCURACY_LIMITS.md" in capability
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "Scientific scope notice" in readme
    assert "docs/SCIENTIFIC_ACCURACY_LIMITS.md" in readme
    for card in (
        "src/metainformant/epigenome/README.md",
        "src/metainformant/singlecell/README.md",
        "src/metainformant/protein/README.md",
        "src/metainformant/longread/README.md",
        "src/metainformant/pharmacogenomics/README.md",
    ):
        text = (ROOT / card).read_text(encoding="utf-8")
        assert "## Scientific accuracy warning" in text, card
        assert "SCIENTIFIC_ACCURACY_LIMITS.md" in text, card
