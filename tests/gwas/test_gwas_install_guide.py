"""Regression tests for the GWAS installation guide and download helper (#264)."""

from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
GUIDE = REPO_ROOT / "docs/gwas/INSTALL_TOOLS.md"
DOWNLOAD_HELPER = REPO_ROOT / "scripts/gwas/preparation/download_genome_scale_data.sh"


def test_install_tools_guide_references_existing_scripts() -> None:
    text = GUIDE.read_text(encoding="utf-8")
    referenced = set(re.findall(r"scripts/[A-Za-z0-9_./-]+", text))
    assert referenced, "guide should reference tracked workflow scripts"
    missing = sorted(path for path in referenced if not (REPO_ROOT / path).is_file())
    assert missing == []


def test_install_tools_guide_removes_absent_commands() -> None:
    text = GUIDE.read_text(encoding="utf-8")
    for obsolete in (
        "scripts/check_tools.sh",
        "scripts/download_genome_scale_data.sh",
        "scripts/align_samples.sh",
        "scripts/call_variants.sh",
    ):
        assert obsolete not in text


def test_download_helper_has_configurable_output_without_personal_path() -> None:
    text = DOWNLOAD_HELPER.read_text(encoding="utf-8")
    assert "/home/" not in text
    assert "METAINFORMANT_SRA_DIR" in text
    assert "data/raw/sra" in text


def test_download_helper_writes_to_configured_directory(tmp_path: Path) -> None:
    sra_dir = tmp_path / "configured sra"
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    tool = bin_dir / "fasterq-dump"
    tool.write_text(
        "#!/bin/sh\n"
        'sample=""\n'
        'for arg in "$@"; do case "$arg" in SRR*) sample="$arg" ;; esac; done\n'
        'printf \'@r\\nACGT\\n+\\nIIII\\n\' > "${sample}_1.fastq"\n'
        'printf \'@r\\nACGT\\n+\\nIIII\\n\' > "${sample}_2.fastq"\n',
        encoding="utf-8",
    )
    tool.chmod(0o755)
    env = {
        **os.environ,
        "METAINFORMANT_SRA_DIR": str(sra_dir),
        "PATH": f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}",
    }

    result = subprocess.run(
        ["bash", str(DOWNLOAD_HELPER)],
        cwd=REPO_ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )

    assert result.returncode == 0, result.stderr
    assert sorted(path.name for path in sra_dir.glob("*.fastq")) == [
        "SRR2096937_1.fastq",
        "SRR2096937_2.fastq",
        "SRR2096938_1.fastq",
        "SRR2096938_2.fastq",
        "SRR2096939_1.fastq",
        "SRR2096939_2.fastq",
    ]
