"""Tests for GWAS variant calling functions."""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

from metainformant.gwas.analysis.calling import (
    call_variants_bcftools,
    check_bcftools_available,
    check_gatk_available,
    merge_vcf_files,
)


def test_check_bcftools_available() -> None:
    """Test checking if bcftools is available."""
    result = check_bcftools_available()
    assert isinstance(result, bool)


def test_check_gatk_available() -> None:
    """Test checking if GATK is available."""
    result = check_gatk_available()
    assert isinstance(result, bool)


def test_merge_vcf_files_single_file_error(tmp_path: Path) -> None:
    """Test VCF merging with a single file — verifies real error handling.

    When bcftools IS available: merge of 1 file raises RuntimeError
    (bcftools requires >=2 files without --force-single).
    When bcftools is NOT available: raises FileNotFoundError.
    Both are correct error handling behaviors.
    """
    vcf1 = tmp_path / "test1.vcf.gz"
    # Write a minimal valid .vcf.gz (plain text works for the existence check)
    vcf1.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t100\trs1\tA\tG\t60\tPASS\t.\tGT\t0/1\n"
    )

    output_vcf = tmp_path / "merged.vcf"

    # Should raise an error regardless of bcftools availability:
    # - FileNotFoundError: bcftools not installed
    # - RuntimeError: bcftools merge fails
    # - CalledProcessError: tabix indexing fails on non-BGZF file
    with pytest.raises((FileNotFoundError, RuntimeError, subprocess.CalledProcessError)):
        merge_vcf_files([str(vcf1)], output_vcf)


def test_merge_vcf_files_file_not_found(tmp_path: Path) -> None:
    """Test VCF merging with non-existent files."""
    vcf_file = tmp_path / "nonexistent.vcf"
    output_vcf = tmp_path / "merged.vcf"

    with pytest.raises(FileNotFoundError, match="VCF file not found"):
        merge_vcf_files([str(vcf_file)], output_vcf)


def test_merge_vcf_files_empty_list(tmp_path: Path) -> None:
    """Test VCF merging with empty file list."""
    output_vcf = tmp_path / "merged.vcf"

    with pytest.raises(ValueError, match="Must provide at least one VCF file"):
        merge_vcf_files([], output_vcf)


def test_call_variants_bcftools_surfaces_verbose_mpileup_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A failing mpileup with >64KB stderr must raise instead of hanging or succeeding (issue #232)."""

    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    bcftools = fake_bin / "bcftools"
    bcftools.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "if '--version' in sys.argv:\n"
        "    print('bcftools 1.0')\n"
        "    sys.exit(0)\n"
        "if len(sys.argv) > 1 and sys.argv[1] == 'mpileup':\n"
        "    sys.stderr.write('mpileup warning line\\n' * 5000)\n"
        "    sys.exit(2)\n"
        "sys.exit(0)\n"
    )
    bcftools.chmod(0o755)
    monkeypatch.setenv("PATH", f"{fake_bin}{os.pathsep}{os.environ['PATH']}")

    with pytest.raises(subprocess.CalledProcessError) as excinfo:
        call_variants_bcftools(
            [tmp_path / "sample.bam"],
            tmp_path / "ref.fa",
            tmp_path / "out.vcf",
        )

    assert excinfo.value.returncode == 2
    assert "mpileup warning line" in (excinfo.value.stderr or "")


def test_call_variants_bcftools_reports_mpileup_exit_status(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A silent mpileup failure must still be surfaced, not masked by a clean call (issue #232)."""

    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    bcftools = fake_bin / "bcftools"
    bcftools.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "if '--version' in sys.argv:\n"
        "    print('bcftools 1.0')\n"
        "    sys.exit(0)\n"
        "if len(sys.argv) > 1 and sys.argv[1] == 'mpileup':\n"
        "    sys.exit(1)\n"
        "sys.exit(0)\n"
    )
    bcftools.chmod(0o755)
    monkeypatch.setenv("PATH", f"{fake_bin}{os.pathsep}{os.environ['PATH']}")

    with pytest.raises(subprocess.CalledProcessError) as excinfo:
        call_variants_bcftools(
            [tmp_path / "sample.bam"],
            tmp_path / "ref.fa",
            tmp_path / "out.vcf",
        )

    assert excinfo.value.returncode == 1
