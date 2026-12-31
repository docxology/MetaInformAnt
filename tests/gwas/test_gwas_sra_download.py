"""Tests for GWAS SRA download module.

All tests follow real-implementation policy and use real implementations.
Tests use real subprocess calls to check SRA tools availability.
"""

from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

from metainformant.gwas.data.sra_download import (
    check_sra_tools_available,
    download_sra_project,
    download_sra_run,
    search_sra_for_organism,
)


def _ncbi_email() -> str:
    """Return the configured NCBI contact or skip live network tests."""
    email = os.environ.get("NCBI_EMAIL", "").strip()
    if not email:
        pytest.skip("Set NCBI_EMAIL to run live SRA network tests")
    return email


class TestCheckSRAToolsAvailable:
    """Test SRA tools availability checking."""

    def test_check_sra_tools_available_real(self):
        """Test real check for SRA tools availability.

        Uses real subprocess calls following the real-implementation policy.
        """
        available = check_sra_tools_available()
        assert isinstance(available, bool)
        # Result depends on whether SRA Toolkit is installed on system

    def test_check_returns_boolean(self):
        """Test that function returns boolean value."""
        result = check_sra_tools_available()
        assert isinstance(result, bool)


class TestDownloadSRARun:
    """Test SRA run download functionality."""

    @pytest.mark.slow
    @pytest.mark.network
    @pytest.mark.external_tool
    @pytest.mark.skipif(
        not shutil.which("fasterq-dump") and not shutil.which("fastq-dump"),
        reason="SRA Toolkit not available - real implementation requires fasterq-dump or fastq-dump",
    )
    def test_download_sra_run_requires_tools(self, tmp_path: Path):
        """Test that the real download returns the run directory.

        This test verifies the function structure but will skip if
        SRA tools are not available on the system.
        """
        try:
            result = download_sra_run("SRR000001", tmp_path, threads=1)
        except RuntimeError as exc:
            pytest.skip(f"SRA download unavailable: {exc}")
        assert isinstance(result, Path)
        assert result == tmp_path / "SRR000001"

    def test_download_sra_run_invalid_accession(self, tmp_path: Path):
        """Invalid accessions are rejected before tools, files or network are touched."""
        with pytest.raises(ValueError, match="Invalid SRA run accession"):
            download_sra_run("INVALID_ACCESSION", tmp_path)
        assert not (tmp_path / "INVALID_ACCESSION").exists()


class TestDownloadSRAProject:
    """Test SRA project download functionality."""

    @pytest.mark.skipif(
        not shutil.which("fasterq-dump") and not shutil.which("fastq-dump"),
        reason="SRA Toolkit not available - real implementation requires tools",
    )
    @pytest.mark.network
    @pytest.mark.external_tool
    def test_download_sra_project_requires_tools(self, tmp_path: Path):
        """Test project download returns a list of run directories."""
        email = _ncbi_email()
        result = download_sra_project("SRP000001", tmp_path, threads=1, email=email)
        assert isinstance(result, list)
        assert all(isinstance(path, Path) for path in result)


class TestSearchSRAForOrganism:
    """Test SRA search functionality."""

    @pytest.mark.network
    @pytest.mark.external_tool
    def test_search_sra_for_organism_interface(self):
        """Test search function interface.

        Tests function structure - actual search requires network access.
        """
        email = _ncbi_email()
        try:
            results = search_sra_for_organism("Homo sapiens", max_results=5, email=email)
        except ImportError as exc:
            pytest.skip(f"biopython unavailable: {exc}")
        except RuntimeError as exc:
            pytest.skip(f"NCBI SRA search unavailable: {exc}")
        assert isinstance(results, list)
        # Results should be dictionaries with SRA metadata
        if results:
            assert isinstance(results[0], dict)

    @pytest.mark.network
    @pytest.mark.external_tool
    def test_search_sra_empty_results(self):
        """Test search with organism that may have no results."""
        email = _ncbi_email()
        try:
            results = search_sra_for_organism("NonexistentSpecies123", max_results=5, email=email)
        except ImportError as exc:
            pytest.skip(f"biopython unavailable: {exc}")
        except RuntimeError as exc:
            pytest.skip(f"NCBI SRA search unavailable: {exc}")
        # Should return a list, not raise.
        assert isinstance(results, list)
