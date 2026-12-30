"""
test_pipeline.py — End-to-end pipeline tests (Real-Implementation policy).

All tests exercise real code against synthetic data generated from
the scripts themselves.  Real implementationing, no patching.
"""

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml


PROJECT_ROOT = Path(__file__).parent.parent
SCRIPTS = PROJECT_ROOT / "scripts"


def run_script(script: Path, config: Path, *extra_args: str) -> subprocess.CompletedProcess:
    """Run a pipeline script as a subprocess and return the result."""
    cmd = [sys.executable, str(script), "--config", str(config), *extra_args]
    result = subprocess.run(cmd, capture_output=True, text=True, cwd=PROJECT_ROOT)
    return result


# ── Stage 99: Synthetic Data ───────────────────────────────────────────────────

class TestSyntheticDataGenerator:
    def test_creates_raw_csv_files(self, tmp_project: Path) -> None:
        """Stage 99 should produce at least two CSV files in data/raw/."""
        config_path = tmp_project / "config" / "default.yaml"
        result = run_script(
            SCRIPTS / "99_create_synthetic_data.py",
            config_path,
            "--n-samples", "50",
            "--n-features", "4",
            "--seed", "1",
        )
        assert result.returncode == 0, f"Script failed:\n{result.stderr}"
        raw_files = list((tmp_project / "data" / "raw").glob("*.csv"))
        assert len(raw_files) >= 2, "Expected at least 2 CSV files"

    def test_creates_metadata_yaml(self, tmp_project: Path) -> None:
        """Stage 99 should produce a valid metadata.yaml."""
        config_path = tmp_project / "config" / "default.yaml"
        run_script(SCRIPTS / "99_create_synthetic_data.py", config_path,
                   "--n-samples", "30", "--seed", "42")
        meta = tmp_project / "data" / "raw" / "metadata.yaml"
        assert meta.exists(), "metadata.yaml not created"
        with meta.open() as fh:
            content = yaml.safe_load(fh)
        assert "generated_at" in content
        assert "datasets" in content
        assert len(content["datasets"]) >= 2

    def test_idempotent_without_force(self, tmp_project: Path) -> None:
        """Running Stage 99 twice without --force should not fail."""
        config_path = tmp_project / "config" / "default.yaml"
        for _ in range(2):
            result = run_script(SCRIPTS / "99_create_synthetic_data.py", config_path,
                                "--n-samples", "20", "--seed", "7")
        assert result.returncode == 0


# ── Stage 01: Data Processing ──────────────────────────────────────────────────

class TestDataProcessing:
    def _generate_data(self, tmp_project: Path, sample_raw_csv: Path) -> None:
        """Ensure raw data exists (fixture already creates it)."""

    def test_produces_processed_csv(
        self, tmp_project: Path, sample_raw_csv: Path
    ) -> None:
        """Stage 1 should write processed_data.csv to data/processed/."""
        config_path = tmp_project / "config" / "default.yaml"
        result = run_script(SCRIPTS / "01_process_data.py", config_path, "--force")
        assert result.returncode == 0, f"Script failed:\n{result.stderr}"
        output = tmp_project / "data" / "processed" / "processed_data.csv"
        assert output.exists(), "processed_data.csv not created"
        assert output.stat().st_size > 0, "processed_data.csv is empty"

    def test_writes_log_file(self, tmp_project: Path, sample_raw_csv: Path) -> None:
        """Stage 1 should write a structured log to logs/."""
        config_path = tmp_project / "config" / "default.yaml"
        run_script(SCRIPTS / "01_process_data.py", config_path, "--force")
        log = tmp_project / "logs" / "01_process_data.log"
        assert log.exists()
        assert log.stat().st_size > 0

    def test_idempotent_skip(self, tmp_project: Path, sample_raw_csv: Path) -> None:
        """Stage 1 without --force should skip and exit 0 if output exists."""
        config_path = tmp_project / "config" / "default.yaml"
        first = run_script(SCRIPTS / "01_process_data.py", config_path, "--force")
        assert first.returncode == 0, first.stderr
        output = tmp_project / "data" / "processed" / "processed_data.csv"
        before = output.read_bytes()
        modified = output.stat().st_mtime_ns
        second = run_script(SCRIPTS / "01_process_data.py", config_path)
        assert second.returncode == 0, second.stderr
        assert "already exists, skipping" in second.stdout.lower()
        assert output.read_bytes() == before
        assert output.stat().st_mtime_ns == modified

    def test_no_raw_files_exits_cleanly(self, tmp_project: Path) -> None:
        """Stage 1 with an empty raw dir should exit 0 (warns, doesn't crash)."""
        config_path = tmp_project / "config" / "default.yaml"
        # Do not create any raw files
        result = run_script(SCRIPTS / "01_process_data.py", config_path, "--force")
        assert result.returncode == 0


# ── Stage 02: Analysis ─────────────────────────────────────────────────────────

class TestAnalysis:
    def _prepare(self, tmp_project: Path, sample_raw_csv: Path) -> None:
        config_path = tmp_project / "config" / "default.yaml"
        run_script(SCRIPTS / "01_process_data.py", config_path, "--force")

    def test_produces_summary_statistics(
        self, tmp_project: Path, sample_raw_csv: Path
    ) -> None:
        """Stage 2 should produce summary_statistics.csv."""
        self._prepare(tmp_project, sample_raw_csv)
        config_path = tmp_project / "config" / "default.yaml"
        result = run_script(SCRIPTS / "02_analyze_results.py", config_path, "--force")
        assert result.returncode == 0, f"Script failed:\n{result.stderr}"
        summary = tmp_project / "results" / "tables" / "summary_statistics.csv"
        assert summary.exists()
        assert summary.stat().st_size > 0

    def test_correlation_includes_the_documented_summary(
        self, tmp_project: Path, sample_raw_csv: Path
    ) -> None:
        self._prepare(tmp_project, sample_raw_csv)
        config_path = tmp_project / "config" / "default.yaml"
        config = yaml.safe_load(config_path.read_text())
        config["analysis"]["method"] = "correlation"
        config_path.write_text(yaml.safe_dump(config))
        result = run_script(SCRIPTS / "02_analyze_results.py", config_path)
        assert result.returncode == 0, result.stderr
        tables = tmp_project / "results" / "tables"
        for name in ("correlation_matrix.csv", "summary_statistics.csv"):
            assert (tables / name).stat().st_size > 0

    def test_pca_on_synthetic_data_with_missing_values(self, tmp_project: Path) -> None:
        config_path = tmp_project / "config" / "default.yaml"
        config = yaml.safe_load(config_path.read_text())
        config["processing"].update(min_sample_count=5, missing_fraction_max=0.2)
        config["analysis"]["method"] = "pca"
        config_path.write_text(yaml.safe_dump(config))
        for script in ("99_create_synthetic_data.py", "01_process_data.py", "02_analyze_results.py"):
            run = run_script(SCRIPTS / script, config_path)
            assert run.returncode == 0, run.stderr

        data = pd.read_csv(tmp_project / "data/processed/processed_data.csv")
        numeric = data.select_dtypes(include="number")
        assert numeric.isna().any().all()
        tables = tmp_project / "results/tables"
        summary = json.loads((tables / "pca_summary.json").read_text())
        assert "error" not in summary
        assert summary == json.loads((tables / "analysis_metadata.json").read_text())["pca"]
        ratios = summary["explained_variance_ratio"]
        assert summary["n_components"] == len(ratios) == 3
        assert all(0 <= ratio <= 1 for ratio in ratios)
        assert 0 < summary["total_variance_explained"] <= 1
        assert sum(ratios) == pytest.approx(summary["total_variance_explained"])

    def test_pca_uses_column_means_only_for_the_pca_matrix(self) -> None:
        from template_bioinformatics_project.analysis import compute_pca_summary

        data = pd.DataFrame({"x": [1, 3, None, None], "y": [None, None, 2, 6], "empty": [float("nan")] * 4})
        original = data.copy()
        result = compute_pca_summary(data, 3)
        # Centered columns are orthogonal with squared lengths 2 and 8.
        assert result["n_components"] == 2
        assert result["explained_variance_ratio"] == pytest.approx([0.8, 0.2])
        pd.testing.assert_frame_equal(data, original)

    @pytest.mark.parametrize(
        ("csv", "reason", "n_numeric"),
        [
            ("id,label\na,left\nb,right\n", "Insufficient numeric columns", 0),
            ("x,y\n", "Insufficient numeric columns", 0),
            ("x,y\n1,\n2,\n", "Insufficient numeric columns", 2),
            ("x,y\n1,2\n", "Insufficient rows", 2),
            ("x,y\n1,2\n1,2\n", "No variance", 2),
        ],
    )
    def test_pca_reports_unusable_input(
        self, tmp_project: Path, csv: str, reason: str, n_numeric: int
    ) -> None:
        config_path = tmp_project / "config" / "default.yaml"
        config = yaml.safe_load(config_path.read_text())
        config["analysis"]["method"] = "pca"
        config_path.write_text(yaml.safe_dump(config))
        (tmp_project / "data/processed/processed_data.csv").write_text(csv)
        run = run_script(SCRIPTS / "02_analyze_results.py", config_path)
        assert run.returncode == 0, run.stderr
        tables = tmp_project / "results/tables"
        result = json.loads((tables / "pca_summary.json").read_text())
        metadata = json.loads((tables / "analysis_metadata.json").read_text())
        assert metadata["pca"] == result
        assert metadata["n_numeric_cols"] == n_numeric
        assert set(result) == {"error"}
        assert reason in result["error"]
        assert f"PCA unavailable ({result['error']})" in run.stdout
        summary = pd.read_csv(tables / "summary_statistics.csv", index_col=0)
        assert list(summary) == ["count", "mean", "std", "min", "25%", "50%", "75%", "max", "cv"]
        assert len(summary) == n_numeric
        assert "variance explained" not in run.stdout

    def test_produces_metadata_json(
        self, tmp_project: Path, sample_raw_csv: Path
    ) -> None:
        """Stage 2 should write analysis_metadata.json."""
        self._prepare(tmp_project, sample_raw_csv)
        config_path = tmp_project / "config" / "default.yaml"
        run_script(SCRIPTS / "02_analyze_results.py", config_path, "--force")
        meta = tmp_project / "results" / "tables" / "analysis_metadata.json"
        assert meta.exists()

    def test_no_input_exits_nonzero(self, tmp_project: Path) -> None:
        """Stage 2 without processed data should exit non-zero."""
        config_path = tmp_project / "config" / "default.yaml"
        result = run_script(SCRIPTS / "02_analyze_results.py", config_path, "--force")
        assert result.returncode != 0


# ── Stage 03: Visualisation ────────────────────────────────────────────────────

class TestVisualisation:
    def _prepare(self, tmp_project: Path, sample_raw_csv: Path) -> None:
        config_path = tmp_project / "config" / "default.yaml"
        run_script(SCRIPTS / "01_process_data.py", config_path, "--force")
        run_script(SCRIPTS / "02_analyze_results.py", config_path, "--force")

    def test_produces_distribution_grid(
        self, tmp_project: Path, sample_raw_csv: Path
    ) -> None:
        """Stage 3 should produce distribution_grid.png."""
        self._prepare(tmp_project, sample_raw_csv)
        config_path = tmp_project / "config" / "default.yaml"
        result = run_script(SCRIPTS / "03_visualize.py", config_path, "--force")
        assert result.returncode == 0, f"Script failed:\n{result.stderr}"
        fig = tmp_project / "results" / "figures" / "distribution_grid.png"
        assert fig.exists()
        assert fig.stat().st_size > 0

    def test_produces_correlation_heatmap(
        self, tmp_project: Path, sample_raw_csv: Path
    ) -> None:
        """Stage 3 should produce correlation_heatmap.png when correlation data exists."""
        self._prepare(tmp_project, sample_raw_csv)
        config_path = tmp_project / "config" / "default.yaml"
        run_script(SCRIPTS / "03_visualize.py", config_path, "--force")
        heatmap = tmp_project / "results" / "figures" / "correlation_heatmap.png"
        assert heatmap.exists()
        assert heatmap.stat().st_size > 0


# ── Full end-to-end ────────────────────────────────────────────────────────────

class TestEndToEnd:
    def test_full_pipeline_from_synthetic_data(self, tmp_project: Path) -> None:
        """
        Generate synthetic data and run all three stages.
        Verifies final expected outputs are present and non-empty.
        """
        config_path = tmp_project / "config" / "default.yaml"

        # Stage 99 — generate data
        r = run_script(SCRIPTS / "99_create_synthetic_data.py", config_path,
                       "--n-samples", "60", "--seed", "99")
        assert r.returncode == 0, f"Stage 99 failed:\n{r.stderr}"

        # Stage 01
        r = run_script(SCRIPTS / "01_process_data.py", config_path, "--force")
        assert r.returncode == 0, f"Stage 01 failed:\n{r.stderr}"

        # Stage 02
        r = run_script(SCRIPTS / "02_analyze_results.py", config_path, "--force")
        assert r.returncode == 0, f"Stage 02 failed:\n{r.stderr}"

        # Stage 03
        r = run_script(SCRIPTS / "03_visualize.py", config_path, "--force")
        assert r.returncode == 0, f"Stage 03 failed:\n{r.stderr}"

        # Verify key outputs
        expected = [
            tmp_project / "data" / "processed" / "processed_data.csv",
            tmp_project / "results" / "tables" / "summary_statistics.csv",
            tmp_project / "results" / "figures" / "distribution_grid.png",
        ]
        for path in expected:
            assert path.exists(), f"Missing expected output: {path}"
            assert path.stat().st_size > 0, f"Empty output: {path}"
