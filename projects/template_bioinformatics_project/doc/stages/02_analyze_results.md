# Stage 2 — Results Analysis

## Purpose

Reads the processed dataset from Stage 1 and computes statistical summaries, optional correlation analysis, and optional PCA. Outputs tables to `results/tables/`.

## Script

`scripts/02_analyze_results.py`

## Inputs

| Source | Path | Description |
| :--- | :--- | :--- |
| Processed data | `data/processed/processed_data.csv` | Output of Stage 1 |
| Config | `config/default.yaml` | Analysis method, number of components, significance threshold |

## Outputs

| Path | Description |
| :--- | :--- |
| `results/tables/summary_statistics.csv` | Descriptive stats (mean, std, min, max, CV) per feature |
| `results/tables/correlation_matrix.csv` | Pairwise Pearson correlations (`method=summary` or `correlation`) |
| `results/tables/pca_summary.json` | Explained variance ratio per component (`method=pca`) |
| `results/tables/analysis_metadata.json` | Run provenance (method, row/column counts) |
| `logs/02_analyze_results.log` | Structured execution log |

## Config Keys

| Key | Default | Effect |
| :--- | :--- | :--- |
| `analysis.method` | `"summary"` | All methods write statistics. `summary` and `correlation` add correlations, `pca` adds PCA. |
| `analysis.n_components` | `10` | PCA components to retain (PCA mode only) |
| `analysis.significance_threshold` | `0.05` | Alpha (reserved for domain fork extension) |
| `analysis.correction` | `"bonferroni"` | Multiple-testing method (reserved for domain fork extension) |

## Usage

```bash
# Standard run (idempotent)
uv run scripts/02_analyze_results.py --config config/default.yaml

# Force rerun
uv run scripts/02_analyze_results.py --config config/default.yaml --force

# PCA mode
# Set analysis.method: "pca" in your config, then:
uv run scripts/02_analyze_results.py --config config/pca_experiment.yaml
```

## Analysis Methods

### `summary` (default)
Runs both descriptive statistics **and** Pearson correlation matrix.

### `correlation`
Writes the same summary statistics and Pearson matrix as `summary`. The selected method is recorded in `analysis_metadata.json`.

### `pca`
Writes summary statistics and runs SVD-based PCA without scikit-learn.
For PCA only, the template skips entirely missing numeric columns and
fills each remaining gap with that column's observed mean before centering.
The processed CSV stays unchanged. Summary statistics use the observed values.
Mean imputation can reduce the measured variance.

`results/tables/pca_summary.json` reports the retained component count
(`n_components`), the variance fraction for each component
(`explained_variance_ratio`) and their sum (`total_variance_explained`).
If PCA is unavailable, the file contains an `error` and the log gives the
reason. Both outcomes also appear under `pca` in `analysis_metadata.json`.
For text-only or header-only input, `summary_statistics.csv` contains just the
header. The metadata records zero numeric columns and both JSON files report
that PCA needs more numeric columns.

## Idempotency

Checks for `results/tables/summary_statistics.csv`. Skips if present unless `--force` is passed. Use `--force` after changing methods.

## Extension Hooks

Replace or extend the analysis with MetaInformAnt modules:

```python
from metainformant.dna.population import nucleotide_diversity, tajimas_d
from metainformant.ml.models.classification import create_biological_classifier, evaluate_classifier
```

## Troubleshooting

| Symptom | Cause | Fix |
| :--- | :--- | :--- |
| Exits non-zero | Stage 1 not run | Run `01_process_data.py` first |
| `Insufficient numeric columns for PCA` | Fewer than two numeric columns have observations | Check the processed columns and their missing values |
| `Insufficient rows for PCA` or `No variance for PCA` | Fewer than two rows or no variation within any column | Check row counts and the spread of observed values |
| All correlations NaN | Data not normalised | Enable `processing.normalize: true` in config |
