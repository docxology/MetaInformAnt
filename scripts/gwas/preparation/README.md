# PREPARATION

## Overview
Command-line helpers for GWAS Preparation workflows. Scripts should remain thin wrappers around `src/metainformant/` implementations and be run from the repository root with `uv`.

## Contents
- [download_genome_scale_data.sh](download_genome_scale_data.sh)
- [download_honeybee_variants.py](download_honeybee_variants.py)
- [generate_phenotypes.py](generate_phenotypes.py)
- [generate_synthetic_variants.py](generate_synthetic_variants.py)
- [query_bioproject_metadata.py](query_bioproject_metadata.py)

## Usage
Run commands from the repository root with `uv`:
```bash
uv run python scripts/gwas/preparation/download_honeybee_variants.py --help
```

`download_genome_scale_data.sh` downloads FASTQs to `data/raw/sra` under the
repository root by default. Set `METAINFORMANT_SRA_DIR` to write them elsewhere,
or `METAINFORMANT_WORK_DIR` to relocate the work tree:
```bash
METAINFORMANT_SRA_DIR=/path/to/sra bash scripts/gwas/preparation/download_genome_scale_data.sh
```
