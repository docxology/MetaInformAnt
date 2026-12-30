# TEMPLATES

## Overview
Runnable examples for Templates workflows. Keep these examples small, deterministic, and aligned with the current public APIs.

## Contents
- [base_template.py.j2](base_template.py.j2)
- [dna_template.py.j2](dna_template.py.j2)
- [ml_template.py.j2](ml_template.py.j2) trains a seeded scikit-learn random
  forest on two-dimensional synthetic points. It writes held-out labels,
  predicted labels, the largest class probability for each prediction and
  accuracy to `output/examples/ml/<name>_results.json`.

## Usage
Run these commands from the repository root to generate and run the point example.

```bash
uv run python scripts/test_examples/generate_example.py ml points
uv run python examples/ml/example_points.py
```
