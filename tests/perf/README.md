# PERF

## Overview
Performance benchmarks and fast pytest wrappers: campaign-scale batch memory
hygiene, ortholog bridge-table parsing/classification, and tau tissue-specificity.

## 📦 Contents
- `[bench_batches_memory.py](bench_batches_memory.py)`
- `[bench_ortholog_classification.py](bench_ortholog_classification.py)`
- `[bench_tau_expression.py](bench_tau_expression.py)`
- `[test_perf_benchmarks.py](test_perf_benchmarks.py)`

## 📊 Structure

```mermaid
graph TD
    perf[perf]
    style perf fill:#f9f,stroke:#333,stroke-width:2px
```

## Usage
Import module:
```python
from metainformant.perf import ...
```

## Process startup and memory

Run from the repository root with the project environment already installed. The wrapper uses `uv run --no-sync` and adds the pinned profiling tools in temporary uv environments for memory and benchmark runs.

```bash
bash scripts/package/uv_profile.sh cpu
uv run --no-sync python -c 'import pstats; pstats.Stats("output/profiles/cpu_profile.stats").strip_dirs().sort_stats("cumulative").print_stats(15)'
bash scripts/package/uv_profile.sh memory tests/perf/bench_batches_memory.py
bash scripts/package/uv_profile.sh benchmark
```

CPU mode defaults to the version command and accepts a script path or `-m module` plus arguments. Memory mode writes sampled process RSS to `output/profiles/memory.dat`. Sampling can miss short peaks. Benchmark mode runs [three process probes](bench_runtime.py) with one warm-up and seven measured launches each. Compare the medians in `output/benchmarks/results.json` on the same host and interpreter. The timings include Python startup and exclude uv setup.
