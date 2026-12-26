# API index — METAINFORMANT

Package: `metainformant` (version from `pyproject.toml`). Public modules live under `src/metainformant/`:

| Module | Location |
| --- | --- |
| `core` | `src/metainformant/core/` |
| `dna` | `src/metainformant/dna/` |
| `ecology` | `src/metainformant/ecology/` |
| `epigenome` | `src/metainformant/epigenome/` |
| `eqtl` | `src/metainformant/eqtl/` |
| `gwas` | `src/metainformant/gwas/` |
| `information` | `src/metainformant/information/` |
| `life_events` | `src/metainformant/life_events/` |
| `longread` | `src/metainformant/longread/` |
| `math` | `src/metainformant/math/` |
| `mcp` | `src/metainformant/mcp/` |
| `menu` | `src/metainformant/menu/` |
| `metabolomics` | `src/metainformant/metabolomics/` |
| `metagenomics` | `src/metainformant/metagenomics/` |
| `ml` | `src/metainformant/ml/` |
| `multiomics` | `src/metainformant/multiomics/` |
| `networks` | `src/metainformant/networks/` |
| `ontology` | `src/metainformant/ontology/` |
| `pharmacogenomics` | `src/metainformant/pharmacogenomics/` |
| `phenotype` | `src/metainformant/phenotype/` |
| `popgen` | `src/metainformant/popgen/` |
| `protein` | `src/metainformant/protein/` |
| `quality` | `src/metainformant/quality/` |
| `rna` | `src/metainformant/rna/` |
| `simulation` | `src/metainformant/simulation/` |
| `singlecell` | `src/metainformant/singlecell/` |
| `spatial` | `src/metainformant/spatial/` |
| `structural_variants` | `src/metainformant/structural_variants/` |
| `visualization` | `src/metainformant/visualization/` |

Core entry points:

- `metainformant.__main__` — CLI dispatcher.
- `metainformant.mcp` — MCP server integration.
- `metainformant.core` — shared configuration, I/O, and runtime helpers.
- `metainformant.math` — numerical/evolutionary/population-genetics primitives with dedicated tests under `tests/math/`.

Each domain package exposes its public functions/classes through `__init__.py` and module files; see the package README/AGENTS and `tests/<domain>/` for executable contracts.
