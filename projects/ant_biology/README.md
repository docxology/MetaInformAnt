# Ant biology

[Audit species names and cross-domain coverage](docs/taxonomy.md) using taxonomy snapshots, within-genus comparisons and subfamily validation. [Stage public releases](docs/registry.md#stage-public-releases-together) and [measure NCBI name coverage](docs/taxonomy.md#reference-catalogue-and-ncbi-coverage) across held-out genera.

[Review candidate names and compare reference assemblies](docs/assembly.md) with separate taxonomic and assembly records.

Build a private [species registry](docs/registry.md) from AntWiki, AntWeb, AntMaps and approved GlobalAnts exports. Join observations and reading records by species ID. Export SQLite views to Parquet or CSV for analysis. Bulk provider data are outside this repository.

Compare species across studies with the [systems orchestrator](docs/systems.md). It audits module coverage, keeps study accessions separate from measurements and reports how individual species affect comparisons. [Evaluate predictions across genera](docs/evaluation.md) and inspect each held-out species, model baseline and optional tree fit.

## Offline reading atlas

Explore Formicidae through published studies. Search by taxon or finding and filter by theme and topic. Each record links to its source. The first edition contains 24 sources, 18 named species and 17 topics. It is a selective bibliography with original summaries, with gaps in geography, taxa and historical coverage. It does not measure the prevalence of a behavior or provide a census.

Read the [documentation](docs/index.md) and [IMRAD paper](docs/manuscript/README.md) for the taxonomic coverage study. Use `uv run --locked python paper.py --check` to recompute the study and `uv run --locked python paper.py` to render it with Pandoc 3 and XeLaTeX.

## Build and test

From this directory with uv and Python 3.14, run the following commands. The first sync requires GitHub and the Python package index. The project pins [MetaInformAnt](https://github.com/docxology/MetaInformAnt/tree/9ecc082159c6c3004b42450879bbd1cd06a75899) and can run offline once installed.

```sh
uv sync --locked
uv run --locked main.py
uv run --locked pytest -q
```

Open `output/index.html` locally. The page needs no server. Only source links require internet access. To build a different collection, pass `--input data/evidence.tsv --output output/edition-1`. Use a dedicated destination. Rebuilding replaces the named outputs and publishes a digest manifest last.

## Reading across studies

- **How do ants find their way?** Compare [stride-based distance estimation](https://pubmed.ncbi.nlm.nih.gov/16809544/), [panoramic views](https://pubmed.ncbi.nlm.nih.gov/21604907/), [route memory and trail cues](https://pmc.ncbi.nlm.nih.gov/articles/PMC3130237/) and [tandem running](https://doi.org/10.1038/439153a). The four studies address different species and decisions.
- **What can a group build?** Compare the roles of workers in [floating rafts](https://pubmed.ncbi.nlm.nih.gov/21518911/) and [living bridges](https://pmc.ncbi.nlm.nih.gov/articles/PMC4679032/). In one case the collective structure withstands water. In the other it shortens travel while occupying workers.
- **What do global studies count?** A [site compilation](https://pubmed.ncbi.nlm.nih.gov/27984661/) reports occurrence and abundance records. A [global estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC9546634/) extrapolates numbers and biomass. A [mapping study](https://pubmed.ncbi.nlm.nih.gov/35921404/) models diversity, including undocumented richness. Keep those units separate.

## Methods and artifacts

[main.py](main.py) delegates to [atlas.py](atlas.py) and [report.py](report.py). The project calls MetaInformAnt directly and keeps data interpretation here.

| Output under `output/` | Interpretation |
| --- | --- |
| `records.jsonl` | Validated [evidence](data/evidence.tsv) with parent themes from a local ontology |
| `links.tsv` | One edge per record and topic. These edges describe indexing decisions, not interactions between ants. |
| `summary.json` | Counts by rank and tag, distinct species names, graph size and Shannon entropy of tag assignments in bits |
| `topics.png` | Number of records carrying each topic. Multiple tags per source are possible. |
| `index.html` | Self-contained reading interface with citations |
| `modules.json` | Public package imports, declared exports and analytical usage |
| `manifest.json` | MetaInformAnt version, input digest and SHA-256 digests of the six results |

The inventory follows the installed package's public names. **Core, ecology, information, networks, ontology and visualization** contribute to the analysis. The remaining packages are imported for inventory only. Import success does not verify every optional dependency or establish scientific suitability. The collection has no molecular measurements, population samples or clinical records.

## Contributing evidence

Follow the [curation contract](data/README.md). Check the underlying paper before interpreting a summary. The taxonomy uses names as published, without automated synonym reconciliation. The code is covered by the [Apache license](LICENSE). Linked publications retain their respective rights.
