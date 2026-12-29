# Ant biology documentation

[Audit species names and cross-domain coverage](taxonomy.md) using taxonomy snapshots, within-genus comparisons and subfamily validation.

[Review candidate names and compare reference assemblies](assembly.md) with separate taxonomic and assembly records.

The [reading atlas](../README.md) connects short findings to their source studies. The [manuscript](manuscript/README.md) asks how much subject coverage depends on the taxonomic scope of a record. Use the same checkout for both builds.

## Reproduce the edition

Run in the directory containing [pyproject.toml](../pyproject.toml) and [uv.lock](../uv.lock). The lock selects a specific public MetaInformAnt commit. The initial install needs network access. Python 3.14 was used to check the edition.

```sh
uv sync --locked
uv run --locked python main.py
uv run --locked python paper.py --check
uv run --locked pytest -q
```

Open `output/index.html` to read the atlas offline. Search by name or finding and use the theme and topic menus together. They filter whole records. A record can match the theme through one tag and the topic through another. Reset clears all filters. Source links open external publications.

## Documentation map

- [Comparative studies](systems.md) covers all public packages, study inputs, within-domain summaries and cross-domain comparisons.

- [Prediction and phylogeny](evaluation.md) explains model plans, blocked validation, prediction errors and phylogenetic sensitivity.

- The [species registry](registry.md) links private provider releases to the reading atlas. Its imports are separate from the manuscript inputs.

- [Evidence rules](../data/README.md) define the seven input fields, source expectations and taxonomic ranks.
- [Source register](sources.md) maps each record to its citation and flags the correction.
- [Implementation and audit guide](methods.md) describes the module boundary, counts, graph and output contracts.
- [Manuscript guide](manuscript/README.md) covers the six chapters, automatic numbering, local editions and Template export.
- [Atlas tests](../tests/test_atlas.py) and [paper tests](../tests/test_paper.py) document failure cases and expected results.

## Scope

The collection covers 24 sources selected for teaching. A gap in this collection says nothing about whether a subject has been studied elsewhere. The reading atlas preserves reported names and does not resolve synonyms or assess whether two papers reused the same field data. Read the original papers for their geographic, experimental and statistical limits.
