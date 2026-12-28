# Specification for the MetaInformAnt manuscript

## Scope

The [software-methods paper](README.md) and [offline reader](reader/README.md) verify selected local table interfaces using deterministic synthetic fixtures. The [historical status record](MANUSCRIPT_STATUS.md) documents the earlier project context.

## Source layout

| Document | Ordered sections | Bibliography | Exporter |
| --- | --- | --- | --- |
| Methods paper | [config.yaml](config.yaml) | [references.bib](references.bib) | [export_methods.py](export_methods.py) |
| Offline reader | [reader/config.yaml](reader/config.yaml) | [reader/references.bib](reader/references.bib) | [reader/export.py](reader/export.py) |

The methods paper uses seven sections, from the [abstract](00_abstract.md) through [availability and reproducibility](06_availability.md). The offline reader uses two sections and a [tracked TSV fixture](reader/synthetic_counts.tsv).

## Evidence and validation

The methods exporter generates fifteen TSVs per run. It checks the three valid tables against their expected records and totals, and checks the twelve negative controls against the expected validation verdicts. The JSON receipt stores those verdicts, the totals for valid cases, and each TSV’s size and SHA-256 digest. The offline reader checks and round-trips its fixture and writes a numeric summary. Both exporters generate a figure from their results.

The reproduction guides specify the dependencies, three core I/O tests, and pinned Template commands for PDF, HTML, and validation. Follow the [directory guidance](AGENTS.md) when updating sources or claims.

The two section lists in each configuration must match the numbered Markdown files exactly. The [local renderer](render_preview.py) creates a PDF and HTML preview from an export. Its digest manifest is checked by the [source validator](../../scripts/check_manuscript.py). Publication validation still uses the pinned Template stages.
