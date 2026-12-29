# Comparative ant biology

[Audit species names and cross-domain coverage](taxonomy.md) using taxonomy snapshots, within-genus comparisons and subfamily validation.

[Review candidate names and compare reference assemblies](assembly.md) with separate taxonomic and assembly records.

The systems command joins structured observations to the [species registry](registry.md). It creates a private snapshot for evaluating coverage and comparing explicitly selected species summaries. The [reading atlas](../README.md) remains a separate bibliography. Neither the bibliography nor the manuscript consumes these private records.

## Load a study

From the project root, run `uv sync --locked`. Place inputs under `output/private/` with access limited to authorized collaborators. Use an existing registry or create one with an approved checklist. Choose either `checklist` for a locally curated list or `antwiki` for a provider checklist. Use one complete backbone per database. A minimal checklist has columns `taxon` and `reference`. A working list of names in historical publications needs nomenclatural review before combining synonyms, subspecies or revised species concepts.

Copy the [observation header](../data/observations_header.tsv) and append one row per value. A release can mix data types. Use one series per study or independent partition. Specify the actual use restrictions and citation. All paths here are examples.

```sh
uv run --locked python -m antdata load checklist output/private/names.tsv --version names-1 --rights "$CHECKLIST_TERMS"
uv run --locked python -m antdata load observations output/private/study.tsv --series survey --version 1 --rights "$STUDY_TERMS" --citation "$STUDY_CITATION"
uv run --locked python -m antdata summary
uv run --locked python -m antdata review --limit 10
uv run --locked python -m antdata systems output/private/inventory
```

For repeatable acquisition, use the [batch plan](registry.md#refresh-together) to pin versions, row counts, citations, terms and file hashes. A registry at schema version 2 gains the observations view automatically. Back up the live database before upgrading. To replay a supplied private package, use the included plan and keep its input directory beside it.

### Observation contract

| Column | Required interpretation |
| --- | --- |
| `id` | Unique row identifier in this release. Preserve the original study key in `entity` or an additional column. |
| `taxon` | Verbatim name. Unresolved and higher-rank records stay available for review. |
| `domain` | One biological module from the table below. |
| `trait` | Stable lower-case identifier with underscores or digits, starting with a letter. |
| `value`, `unit` | A finite decimal and explicit unit for a numeric feature. Use unit `1` for categories and accessions. Keep zeros. Omit missing values and document missingness in the study notes. |
| `kind` | `numeric`, `category` or `accession`. A link to an archive or paper is evidence of availability only. |
| `grain` | `species`, `population`, `colony`, `individual`, `sample`, `site`, `study` or `assembly`. Use `species` only for a defensible species summary. |
| `entity` | Original specimen, colony, sample, study or assembly ID. Retain additional linking keys as extra columns. |
| `context` | Shared measurement definition, including stage, caste, tissue, assay, normalization, statistic and time window where relevant. |
| `reference` | HTTPS link to the publication or provider record. Use a stable study reference across comparable values. |

Extra columns persist in `records.payload`. Preserve uncertainty, limits of detection, censoring, coordinate precision, vouchers, sampling effort, reference versions and provenance. Do not turn a censored duration into an exact one. Keep environmental and host measurements distinct. Sample IDs from unrelated studies do not establish paired measurements.

### Domain and method map

The [contract](../antdata/domains.py) enumerates all public MetaInformAnt packages. A mismatch with the installed package stops the build. The observation adapter accepts standardized summaries and catalog links. Native raw formats require separate acquisition and study-specific validation.

| Domain | Evidence to curate |
| --- | --- |
| `dna` | Versioned assembly, voucher, reference span and composition. Record the distinction between assembly span and estimated genome size. |
| `ecology` | Habitat, diet, effort and abundance with a defined spatial unit. |
| `epigenome` | Study, tissue, caste, assay and measured mark. |
| `eqtl` | Published expression association summary, population and genome build. |
| `gwas` | Published population study, trait definitions and cohort size. |
| `life_events` | Dated events, intervals, individual or colony identity and censoring. |
| `longread` | Study and run IDs, platform and read length summaries. |
| `metabolomics` | Analyte, matrix, normalization and units. Separate the nest environment from ant tissue. |
| `metagenomics` | Survey type, host voucher, compartment and community summary. Distinguish amplicon surveys from shotgun data. |
| `networks` | Interaction definition, participants, observation window and sampling effort. |
| `ontology` | Taxonomic concepts, stable vocabulary identifiers and authority. |
| `phenotype` | Trait, statistic, protocol, stage, caste and units. |
| `popgen` | Population, sampling extent, date and published diversity summary. |
| `protein` | Catalog entry, annotation version or measured abundance with tissue and assay. |
| `rna` | Study, tissue, caste and expression statistic. Separate annotation counts from expression. |
| `singlecell` | Atlas, biological donor, tissue, cell class and annotation version. |
| `spatial` | Coordinates or region, uncertainty, date and polygon source. |
| `structural_variants` | Study, population, coordinate build and reported variant summaries. |

The remaining packages provide infrastructure or analysis. The systems run uses `core` for output, `ecology` for represented species, `networks` for the species–domain graph, `multiomics` for numeric block summaries, `quality` for interquartile flags, `information` for category entropy, `math` for correlations of ranks and `phenotype` for grouped summaries when applicable. The recorded `applied` flag covers this run only. The reading atlas uses `ontology` and `visualization` separately. `menu` and `mcp` are interfaces. Optional [model plans](evaluation.md) use `ml` for ridge regression and `ecology` for phylogenetic signal. The study does not simulate populations with `simulation`. Clinical `pharmacogenomics` has no defined ant equivalent in this project.

## Compare selected features

First inspect `inventory/features.csv`. Select each feature by series, domain and trait. If necessary add `unit`, `kind`, `context` or `reference` to disambiguate. An unknown, ambiguous, repeated or self-paired selection fails the build. In a local JSON file, list each comparison once, for example with two compatible features in the same survey.

```json
[
  [
    {"series":"survey","domain":"phenotype","trait":"worker_width","unit":"mm"},
    {"series":"survey","domain":"ecology","trait":"nest_type"}
  ]
]
```

```sh
uv run --locked python -m antdata systems output/private/study-1 --pairs output/private/pairs.json
uv run --locked python -m antdata benchmark-systems --species 15000
```

Open `index.html` locally. Expand a pair to inspect its species and source links. The synthetic benchmark times four numeric values per generated species and one comparison. Input generation and checklist loading are outside the timed interval.

### What the results mean

1. Each feature is defined by series, domain, trait, unit, context, kind and citation. Active releases supply values. Only species-level numeric and categorical summaries enter comparisons. Repeated rows within a species and feature are marked ambiguous and excluded. Summarize replicates using a documented design upstream.
2. Numeric summaries include range, mean and median. With four or more values, the standard 1.5 IQR rule flags possible outliers for review. All values remain present. Category frequencies and Shannon entropy describe this sample.
3. Comparisons use the intersection of species UUIDs without imputation. Fewer than five shared species produce an insufficient-overlap flag. This is a display rule, not a statistical power calculation.
4. Numeric pairs use Spearman correlation with average ranks for ties. Constant inputs have no coefficient. For 5–100 species the report recomputes ranks after each single omission and stores all defined results. The omission range measures sensitivity, not confidence. A categorical and a numeric feature yield group sizes, medians and ranges. Small groups are visible. Two categorical features require a different analysis.
5. The same sample can occur under different accessions. Taxonomic relatedness, ascertainment, batch effects, unbalanced sampling and duplicated study material can produce apparent associations. Check these before hypothesis testing. Use [genus-held-out evaluation](evaluation.md) to compare predictions against a training mean. An independent study cohort is still needed for external validation. These comparisons cannot establish causality.

### Snapshot tables

When supplied, `--models` adds the [prediction audit](evaluation.md#inspect-a-run) to this same snapshot. The plan may be used independently of `--pairs`.

`systems.sqlite` contains a complete SQLite backup, including inactive releases, and these derived tables or views. The project opens it in query-only mode. Refresh the live registry and create a fresh directory for each run. The export is private and unredacted. Treat CSV fields as untrusted text in spreadsheet software.

- `species_profile` links original registry counts to structured evidence counts. `observations` preserves grain, entity, source, trait and value. Legacy records remain in their original views and are never silently converted to species means.
- `module_inventory` counts rows by kind including unresolved rows, with distinct matched species and method usage separately. `domain_coverage` and `domain_overlap` count matched evidence. Overlap can be accession-only or involve different sampling units.
- `features`, `categories` and `values_by_species` provide denominators, original values and a path through `release_id` and `row_no` to `facts`. Feature numbers are local to this snapshot.
- `comparisons`, `paired_values`, `omissions` and `strata` describe the actual pairs and sensitivity. The HTML view shows at most 100 paired species per comparison. The CSVs include every pair. `plan.json` saves the comparison choices, and `manifest.json` records output hashes and package version.

```sql
SELECT a.trait AS left_trait, b.trait AS right_trait, c.shared_species,
       c.status, c.spearman, c.omit_min, c.omit_max
FROM comparisons c JOIN features a ON a.feature_id=c.left_id
JOIN features b ON b.feature_id=c.right_id
WHERE c.scope='across';
```

### Test dependence on individual data sources

Use `domain_support.csv` to interpret overlap before fitting a model. It covers
all domain pairs and uses the same unambiguous species summaries as
`domain_readiness.csv`. A species contributes once per domain, regardless of
the number of traits. The HTML report shows pairs with positive overlap.

- `distinct_series_species` counts species for which one can choose different series for the two domains. Series can share specimens and citations.
- `min_after_series_drop` is the fewest shared species left after removing one entire series, across all single removals. A species disappears if either side loses its only series. `limiting_series` is blank when no removal reduces support.
- `min_after_genus_drop` excludes the largest contributing genus. Ties in either analysis use alphabetical order.
- `expected_within_genera` sums the product of the two domain counts divided by the number of accepted working names in each genus. This describes independent sampling conditional on genus and the chosen checklist. Changing that denominator changes the expectation.

These counts describe availability. They cannot establish biological association
or replace a feature-specific validation split. A missing domain contributes
zero overlap. An unmeasured trait remains missing.
