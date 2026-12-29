# Auditing ant names and comparative evidence

The [registry](registry.md) owns species identities. The optional taxonomy audit compares names against a local NCBI Taxonomy subtree and dated checklist evidence. The procedure never edits the registry, assigns a new species ID or records a synonym automatically. A matching name does not guarantee that the underlying specimens represent the same species concept.

## Prepare a reference directory

Start from a loaded registry with [candidate names](assembly.md#screen-names-before-adding-species) and structured observations. Obtain the index through an approved package source or local wheel cache. Only the export command requires Taxoniq. The optional dependency can be large. The exporter uses local taxonomy nodes and never reads sequence data.

```sh
b=output/private
uv run --locked --with taxoniq==1.0.4 --with ncbi-taxon-db==2026.10.22 python -m antdata ncbi-index "$b/nodes.tsv"
```

The export starts at [Formicidae, NCBI TaxID 36668](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=36668). It follows every child in the installed index, preserving provisional labels and ranks. The TSV contains tax_id, name, rank, parent_id, subfamily and index_version. The root has an empty parent. Parents must precede their children. A reader checks the family root, one index version, taxon identifiers and inherited subfamily. Only species-rank scientific names participate in exact comparisons. Database node counts include unnamed taxa and do not estimate species richness. Consult [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy) and the underlying taxonomic literature before adopting a name.

Prepare a UTF-8 TSV named `references.tsv` beside the nodes file with exactly the following tab-separated header.

```text
name	status	senior	subfamily	year	areas	reference	locator
```

| Field | Interpretation |
| --- | --- |
| name | Canonical binomial in the source. Do not silently reduce subspecies or qualifiers. |
| status | Use `listed` for a species-level checklist heading, `synonym` for an explicit subordinate synonym, `fossil` for the fossil section, `ambiguous` for a qualified spelling or homonym, `category` for a category index, and `page` for a directory or title lead. |
| senior | Required only for a synonym. Its senior must appear as a listed species in the same reference. |
| subfamily, year | Published subfamily and four-digit description year, blank if unavailable. |
| areas | JSON array of distinct linked geographic labels for listed species. Use `[]` otherwise. These labels can cover overlapping geographic units and give no effort, native status or sampling date. |
| reference, locator | HTTPS citation and a unique row or page locator within that source. Prefer fixed revisions and keep a source log with access terms. |

Use standard CSV quoting with a tab delimiter. After preparing the two files, build a fresh [analysis snapshot](systems.md).

```sh
uv run --locked python -m antdata --db "$b/live.sqlite" systems "$b/audit" --taxonomy "$b" --pairs "$b/pairs.json" --models "$b/models.json"
```

The last two plan arguments are optional. Keep the entire snapshot private. The database, CSV files and source URLs can include unpublished information. The `taxonomy_inputs` table records file hashes and row counts. The `ncbi_nodes`, `name_evidence` and `area_mentions` tables preserve the evidence for rechecking each conclusion.

## Read the results

`name_audit` covers candidate, registered and observed normalized spellings. `candidate_audit.csv` restricts this to candidate names and adds NCBI links, checklist URLs and reported senior names. Counts use exact spellings with case and spacing normalized upstream. Two sources may reuse the same taxonomic literature.

| Decision | Meaning |
| --- | --- |
| both | One listed checklist match and one NCBI species match |
| checklist, ncbi | One of those two forms of support |
| index_only | Only category or page leads found |
| synonym_review, fossil_review | Explicit synonym or fossil evidence requiring review |
| conflict | Conflicting statuses, ambiguous labels, different subfamilies or multiple records requiring disambiguation |
| unresolved | No evidence in the supplied files |

Conflict checks take priority. Missing names may reflect incomplete reference coverage or revised combinations. Verify authorship, year, type and voucher. Review the original reference before altering any checklist. This query also finds problems outside the candidate index.

```sql
SELECT a.name, a.decision, a.tax_id, e.status, e.senior, e.reference
FROM name_audit a LEFT JOIN name_evidence e USING(name)
WHERE a.species_id IS NOT NULL AND a.decision NOT IN ('both','ncbi','checklist')
ORDER BY a.name;
```

## Compare data coverage and test sensitivity

Every systems snapshot includes `domain_readiness` for all unordered pairs of biological domains. Columns count species with any comparable summary in both domains, species with numeric summaries on both sides, and the largest shared cohort for a single pair of numeric features. Ties use the smallest snapshot feature IDs. High overlap alone does not justify comparing units, protocols or dependent measurements.

`within_genera` covers planned numeric pairs. Within each genus, both variables must vary. The method ranks each variable with average ranks for ties, centers the ranks per genus, then computes their pooled Pearson correlation. Large genera can contribute more. The pooled Spearman comparison may include additional species. Differences can arise from cohort selection as well as within-genus variation.

For at least 12 informative species in four genera, 1,999 permutations shuffle the second variable within each genus with seed 42. The two-sided Monte Carlo probability adds one to the extreme count and denominator. Benjamini–Hochberg adjustment covers all eligible pairs in that run. This exploratory screen assumes exchangeability within each genus and does not model shared study provenance or phylogenetic distance. See [Benjamini and Hochberg (1995)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x).

For a matched sensitivity analysis, run a model twice under distinct names with `"block": "matched_genus"` and `"block": "subfamily"`. Both settings require the taxonomy files and keep only unconflicted checklist or NCBI matches with known subfamily. The second holds out entire subfamilies. The default `genus` setting keeps the original cohort rules. See [model evaluation](evaluation.md) for support requirements, audit tables and tree-based analysis.
