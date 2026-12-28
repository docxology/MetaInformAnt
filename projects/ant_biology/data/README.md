# Evidence table

Edit [evidence.tsv](evidence.tsv) as UTF-8 TSV. Preserve the seven-column header and use one row per claim. Avoid embedded tabs and newlines.

| Field | Rule |
| --- | --- |
| `id` | Stable lowercase identifier using letters, digits and hyphens. Start with a letter. |
| `taxon` | Published name. Species entries use a binomial. |
| `rank` | `family`, `genus` or `species`. Keep broader evidence at its reported rank. |
| `evidence` | Describe the source type, such as Study, Model, Dataset or Synthesis. |
| `topics` | Distinct terms from `GROUPS` in [atlas.py](../atlas.py), separated by a vertical bar. |
| `finding` | Original short summary with relevant scope, uncertainty and geographic limits. |
| `source` | Stable HTTPS article, DOI or collection record. Reuse the same URL for multiple claims from one paper. |

Read the cited source, check the taxon, and avoid claims beyond the study. Include conflicting findings separately. The build validates structure and URLs syntactically. Citation fidelity, taxonomy, bibliographic duplicates and selection bias require human review. A count of distinct URLs can overstate independent evidence when datasets or articles overlap.
