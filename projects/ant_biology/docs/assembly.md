# Linking names and reference assemblies

[Audit species names and cross-domain coverage](taxonomy.md) using taxonomy snapshots, within-genus comparisons and subfamily validation.

The [registry](registry.md) maintains a curated checklist, candidate names and assembly observations separately. Assign species identities only from the checklist. The procedures here use local files with documented rights. Keep inputs and outputs private.

## Screen names before adding species

Prepare a UTF-8 TSV with columns `taxon` and `reference`. Include an exact binomial with a capitalized genus and a per-row HTTPS source. Record the source version, authors and any reuse restrictions with the release. A name from a genus list might represent a synonym, fossil, misidentification or outdated combination.

```sh
uv run --locked python -m antdata load candidates output/private/names-to-check.tsv --series review --version 1 --rights "$NAME_TERMS" --citation "$NAME_SOURCE"
uv run --locked python -m antdata systems output/private/name-review
```

A candidate can link to an existing checklist entry by an exact name or reviewed alias. Loading candidates creates no species IDs, aliases, occurrences or trait values. The active candidate records remain in the registry. The analysis adds two tables.

- `candidate_names` groups active candidate records by spelling. The citations column counts source rows, which may repeat. The evidence count uses the same spelling in sources other than checklists and candidate lists. Multiple records can come from one study.
- `candidate_genera` counts distinct names and links. Start with unlinked names that have independent records in the database. Check nomenclature, author, date, type and voucher before updating the complete checklist or recording a supported alias. A missing link in the candidate index can also reflect incomplete list coverage.

To recover citations for unresolved names with evidence, use the following query on `systems.sqlite`.

```sql
SELECT c.name, c.evidence_rows, json_extract(r.payload,'$.reference') AS source
FROM candidate_names c JOIN records r ON c.name=r.name_key
WHERE r.source='candidates' AND c.species_id IS NULL AND c.evidence_rows>0
ORDER BY c.evidence_rows DESC,c.name;
```

## Assemble a GenArk input

Join the [hub index](https://hgdownload.gi.ucsc.edu/hubs/invertebrate/index.html), [assembly statistics](https://hgdownload.gi.ucsc.edu/hubs/invertebrate/asmStats.html) and [track statistics](https://hgdownload.gi.ucsc.edu/hubs/invertebrate/trackData.html) on the **full versioned assembly accession**. Check the scientific name and family independently. Common names in the invertebrate index can be misleading. Keep source snapshots and log exclusions. This is a local summary import. It does not download sequence data.

Copy the [header](../data/genark_header.tsv). Use one row per accession. Supply numbers without thousands separators, spaces or percent signs.

| Columns | Meaning |
| --- | --- |
| `taxon`, `assembly`, `biosample`, `bioproject`, `assembly_date` | Canonical binomial, GCA or GCF accession including version, sample, project and hub date (YYYY-MM-DD) |
| `sequences`, `span_bp`, `gaps`, `unknown_bp`, `masked_percent` | Sequence count, total nucleotide span, gap count, unknown bases and masked percentage from the assembly table |
| `refseq_items` | Number of ncbiRefSeq track items. Annotation density and pipeline differences affect this count. It measures neither expression nor the number of distinct protein-coding genes. |
| `gc_percent`, `gc_coverage` | gc5Base average and accompanying coverage percentage. Supply both together. |
| `repeat_percent` | RepeatMasker track coverage percentage, distinct from the general masking statistic |
| `selected` | 1 for at most one designated reference per taxon and series, 0 to archive. Use 0 for unresolved names. Record selection criteria in the study notes. |

Use `n/a` for missing track fields. Quarantine out-of-range percentages and preserve original reported values before treating them as missing. A GCA and a GCF may represent the same underlying material. Check both BioSample and assembly histories. A date alone cannot establish assembly quality.

```sh
uv run --locked python -m antdata genark output/private/assemblies.tsv output/private/converted
uv run --locked python -m antdata load observations output/private/converted/observations.tsv --series genark --version 1 --citation "$ASSEMBLY_CITATION" --rights "$ASSEMBLY_TERMS"
uv run --locked python -m antdata systems output/private/assembly-report
```

The converter validates the whole TSV before publishing the directory. It retains every assembly's available measurements and accession links at assembly grain. A selected assembly also contributes species-level proxies for available numeric fields. The entity is always the versioned accession. The `genark_assemblies` table lists sample, project, date, source series, selection and species link. A series cannot select multiple assemblies for the same resolved species in an analysis, including through aliases.

## Interpret comparisons

The total number of rows includes the species projections. Count distinct assembly accessions to describe assembly coverage. For [model evaluation](evaluation.md), restrict comparisons to selected species proxies. Repeat analyses with another documented selection, checking that the same species qualify in each run. A renamed species, different annotation pipeline or different sample can change the result. An assembly sensitivity check does not establish an independent biological replication.

For database background see [Clawson et al., GenArk](https://doi.org/10.1186/s13059-023-03057-x).
