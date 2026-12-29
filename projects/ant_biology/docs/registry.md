# Ant species registry

[Review candidate names and compare reference assemblies](assembly.md) with separate taxonomic and assembly records.

Start with a curated list of valid species. The registry assigns one project UUID to each accepted binomial and uses that key to join evidence from different releases. Keep the database and the original files together. All imports, including the taxonomy, are local. The [reading atlas](../README.md) and [paper](manuscript/README.md) still use the curated bibliography alone.

## First run

Run from the project root after `uv sync --locked`. These commands use only the supplied literature register and an isolated test database. With no accepted list yet, all 24 records will be in review.

```sh
uv run --locked python -m antdata --db output/trial.sqlite load atlas data/evidence.tsv --version edition1
uv run --locked python -m antdata --db output/trial.sqlite summary
uv run --locked python -m antdata --db output/trial.sqlite review --limit 2
```

Without `--db`, commands use `output/registry/ants.sqlite`. Use a separate database per research project if rights differ. The default local directories are ignored by Git. Ignore rules do not provide access control. Protect the folder and backups, restrict collaborator access and check rights before sharing even a subset. The exporters include original fields, precise locations and release metadata. There is no automatic redaction.

## Sources and rights

| Input | What to obtain | Interpretation and checks |
| --- | --- | --- |
| `antwiki` | [AntWiki downloadable data](https://antwiki.org/wiki/Downloadable_Data), valid living species table | Use one complete, curated species list. Review the snapshot date, authorship, homonyms and later revisions. An indexed page title alone establishes only a reference. |
| `antweb` | California Academy of Sciences, Fisher B. L., [AntWeb via GBIF](https://www.gbif.org/dataset/13b70480-bd69-11dd-b15f-b8a03c50a862), [dataset DOI](https://doi.org/10.15468/wqmjjt) | Retain the occurrence or specimen key, verbatim fields and event date. Check the published CC BY 4.0 terms and cite the specific download. Review rights separately for direct exports and media. |
| `antmaps` | [GABI 1.0 archive and notes](https://antmaps.org/about.html), Guénard et al. (2017) | The 18 January 2020 native-range release excludes AntWeb and includes subspecies. Prefer polygons. Keep underlying citations. The live map has different coverage. The provider recommends [Kass et al. (2022)](https://doi.org/10.1126/sciadv.abp9908) for newer native distributions. |
| `globalants` and `assemblages` | Approved [GlobalAnts](https://globalants.org/AntsDB/Entry) trait and site exports | Follow the [data request and intellectual property guidelines](https://globalants.org/static/intellectual-property-guidelines-for-the-global-ants-database.pdf) even for public data. Specify the project, team, fields and use. Obtain any additional contributor permissions for restricted data and redistribution. Record the approval scope without secrets in `--rights`. |
| `atlas` | [Local register](../data/evidence.tsv) | Keep family and genus studies at their original rank. |

### Stage public releases together

Run the following command with a fresh destination to attempt the three public sources independently.

```sh
uv run --locked python -m antdata acquire output/private/releases-01
```

The command writes `manifest.json` after each provider, preserves successful files on partial failure and exits with status 1 if any public source failed. A failure category such as `proxy_denied` records the observed transfer problem without copying credentials or request headers. GlobalAnts remains a separate authorized local import. The command never activates a release or changes network settings.

The client rejects partial HTTP responses, obvious error pages and archives without a nonempty delimited table. This screening cannot establish completeness, correct fields or licensing. Check the provider receipt, archive and row counts before using the batch importer. Use the individual commands below to retry a failed provider.

### Retrieve public files

Both `fetch` and `acquire` make provider requests. Each command attempts a single public bulk release. No login or crawling is required. The downloader tries the AntWiki file redirect, the AntWeb Darwin Core Archive endpoint listed in GBIF metadata and the GABI 1.0 ZIP respectively. The current deployment could not reach these bulk endpoints. Confirm live availability, schema, terms and record counts before production use. In particular, publisher redirects and column names can change.

```sh
uv run --locked python -m antdata fetch antwiki
uv run --locked python -m antdata fetch antweb
uv run --locked python -m antdata fetch antmaps
```

Files in `output/registry/raw/` use their SHA-256 in the filename. Keep the adjacent receipt. The client checks HTTPS hosts, follows a bounded number of redirects, retries transient errors and caps each download at 8 GiB. If discovery fails, use an authorized local file. GlobalAnts imports always require an approved local export.

### Inspect and map columns

The following examples assume local filenames and illustrative column names. Use `inspect` to check the actual header, then adjust field mappings. Inputs can be delimited text, gzip-compressed text with a `.gz` suffix, a ZIP member or a Darwin Core archive with a single delimited core. Archive extensions such as media are excluded. Convert spreadsheets to delimited text while preserving IDs as strings. A ZIP member is streamed without extraction, up to 32 GiB.

```sh
uv run --locked python -m antdata inspect output/private/names.tsv
uv run --locked python -m antdata inspect output/private/gabi.zip
uv run --locked python -m antdata inspect output/private/gabi.zip --member ranges.csv
uv run --locked python -m antdata load antwiki output/private/names.tsv --version checklist-1 --map name=Binomial
uv run --locked python -m antdata load antweb output/private/antweb.zip --version archive-1
uv run --locked python -m antdata load antmaps output/private/gabi.zip --member ranges.csv --version gabi-1 --map region=Polygon
uv run --locked python -m antdata load atlas data/evidence.tsv --version edition1
```

The [field dictionary](../antdata/sources.py) ignores punctuation and case in auto-detection. Explicit mappings use exact header strings. Choose `--separator tab`, `comma` or `semicolon` and `--encoding` when detection is unsuitable. Use `--map name=` to ignore an authorship column when a vetted genus and epithet are available. Check a sample of accepted and rejected names after each import.

| Field | Meaning |
| --- | --- |
| `name` or `genus` and `epithet` | Binomial, or its two components. A column named species can also contain a full binomial. |
| `id`, `sid`, `dataset` | Native row ID, explicitly mapped project UUID for taxonomy revisions, GBIF dataset key. AntWeb requires an identifier and rejects a foreign nonempty dataset key. |
| `rank`, `subspecies`, `qualifier` | Evidence of other ranks or uncertain identifications prevents automatic joins. |
| `region`, `latitude`, `longitude`, `event`, `status` | Region or site required for ranges and assemblages. Incomplete, out-of-bounds and zero-zero coordinates stay in the original payload and trigger review. A valid number pair still needs geographic validation. |
| `trait`, `value`, `unit` | Trait label and value required for long trait tables. Assemblages require a value. Units and values remain text. Preserve caste, method and sampling effort in the payload. |

For approved GlobalAnts files, provide the actual terms in the environment variable below. Choose long format or wide format for a given trait release. Wide import creates one fact per nonblank selected measurement, including zero. It skips empty measurements. No automatic imputation or unit conversion occurs.

```sh
uv run --locked python -m antdata load globalants output/private/traits.csv --version traits-1 --rights "$APPROVED_TERMS"
uv run --locked python -m antdata load globalants output/private/wide.csv --version traits-2 --wide 'Head length=mm' --wide 'Mass=mg' --rights "$APPROVED_TERMS"
uv run --locked python -m antdata load assemblages output/private/sites.tsv --version sites-1 --rights "$APPROVED_TERMS"
```

## Refresh together

Each source and series has one active version. A new version replaces the entire active series. Use different `--series` labels for independent partitions and avoid overlapping them. The taxonomy has one default series. A repeated version with identical bytes and import settings returns the existing release. A change needs a new version. Loading a historical version again leaves it inactive.

For a repeatable update, save a local JSON array such as the one below in `output/private/plan.json`. Change filenames, versions, mappings and expected counts to match the exports. Paths resolve from the plan. Add `sha256` for an expected file digest, `rows` for an expected fact count, `rights` and `citation` for permissions and attribution. Other keys mirror [ingest](../antdata/store.py), including `member`, `series`, `encoding`, literal `separator` and `wide` as a column-to-unit object.

```json
[
  {"source":"antwiki","file":"names.tsv","version":"checklist-1","mapping":{"name":"Binomial"}},
  {"source":"antweb","file":"antweb.zip","version":"archive-1"},
  {"source":"antmaps","file":"gabi.zip","member":"ranges.csv","version":"gabi-1","mapping":{"region":"Polygon"}},
  {"source":"atlas","file":"../../data/evidence.tsv","version":"edition1","rows":24}
]
```

```sh
uv run --locked python -m antdata batch output/private/plan.json
uv run --locked python -m antdata history
uv run --locked python -m antdata summary
uv run --locked python -m antdata lookup 'Lasius niger' --limit 3
uv run --locked python -m antdata review --limit 20
```

Batch activation uses one SQLite transaction. A digest mismatch, unexpected count, parser failure, duplicate series or inactive version rolls back the batch. Unmatched rows are valid review items, so also compare species totals, warning counts and coverage with prior releases. A partial checklist can retire valid names. Test each new source format on a copy first.

## Resolve identities

The first accepted spelling generates a deterministic UUIDv5. Keep this project ID distinct from provider identifiers. Matching normalizes spacing and case. There is no fuzzy matching. Syntax checks cannot establish taxonomic validity. Check homonyms, splits and lumps against dated authorities before loading. Duplicate accepted names or two accepted names for one UUID abort activation.

For a reviewed rename, carry the original UUID into the new full checklist using `--map sid=species_id`. Unchanged names can leave this field blank. Once the old name is no longer accepted, link it explicitly with `uv run --locked python -m antdata alias "$OLD_NAME" "$SPECIES_ID" --reference "$REVISION"`. Aliases are unique and must agree with historical IDs. A name that needs reassignment or an alias that becomes accepted again requires manual reconciliation. Save an export before each revision. Current views resolve against the active checklist and aliases, even for evidence imported earlier.

## Analyze and exchange

The [comparative study guide](systems.md) covers curated checklists and the additional observations table, including study links, biological measurements and within-domain and cross-domain analyses.

```sh
uv run --locked python -m antdata export output/private/snapshot-1
uv run --locked python -m antdata export output/private/snapshot-csv --format csv
uv run --locked python -m antdata benchmark --species 15000 --observations 1000000
```

Exports require a fresh destination. Parquet uses Zstandard compression and bounded batches. CSV is UTF-8 and preserves provider strings. Treat text as untrusted when importing it into spreadsheets. Verify files against `manifest.json`. Keep the SQLite database for history and use the nine exported tables for analysis.

- `accepted`, `names` and `aliases` describe current species, active match keys and recorded synonym decisions.
- `releases` lists the import recipe, citation, terms, digest, time and active flag. Join to `records.release_id` using `releases.id`.
- `records` contains active observations and JSON payloads. SQLite also offers `traits`, `specimens`, `ranges` and `assemblages` views. `review` isolates warnings and unresolved names. `duplicate_ids` flags repeated native keys within a series, including legitimate repeated measurements.
- `coverage` gives one row per species with counts by evidence type. Use it to avoid multiplying many-to-many rows. A zero indicates missing evidence in these inputs. Counts do not establish abundance or absence.

```sql
SELECT species_id, name, specimen_rows, georeferenced_rows, range_rows, trait_rows
FROM coverage WHERE specimen_rows > 0 AND trait_rows = 0
ORDER BY specimen_rows DESC, name;
```

Start with one SQLite writer and local Parquet for analytical scans. The benchmark builds synthetic files, times ingestion and aggregation, tests 200 warm indexed lookups and runs an integrity check. Measure again with real field widths, storage and concurrency before choosing paid infrastructure. Consider PostgreSQL with PostGIS for concurrent writers or polygon queries. Future genome catalog records can reference the same UUID with a separate accession, version, source and attribution table. No genome data are included.

### Import an archived AntWiki Cargo page export

Use a local UTF-8 JSON object with an `antwiki` array and unique `Page` fields.
Supply the exact HTTPS source citation. The conversion records both SHA-256
digests and leaves the original archive and active registry unchanged.

```sh
uv run --locked python -m antdata cargo "$ARCHIVE" output/cargo --reference "$CITATION"
uv run --locked python -m antdata --db output/study.sqlite load observations output/cargo/observations.tsv --series cargo --version "$EDITION" --rights "$RIGHTS"
```

A canonical binomial must equal the recorded species and agree with its genus.
Pages with a subspecies, classification status or fossil formation are excluded.
Retain the original pages for audit. This screen does not verify current validity.
An archival name match must never automatically promote a checklist entry.

Nested values are flattened per field. Only one distinct positive integer
is retained for each chromosome or antennal count. Disagreement is excluded.
Flight coverage counts distinct reported calendar months across sites, with
unrecognized labels excluded at the page level. Associate coverage counts
distinct binomial labels regardless of direction. These counts depend on
reporting effort. They cannot establish phenology, interaction strength or
the absence of a partner. A missing field yields no measurement.

### Measure documentation coverage

Add `--documentation` to the `cargo` command to include four optional species-page summaries.
This keeps the provenance indicators in the same source series as the other archive measurements.
The default export remains unchanged.

| Trait | Unit of observation | Interpretation |
| --- | --- | --- |
| `associate_sources` | Distinct source field strings | Proxy for documentation effort. A field may cite several papers or one database. |
| `type_countries` | Distinct type country strings | Collection documentation. Do not use it as a range estimate. |
| `type_institutions` | Distinct repository labels | Multiple spellings may identify one repository. |
| `type_names` | Distinct names on type specimens | Evidence for review. These names do not create aliases. |

Counts ignore blank fields after decoding HTML entities and collapsing whitespace.
The converter treats the fields independently because archival arrays can differ in length.
Missing fields produce no observation. To test whether documentation explains a result,
compare source counts alone, associate counts alone and both predictors on the same
held-out species. Both counts come from one archive, so this sensitivity analysis
cannot establish a biological mechanism.
