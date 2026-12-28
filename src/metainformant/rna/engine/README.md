# RNA engine

The engine implements the current Amalgkit workflow as a bounded producer,
SQLite progress store, typed workflow planner, and hash-bound evidence layer.
The producer refuses to start into a broken environment: `run_all()` holds
the campaign writer lock of the data root and executes the campaign preflight
before any discovery or scheduling work.

## Components

`AMALGKIT_PROGRESS_DB_JOURNAL_MODE=DELETE` selects rollback journaling for the
progress database with verified `synchronous=FULL` and `mmap_size=0`; the
default is WAL at the data root. Any other mode refuses before the database is
created.

| Module | Purpose |
|---|---|
| `streaming_orchestrator.py` | ENA-first acquisition, integration, and quantification from a frozen cohort (Amalgkit metadata/select only without a cohort and with metadata refresh allowed) |
| `campaign_lock.py` | One `flock` writer per data root (`<root>/.campaign.flock`): launcher, producer, finalization, import, migration and seal exclude each other, and a launcher's producer and finalization passes inherit its lock; `status`/`run` CLI; producer exit codes |
| `producer_stop.py` | Graceful SIGINT/SIGTERM/SIGHUP stop (`ProducerStop`): stops admitting work, cancels queued tasks, and terminates the producer's child process groups before the writer lock is released |
| `preflight.py` | Mandatory producer preflight (data-root probe, tools, Kallisto compatibility and frozen-index inspection, free-space floors, optional reuse dry-run) |
| `tool_environment.py` | Durable campaign environment record: resolved executable SHA-256, version, platform/arch, package source/build, wrapper chain and underlying executable (or explicit unknown), plus a path-free summary for quantification sidecars |
| `tool_diagnostics.py` | Bounded, credential-redacted subprocess failure records (command, return code, signal, excerpts, stage, accession, log reference) and the progress-database message that points to them |
| `process_observation.py` | Native confirmed absence/zombie checks for recovery observers; live or denied processes remain unresolved |
| `progress_db.py` | Concurrent-safe SQLite sample state, exclusions, resume queries, and frozen-cohort migration |
| `cohort.py` | Frozen cohort definition (`COHORT.json`), install, hash verification, producer task tables |
| `quant_import.py` | Plan/execute import of verified quantifications from other data roots (never overwrites) |
| `durable_quant.py` | Immutable quantification receipt publication and verified restoration |
| `quant_storage.py` | Append-only content-addressed storage for quantification recovery (`DirectoryStore`) |
| `quant_validation.py` | Portable quantification input and output validation (`validate_quantification`) |
| `reference_digest.py` | Content digests of reference files, computed once per file identity (`IndexDigestCache`) |
| `acquisition_manifest.py` | Hash-bound frozen acquisition snapshot loader (`snapshot.json` plus its `manifest.jsonl`) that cohort definition and install read |
| `acquisition_order.py`, `acquisition_size_overlay.py` | Species-fair, size-banded or smallest-first acquisition order over frozen compressed FASTQ weights |
| `progress_dashboard.py` | Mosaic PDF/PNG dashboard of per-species sample processing status rendered from the progress DB |
| `exclusions.py` | CLI for recording and inspecting sample exclusions |
| `workflow.py` | Public re-export hub for configuration, planning, and execution |
| `workflow_core.py` | Typed configuration, path mapping, validation, and defaults |
| `workflow_planning.py` | Current nine-stage plan and parameter resolution |
| `workflow_execution.py` | Amalgkit step execution and result records |
| `workflow_steps.py` | Individual current step implementations |
| `workflow_cleanup.py` | Provenance-gated raw cleanup and disk checks |
| `provenance.py` | Hash-bound metadata, quantification, and downstream receipts |
| `evidence_bundle.py` | Immutable single-file JSON evidence bundles for release-grade artifacts (`EvidenceBundleBuilder`, `validate_bundle`) |
| `ehd_storage.py` | Validated EHD write-root admission, independent of unused host storage (`capture_ehd_write_policy`) |
| `raw_cleanup.py` | Per-accession reclamation primitives: raw FASTQ/SRA and failed partials in `getfastq`, orphaned `.fasterq_tmp/<run>` staging, and the shared `.sra-cache` entries |
| `raw_reclamation.py` | Audited reclamation pass (`scripts/rna/reclaim_quantified_raw.py`): releases inputs only for content-verified reusable outputs or cohort permanent exclusions; dry run by default, maintenance-locked `--execute` |
| `cohort_host.py` | Fresh-host preparation (`scripts/rna/prepare_cohort_host.py`): places the frozen cohort's exact kallisto index bytes where each species configuration resolves them and writes the reference manifest cohort discovery and imports require; never replaces different bytes (a rebuilt index is not byte-identical); plan by default |
| `reviewed_exclusions.py` | Verifies an independently approved Git revision and ledger digest, then projects permanent exclusions for frozen-cohort publication. Version 1 carries prior per-decision review references. Version 2 supports maintainer approval of all decisions in one ledger revision. |
| `quant_snapshot.py` | Portable snapshot export (`scripts/rna/export_quant_snapshot.py`): copies only content-verified reusable cohort outputs (allowlisted payload and witness files, never indexes or reads), compares against a destination or a Git tree (LFS pointers for HDF5), never overwrites, and writes a timestamp-free inventory; plan by default |
| `species.py` | Shared config and data-root discovery |
| `pipeline.py` | Matrix and downstream table helpers |
| `discovery.py` | Read-only species and sample discovery utilities |
| `sra_extraction.py` | SRA fallback extraction helpers |
| `fastq_compression.py` | Strict lossless pigz level and thread command settings; default level 6, optional level 1 for temporary FASTQ scratch |

## Key interfaces

- Producer acquisition settings: `AMALGKIT_NCBI_PREFETCH_FIRST=yes` resumes
  verified archives inside the sample's raw tree before SSD extraction.
  `AMALGKIT_LOCAL_ENA_SCRATCH_DIR` enables bounded fresh SSD acquisition and
  serialized verified promotion to the selected data root. The opt-in
  `AMALGKIT_PIPELINE_DOWNLOAD_FIRST_PASS_SECONDS` reports `deferred_download`
  as pending without immediate recovery; retry phases must reset it to zero.
  `AMALGKIT_PIPELINE_VALIDATE_FASTQ_RECORDS=yes` applies to ENA, recovery,
  local SRA extraction and reuse. SSD acquisition also requires record
  validation for retained inputs when the explicit flag is disabled. Promotion
  validates the prospective retained and extracted mate union before modifying
  inputs. Conflicting extracted reads stay in a unique
  `<accession>-conflict-*/output/` directory beside the extraction workspace;
  recovery refuses invalid complete canonical inputs.
  [Transfer and preservation contract](../retrieval/README.md).

- `acquisition_order.py` orders the producer's fresh acquisitions in global
  size bands (`size_bands`), smallest first (`smallest_first`) or by
  species-fair rotation (`species_order`); duplicate task identities are
  refused. `reference_digest.IndexDigestCache` shares full index digests within
  one producer only while the resolved path, device, inode, size, modification
  time and change time still match; each distinct index copy is hashed
  independently. An unchanged invalid-SRA validation witness rejects
  extraction before waiting for a fallback slot, so ENA recovery can proceed
  while another SRA is extracting.

- `StreamingPipelineOrchestrator.run_all()` starts the bounded producer for a
  declared config set and returns a run summary. It holds the campaign writer
  lock (`campaign_lock.acquire(root, "producer")`) for the whole run and
  raises `CampaignLockBusy` before touching state when another writer (a
  producer, an import, a migration or a seal) holds the root. Under the
  lock it runs `run_campaign_preflight()` (data-root write probe, every
  producer tool on PATH, installed kallisto equal to the version and index
  format recorded in one `run_info.json` per species, free-space floors) and
  refuses to start on failure; the same check is available standalone via
  `python -m metainformant.rna.engine.preflight --data-root <root>`.
  In frozen cohort mode, each assigned Kallisto index must match the cohort
  reference digest and open successfully with the producer's Kallisto
  executable within 120 seconds. The producer CLI checks this before opening
  its run log or progress database. The historical Kallisto version-drift
  option cannot admit a failed inspection. For host preparation, add
  `--cohort DIR --cohort-definition-sha256 SHA --config-dir DIR` and repeat
  `--species NAME` for the assignments. `--inspect-only` performs just the
  read-only frozen index checks. `--no-write-probe` retains the other
  environment checks without probing writes to the data root.
  A start-of-run preflight prevents the observed 2026-09-03 failure class in
  which a producer without external-volume write access failed thousands of
  tasks before its first successful write. After it passes, the producer
  writes `.metainformant_environment.json` at the data root
  (`tool_environment.write_campaign_environment_record`): resolved executable
  bytes and SHA-256, version, platform/architecture, package build/source,
  wrapper chain and underlying executable (or an explicit `unknown`) for every
  producer tool. New quantification sidecars reference
  `environment_record_sha256` and, in cohort mode, `reference_index_sha256`
  without entering the quantification contract, so legacy sidecars stay
  current.
  Startup then returns every `downloading`/`downloaded`/`quantifying` row and
  every environment-class failure to `pending` (no age threshold), keeps
  `permanent_drop` rows excluded and runs the reuse dry-run: it classifies a
  deterministic sample (`--reuse-dry-run FRACTION`, else
  `AMALGKIT_PREFLIGHT_REUSE_DRY_RUN`, else 1% with `--cohort` and off
  without; `0` turns it off) of each species' recorded-quantified outputs and
  refuses (exit 69) when more than 1% of the readable sample would be
  quarantined. An output whose files exist but cannot be read is reported as
  unreadable, not counted, as in reconcile.
- Resume reconcile (`ProgressDB.reconcile_outputs()`) lists each species'
  quant directory once and trusts an output whose provenance sidecar
  fingerprint `(st_ino, st_size, st_mtime_ns)` and scope (configuration
  sha256, reference sha256, rule revision and pinned Amalgkit runtime) equal
  its recorded audit: one `lstat`, no reads. Only new or changed outputs are
  classified, and all changes land in one transaction that leaves unchanged
  rows' `updated_at` alone. `AMALGKIT_RESUME_VERIFY_HASHES=1` re-judges and
  re-hashes every output. A 10,000-output synthetic fixture restarts in
  0.16 s with 10,000 `lstat` calls (cold first pass 2.3 s, internal SSD).
- An environment circuit breaker stops admitting samples after
  `AMALGKIT_ENV_FAILURE_TRIP` (default 5) consecutive EPERM, EACCES, EROFS,
  ENXIO or ENOSPC failures under the data root; those rows stay `pending`
  with an `environment-deferred[...]` note. A signal exit is not treated as
  environmental by itself: after `AMALGKIT_ENV_SIGNAL_CORROBORATION_TRIP`
  (default 2) independent samples share the same structured failure signature
  (stage, executable identity, class, normalized causal error), the breaker
  trips for a `corroborated-signal[...]` failure, leaves the current row
  pending and keeps prior history. Isolated signals continue through ordinary
  transient retry handling. `tool_diagnostics.ToolFailureRecorder` keeps
  bounded, credential-redacted JSON records (command, return code, signal,
  bounded output, stage, accession and log reference) under
  `<log_dir>/tool_failures/`, referenced from the progress database message.
  The summary's `exit_code`, which
  `scripts/rna/run_all_species.py` and `process_species.py` exit with, is
  `0` (drained: every scheduled task, and in cohort mode every cohort row,
  quantified or permanently excluded; without a cohort quarantined and held
  tasks also count as drained), `65` (cohort mode only: nothing is left to
  run, but rows are held by the retry bookkeeping, quarantined or above
  `--max-gb`; the summary's `needs_operator` counts them and finalization
  would refuse them), `75` (retryable work remains, including backed-off
  tasks, species whose discovery failed this run, outputs reconcile could not
  read and a run stopped by SIGINT/SIGTERM/SIGHUP), `73` (another writer
  holds the root), `69` (environment, preflight or cohort failure, including
  the breaker and a lost database volume) or `70` (internal error). The
  scripts log INFO to `<root>/logs/<script>_<utc>_<pid>.log`; the final
  `Producer finished:` line carries the `needs_operator` counts.
- `quant_sample()` bounds each quantification with
  `AMALGKIT_PIPELINE_QUANT_TIMEOUT_SECONDS` (default 7200) and, when
  `AMALGKIT_PIPELINE_QUANT_STALL_TIMEOUT_SECONDS` is set to a positive
  number of seconds (default 0, disabled), with an output-growth watchdog:
  the sample's quant output directory plus any local scratch workspace is
  size-sampled every 30 seconds, and a batch showing no growth for that
  duration is terminated early and recorded as
  `Quant stalled (no output growth for ...)` instead of holding its slot
  for the full timeout. Opt-in because kallisto can legitimately spend long
  stretches in its EM phase before writing abundance files; see the
  performance contract (`projects/hymenoptera_amalgkit/doc/01_infrastructure/04_performance_and_resume.md`, optional private extension).
- `classify_sample_error()` (in `progress_db.py`) maps stored sample
  failure text to a durable class via the order-sensitive markers in
  `SAMPLE_ERROR_CLASSES` (first match wins): `environment_write_denied`,
  `environment_access_denied`, `environment_read_only`, `environment_no_space`,
  `environment_device_unavailable` (ENXIO), `environment_missing_tool`, `transfer_all_sources_failed`,
  `extraction_timeout`, `quantification_timeout`, `quantification_failed`,
  `quantification_exception`; text matching no marker is `unclassified`,
  and a missing/empty error is `unrecorded`. Terminal-failure audits can
  thus separate environmental damage (fully retryable) from genuine
  per-sample failures; the campaign status report surfaces the counts as
  `db_failure_classes`.
- `build_cohort_funnel()` in `metainformant.rna.analysis.cohort_accounting`
  consumes the progress DB read-only plus the per-species amalgkit config
  directory and produces a fail-closed `FunnelReport`: stages `configured`,
  `with_progress`, `quantified_runs`, `failed_runs`, `excluded_runs`,
  `pending_runs`, `active_runs` in `STAGE_NAMES` order, plus `reason_codes`
  classified with `classify_sample_error()`. Missing inputs, a DB without a
  `samples` table, or a DB above the optional `max_gb` guard raise
  `CohortFunnelError`; `FunnelReport.to_tsv()` writes a byte-deterministic
  two-column TSV and `render_funnel_lines()` renders
  `cohort_funnel_<stage>: <count>` summary lines.
- `ProgressDB` stores the states `pending`, `downloading`, `downloaded`,
  `quantifying`, `quantified`, `quarantined`, and `failed`, plus
  quantification compatibility audit records and durable `sample_exclusions`
  rows (`permanent_drop` removes accessions from task eligibility;
  `re_download` marks a stale transfer for a fresh ENA fetch without blocking
  eligibility). Record them with
  `python -m metainformant.rna.engine.exclusions`.
- `plan_workflow()` resolves the fixed per-species chain:
  `metadata → select → getfastq → integrate → quant → merge → wsfilter → finalize → sanity`.
- `provenance.py` rejects missing, stale, or hash-mismatched receipts.
  `downstream_freshness` compares recorded content digests (and legacy
  timestamps only when no digest exists), so a byte-identical metadata copy
  with a newer mtime does not recommend a rerun; a real content change or a
  missing output still does.
- `durable_quant.py` locks validated per-sample outputs into a content-addressed
  directory store (`quant_storage.DirectoryStore`) and restores them after
  verification. See [the durable quantification guide](../../../../docs/rna/DURABLE_QUANT.md).

## Python example

```python
from pathlib import Path

from metainformant.rna.engine.progress_db import ProgressDB
from metainformant.rna.engine.streaming_orchestrator import StreamingPipelineOrchestrator

data_root = Path("/Volumes/external_drive/Data/amalgkit")
db = ProgressDB(data_root / "pipeline_progress.db")
orchestrator = StreamingPipelineOrchestrator(
    config_dir=Path("projects/hymenoptera_amalgkit/config/amalgkit"),
    log_dir=data_root / "logs",
    db_path=data_root / "pipeline_progress.db",
)
```

The project shell entrypoint supplies bounded resource budgets and owns the
producer/downstream lock boundary. See the running guide (`projects/hymenoptera_amalgkit/doc/00_setup/04_running_the_pipeline.md`, optional private extension)
and storage contract (`projects/hymenoptera_amalgkit/doc/01_infrastructure/02_storage_contract.md`, optional private extension).

### Frozen cohort mode

A frozen cohort (`cohort.py`) is a directory holding the frozen acquisition
snapshot verbatim (`snapshot.json`, `manifest.jsonl`, `inventory.json`,
`inputs/<species>/work/{metadata/metadata_selected.tsv,index/<Stem>.idx}`)
plus `COHORT.json` (schema `metainformant.rna.frozen_cohort.v1`): sha256 and
size of every file, per-species configuration/metadata/index digests and the
`permanent_drop` exclusions. The definition has no timestamps of its own, so
its sha256 can be pinned. `load_frozen_cohort()` re-hashes every file and
checks manifest, inventory and that each task's `batch_index` is its row in
the frozen table; any mismatch raises `CohortError`.

```bash
python -m metainformant.rna.engine.cohort define  --source FROZEN --cohort-id ID --output COHORT.json
python -m metainformant.rna.engine.cohort install --source FROZEN --cohort-dir DIR --cohort-id ID
python -m metainformant.rna.engine.cohort verify  --cohort DIR --config-dir CONFIGS
python -m metainformant.rna.engine.cohort audit-technology --cohort DIR --cohort-definition-sha256 HEX --species SPECIES
python -m metainformant.rna.engine.cohort migrate-db --cohort DIR --db ROOT/pipeline_progress.db
python3 scripts/rna/run_all_species.py --cohort DIR [--cohort-definition-sha256 HEX] ...
```

`audit-technology` checks the original selected table before acquisition. Repeat
`--species` for multiple assignments or omit it to audit the entire cohort. The
default short-read policy requires `ILLUMINA`, a recognized Illumina instrument
family, `RNA-Seq`, and `SINGLE` or `PAIRED` consistent with the frozen task.
Other known platforms, including non-Illumina short-read platforms, need a
reviewed policy change. Blank or unavailable fields and unrecognized values
remain separate findings. The JSON report binds the definition digest and lists
each accession with its field results and overall status. Exit `0` means the
selected tasks pass, `3` means at least one task is blocked, and `2` means the
input or cohort verification failed. The audit leaves the frozen files,
progress database, and exclusion history intact.

An integration that already knows a task is inactive can supply its explicit
`(species, accession)` identity to `audit_cohort_technology()`. The function
reports those tasks separately and preserves their findings. Only identities in
the selected frozen tasks are accepted. Existing exclusions in the frozen
definition are counted separately. Maintainer review and approval stay outside
this audit.

With `--cohort`, discovery builds tasks only from the cohort minus
`permanent_drop` exclusions (cohort and DB) minus reusable, quarantined and
size-deferred runs. It never runs Amalgkit metadata/select or tissue
normalization, never writes `metadata_selected.tsv`, and prunes nothing.
`amalgkit quant --metadata` receives `work/metadata/metadata_cohort_<ID>.tsv`
(frozen rows of the schedulable tasks, written atomically only when its bytes
change); every quantification refuses a batch whose row is not its run.
Without a cohort the producer scripts refuse an NCBI metadata refresh unless
`--refresh-metadata` is given; `--max-gb` defaults to `AMALGKIT_MAX_SAMPLE_GB`
(the launcher's budget), then `PIPELINE_MAX_GB`, then 1000.

`ProgressDB.prune_species()` reports rows outside the task universe and
deletes none. `migrate_to_cohort()` adds missing task rows, records cohort
exclusions, resets environment-class failures (`RETRYABLE_ENVIRONMENT_CLASSES`;
transfer failures only on request) to `pending` with the old message after a
`reset-by-cohort-migration[<class>]` prefix, and binds the store to the cohort
in `campaign_meta`, all in one transaction.

`scripts/rna/import_quantifications.py` (`quant_import.py`) imports outputs
from other data roots: each sample is validated in its source context (reuse
contract v2 with content hashes, numeric checks, and an optional reference-bound
receipt store), must match the cohort configuration and index bytes that the
destination itself uses (else `reference_mismatch`), and is copied into a
staging directory, re-hashed, given a portable binding witness and published
with one `rename`. Existing destination samples are never replaced
(`exists_identical` / `exists_different`). By default identity needs
byte-identical sidecars, equal file sizes, and, on both sides, the abundance
table the sidecar names hashing to its `quantification_file_sha256`
(`identity_basis` `sidecar_bytes+sizes+quantification_sha256`), because blocks
overwritten in place keep a file's size. A side whose table does not match its
own sidecar is `exists_different` with the reason `destination quantification
does not match its sidecar` (or `source …`); a source like that is never
imported. `deep_compare` hashes every file on both sides instead
(`identity_basis` `sha256`). A conflict records whether the abundance tables
differ (`quantification`: `identical`, `different`, or `unknown` when a table
no longer matches its sidecar) and which side's evidence proves the index bytes
rather than only the index name (`index_bytes_proven`). Decisions
go to a JSON-lines manifest; a dry run writes it only to an explicit
`--manifest` path.

### Restored quantification inputs

Portable restoration accepts `verified_config_path` alongside the frozen reference
index hash. It preserves original provenance and creates checksum-bound local
configuration/reference witnesses for strict downstream classification. See
[durable quantification](../../../../docs/rna/DURABLE_QUANT.md).
## Whole-sample acquisition admission

`AMALGKIT_PIPELINE_ACQUISITION_SLOTS` optionally bounds simultaneous
`download_fastq` calls separately from task workers, file connections and
quantification slots. Zero leaves sample admission unbounded.
`AMALGKIT_PIPELINE_ACQUISITION_QUEUE_TIMEOUT_SECONDS` is a finite positive
queue allowance (default 7,200 seconds). A queue expiry defers the task without
touching its inputs. The first-pass clock starts after admission; no file
request, retry, validation, or mate resets that clock. The lease is released
before quantification and on every error path.

## Cross-species size bands

The producer's default scheduling order is `size_bands`
(`AMALGKIT_PIPELINE_SCHEDULING_ORDER` or `run_all_species.py
--scheduling-order`). Known positive frozen compressed-size weights enter
global bands ending at 100 MiB, 500 MiB, 1 GiB, 2 GiB, 5 GiB and 20 GiB;
larger known sizes follow, then unknown/nonpositive sizes. Species rotate
inside each band, with smaller samples first within a species. An unknown
order raises `ValueError` when the resource profile is resolved.

Bands govern admission order, not completion barriers, eligibility or remote
bandwidth. Every selected identity appears once. Frozen size weights can
contain metadata fallbacks and do not subtract retained local inputs or
resumable parts.

`smallest_first` uses `plan_acquisition_order(..., global_size_order=True)`:
positive frozen weights are globally sorted, ties use task identity, and
nonpositive/unknown sizes come last. Concurrent acquisition, recovery and
quantification can change start and completion order. Frozen weights are
estimated total compressed sizes, not remaining network bytes; the order does
not alter validation, concurrency or deadlines.

[Recovery observations and preservation](../../../../docs/rna/recovery.md) separates native liveness, raw DB custody, fixture deadlines and launch authority.

## Acquisition-scoped technology audit

The default frozen-cohort technology audit remains strict.

For frozen-cohort campaigns using the preserve requantification
policy, operators may opt into verified technology reuse with
`--allow-verified-technology-reuse`.

Previously quantified tasks with technology findings may remain
inactive for acquisition only when their existing quantifications
satisfy the reuse contract.

Verification uses the frozen configuration, reference context,
and quantification content rather than relying solely on database
state.

The original technology findings remain available for review.
Acceptance of existing quantifications does not establish support
for new acquisition from those sequencing platforms.

Missing, corrupted or otherwise non-reusable outputs remain
subject to the strict technology audit. Unsupported pending
tasks are not silently skipped or permanently excluded.
