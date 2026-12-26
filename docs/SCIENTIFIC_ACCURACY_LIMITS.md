# Scientific accuracy limits and release-readiness matrix

This matrix is the release-readiness record for the remaining scientific gaps
listed in [`../TODO.md`](../TODO.md). A green engineering gate or a passing
unit test does not make any blocked item fully validated; each row names its
current boundary and the evidence that must change before promotion. The same
qualification is advertised in the [capability matrix](CAPABILITY_MATRIX.md)
and the module README cards.

| ID | Surface | Current status | Source / entry points | Existing evidence | Release boundary |
| --- | --- | --- | --- | --- | --- |
| SAL-1 | CYP1A2 activity values and unsupported-gene phenotype calls | Blocked / provenance incomplete | `src/metainformant/pharmacogenomics/` | `tests/pharmacogenomics/`; unsupported genes raise and unknown alleles are indeterminate | Built-in activity values are not primary-source traced; do not use for clinical dosing |
| SAL-2 | LSK110 adapter motifs | Blocked / unverified short motifs | `src/metainformant/longread/quality/filtering.py` | `tests/longread/test_longread_adapter_matching.py` pins that LSK110 is not in `ALL_KNOWN_ADAPTERS` | Do not advertise full ONT adapter coverage until verified full-length sequences are supplied |
| SAL-3 | Whole-genome scaling of per-CpG site lists and windowed methylation entropy | Partial / scaling review pending | `src/metainformant/epigenome/` | `tests/epigenome/`; peak association uses an interval index | Not claimed to scale to whole genomes without a measured scaling receipt |
| SAL-4 | BEDgraph methylation levels vs measured read counts | Blocked for inferential DMR tests | `src/metainformant/epigenome/analysis/tracks.py`, `src/metainformant/epigenome/assays/methylation.py` | `tests/epigenome/` descriptive track tests | BEDgraph levels are descriptive only; never treat them as read counts for inferential DMR testing |
| SAL-5 | ArrayExpress atlas downloader | Blocked / unsupported accessions raise | `src/metainformant/singlecell/io.py` | `tests/singlecell/test_singlecell_basic.py` pins `NotImplementedError` for `E-` accessions | Download unsupported accessions manually from BioStudies; no silent empty dataset |
| SAL-6 | Simplified Slingshot-style trajectories, heuristic pseudotime and sequence-based secondary structure | Blocked / explicitly scoped approximations | `src/metainformant/singlecell/analysis/trajectory.py`, `src/metainformant/protein/structure/secondary.py` | `tests/singlecell/`, `tests/protein/`; structure-based assignment has explicit parameters | Do not present approximate trajectories or sequence-only structure prediction as validated biological inference |
| SAL-7 | Pharmacogenomic CNV, ambiguous-diplotype rules, unknown-drug dose defaults and annotation provenance | Blocked for clinical use | `src/metainformant/pharmacogenomics/` | `tests/pharmacogenomics/` | Research-only defaults; clinical interpretation requires reviewed guidelines and provenance |
| SAL-8 | Fixed RNG seeds, degenerate-input conventions and approximate statistical fallbacks | Review pending | Module contracts and `docs/testing.md` | `tests/quality/`, `tests/math/`, `tests/information/` | Treat as deterministic engineering defaults, not biological validation receipts |

## Module card warnings

- `src/metainformant/epigenome/README.md` — BEDgraph levels are not read counts; methylation entropy scaling is not whole-genome validated.
- `src/metainformant/singlecell/README.md` — ArrayExpress accessions raise; trajectory/pseudotime models are simplified and explicitly scoped.
- `src/metainformant/protein/README.md` — sequence-based secondary-structure prediction is heuristic/simplified, not validated structure inference.
- `src/metainformant/longread/README.md` — LSK110 motifs are short/unverified and excluded from advertised full adapter coverage.
- `src/metainformant/pharmacogenomics/README.md` — phenotype/CNV/dose defaults are research-only and require primary-source review.

## Status vocabulary

- **Resolved**: verified implementation plus source citation, regression fixture and
  hosted/measured receipt; none of the rows above currently claim Resolved.
- **Blocked**: a known scientific limitation that must stay visible in the
  release notes and module cards until new evidence lands.
- **Review pending**: contract review needed before a stronger claim.

`tests/quality/test_scientific_accuracy_limits.py` enforces that every row has
a status, linked source, and existing evidence path so these gaps cannot silently
disappear from the release record.
