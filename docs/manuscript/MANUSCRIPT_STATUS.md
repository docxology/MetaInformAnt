# Historical manuscript status for MetaInformAnt

This record predates the [current methods paper](README.md) and the [offline reader](reader/README.md), both maintained in this directory.

**Repo type:** Tool/library ecosystem. `metainformant` is a multi-domain
ant-science analysis platform (RNA-seq, genomics, eQTL, GWAS, ecology,
epigenome, phylogenetics, multi-omics integration — see `docs/` topic
folders and `docs/CAPABILITY_MATRIX.md`), driven by `uv` and organized as
`src/metainformant/` plus per-study subprojects under `projects/`.

**Evidence checked:** root listing (`README.md`, `pyproject.toml`,
`QUICKSTART.md`, `SPEC.md`, `src/`, `tests/`, `scripts/`, `docs/` with 60+
topic files, `projects/` gitlinks/subprojects, `output/`), `docs/index.md`,
`docs/AGENTS.md`. No `manuscript/` or `docs/manuscript/` directory existed
before this file.

**Scope at the time of this record.** The repository’s deliverables were
code, pipelines, configs, and generated analyses. It hosted independent subprojects
(`projects/apis_gwas`, `projects/hymenoptera_amalgkit`,
`projects/drosophila_scrna_2026`) and any manuscripts for those studies belonged to their subprojects.

**Plans at the time.** The record proposed a package-level methods paper or a
publication-track study from one of the subprojects. The current paper covers a
subset of the package’s core table and metadata interfaces.
