# Software-methods manuscript

**MetaInformAnt Core Table and Metadata Methods** documents public table I/O and validation interfaces using independent checks and deterministic controls. It is a software paper with synthetic evidence. The [historical manuscript status](MANUSCRIPT_STATUS.md) describes prior project context. The [offline reader](reader/README.md) remains available for a shorter worked example.

The canonical [configuration](config.yaml) orders the [abstract](00_abstract.md), [introduction](01_introduction.md), [architecture](02_architecture.md), [methods](03_methods.md), [results](04_results.md), [discussion](05_discussion.md), and [availability statement](06_availability.md). Citations are in [references.bib](references.bib). The [documentation index](../index.md) links to package guides.

## Reproduce the paper

Use Python 3.14 with `matplotlib==3.11.2`, `psutil==7.2.2`, `PyYAML==6.0.3`, and `pytest==9.2.0` available in the active environment. From a clean MetaInformAnt checkout, set `PAPER_ROOT` to a new absolute path ending in `MetaInformAnt-methods`:

```bash
export PYTHONPATH="$PWD/src"
python docs/manuscript/export_methods.py "$PAPER_ROOT"
python -m pytest --noconftest -o addopts= -q \
  tests/core/test_core_io.py::test_tsv_roundtrip \
  tests/core/test_core_io.py::test_json_roundtrip \
  tests/core/test_core_io.py::test_jsonl_roundtrip
```

The export copies the ordered sources and runs the benchmark. The generated `output/data/` holds all fifteen case tables and `table_contract.json`. The receipt records expected and observed verdicts, the count totals for valid cases, and each TSV’s byte size and SHA-256 digest. The chart is written to `output/figures/table_contract.png`.

In a separate [Template checkout at the verified pin](https://github.com/docxology/template/tree/87704feae0a4490ef7dad9c931d268e8c30273c2) with its Python environment initialized and Pandoc, pandoc-crossref, and LaTeX on PATH, register the export under an unused `projects/working/MetaInformAnt-methods` alias. This alias matches the export directory’s basename for PDF validation.

```bash
unset PYTHONPATH
git -C "$PAPER_ROOT" init --quiet
git -C "$PAPER_ROOT" add docs/manuscript output/data output/figures
ln -s "$PAPER_ROOT" projects/working/MetaInformAnt-methods
uv run --no-sync python scripts/pipeline/stage_03_render.py --project working/MetaInformAnt-methods --skip-manuscript-hydration
uv run --no-sync python scripts/pipeline/stage_04_validate.py --project working/MetaInformAnt-methods
```

The PDF, HTML, validation report, and rendered provenance receipt appear under the export’s `output/` directory. The checks establish the behavior of the table and metadata interfaces exercised here.

## Local preview and integrity checks

For a standalone preview, use Pandoc 3 with Citeproc and XeLaTeX. Run these commands from the repository root in the initialized project environment. Each export requires a new directory.

```bash
uv run --no-sync python docs/manuscript/export_methods.py output/paper-preview
uv run --no-sync python docs/manuscript/reader/export.py output/reader-preview
for project in output/paper-preview output/reader-preview; do
  uv run --no-sync python docs/manuscript/render_preview.py "$project"
  uv run --no-sync python scripts/check_manuscript.py --root "$project"
done
```

Open `output/manuscript/preview.pdf` or the self-contained `preview.html` inside either export. The adjacent `render_manifest.json` records the Pandoc version and hashes of the ordered sources, configuration, bibliography, figures and outputs. Rerun the validator after copying a project to check for changes. A source-only check cannot certify a render. These previews use Pandoc defaults. The pinned Template pipeline above is the separate publication check.

Keep the numbered chapters in both `front_matter.files` and `files` in the same order. Maintenance notes stay outside the paper. Run `uv run --no-sync pytest -q tests/scripts/test_manuscript.py` to exercise the two exports and validation failures.
