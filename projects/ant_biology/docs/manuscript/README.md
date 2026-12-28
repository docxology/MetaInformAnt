# Which ants make it onto the reading list?

The manuscript is a descriptive study of the [reading atlas](../../README.md). The main finding is that removing broader taxonomic records eliminates three subjects, while single-record deletions expose two different subjects. [Scope and limitations](../methods.md) explains how the evidence is counted.

## Reading order

[Abstract](00_abstract.md) · [Introduction](01_introduction.md) · [Methods](02_methods.md) · [Results](03_results.md) · [Discussion](04_discussion.md) · [Data and software availability](05_availability.md)

[config.yaml](config.yaml) declares the same ordered files under `files` and `front_matter.files`. Numbered filenames control order. Heading numbers are assigned at render time. The abstract and availability statement are unnumbered. [references.bib](references.bib) has 24 evidence keys and three additional works. See the [source register](../sources.md).

## Local PDF and HTML

From the ant project root, after `uv sync --locked`, use Pandoc 3 and XeLaTeX with the standard LaTeX packages for fonts, tables, graphics and floats. The checked local renderer uses Pandoc's Citeproc and a [Lua filter](numbering.lua). The HTML edition embeds the plot and uses MathML.

```sh
uv run --locked python paper.py --check
uv run --locked python paper.py
uv run --locked python paper.py --verify
```

The build writes `preview.pdf`, `preview.html`, `coverage.json` and `render_manifest.json` under `output/manuscript/`. To regenerate the tracked [scope figure](figures/scope.png), run `uv run --locked python paper.py --figure`, inspect the plot, then render again. Figure generation may vary with fonts and plotting versions.

## Numbering and citations

Use ordinary Markdown headings without numerical prefixes. Keep a unique label on each display equation, table caption and figure. The local filter recognizes `{#eq:coverage}` after a closing display delimiter, `{#tbl:scope}` at the end of a table caption and `{#fig:scope}` after a figure link. Reference one object at a time with `@eq:coverage`, `@tbl:scope` or `@fig:scope`. Numbers follow document order for each kind of object. Literature citations use Pandoc brackets and the record key, for example `[@tandem]`. The local filter supports this subset of pandoc-crossref syntax only.

## Publication export for docxology/template

The [Template project conventions](https://github.com/docxology/template/blob/main/AGENTS.md) allow populated `docs/manuscript/` trees. The following procedure targets the [Template pin used by MetaInformAnt](https://github.com/docxology/template/tree/87704feae0a4490ef7dad9c931d268e8c30273c2). Native Template rendering requires a separate initialized checkout and its tools, including pandoc-crossref. The local preview has a separate validation receipt.

From the ant project root, set `TEMPLATE_ROOT` to the absolute path of that checkout. Use a new export and an unused alias.

```bash
set -eu
test "$(git -C "$TEMPLATE_ROOT" rev-parse HEAD)" = 87704feae0a4490ef7dad9c931d268e8c30273c2
PAPER_ROOT="$PWD/output/template/ant_biology"
uv run --locked python paper.py --export "$PAPER_ROOT"
git -C "$PAPER_ROOT" init --quiet
git -C "$PAPER_ROOT" add docs/manuscript output/data output/figures
cd "$TEMPLATE_ROOT"
test ! -e projects/working/ant_biology
mkdir -p projects/working
ln -s "$PAPER_ROOT" projects/working/ant_biology
uv run --no-sync python scripts/pipeline/stage_03_render.py --project working/ant_biology --skip-manuscript-hydration
uv run --no-sync python scripts/pipeline/stage_04_validate.py --project working/ant_biology
```

The export includes the six chapters, configuration, bibliography, figure, evidence and analysis. It omits local render receipts and the preview-only filter. Inspect the native validation report, all references, numbered objects and page breaks before publication. The project label is provisional pending human author review.
