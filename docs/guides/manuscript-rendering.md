# Manuscript rendering

## Choose the document

The [documentation manual](../index.md) follows the Sphinx table of contents.
Its [build configuration](../conf.py) names the LaTeX target
`metainformant.tex` and excludes the numbered methods paper sections. For a
continuous manual, run the following from the repository root with the
documentation dependencies available.

```sh
uv run --no-sync --with sphinx --with sphinx-rtd-theme --with sphinx-autodoc-typehints --with myst-parser --with sphinxcontrib-mermaid python -m sphinx -b singlehtml docs output/manual/html
```

The result is `output/manual/html/index.html`. Keep its adjacent assets.
The [core methods paper](../manuscript/README.md) and the
[offline reader](../manuscript/reader/README.md) have separate export
commands. A passing manuscript check covers only that paper's configured
sources. It does not validate the documentation manual.

## Validate the paper

Manuscript sources live in `docs/manuscript/`:

- `config.yaml` — paper metadata (`paper.title`, `paper.version`, `authors`, `files`)
- `references.bib` — bibliography
- sections listed in `files`
- `figures/` — figure assets or registry

Validate that every listed section exists, is non-empty, and has no unresolved
placeholders (`{{token}}` or `<<TOKEN>>`). Render the manuscript offline to
Markdown/HTML (and PDF when Pandoc and XeLaTeX are available), describing the
rendered outputs with SHA-256 digests in a deterministic manifest.
