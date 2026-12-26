# Manuscript rendering

Manuscript sources live in `docs/manuscript/`:

- `config.yaml` — paper metadata (`paper.title`, `paper.version`, `authors`, `files`)
- `references.bib` — bibliography
- sections listed in `files`
- `figures/` — figure assets or registry

Validate that every listed section exists, is non-empty, and has no unresolved
placeholders (`{{token}}` or `<<TOKEN>>`). Render the manuscript offline to
Markdown/HTML (and PDF when Pandoc and XeLaTeX are available), describing the
rendered outputs with SHA-256 digests in a deterministic manifest.
