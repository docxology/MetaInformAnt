# Maintaining the offline table reader

Use the [reader guide](README.md) for the local export and validation steps.
The [manuscript guidance](../AGENTS.md) covers this reader and the companion
software-methods paper.

- Follow [the reader configuration](config.yaml) for section order. Edit
  [scope](01_scope.md), [the table check](02_table_check.md), or the
  [bibliography](references.bib) at the source, then use the guide to render
  into a fresh export directory.
- Use the [synthetic TSV](synthetic_counts.tsv) to check the narrative against
  the reader's [exporter](export.py). The fixture records A = 4, B = 7,
  and C = 2, for a total of 13. Check these values against the exported
  summary and chart before changing a result or caption.
- Keep the shorter example tied to the local synthetic fixture. For findings
  about the broader software-methods benchmark, see the [paper guide](../README.md).
