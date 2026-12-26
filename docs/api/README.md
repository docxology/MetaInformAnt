# METAINFORMANT API reference

This directory indexes the public Python surface of `src/metainformant/` (29 domain packages plus shared core utilities).

- [index.md](index.md) — module/package map and primary entry points.
- Domain modules are importable as `metainformant.<module>`; each package carries its own README/AGENTS notes and tests under `tests/<domain>/`.
- The CLI entry point is `metainformant` (`src/metainformant/__main__.py`); the MCP server lives under `src/metainformant/mcp/`.

See [../README.md](../README.md) for installation and the test runner (`scripts/package/test.sh`), and [../CAPABILITY_MATRIX.md](../CAPABILITY_MATRIX.md) for domain capability status.
