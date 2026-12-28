# Python API reference

Start with the [package index](index.md) for links to all 29 lazy subpackages, guides and tests. The [core reference](../core/API_REFERENCE.md) gives signatures and summaries by implementation module. See the [CLI guide](../cli.md) for commands and the [migration guide](../MIGRATION_0.4.md) for removed imports.

## Search the source signatures

From the repository root, build a single offline HTML page and open `output/api/signatures.html` in a browser. Use Find to locate a class, method or function by name. Each heading gives its defining module and file. Line numbers refer to the checkout used to build the page.

```bash
uv run --no-sync python docs/api/generate.py --check --html output/api/signatures.html
```

The catalog parses Python files without importing optional dependencies. It includes non-underscore classes, functions and methods declared directly in module and class bodies, plus explicit constructors. Signatures show the unbound receiver and source defaults. Conditional definitions, generated constructors, inherited members, decorators that alter signatures and re-export aliases need separate inspection. A source declaration alone does not guarantee a supported public import. Check the linked initializer and tests before depending on a name.

## Check or regenerate

```bash
uv run --no-sync python docs/api/generate.py --check
uv run --no-sync python scripts/package/generate_core_api_reference.py --check
uv run --no-sync python scripts/core_docs_cross_check.py --strict
uv run --no-sync pytest -q tests/scripts/test_generate_core_api_reference.py
```

Omit `--check` from either generator to refresh its tracked Markdown. The package generator compares the root `__all__` with package directories. The core cross-check compares source signatures with the reference and rewrites the [coverage report](../core/CROSS_CHECK_REPORT.md).
