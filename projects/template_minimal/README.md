# Minimal MetaInformAnt project

Copy this directory to start a Python 3.14 project. Run these commands from the copy with uv installed. The first run needs access to GitHub and the package index.

```sh
uv run main.py
uv run pytest -q
```

The [example](data/counts.tsv) is synthetic. Each label must be unique and each count a nonnegative integer. [The entry point](main.py) reads TSV through MetaInformAnt, validates the counts and writes an atomic JSON summary to `output/summary.json`. Expect three labels and a total of 13. Override paths with `--input` and `--output`.

Change the project name and dependency revision in [pyproject.toml](pyproject.toml) when forking. Keep inputs read-only, generated files under `output/` and application logic in tested functions.
