# Versioning and releases

`compliance-MetaInformAnt` uses Semantic Versioning (or CalVer `YYYY.MM.DD[.N]`). The version
must agree in `pyproject.toml`, the package `__version__` when present,
`CITATION.cff`, and the newest released `CHANGELOG.md` heading.

Current version: `0.4.0`.

Before release: regenerate derived docs, run tests, add release notes under
`docs/releases/`, and tag only with maintainer authorization. Never move or
delete tags or minted DOIs.
