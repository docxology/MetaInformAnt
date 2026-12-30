# Versioning and releases

`MetaInformAnt` uses Semantic Versioning. The version must agree in
`pyproject.toml`, `src/metainformant/__init__.py`, `CITATION.cff`, `codemeta.json`
and the newest released `CHANGELOG.md` heading.

From a clean checkout with the project environment and uv cache populated,
run `bash scripts/package/release.sh --dry-run` to validate a patch bump.
Explicit versions and release tags require all three `MAJOR.MINOR.PATCH`
components. Use canonical Python package spelling, such as `0.5.0` or
`0.5.0rc1`. Public Python prerelease, development and post-release suffixes
are supported. Epochs (even `0!`) and local identifiers are excluded. Automatic
bumps start from a plain three-part version. To promote `0.5.0rc1`, specify
`0.5.0` explicitly. YAML would read a short version like `1.10` as a number
in `CITATION.cff`.

Preparation moves unreleased notes under a dated heading and refreshes
`uv.lock` offline. The release workflow checks the tag and prerelease flag
against the package version before publication. A manual workflow dispatch
publishes only to TestPyPI.

The installation check selects exactly one `metainformant` wheel for the
requested version in `dist/`. It checks both the installed distribution and
the imported package against that version. Older wheels cannot satisfy this
check. Remove ambiguity by keeping a single build of the requested version.

Before release: regenerate derived docs, run tests, add release notes under
`docs/releases/`, and tag only with maintainer authorization. Never move or
delete tags or minted DOIs.
