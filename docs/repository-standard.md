# docxology public-repository standard (v0.1.0)

This document describes how MetaInformAnt applies the public-repository
standard. The [compliance profile](../compliance_profile.yaml) records the
expected layout and commands. Section 10 lists the checks available here.

Requirement words: **MUST** = required (checker failure if absent),
**SHOULD** = recommended (checker warning if absent).

## 1. Scope

- Applies to every public `docxology/*` repository, including template
  exemplars, software packages, data/analysis projects, and manuscripts.
- Private repositories SHOULD follow the same layout and checks, except that
  publication, release, and public documentation steps are disabled and private
  sources are never published.
- Repositories with a different primary language (for example Node/TypeScript)
  MUST still provide the documentation, manuscript, versioning, test, and CI
  surfaces; the Python-specific checker rules MAY be satisfied by equivalent
  scripts and declared in `compliance_profile.yaml`.

## 2. Required root files

| File | Requirement | Purpose |
| --- | --- | --- |
| `README.md` | MUST | Front door; MUST mention docs (`docs/`), tests, license, and citation |
| `LICENSE` | MUST | OSI-approved license (Apache-2.0 for docxology) |
| `CITATION.cff` | MUST | CFF 1.2.0 with `title`, `authors`, `license`, `repository-code`, `version` |
| `CHANGELOG.md` | MUST | Keep a Changelog format; newest released heading matches the package version; keeps `Unreleased` (SHOULD) |
| `AGENTS.md` | MUST | Working rules for human and AI contributors |
| `CONTRIBUTING.md` | MUST | Development setup, contribution workflow, checks, release steps |
| `pyproject.toml` | MUST | PEP 621 metadata declaring `[project].version` and dependencies (other stacks: equivalent manifest plus documented mapping) |
| `codemeta.json` | SHOULD | CodeMeta software metadata |
| `compliance_profile.yaml` | SHOULD | Declarative profile consumed by the conformance checker |
| `run.sh` | SHOULD | Convenience entry point for common checks |

## 3. `docs/` layout

Every repository MUST keep its documentation under `docs/`:

| Path | Requirement | Purpose |
| --- | --- | --- |
| `docs/README.md` | MUST | Documentation front door and map |
| `docs/documentation-index.md` | MUST | Complete index of documents |
| `docs/repository-standard.md` | MUST | Repository-specific or inherited standard it abides by |
| `docs/verification.md` | MUST | Exact reproducible verification commands and what they prove |
| `docs/guides/*.md` | MUST (≥2) | Task-oriented guides (getting started, testing, rendering, release, …) |
| `docs/manuscript/` | MUST | Canonical manuscript sources (Section 4) |
| `docs/api/` | MUST | API reference (Section 5) |
| `docs/releases/*.md` | SHOULD | Release notes per version |
| `docs/architecture.md` | SHOULD | How the repository is structured |

Relative links in Markdown SHOULD resolve to tracked files; repositories SHOULD
run a local link check in CI.

## 4. `docs/manuscript/` contract

Standalone public repositories carry their manuscript sources under
`docs/manuscript/`:

| Path | Requirement | Purpose |
| --- | --- | --- |
| `docs/manuscript/README.md` | MUST | How the manuscript is built, validated, and rendered |
| `docs/manuscript/config.yaml` | MUST | `paper.title`, `paper.version`, `authors` (non-empty), `files` (ordered list, non-empty), `publication` (SHOULD) |
| `docs/manuscript/references.bib` | MUST | Non-empty BibTeX bibliography |
| `docs/manuscript/<section>.md` | MUST | Every file listed in `files` exists, is non-empty, and stays inside `docs/manuscript/` |
| `docs/manuscript/figures/` | SHOULD | Figure assets or figure registry |

Additional rules:

- No unresolved result placeholders such as `{{token}}` or `<<TOKEN>>` may
  remain in manuscript sections.
- Rendered output belongs under `output/manuscript/` (ignored, regenerable) and
  MUST include a deterministic `render_manifest.json` with SHA-256 digests of
  sources, bibliography, config, and outputs.
- Validate sources with `uv run --no-sync python scripts/check_manuscript.py`.
  Follow the [offline preview instructions](manuscript/README.md#local-preview-and-integrity-checks)
  to export and render a fresh preview with `docs/manuscript/render_preview.py`,
  then verify it with `scripts/check_manuscript.py --root` on that export.
  A source-only check cannot certify rendered files.
- `config.yaml` metadata is compatible with the rendering pipeline in
  `docxology/template`; repositories migrating from the template MUST keep the
  hydrated sources and figure/evidence registries consistent with what the
  rendered manuscript claims.

## 5. `docs/api/` contract

- `docs/api/README.md` MUST describe how the API documentation is organized and
  generated.
- `docs/api/index.md` lists packages. `docs/core/API_REFERENCE.md` records
  public core signatures and summaries.
- Run both API freshness commands in section 10. Each MUST fail when its
  generated file differs from the current sources. Regenerate these files
  using their respective generators.

## 6. Tests and CI contract

- `tests/` MUST contain at least one real test file (`test_*.py` or
  `*_test.py`, or an equivalent documented suite for other stacks).
- Tests MUST use real files/fixtures or crafted temporary data; mocking the
  behavior under test is prohibited for conformance-critical paths.
- `.github/workflows/` MUST contain at least one workflow that invokes the test
  suite.
- CI SHOULD also check version consistency, API-doc freshness, manuscript
  validation/rendering, and the compliance audit itself.
- Test results and commands SHOULD be summarized in `docs/verification.md`.

## 7. Versioning and releases

- The project MUST declare a version in `pyproject.toml` matching either
  Semantic Versioning (`MAJOR.MINOR.PATCH`, optional pre-release/build suffix)
  or calendar versioning (`YYYY.MM.DD` with optional `.N`).
- The version MUST be consistent across:
  1. `pyproject.toml` → `[project].version`
  2. package `__version__` (`src/<package>/__init__.py`)
  3. `CITATION.cff` → `version`
  4. `codemeta.json` → `version`
  5. newest released `CHANGELOG.md` heading
- `CHANGELOG.md` MUST follow Keep a Changelog and SHOULD keep an `Unreleased`
  section.
- Releases SHOULD add `docs/releases/v<version>.md` and record validation
  evidence. Tags and public releases MUST NOT be moved or deleted; DOI/Zenodo
  or alphaXiv actions require explicit maintainer authorization.
- Private repositories still track versions and changelogs but MUST NOT publish
  releases, DOIs, or rendered outputs.

## 8. Licensing, citation, and integrity

- LICENSE MUST be OSI-approved; docxology defaults to Apache-2.0 for code and
  mixed public repositories unless a repository declares otherwise.
- `CITATION.cff` MUST carry accurate title, authors, repository code, license,
  and version; DOIs MUST NOT be invented.
- `AGENTS.md` MUST prohibit secrets in tracked files, force-pushes, moving
  tags, bypassing failing gates, and hand-editing generated artifacts.
- Repositories MUST NOT retain machine-local absolute paths (`/Users/<name>/`,
  `/home/<name>/`) in tracked public outputs.

## 9. Relationship to `docxology/template`

`docxology/template` is the manuscript-rendering and research-codebase
meta-repo. Compliance with its conventions means, at minimum:

- the documentation, manuscript, API, test, versioning, and CI surfaces above
  exist and are verifiable offline;
- `docs/manuscript/` sources and rendering metadata are valid and consistent
  with the paper version and provenance;
- generated artifacts are reproducible and never hand-edited;
- repository layout stays composable so the template's pipeline, publishing
  scripts, and fleet sweeps can inspect any repository uniformly.

## 10. Local conformance checks

From the repository root in the initialized environment, run the local checks.

```bash
uv run --no-sync python docs/api/generate.py --check
uv run --no-sync python scripts/package/generate_core_api_reference.py --check
uv run --no-sync python scripts/check_manuscript.py
uv run --no-sync python -m pytest -q tests/infrastructure/test_build.py
```

These commands cover API freshness, manuscript sources and package checks.
Review the layout in the compliance profile separately. The repository
does not ship a fleet checker.

Discovery issues across the fleet use five severity labels in the title prefix:

| Severity | Meaning |
| --- | --- |
| `[critical]` | Security, data loss, broken release, or invalid publication claim |
| `[major]` | Missing required standard surface, failing tests/render, incorrect core behavior |
| `[medium]` | Substantive documentation, API, versioning, or test gap |
| `[minor]` | Narrow clarity, metadata, or hygiene improvement |
| `[ambitious]` | Larger composability, automation, or research capability worth pursuing |

## 11. Checklist

- [ ] README, LICENSE, CITATION.cff, CHANGELOG.md, AGENTS.md, CONTRIBUTING.md, pyproject.toml
- [ ] docs/README.md, docs/documentation-index.md, docs/repository-standard.md, docs/verification.md
- [ ] docs/guides/ (≥2), docs/releases/, docs/manuscript/, docs/api/
- [ ] docs/manuscript/config.yaml valid; sections and references present; no placeholders
- [ ] Version and API checks pass, and manuscript sources and renders have been verified
- [ ] tests/ with real tests; .github/workflows CI runs tests and checks
- [ ] Version consistent in pyproject, package, CITATION.cff, CHANGELOG.md
- [ ] Run the checks in section 10 and review the remaining layout requirements
