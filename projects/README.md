# Projects

| Project | Starting point | Main result |
| --- | --- | --- |
| [Minimal template](template_minimal/) | A small TSV and one entry point | Validated JSON summary |
| [Ant biology](ant_biology/) | A curated reading list with per-record citations | Offline interactive atlas, linked evidence and coverage metrics |
| [Multi-stage template](template_bioinformatics_project/) | Configurable processing, analysis and visualization stages | A full project scaffold |

## Run from a configured MetaInformAnt checkout

```sh
uv run --no-sync python projects/template_minimal/main.py
uv run --no-sync python projects/ant_biology/main.py
uv run --no-sync pytest -q projects/template_minimal/tests projects/ant_biology/tests
```

The first two directories also work independently. Copy either directory with its lockfile, enter the copy and run `uv run --locked main.py`. This installs the pinned public MetaInformAnt revision on first use. Large Git histories may take time to download. Use the root commands above to reuse an existing environment. Output stays inside the chosen project by default.

The ant project is included as a source snapshot to keep recursive clones independent of additional repository permissions. Its intended standalone location is `docxology/ant_biology`. Compare the standalone root tree with `git rev-parse HEAD:projects/ant_biology` before synchronizing changes.

## Optional Private Extensions

Two research campaign repositories are optional private extensions and are omitted from `.gitmodules` so `git clone --recursive` of this public repository succeeds without credentials:

- `projects/hymenoptera_amalgkit` (`docxology/hymenoptera_amalgkit`) — optional private Hymenoptera Amalgkit RNA-seq campaign configs and orchestration scripts.
- `projects/apis_gwas` (`docxology/apis_gwas`) — optional private *Apis mellifera* BeeWAS GWAS campaign workflows and analyses.

Authorized users with repository access can check them out locally alongside the public tree (both paths are ignored by `.gitignore`):

```bash
git clone https://github.com/docxology/hymenoptera_amalgkit.git projects/hymenoptera_amalgkit
git clone https://github.com/docxology/apis_gwas.git projects/apis_gwas
```
