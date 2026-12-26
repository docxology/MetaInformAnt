# Protein Module

## Scientific accuracy warning

Sequence-based secondary-structure predictions are heuristic/simplified and scope-limited; structure-based assignment requires explicit parameters. Do not present them as validated structural inference. See [`docs/SCIENTIFIC_ACCURACY_LIMITS.md`](../../../docs/SCIENTIFIC_ACCURACY_LIMITS.md) (SAL-6).

Protein sequence analysis, 3D structure prediction, database integration, and functional annotation for METAINFORMANT.

## Overview

Protein sequence analysis, 3D structure prediction, database integration, and functional annotation for METAINFORMANT.


## Table of Contents

- [Architecture](#architecture)
- [Submodules](#submodules)
- [Key Capabilities](#key-capabilities)
  - [Database Integration](#database-integration)
  - [Structure Analysis](#structure-analysis)
  - [Sequence Processing](#sequence-processing)
- [Quick Start](#quick-start)
- [Related](#related)

## Architecture

```mermaid
graph TD
    subgraph "Protein Module"
        DB[database/] --> |uniprot.py| UP[UniProt Record Fetching]
        DB --> |interpro.py| IP[InterPro Domain Lookup]

        ST[structure/] --> |analysis.py| AN[Contact Maps, Domain ID]
        ST --> |alphafold.py| AF[AlphaFold Model Retrieval]
        ST --> |pdb.py| PD[PDB Parsing]
        ST --> |contacts.py| CO[Residue Contacts]
        ST --> |secondary.py| SS[Secondary Structure]

        SQ[sequence/] --> |sequences.py| FA[FASTA Read/Write]
        SQ --> |alignment.py| AL[Sequence Alignment]
        SQ --> |proteomes.py| PR[Proteome Downloads]

        FN[function/] --> |prediction_core.py, prediction_analysis.py| FP[Function Prediction]
        DO[domains/] --> |detection.py| DD[Domain Detection]
    end
```

## Submodules

| Module | Purpose |
|--------|---------|
| [`database/`](database/) | UniProt (`fetch_uniprot_record`) and InterPro integration |
| [`structure/`](structure/) | 3D analysis (`calculate_contact_map`, `identify_domains`), PDB parsing, AlphaFold |
| [`sequence/`](sequence/) | Protein FASTA I/O (`read_fasta`), alignment, proteome downloads |
| [`function/`](function/) | Function prediction from sequence and structure features |
| [`domains/`](domains/) | Domain detection and classification (Pfam-style) |
| [`visualization/`](visualization/) | Structure and sequence visualization |
| [`workflow/`](workflow/) | End-to-end protein analysis orchestration |

## Key Capabilities

### Database Integration

```python
from metainformant.protein.database.uniprot import fetch_uniprot_record

record = fetch_uniprot_record("P12345")
print(record["protein_name"])       # Recommended protein name
print(record["organism"])           # Scientific name
print(record["sequence"][:50])      # First 50 residues
print(record["domains"])            # Annotated domains
```

### Structure Analysis

| Function | Description |
|----------|-------------|
| `calculate_contact_map` | Residue contact map from 3D coordinates |
| `identify_domains` | Domains by spectral bisection of the residue contact graph (normalised cut, `min_domain_size`, `max_normalized_cut`) |
| `calculate_structural_similarity` | Kabsch RMSD and TM-score of the C-alpha atoms of two structures |
| `calculate_structure_sasa` | Shrake-Rupley solvent accessible surface area per atom and per residue |
| `analyze_structural_motifs` | Helices and extended segments from the C-alpha trace, and zinc coordination sites |
| `identify_ligand_binding_sites` | Buried pockets found by a LIGSITE-style grid search |
| `build_alphafold_url` | AlphaFold DB URL from UniProt accession |
| `fetch_alphafold_model` | Download AlphaFold predicted structure |
| `get_alphafold_metadata`, `parse_alphafold_pae`, `parse_alphafold_confidence` | pLDDT (per residue) and predicted aligned error read from local AlphaFold model files |

```python
from metainformant.protein.structure.analysis import calculate_contact_map, identify_domains
from metainformant.protein.structure.alphafold import fetch_alphafold_model

contacts = calculate_contact_map(coords, threshold=8.0)   # numpy array
domains = identify_domains(structure_dict)                  # list of domain dicts
model_path = fetch_alphafold_model("P12345", out_dir=Path("output/structures"))
```

Domains, surface areas, structural similarity and P-SEA secondary structure elements use the standard algorithms listed in [structure/README.md](structure/README.md), which also lists the simple approximations that remain (sequence-based secondary structure prediction, distance-only hydrogen bonds).

### Sequence Processing

```python
from metainformant.protein.sequence.sequences import read_fasta
from metainformant.protein.sequence.alignment import global_align

proteins = read_fasta("data/proteome.fasta")
alignment = global_align(list(proteins.values())[0], list(proteins.values())[1])
```

## Quick Start

```python
from metainformant.protein.database.uniprot import fetch_uniprot_record
from metainformant.protein.structure.alphafold import fetch_alphafold_model
from pathlib import Path

# Fetch annotation and predicted structure for a protein
record = fetch_uniprot_record("Q9Y6K9")
model = fetch_alphafold_model("Q9Y6K9", out_dir=Path("output/protein"))
print(f"{record['protein_name']} - {record['length']} residues")
```

## Related
- [API Reference](SPEC.md) — Type signatures, error codes, data structures

- [metainformant.networks](../networks/) - Protein-protein interaction networks
- [metainformant.ontology](../ontology/) - GO term annotation for proteins
- [metainformant.dna](../dna/) - DNA-level sequence analysis
- [docs/protein/](../../../docs/protein/) - Protein module documentation
