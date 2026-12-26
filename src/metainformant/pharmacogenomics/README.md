# Pharmacogenomics Module

## Scientific accuracy warning

Phenotype calls, CNV/ambiguous-diplotype rules and unknown-drug dose defaults are **research-only** and blocked for clinical use pending primary-source and guideline review. See [`docs/SCIENTIFIC_ACCURACY_LIMITS.md`](../../../docs/SCIENTIFIC_ACCURACY_LIMITS.md) (SAL-1, SAL-7).

Clinical pharmacogenomic analysis: star allele calling, metabolizer phenotyping, CPIC guideline lookups, drug interaction prediction, and report generation.

## Overview

Clinical pharmacogenomic analysis: star allele calling, metabolizer phenotyping, CPIC guideline lookups, drug interaction prediction, and report generation.


## Table of Contents

- [Architecture](#architecture)
- [Submodules](#submodules)
- [Key Capabilities](#key-capabilities)
  - [Star Allele Calling](#star-allele-calling)
  - [Metabolizer Prediction](#metabolizer-prediction)
  - [Guideline Annotations](#guideline-annotations)
  - [Drug Interactions & Clinical](#drug-interactions--clinical)
- [Quick Start](#quick-start)
- [Related](#related)

## Architecture

```mermaid
graph TD
    subgraph "Pharmacogenomics Module"
        AL[alleles/] --> |star_allele.py| SA[Star Allele Calling]
        AL --> |diplotype.py| DI[Diplotype Determination]
        AL --> |phenotype.py| PH[Phenotype Classification]

        AN[annotations/] --> |cpic.py| CP[CPIC Guidelines]
        AN --> |pharmgkb.py| PG[PharmGKB Queries]
        AN --> |drug_labels.py| DL[FDA Drug Labels]

        ME[metabolism/] --> |metabolizer_status.py| MS[Activity Score + Phenotype]

        IN[interaction/] --> |drug_interactions.py| DDI[Drug-Drug Interactions]

        CL[clinical/] --> |reporting.py| RP[Clinical Reports]
        CL --> |pathogenicity.py| PA[ACMG Classification]
        CL --> |drug_interaction.py| CI[Drug-Gene Interactions]

        VZ[visualization/] --> |plots.py| PL[Publication Plots]
    end

    SA --> MS
    CP --> RP
    CI --> RP
```

## Submodules

| Module | Purpose |
|--------|---------|
| [`alleles/`](alleles/) | Star allele calling, diplotype determination, phenotype classification |
| [`annotations/`](annotations/) | CPIC guideline lookups, PharmGKB queries, FDA drug label parsing |
| [`metabolism/`](metabolism/) | CPIC activity score computation, metabolizer phenotype prediction |
| [`interaction/`](interaction/) | Drug-drug interaction prediction, polypharmacy risk, CYP profiling |
| [`clinical/`](clinical/) | ACMG variant classification, drug-gene analysis, clinical reports |
| [`visualization/`](visualization/) | Metabolizer distributions, allele frequencies, drug response heatmaps |

## Key Capabilities

### Star Allele Calling

| Class/Function | Description |
|----------------|-------------|
| `StarAllele` | Dataclass representing a pharmacogene star allele with activity value |
| `call_star_alleles` | Identify star alleles from observed variants |
| `detect_novel_alleles` | Flag variants not matching known allele definitions |
| `handle_cyp2d6_cnv` | CYP2D6 copy number variation handling |

### Metabolizer Prediction

| Function | Description |
|----------|-------------|
| `predict_metabolizer_status` | Genotype dict to metabolizer phenotype; the same phenotype `alleles.phenotype.classify_phenotype` gives for the diplotype (an allele with no activity value is `"indeterminate"`, never normal) |
| `compute_activity_score` | Sum allele function values into CPIC activity score |
| `classify_metabolizer` | Map activity score to phenotype (PM/IM/NM/RM/UM; CYP2D6 has no RM); a gene CPIC defines no phenotype for, such as CYP1A2, raises `ValueError` |
| `dose_adjustment` | Evidence-based dose adjustment recommendations; the phenotype may be `"poor"`, `"Poor Metabolizer"` or `"PM"` |

### Guideline Annotations

| Function | Description |
|----------|-------------|
| `lookup_drug_gene` | Query CPIC drug-gene pair data |
| `get_dosing_recommendation` | Phenotype-specific dosing guidance |
| `list_actionable_genes` | List genes with CPIC Level A/B evidence |
| `parse_cpic_allele_definitions` | Parse allele definition tables |

### Drug Interactions & Clinical

| Function | Description |
|----------|-------------|
| `predict_drug_interaction` | Predict interactions between drug pairs |
| `polypharmacy_risk` | Assess risk from multiple concurrent medications |
| `cyp_inhibition_prediction` | CYP enzyme inhibition/induction profiling |
| `generate_clinical_report` | Comprehensive pharmacogenomic report generation |
| `export_report` | Export reports in text, HTML, or JSON format |

## Quick Start

```python
from metainformant.pharmacogenomics import predict_metabolizer_status
from metainformant.pharmacogenomics.annotations.cpic import get_dosing_recommendation
from metainformant.pharmacogenomics.clinical.reporting import generate_clinical_report


# Predict metabolizer status from a diplotype string
result = predict_metabolizer_status(
    {"diplotype": "*1/*4"},
    gene="CYP2D6",
)
# result = {"phenotype": "intermediate", "activity_score": 1.0, ...}

# Get dosing recommendation
rec = get_dosing_recommendation(drug="codeine", phenotype="Poor Metabolizer")

# Generate clinical report
report = generate_clinical_report(
    patient_data={"patient_id": "P001"},
    genotypes={"CYP2D6": {"diplotype": "*1/*4"}},
    drugs=["codeine", "tramadol"],
)
```

## Related
- [API Reference](SPEC.md) — Type signatures, error codes, data structures

- [docs/pharmacogenomics/](../../../docs/pharmacogenomics/) - CPIC, ACMG, star allele documentation
- [metainformant.gwas](../gwas/) - GWAS variant data for pharmacogenomic loci
- [metainformant.dna.variation](../dna/variation/) - Variant calling upstream of star allele analysis
