"""Evidence contracts for the public MetaInformAnt modules."""

import math
import re
from urllib.parse import urlsplit

# These are acquisition requirements, not claims of analytical use.
DOMAINS = {
    "dna": "Assembly accession and version, assembly span, composition, specimen voucher",
    "ecology": "Site and sampling effort, abundance, diet and nesting habitat",
    "epigenome": "Dataset accession, tissue, caste, mark and assay summary",
    "eqtl": "Published association summary, population, coordinate build and study",
    "gwas": "Study accession, phenotype definition, population and reported sample size",
    "life_events": "Colony or individual event, age bounds, duration unit and censoring",
    "longread": "Run and specimen identifiers, platform and length distribution summary",
    "metabolomics": "Study, analyte, matrix, normalization and concentration unit",
    "metagenomics": "Community study accession, host voucher, sampled compartment and diversity summary",
    "networks": "Observed interaction counts, nodes, observation interval and network definition",
    "ontology": "Taxonomic checklist, concept identifiers and controlled vocabulary",
    "phenotype": "Caste, stage, measurement protocol, trait and unit",
    "popgen": "Population identifier, geographic extent and published diversity summary",
    "protein": "Proteome accession, tissue and protein annotation summary",
    "rna": "Expression study accession, tissue, caste and reported assay summary",
    "singlecell": "Atlas accession, tissue, donor, cell class and annotation version",
    "spatial": "Georeferenced specimen, coordinate uncertainty, date or polygon authority",
    "structural_variants": "Study, reference build, population and published variant counts",
}
SERVICES = {
    "core": "Release provenance, data exchange and atomic publication",
    "information": "Diversity of categorical states in a documented cohort",
    "math": "Rank correlation on shared species",
    "mcp": "Tool interface, no independent observations",
    "menu": "Interactive navigation, no independent observations",
    "ml": "Requires defined targets, adequate independent groups and evaluation design",
    "multiomics": "Feature summaries aligned by species and study context",
    "quality": "Integrity and distribution checks",
    "simulation": "Model outputs must be separated from observed values",
    "visualization": "Figures and reports derived from recorded evidence",
    "pharmacogenomics": "Clinical drug-response annotations fall outside this ant atlas",
}
HEADERS = ("id", "taxon", "domain", "trait", "value", "unit", "kind", "grain", "entity", "context", "reference")
BACKBONES = {"antwiki", "checklist"}


def validate_observation(row):
    if any(not row[key].strip() or row[key] != row[key].strip() for key in HEADERS):
        raise ValueError("Blank or padded observation field")
    if row["domain"] not in DOMAINS:
        raise ValueError("Expected a biological domain")
    if not re.fullmatch("[a-z][a-z0-9_]*", row["trait"]):
        raise ValueError("Use a stable lowercase trait identifier")
    if row["grain"] not in {"species", "population", "colony", "individual", "sample", "site", "study", "assembly"}:
        raise ValueError("Unexpected observation grain")
    ref = urlsplit(row["reference"])
    if ref.scheme != "https" or not ref.hostname or ref.username is not None:
        raise ValueError("Expected an HTTPS citation without credentials")
    kind = row["kind"]
    if kind == "numeric":
        if not re.fullmatch(
            r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", row["value"]
        ) or not math.isfinite(float(row["value"])):
            raise ValueError("Expected a finite numeric measurement")
    elif kind not in {"category", "accession"} or row["unit"] != "1":
        raise ValueError("Use numeric with units, or category/accession with unit 1")
