"""Normalize curated GenArk assembly, hub and annotation summaries by accession."""

import csv
import re
import tempfile
from datetime import date
from decimal import Decimal
from pathlib import Path

from .domains import HEADERS
from .sources import binomial

ROOT = "https://hgdownload.gi.ucsc.edu/hubs/invertebrate/"
METRICS = {
    "sequences": ("dna", "count", "asmStats"),
    "span_bp": ("dna", "bp", "asmStats"),
    "gaps": ("dna", "count", "asmStats"),
    "unknown_bp": ("dna", "bp", "asmStats"),
    "masked_percent": ("dna", "percent", "asmStats"),
    "refseq_items": ("rna", "count", "trackData"),
    "gc_percent": ("dna", "percent", "trackData"),
    "gc_coverage": ("dna", "percent", "trackData"),
    "repeat_percent": ("dna", "percent", "trackData"),
}
LINKS = {"assembly": r"GC[AF]_\d{9}\.[1-9]\d*", "biosample": r"SAM[NED][A-Z]?\d+", "bioproject": r"PRJ[NED][A-Z]\d+"}
COLUMNS = {"taxon", "assembly_date", "selected", *LINKS, *METRICS}


def validate(row):
    """Validate the joined row before emitting any of its observations."""
    if set(row) != COLUMNS or any(not x or x.strip() != x for x in row.values()):
        raise ValueError("Missing or padded GenArk fields")
    if row["taxon"] != binomial(row["taxon"]) or row["selected"] not in ("0", "1"):
        raise ValueError("Expected a canonical binomial and a 0/1 selection")
    if date.fromisoformat(row["assembly_date"]).isoformat() != row["assembly_date"]:
        raise ValueError("Use an ISO calendar date")
    for key, pattern in LINKS.items():
        if not re.fullmatch(pattern, row[key]):
            raise ValueError(f"Invalid {key}")
    for key, (_, unit, _) in METRICS.items():
        value = row[key]
        if value == "n/a" and METRICS[key][2] == "trackData":
            continue
        if unit == "percent":
            if not re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", value) or Decimal(value) > 100:
                raise ValueError(f"Invalid percentage for {key}")
        elif not re.fullmatch("[0-9]+", value):
            raise ValueError(f"Expected nonnegative integer for {key}")
    span = int(row["span_bp"])
    if not 0 < int(row["sequences"]) <= span or not int(row["gaps"]) <= int(row["unknown_bp"]) <= span:
        raise ValueError("Inconsistent assembly lengths or counts")
    if (row["gc_percent"] == "n/a") != (row["gc_coverage"] == "n/a"):
        raise ValueError("GC and its coverage must be reported together")


def project(row):
    accession = row["assembly"]
    for key in [*LINKS, *METRICS]:
        if row[key] == "n/a":
            continue
        link = key in LINKS
        domain, unit, page = METRICS.get(key, ("dna", "1", "index"))
        # Keep every assembly. Only explicitly chosen measurements are projected to species.
        for grain in ["assembly", "species"] if row["selected"] == "1" and not link else ["assembly"]:
            context = "GenArk selected reference proxy" if grain == "species" else "GenArk assembly metadata"
            yield [
                f"{accession}-{grain}-{key}",
                row["taxon"],
                domain,
                key,
                row[key],
                unit,
                "accession" if link else "numeric",
                grain,
                accession,
                context,
                ROOT + page + ".html",
                row["assembly_date"],
                row["selected"],
                row["biosample"],
                row["bioproject"],
            ]


def convert(source, directory):
    """Create a fresh import directory atomically from a curated UTF-8 TSV."""
    if directory.exists():
        raise FileExistsError("Choose a new assembly directory")
    directory.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    chosen = set()
    samples = {}
    count = 0
    with tempfile.TemporaryDirectory(dir=directory.parent) as tmp, source.open(encoding="utf-8-sig", newline="") as f:
        stage = Path(tmp) / "result"
        stage.mkdir()
        rows = csv.DictReader(f, delimiter="\t", strict=True)
        if set(rows.fieldnames or []) != COLUMNS or len(rows.fieldnames) != len(COLUMNS):
            raise ValueError("Expected one column per GenArk field")
        with (stage / "observations.tsv").open("w", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow([*HEADERS, "assembly_date", "selected", "biosample", "bioproject"])
            for row in rows:
                validate(row)
                taxon = row["taxon"]
                if row["assembly"] in seen:
                    raise ValueError("Duplicate assembly accession")
                if samples.setdefault(row["biosample"], taxon) != taxon:
                    raise ValueError("Conflicting taxa for a BioSample")
                seen.add(row["assembly"])
                if row["selected"] == "1":
                    if taxon in chosen:
                        raise ValueError("Multiple selections for one taxon")
                    chosen.add(taxon)
                for record in project(row):
                    writer.writerow(record)
                    count += 1
        if not count:
            raise ValueError("Empty assembly file")
        stage.rename(directory)
    return dict(assemblies=len(seen), selected=len(chosen), rows=count)
