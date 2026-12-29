"""Read historical AntWiki Cargo page exports without activating a backbone."""

import csv
import html
import json
import tempfile
from collections import Counter
from pathlib import Path
from urllib.parse import urlsplit

from .domains import HEADERS
from .sources import binomial
from .store import fingerprint

MONTHS = set("Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split())


def exact(page):
    """Require a canonical page name and concordant, unqualified species fields."""
    name = page["Page"]
    return (
        binomial(name) == name
        and page.get("TaxonName_Species") == name
        and page.get("TaxonName_Genus") == name.split()[0]
        and not any(
            page.get(k)
            for k in ("TaxonName_Subspecies", "TaxonName_ClassificationStatus", "FossilOccurrence_Formation")
        )
    )


def values(item):
    if isinstance(item, list):
        for x in item:
            yield from values(x)
    elif item is not None and str(item).strip():
        yield str(item).strip()


def summaries(page):
    """Report only observed summaries. Leave polymorphism and missing values uncollapsed."""
    for field, domain, trait in [
        ("Karyotype_Haploid", "dna", "haploid_count"),
        ("Karyotype_Diploid", "dna", "diploid_count"),
        ("WorkerMorphology_AntennalSegmentCount", "phenotype", "worker_segments"),
    ]:
        counts = set(values(page.get(field)))
        if len(counts) == 1:
            value = counts.pop()
            if value.isascii() and value.isdigit() and int(value) > 0:
                yield domain, trait, int(value), "count", "Unique recorded value in " + field
    months = set(values(page.get("FlightMonth_Month")))
    if months and months <= MONTHS:
        yield "life_events", "flight_months", len(months), "months", "Distinct reported flight months across localities"
    associates = {v for v in values(page.get("Associate_AssociateTaxon")) if binomial(v) == v}
    if associates:
        yield (
            "networks",
            "associate_labels",
            len(associates),
            "labels",
            "Distinct reported binomial associate names on a page",
        )


def documentation(page):
    """Count positive documentation signals independently of row alignment and taxon identity."""
    for field, domain, trait, context in [
        ("Associate_Source", "networks", "associate_sources", "Distinct nonblank source fields for associates"),
        ("TypeSpecimen_Country", "spatial", "type_countries", "Distinct reported type country fields"),
        ("TypeSpecimen_Institution", "ontology", "type_institutions", "Distinct type repository labels"),
        ("TypeSpecimen_PublishedName", "ontology", "type_names", "Distinct published names on type records"),
    ]:
        labels = {" ".join(html.unescape(text).split()) for text in values(page.get(field))}
        labels.discard("")
        if labels:
            yield domain, trait, len(labels), "labels", context


def convert(source, destination, reference, *, include_documentation=False):
    """Create a private TSV and receipt in a fresh directory. Never infer accepted names."""
    url = urlsplit(reference)
    if url.scheme != "https" or not url.hostname or url.username is not None or url.query or url.fragment:
        raise ValueError("Use a stable HTTPS citation without credentials or query")
    if destination.exists():
        raise FileExistsError("Choose a fresh destination")
    digest = fingerprint(source)
    data = json.loads(source.read_text(encoding="utf-8-sig"))
    pages = data.get("antwiki") if isinstance(data, dict) else None
    if not isinstance(pages, list) or not pages or digest != fingerprint(source):
        raise ValueError("Expected a stable nonempty antwiki page array")
    by_name = {}
    for page in pages:
        name = page.get("Page") if isinstance(page, dict) else None
        if not isinstance(name, str) or not name.strip() or name in by_name:
            raise ValueError("Missing or duplicate page")
        by_name[name] = page
    destination.parent.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    eligible = 0
    with tempfile.TemporaryDirectory(dir=destination.parent) as temp:
        stage = Path(temp) / "cargo"
        stage.mkdir()
        path = stage / "observations.tsv"
        with path.open("w", encoding="utf8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(HEADERS)
            for name, page in sorted(by_name.items()):
                if not exact(page):
                    continue
                eligible += 1
                rows = list(summaries(page))
                if include_documentation:
                    rows.extend(documentation(page))
                for domain, trait, value, unit, context in rows:
                    key = name.replace(" ", "_") + "-" + trait + "-taxon"
                    writer.writerow(
                        [key, name, domain, trait, value, unit, "numeric", "species", name, context, reference]
                    )
                    counts[trait] += 1
        result = dict(
            pages=len(pages),
            eligible=eligible,
            traits=dict(counts),
            rows=sum(counts.values()),
            source_sha256=digest,
            sha256=fingerprint(path),
            reference=reference,
        )
        if include_documentation:
            result["include_documentation"] = True
        (stage / "manifest.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
        stage.rename(destination)
    return result
