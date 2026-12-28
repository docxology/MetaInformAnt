"""Connect a curated literature index to general-purpose MetaInformAnt methods."""

from __future__ import annotations

import hashlib
import re
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import urlsplit

from report import plot_coverage, render

import metainformant as mi
from metainformant.core import io
from metainformant.core.io.atomic import atomic_write
from metainformant.ecology import species_richness
from metainformant.information.metrics.core.syntactic import shannon_entropy_from_counts
from metainformant.networks.analysis.graph_core import create_network, get_network_summary
from metainformant.ontology.core.types import Ontology, Term

FIELDS = ["id", "taxon", "rank", "evidence", "topics", "finding", "source"]
GROUPS = {
    "Communities": ["Abundance", "Biogeography", "Conservation", "Invasions", "Mutualism"],
    "Form and history": ["Evolution", "Morphology", "Taxonomy", "Thermoregulation"],
    "Colony life": ["Collective action", "Construction", "Nutrition", "Social roles"],
    "Behavior": ["Communication", "Foraging", "Movement", "Navigation"],
}
METHODS = {
    "core": "TSV input and atomic JSON, JSONL and table output",
    "ecology": "Count distinct represented species labels",
    "information": "Shannon entropy of topic assignments in bits",
    "networks": "Summarize the record-to-topic graph",
    "ontology": "Validate topics and recover their parent themes",
    "visualization": "Plot the number of records per topic",
}


def vocabulary() -> Ontology:
    terms = Ontology()
    for parent, topics in GROUPS.items():
        terms.add_term(Term(term_id=parent, name=parent))
        for topic in topics:
            terms.add_term(Term(term_id=topic, name=topic, is_a_parents=[parent]))
    return terms


def records(path: Path) -> list[dict]:
    terms = vocabulary()
    rows = []
    seen = set()
    for line, row in enumerate(io.read_delimited(path, delimiter="\t"), 2):
        if list(row) != FIELDS or not all(value and value.strip() == value for value in row.values()):
            raise ValueError(f"Invalid columns or blank values on line {line}")
        key = row["id"]
        if not re.fullmatch("[a-z][a-z0-9-]*", key) or key in seen:
            raise ValueError(f"Invalid or duplicate ID on line {line}")
        seen.add(key)
        url = urlsplit(row["source"])
        if url.scheme != "https" or not url.hostname or url.username is not None:
            raise ValueError(f"Expected an HTTPS source on line {line}")
        if row["rank"] not in {"genus", "family", "species"}:
            raise ValueError(f"Invalid rank on line {line}")
        if row["rank"] == "species" and not re.fullmatch(r"[A-Z][a-z]+ [a-z]+", row["taxon"]):
            raise ValueError(f"Expected a binomial on line {line}")
        topics = row["topics"].split("|")
        if len(topics) != len(set(topics)) or any(t not in terms.terms or t in GROUPS for t in topics):
            raise ValueError(f"Unknown or repeated topic on line {line}")
        themes = sorted(set().union(*(terms.get_parents(t) for t in topics)))
        rows.append({**row, "topics": topics, "themes": themes})
    if not rows:
        raise ValueError("Empty evidence table")
    return rows


def inventory() -> list[dict]:
    """Exercise the installed public package surface and report analytical use separately."""
    result = []
    for name in sorted(n for n in mi.__all__ if not n.startswith("_")):
        module = getattr(mi, name)
        exports = sorted(getattr(module, "__all__", ()))
        result.append(
            {
                "module": name,
                "status": "applied" if name in METHODS else "inventory",
                "purpose": METHODS.get(name, "Package import and declared exports only"),
                "exports": exports,
            }
        )
    return result


def summarize(rows: list[dict]) -> tuple[dict, list[dict]]:
    species = Counter(row["taxon"] for row in rows if row["rank"] == "species")
    counts = Counter(t for row in rows for t in row["topics"])
    edges = [{"record": row["id"], "topic": t} for row in rows for t in row["topics"]]
    graph = create_network([("record:" + edge["record"], "topic:" + edge["topic"]) for edge in edges])
    network = get_network_summary(graph)
    summary = {
        "records": len(rows),
        "sources": len({row["source"] for row in rows}),
        "represented_species": int(species_richness(list(species.values()))),
        "by_rank": dict(Counter(row["rank"] for row in rows)),
        "by_topic": dict(sorted(counts.items())),
        "topic_entropy_bits": float(shannon_entropy_from_counts(dict(counts))),
        "topic_links": network["n_edges"],
        "graph_nodes": network["n_nodes"],
    }
    return summary, edges


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(source: Path, output: Path) -> Path:
    """Build in a temporary directory and publish the receipt last."""
    output = output.resolve()
    if source.resolve().is_relative_to(output):
        raise ValueError("Keep source data outside the output directory")
    original = digest(source)
    rows = records(source)
    summary, edges = summarize(rows)
    modules = inventory()
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as temp:
        stage = Path(temp)
        io.dump_json(summary, stage / "summary.json", indent=2)
        io.dump_json(modules, stage / "modules.json", indent=2)
        io.write_jsonl(rows, stage / "records.jsonl")
        io.write_delimited(edges, stage / "links.tsv", delimiter="\t")
        plot_coverage(summary["by_topic"], stage / "topics.png")
        with atomic_write(stage / "index.html") as page:
            page.write(render(rows, summary, modules))
        if original != digest(source):
            raise ValueError("Evidence changed during the build")
        files = {file.name: digest(file) for file in sorted(stage.iterdir())}
        io.dump_json(
            {"metainformant": mi.__version__, "input_sha256": original, "outputs": files},
            stage / "manifest.json",
            indent=2,
        )
        for name in [*files, "manifest.json"]:
            (stage / name).replace(output / name)
    return output / "index.html"
