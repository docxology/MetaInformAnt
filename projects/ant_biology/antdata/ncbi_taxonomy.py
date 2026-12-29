"""Export the complete Formicidae subtree of an installed Taxoniq index offline."""

import csv
import os
import tempfile
from importlib.metadata import version
from pathlib import Path

HEADERS = ("tax_id", "name", "rank", "parent_id", "subfamily", "index_version")


def export_subtree(destination):
    """Write taxonomic nodes, including unnamed ranks and provisional labels."""
    import taxoniq

    if destination.exists():
        raise FileExistsError("Choose a new taxonomy file")
    destination.parent.mkdir(exist_ok=True, parents=True)
    root = taxoniq.Taxon(tax_id=36668)
    if root.scientific_name != "Formicidae" or root.rank.name != "family":
        raise ValueError("Unexpected NCBI family root")
    release = version("ncbi-taxon-db")
    seen = set()
    pending = [(root, None, "")]
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        path = Path(tmp) / "nodes.tsv"
        with path.open("w", encoding="utf8", newline="") as f:
            out = csv.writer(f, delimiter="\t", lineterminator="\n")
            out.writerow(HEADERS)
            while pending:
                node, parent, subfamily = pending.pop()
                if node.tax_id in seen or (parent and node.parent.tax_id != parent):
                    raise ValueError("Inconsistent NCBI hierarchy")
                seen.add(node.tax_id)
                if node.rank.name == "subfamily":
                    subfamily = node.scientific_name
                out.writerow([node.tax_id, node.scientific_name, node.rank.name, parent, subfamily, release])
                try:
                    children = node.child_nodes
                except taxoniq.NoValue:
                    children = []
                pending.extend((child, node.tax_id, subfamily) for child in sorted(children, key=lambda x: -x.tax_id))
        if len(seen) < 2:
            raise ValueError("Empty family subtree")
        os.replace(path, destination)
    return dict(nodes=len(seen), index_version=release)
