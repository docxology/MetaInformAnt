"""Summarize a tab-separated count table with the MetaInformAnt core API."""

import argparse
from pathlib import Path

from metainformant.core import io
from metainformant.core.data.validation import validate_range

ROOT = Path(__file__).resolve().parent


def summarize(source: Path, destination: Path) -> dict[str, int]:
    if source.resolve() == destination.resolve():
        raise ValueError("Choose a destination distinct from the input")
    counts: dict[str, int] = {}
    for line, row in enumerate(io.read_delimited(source, delimiter="\t"), 2):
        if list(row) != ["label", "count"] or not (label := (row["label"] or "").strip()):
            raise ValueError(f"Expected label and count on line {line}")
        if label in counts:
            raise ValueError(f"Duplicate label on line {line}")
        count = int(row["count"] or "")
        validate_range(count, min_val=0, name=f"count on line {line}")
        counts[label] = count
    if not counts:
        raise ValueError("Expected at least one row")
    summary = {"labels": len(counts), "total": sum(counts.values())}
    io.dump_json(summary, destination, indent=2)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "data/counts.tsv")
    parser.add_argument("--output", type=Path, default=ROOT / "output/summary.json")
    options = parser.parse_args()
    print(summarize(options.input, options.output))
