"""Select the GitHub Actions test matrix for a dispatch or normal full run."""

from __future__ import annotations

import json
import sys


def select_matrix(selection: str) -> dict[str, list[dict[str, str]]]:
    """Return the requested jobs, with the full matrix for automatic runs."""
    rows = [
        {"os": os, "python-version": version, "test-type": "fast"}
        for os in ("ubuntu-latest", "macos-latest")
        for version in ("3.14", "3.15")
    ]
    rows.extend(
        {"os": "ubuntu-latest", "python-version": "3.14", "test-type": test_type}
        for test_type in ("network", "external", "all")
    )
    if selection != "all":
        rows = [row for row in rows if row["test-type"] == selection]
    if not rows:
        raise ValueError(f"Unknown test selection: {selection}")
    return {"include": rows}


if __name__ == "__main__":
    print(json.dumps(select_matrix(sys.argv[1])))
