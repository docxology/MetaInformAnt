#!/usr/bin/env python3
"""Inventory the example scripts and verify their compressed JSONL export.

This offline orchestration example compares files on disk with the dependency
manifest. It reads script names without executing the scripts or analyzing data.

Usage:
    uv run python examples/integration/example_complete_workflow.py

Output:
    output/examples/integration/example_inventory.jsonl.gz
    output/examples/integration/complete_workflow.json
"""

from __future__ import annotations

from pathlib import Path

from metainformant.core.io import io
from metainformant.core.utils import logging


def main() -> None:
    """Compare the example tree with the manifest and report observed counts."""
    logger = logging.get_logger(__name__)
    examples = Path(__file__).resolve().parents[1]
    manifest = io.load_json(examples / "dependencies.json")["example_dependencies"]
    scripts = sorted(path.relative_to(examples).as_posix() for path in examples.rglob("example_*.py") if path.is_file())
    if not scripts:
        raise ValueError("No example scripts found")

    inventory = [
        {
            "script": name,
            "listed": name in manifest,
            "required": manifest.get(name, {}).get("required", []),
        }
        for name in scripts
    ]
    output_dir = Path("output/examples/integration")
    export = output_dir / "example_inventory.jsonl.gz"
    io.write_jsonl(inventory, export)
    restored = list(io.read_jsonl(export))
    if restored != inventory:
        raise ValueError("The exported inventory differs from the discovered scripts")
    logger.info("Verified %d records in %s", len(restored), export)

    report = {
        "example": Path(__file__).stem,
        "domain": "integration",
        "results": {
            "scope": "example file inventory only",
            "script_count": len(restored),
            "manifest_entries": len(manifest),
            "unlisted_scripts": [row["script"] for row in restored if not row["listed"]],
            "missing_scripts": sorted(set(manifest).difference(scripts)),
            "inventory": export.name,
            "inventory_bytes": export.stat().st_size,
        },
    }
    destination = output_dir / "complete_workflow.json"
    io.dump_json(report, destination, indent=2)
    print(f"Verified {len(restored)} example paths. Inventory report saved to {destination}")


if __name__ == "__main__":
    main()
