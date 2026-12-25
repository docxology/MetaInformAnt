"""Tool adapter wiring the existing amalgkit monitor into the MCP registry.

This module exposes the pre-existing
:mod:`metainformant.mcp.tools.amalgkit_monitor` status snapshot as a declarative
MCP tool.  The monitor module itself is imported, never modified.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Mapping

from metainformant.mcp.registry import Tool
from metainformant.mcp.tools import amalgkit_monitor

_DEFAULT_DATA_ROOT = Path(os.environ.get("AMALGKIT_DATA_ROOT", "output/amalgkit"))


def _configured_campaign_root() -> Path:
    """Return the trusted campaign root configured for this MCP server."""
    raw = os.environ.get("AMALGKIT_CAMPAIGN_ROOT") or os.environ.get("AMALGKIT_DATA_ROOT") or str(_DEFAULT_DATA_ROOT)
    return Path(raw).expanduser().resolve()


def _resolve_confined(root: Path, candidate: Path, label: str) -> Path:
    """Resolve ``candidate`` and require it to stay within ``root``."""
    resolved = candidate.expanduser().resolve()
    if resolved != root and root not in resolved.parents:
        raise ValueError(f"{label} must resolve within the configured campaign root")
    return resolved


def _run_amalgkit_monitor(arguments: Mapping[str, Any]) -> dict[str, Any]:
    """Execute the monitor snapshot with validated, confined arguments."""

    campaign_root = _configured_campaign_root()
    raw_root = arguments.get("data_root")
    data_root = _resolve_confined(campaign_root, Path(str(raw_root)), "data_root") if raw_root else campaign_root
    log_file_raw = arguments.get("log_file")
    log_file: Path | None = None
    if log_file_raw:
        log_candidate = Path(str(log_file_raw))
        if not log_candidate.is_absolute():
            log_candidate = data_root / log_candidate
        log_file = _resolve_confined(data_root, log_candidate, "log_file")
    inspect_processes = bool(arguments.get("inspect_processes", False))
    return amalgkit_monitor.build_status(
        data_root=data_root,
        log_file=log_file,
        inspect_processes=inspect_processes,
    )


TOOL = Tool(
    name="amalgkit_monitor",
    description=(
        "Machine-readable operational snapshot of the Amalgkit RNA campaign: "
        "process status, log-derived progress, database-backed cohort readiness "
        "(descriptive only; biological inference always withheld), and system stats."
    ),
    input_schema={
        "type": "object",
        "properties": {
            "data_root": {
                "type": "string",
                "description": (
                    "Campaign data root containing pipeline_progress.db " f"(default: {_DEFAULT_DATA_ROOT})."
                ),
            },
            "log_file": {
                "type": "string",
                "description": "Optional explicit path to the campaign log file.",
            },
            "inspect_processes": {
                "type": "boolean",
                "description": (
                    "Scan the process table for running workflow processes "
                    "(default false; locks and receipts are used instead)."
                ),
            },
        },
        "required": [],
    },
    handler=_run_amalgkit_monitor,
    metadata={"module": "metainformant.mcp.tools.amalgkit_monitor", "read_only": True},
)

TOOLS = [TOOL]
