"""Security regression tests for the 2026-12-24 deep audit monitor findings."""

from __future__ import annotations

from pathlib import Path

import pytest

from metainformant.mcp.tool_adapters import _run_amalgkit_monitor
from metainformant.mcp.tools import amalgkit_monitor


def test_build_status_rejects_log_outside_data_root(tmp_path: Path) -> None:
    root = tmp_path / "campaign"
    root.mkdir()
    outside = tmp_path / "outside.log"
    outside.write_text("[1/2] x\n", encoding="utf-8")
    with pytest.raises(ValueError, match="data_root"):
        amalgkit_monitor.build_status(data_root=root, log_file=outside, inspect_processes=False)


def test_build_status_rejects_log_traversal_and_symlink_escape(tmp_path: Path) -> None:
    root = tmp_path / "campaign"
    root.mkdir()
    outside = tmp_path / "outside.log"
    outside.write_text("[1/2] x\n", encoding="utf-8")
    with pytest.raises(ValueError):
        amalgkit_monitor.build_status(data_root=root, log_file=root / ".." / "outside.log", inspect_processes=False)
    link = root / "escape.log"
    link.symlink_to(outside)
    with pytest.raises(ValueError):
        amalgkit_monitor.build_status(data_root=root, log_file=link, inspect_processes=False)


def test_adapter_confines_data_root_and_log_to_configured_root(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    campaign = tmp_path / "campaign"
    nested = campaign / "sub"
    nested.mkdir(parents=True)
    outside = tmp_path / "elsewhere"
    outside.mkdir()
    log = nested / "run.log"
    log.write_text("[4/5] SRR4\n", encoding="utf-8")
    escape = nested / "escape.log"
    escape.symlink_to(tmp_path / "secret.log")
    monkeypatch.setenv("AMALGKIT_CAMPAIGN_ROOT", str(campaign))

    # Nested root and relative log within it are allowed.
    snapshot = _run_amalgkit_monitor({"data_root": str(nested), "log_file": "run.log", "inspect_processes": False})
    assert snapshot["progress"]["processed"] == 4

    # Absolute root outside configured root, traversal, and symlink escapes are rejected.
    with pytest.raises(ValueError):
        _run_amalgkit_monitor({"data_root": str(outside), "inspect_processes": False})
    with pytest.raises(ValueError):
        _run_amalgkit_monitor({"data_root": str(campaign / ".." / "elsewhere"), "inspect_processes": False})
    with pytest.raises(ValueError):
        _run_amalgkit_monitor({"data_root": str(nested), "log_file": str(tmp_path / "secret.log")})
    with pytest.raises(ValueError):
        _run_amalgkit_monitor({"data_root": str(nested), "log_file": "../outside.log"})
    with pytest.raises(ValueError):
        _run_amalgkit_monitor({"data_root": str(nested), "log_file": str(escape)})


def test_process_inspection_is_opt_in_and_sanitized(tmp_path: Path) -> None:
    root = tmp_path / "campaign"
    root.mkdir()
    snapshot = amalgkit_monitor.build_status(data_root=root)
    assert snapshot["process"] == {"scanned": False, "running": None, "pid": None}
    status = amalgkit_monitor.get_process_status()
    assert "cmd" not in status
    if status.get("running"):
        assert "executable" in status and "arg_count" in status
