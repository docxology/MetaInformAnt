"""Durable campaign environment record for quantification tool identity.

A version string does not identify a tool: two Kallisto 0.52.0 builds from
different package channels loaded a frozen index differently (issue #221).
This module records the exact executable bytes behind each producer command,
the platform it runs on, the wrapper chain and the underlying executable (or
an explicit ``unknown``), so a new quantification can reference the environment
that produced it instead of a version label.

The full record is campaign-local and may name the data volume; the compact
summary embedded in a quantification sidecar contains only digests, versions and
platform labels, never paths or credentials.
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import os
import platform as platform_module
import re
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from metainformant.core.utils.hash import sha256_file

SCHEMA = "metainformant.rna.tool_environment.v1"
FILENAME = ".metainformant_environment.json"
SUMMARY_SCHEMA = "metainformant.rna.tool_environment.summary.v1"
_VERSION = re.compile(r"(?<![0-9])([0-9]+(?:\.[0-9]+){1,3}(?:[-+][0-9A-Za-z.-]+)?)")
_VERSION_COMMANDS = {
    "amalgkit": ("version",),
    "kallisto": ("version",),
    "fasterq-dump": ("--version",),
    "prefetch": ("--version",),
    "vdb-validate": ("--version",),
    "pigz": ("--version",),
}
DEFAULT_VERSION_TIMEOUT_SECONDS = 30.0


def portable_path(path: str | Path) -> str:
    """A record-safe path: the home directory is replaced with ``$HOME``; no other rewriting."""

    resolved = Path(path)
    try:
        home = Path.home().resolve()
        resolved = resolved.resolve()
        if resolved.is_relative_to(home):
            return "$HOME/" + resolved.relative_to(home).as_posix()
    except (OSError, ValueError):
        pass
    return str(resolved)


def _digest(path: Path) -> str | None:
    try:
        return sha256_file(path)
    except OSError:
        return None


def _platform_record() -> dict[str, str]:
    return {
        "system": platform_module.system(),
        "machine": platform_module.machine(),
        "release": platform_module.release(),
        "python": platform_module.python_version(),
    }


def _version_of(tool: str, executable: Path, *, timeout: float) -> tuple[str | None, str]:
    arguments = _VERSION_COMMANDS.get(tool)
    if arguments is None:
        return None, "no version probe"
    try:
        completed = subprocess.run(
            [str(executable), *arguments],
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
            stdin=subprocess.DEVNULL,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        return None, f"version probe failed: {type(error).__name__}"
    match = _VERSION.search(f"{completed.stdout}\n{completed.stderr}")
    if completed.returncode != 0 or match is None:
        return None, f"version probe exit {completed.returncode}"
    return match.group(1), "reported"


def _conda_package(tool: str, executable: Path) -> dict[str, Any] | None:
    candidates: list[Path] = []
    prefix = os.environ.get("CONDA_PREFIX")
    if prefix:
        candidates.append(Path(prefix))
    for parent in executable.parents:
        if parent.name == "bin":
            candidates.append(parent.parent)
    for prefix_path in candidates:
        metadata = prefix_path / "conda-meta"
        if not metadata.is_dir():
            continue
        for path in sorted(metadata.glob(f"{tool}-*.json")):
            try:
                payload = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError, UnicodeDecodeError):
                continue
            if not isinstance(payload, dict) or payload.get("name") != tool:
                continue
            channel = str(payload.get("channel") or "")
            return {
                "source": "conda",
                "name": tool,
                "version": str(payload.get("version") or "") or None,
                "build": str(payload.get("build") or "") or None,
                "build_string": str(payload.get("build_string") or "") or None,
                "channel": channel or None,
            }
    return None


def _homebrew_package(tool: str, executable: Path) -> dict[str, Any] | None:
    parts = executable.parts
    if "Cellar" not in parts:
        return None
    position = parts.index("Cellar")
    if len(parts) <= position + 2:
        return None
    return {
        "source": "homebrew",
        "name": parts[position + 1],
        "version": parts[position + 2],
        "build": None,
        "channel": "homebrew",
    }


def _python_distribution(tool: str) -> dict[str, Any] | None:
    if tool != "amalgkit":
        return None
    try:
        distribution = importlib.metadata.distribution(tool)
    except importlib.metadata.PackageNotFoundError:
        return None
    revision: str | None = None
    requested: str | None = None
    try:
        direct_url = json.loads(distribution.read_text("direct_url.json") or "{}")
    except (OSError, ValueError, TypeError, UnicodeDecodeError):
        direct_url = {}
    vcs_info = direct_url.get("vcs_info") if isinstance(direct_url, dict) else None
    if isinstance(vcs_info, dict):
        revision = vcs_info.get("commit_id") if isinstance(vcs_info.get("commit_id"), str) else None
        requested = vcs_info.get("requested_revision") if isinstance(vcs_info.get("requested_revision"), str) else None
    return {
        "source": "python-distribution",
        "name": tool,
        "version": distribution.version,
        "build": None,
        "channel": "pypi-vcs" if revision else "pypi",
        "revision": revision,
        "requested_revision": requested,
    }


def _package_identity(tool: str, executable: Path) -> dict[str, Any]:
    return (
        _conda_package(tool, executable)
        or _homebrew_package(tool, executable)
        or _python_distribution(tool)
        or {"source": "unknown", "name": tool, "version": None, "build": None, "channel": None}
    )


def _symlink_chain(invoked: Path) -> list[str]:
    chain: list[str] = []
    current = invoked
    for _ in range(16):
        if not current.is_symlink():
            break
        chain.append(portable_path(current))
        try:
            target = os.readlink(current)
        except OSError:
            break
        current = Path(target) if os.path.isabs(target) else current.parent / target
    return chain


def _script_underlying(text: str, *, search_path: str | None) -> dict[str, Any]:
    """The executable a wrapper script explicitly hands control to, or an explicit unknown."""

    for line in text.splitlines():
        match = re.match(r"\s*exec\s+(?:--\s+)?(?P<command>\S+)", line)
        if match is None:
            continue
        raw = match.group("command").strip("'\"")
        if not raw or "$" in raw or raw in {"exec", "command"}:
            return {"status": "unknown", "reason": "wrapper does not name a static executable"}
        candidate = Path(raw).expanduser()
        found: Path | None = None
        if candidate.is_absolute() or candidate.parent != Path("."):
            if candidate.is_file():
                found = candidate
        else:
            resolved = shutil.which(raw, path=search_path)
            if resolved:
                found = Path(resolved)
        if found is None:
            return {"status": "unknown", "reason": "named executable is not resolvable", "name": Path(raw).name}
        try:
            resolved_target = found.resolve(strict=True)
        except OSError:
            resolved_target = found.absolute()
        return {
            "status": "identified",
            "name": resolved_target.name,
            "path": portable_path(resolved_target),
            "sha256": _digest(resolved_target),
        }
    return {"status": "unknown", "reason": "wrapper does not hand control to one executable"}


def describe_executable(
    tool: str,
    *,
    search_path: str | None = None,
    version_timeout: float = DEFAULT_VERSION_TIMEOUT_SECONDS,
) -> dict[str, Any]:
    """Describe one resolved executable: bytes, version, wrapper chain and package source."""

    resolved = shutil.which(tool, path=search_path)
    if resolved is None:
        return {
            "tool": tool,
            "status": "missing",
            "resolved_path": None,
            "sha256": None,
            "size": None,
            "kind": None,
            "version": None,
            "version_source": "executable not found",
            "wrapper": None,
            "underlying": {"status": "unknown", "reason": "executable not found on PATH"},
            "package": {"source": "unknown", "name": tool, "version": None, "build": None, "channel": None},
        }
    invoked = Path(resolved)
    try:
        target = invoked.resolve(strict=True)
    except OSError:
        target = invoked.absolute()
    try:
        raw = target.read_bytes()
    except OSError:
        raw = b""
    digest = hashlib.sha256(raw).hexdigest() if raw else _digest(target)
    links = _symlink_chain(invoked)
    try:
        text = target.read_text(encoding="utf-8", errors="ignore")
    except OSError:
        text = ""
    has_shebang = raw.startswith(b"#!")
    interpreter_argv = shlex.split(text.splitlines()[0][2:].strip()) if has_shebang and text else []
    interpreter = interpreter_argv[0] if interpreter_argv else None
    if interpreter is not None and Path(interpreter).name == "env" and len(interpreter_argv) > 1:
        # ``#!/usr/bin/env python3``: record the runtime that actually runs the
        # wrapper, not the ``env`` dispatcher.
        interpreter = interpreter_argv[1]
    resolved_interpreter = shutil.which(interpreter, path=search_path) if interpreter else None
    script_detail = {
        "kind": "script",
        "path": portable_path(invoked),
        "sha256": digest,
        "interpreter": {
            "name": Path(interpreter).name if interpreter else None,
            "path": portable_path(resolved_interpreter) if resolved_interpreter else None,
            "sha256": _digest(Path(resolved_interpreter)) if resolved_interpreter else None,
        },
    }
    underlying: dict[str, Any]
    wrapper: dict[str, Any] | None
    if links:
        # The invoked path is the wrapper; the resolved target is the executable
        # identity. A target that is itself a script keeps its interpreter and
        # (when statically discoverable) its exec target as nested detail.
        wrapper = {
            "kind": "symlink_chain",
            "invoked_path": portable_path(invoked),
            "links": links,
            "sha256": digest,
        }
        underlying = {
            "status": "identified",
            "name": target.name,
            "path": portable_path(target),
            "sha256": digest,
        }
        if has_shebang:
            underlying["script"] = {
                "interpreter": script_detail["interpreter"],
                "exec_target": _script_underlying(text, search_path=search_path),
            }
    elif has_shebang:
        wrapper = script_detail
        underlying = _script_underlying(text, search_path=search_path)
    else:
        wrapper = None
        underlying = {"status": "not_a_wrapper"}
    version, version_source = _version_of(tool, target, timeout=version_timeout)
    return {
        "tool": tool,
        "status": "resolved",
        "resolved_path": portable_path(target),
        "invoked_path": portable_path(invoked),
        "sha256": digest,
        "size": len(raw) if raw else None,
        "kind": "script" if has_shebang else "binary",
        "version": version,
        "version_source": version_source,
        "wrapper": wrapper,
        "underlying": underlying,
        "package": _package_identity(tool, target),
    }


def _default_tools() -> Sequence[str]:
    from metainformant.rna.engine.preflight import PRODUCER_TOOLS

    return PRODUCER_TOOLS


def build_environment_record(
    tools: Iterable[str] | None = None,
    *,
    search_path: str | None = None,
    version_timeout: float = DEFAULT_VERSION_TIMEOUT_SECONDS,
) -> dict[str, Any]:
    """Build a content-deterministic record of the producer environment (no wall clock)."""

    names = tuple(dict.fromkeys(tools)) if tools is not None else tuple(_default_tools())
    return {
        "schema": SCHEMA,
        "platform": _platform_record(),
        "executable_search_path": [
            portable_path(item)
            for item in (
                search_path if search_path is not None else os.environ.get("PATH", "")
            ).split(os.pathsep)
            if item
        ],
        "tools": {
            name: describe_executable(name, search_path=search_path, version_timeout=version_timeout)
            for name in sorted(names)
        },
    }


def environment_record_digest(record: Mapping[str, Any]) -> str:
    """The canonical SHA-256 of a complete environment record."""

    payload = json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def compact_environment_summary(record: Mapping[str, Any]) -> dict[str, Any]:
    """The path-free, credential-free environment identity embedded in quantification sidecars."""

    tools: dict[str, Any] = {}
    for name, identity in sorted((record.get("tools") or {}).items()):
        if not isinstance(identity, dict):
            continue
        package = identity.get("package") if isinstance(identity.get("package"), dict) else {}
        tools[name] = {
            "sha256": identity.get("sha256"),
            "version": identity.get("version"),
            "kind": identity.get("kind"),
            "package_source": package.get("source"),
            "package_version": package.get("version"),
            "package_build": package.get("build"),
        }
    platform_record = record.get("platform") if isinstance(record.get("platform"), dict) else {}
    return {
        "schema": SUMMARY_SCHEMA,
        "platform": platform_record.get("system"),
        "machine": platform_record.get("machine"),
        "tools": tools,
    }


def _durable_write(destination: Path, payload: bytes) -> None:
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.name}.", suffix=".tmp", dir=destination.parent
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, destination)
        directory = os.open(destination.parent, os.O_RDONLY)
        try:
            os.fsync(directory)
        finally:
            os.close(directory)
    finally:
        temporary.unlink(missing_ok=True)


def environment_record_path(data_root: Path | str) -> Path:
    return Path(data_root) / FILENAME


def write_environment_record(data_root: Path | str, record: Mapping[str, Any]) -> Path:
    """Atomically and durably write the campaign environment record."""

    destination = environment_record_path(data_root)
    destination.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(record, indent=2, sort_keys=True) + "\n"
    _durable_write(destination, payload.encode("utf-8"))
    return destination


def read_environment_record(data_root: Path | str) -> dict[str, Any] | None:
    """Read a campaign environment record, or ``None`` when it is absent or malformed."""

    try:
        payload = json.loads(environment_record_path(data_root).read_text(encoding="utf-8"))
    except (OSError, ValueError, UnicodeDecodeError):
        return None
    if not isinstance(payload, dict):
        return None
    return payload if payload.get("schema") == SCHEMA else None


def write_campaign_environment_record(
    data_root: Path | str,
    *,
    tools: Iterable[str] | None = None,
    search_path: str | None = None,
) -> tuple[dict[str, Any], Path]:
    """Build and persist the environment record for a campaign data root."""

    record = build_environment_record(tools, search_path=search_path)
    return record, write_environment_record(data_root, record)


def executable_summary(record: Mapping[str, Any] | None, tool: str = "amalgkit") -> str | None:
    """The executable digest used in failure signatures, or ``None`` without a record."""

    if not record:
        return None
    identity = (record.get("tools") or {}).get(tool)
    if isinstance(identity, dict) and isinstance(identity.get("sha256"), str):
        return str(identity["sha256"])
    return None
