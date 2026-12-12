"""Structured diagnostics for failed producer tool invocations.

Amalgkit reports a failed quantification as a generic ``RuntimeError``; the
progress database therefore saw only a short message and, for a signal exit, an
unclassified return code (issue #220: Kallisto ``SIGABRT``/``-6``). This module
keeps the information that is actually available at the subprocess boundary --
command, return code, termination signal, bounded output, a durable records
path, stage and accession -- so classification never has to infer a cause from
an exit code alone.

A signal exit is described, never interpreted: ``SIGABRT`` is a fact about the
process, not proof that the host or the sample caused it. The circuit breaker
uses repeated matching signatures as corroboration instead.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import os
import re
import signal
import tempfile
import threading
import time
from pathlib import Path
from typing import Any, Mapping, Sequence

SCHEMA = "metainformant.rna.tool_failure.v1"
DEFAULT_MAX_EXCERPT_BYTES = 2048
DEFAULT_MAX_RECORD_BYTES = 8192
DEFAULT_MAX_RECORDS = 200
DEFAULT_MAX_LOG_BYTES = 16 * 1024 * 1024

_MAX_SIGNAL = max(int(item) for item in signal.Signals)
_ERROR_WORDS = (
    "error",
    "exception",
    "failed",
    "failure",
    "fatal",
    "abort",
    "segmentation",
    "no such file",
    "permission denied",
    "could not",
    "cannot ",
    "out of memory",
    "killed",
)
_URL_CREDENTIALS = re.compile(r"(?P<scheme>\b[a-zA-Z][a-zA-Z0-9+.-]*://)(?P<userinfo>[^/\s:@]+):[^/\s@]+@")
_BEARER = re.compile(r"(?i)\b(?:bearer|basic)\s+[A-Za-z0-9._~+/=-]+")
_FLAG_CREDENTIAL = re.compile(
    r"(?i)(?P<flag>--?(?:api[_-]?key|access[_-]?key|secret[_-]?key|token|password|passwd|authorization))"
    r"(?P<sep>=|\s+)(?P<value>\S+)"
)
_KEY_VALUE_CREDENTIAL = re.compile(
    r"(?i)(?<![A-Za-z0-9])(?P<key>password|passwd|passphrase|secret|token|api[_-]?key|access[_-]?key|"
    r"secret[_-]?key|authorization)(?![A-Za-z0-9])\s*(?P<sep>[:=])\s*(?P<value>[^\s,;'\"]+)"
)
_LOG_LOCK = threading.Lock()
_INNER_SIGNAL = re.compile(r"died with <Signals\.(?P<name>SIG[A-Z0-9]+): (?P<number>[0-9]+)>")


def signal_for_returncode(returncode: int | None) -> dict[str, Any] | None:
    """Describe a signal termination carried by a return code, else ``None``.

    ``subprocess`` reports a signal as a negative code (``-6`` for ``SIGABRT``).
    A shell wrapper reports ``128 + signal`` instead (``134``/``139``). Both
    forms are described here; a positive code outside that range is an ordinary
    exit status and is never turned into a signal.
    """

    if not isinstance(returncode, int) or isinstance(returncode, bool) or returncode == 0:
        return None
    if returncode < 0:
        number, source, shell_status = -returncode, "wait_status", None
    elif 128 < returncode <= 128 + _MAX_SIGNAL:
        number, source, shell_status = returncode - 128, "shell_status", returncode
    else:
        return None
    try:
        name = signal.Signals(number).name
    except ValueError:
        name = f"SIG{number}"
    return {
        "number": number,
        "name": name,
        "source": source,
        "shell_status": shell_status,
        "returncode": returncode,
    }


def termination_kind(
    returncode: int | None = None,
    *,
    timed_out: bool = False,
    missing_executable: bool = False,
) -> str:
    """A coarse, non-causal termination kind: success/timeout/missing_executable/signal/nonzero_exit."""

    if timed_out:
        return "timeout"
    if missing_executable:
        return "missing_executable"
    if signal_for_returncode(returncode) is not None:
        return "signal"
    if returncode == 0:
        return "success"
    return "nonzero_exit"


def redact_credentials(text: str) -> str:
    """Remove URL userinfo and common credential values from text.

    Applied to diagnostic excerpts, failure messages and append-only logs, so a
    subprocess echo of an environment variable cannot make credentials durable.
    """

    if not text:
        return text
    value = _URL_CREDENTIALS.sub(lambda match: f"{match.group('scheme')}<redacted>@", text)
    value = _BEARER.sub("<redacted>", value)
    value = _FLAG_CREDENTIAL.sub(lambda match: f"{match.group('flag')}{match.group('sep')}<redacted>", value)
    return _KEY_VALUE_CREDENTIAL.sub(lambda match: f"{match.group('key')}{match.group('sep')}<redacted>", value)


def bounded_text(text: str | None, limit: int = DEFAULT_MAX_EXCERPT_BYTES) -> str:
    """Return ``text`` with at most ``limit`` UTF-8 bytes, keeping its head and tail."""

    if not text:
        return ""
    if limit < 32:
        raise ValueError("bounded text limit must be at least 32 bytes")
    encoded = text.encode("utf-8", "replace")
    if len(encoded) <= limit:
        return text
    marker = f"\n...[truncated {len(encoded) - limit} bytes]...\n"
    marker_bytes = len(marker.encode("utf-8"))
    head_bytes = max(1, int((limit - marker_bytes) * 0.6))
    tail_bytes = max(1, (limit - marker_bytes) - head_bytes)
    head = encoded[:head_bytes].decode("utf-8", "ignore")
    tail = encoded[-tail_bytes:].decode("utf-8", "ignore")
    result = f"{head}{marker}{tail}"
    while len(result.encode("utf-8", "replace")) > limit and tail_bytes > 1:
        tail_bytes -= 1
        result = f"{head}{marker}{encoded[-tail_bytes:].decode('utf-8', 'ignore')}"
    return result


def causal_error_text(text: str | None, limit: int = 400) -> str:
    """The first error-looking line in tool output (or the last nonempty line), redacted and bounded."""

    if not text:
        return ""
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    for line in lines:
        lowered = line.lower()
        if any(word in lowered for word in _ERROR_WORDS):
            return bounded_text(redact_credentials(line), limit)
    return bounded_text(redact_credentials(lines[-1]), limit) if lines else ""


def failure_signature(
    *,
    stage: str,
    executable: str,
    failure_class: str | None,
    returncode: int | None,
    causal: str,
) -> str:
    """A stable signature for corroborating the same failure across independent samples.

    Includes the stage, the executable identity the caller supplies (a hash
    when available, otherwise the command name), the class and the return code.
    The causal text is normalized (paths, accessions and whitespace are
    discarded) so two samples failing the same Kallisto exception corroborate
    each other while unrelated signals do not.
    """

    normalized = re.sub(r"/\S+", "<path>", causal.lower())
    normalized = re.sub(r"\b(?:SRR|ERR|DRR)\d+\b", "<accession>", normalized)
    normalized = re.sub(r"\s+", " ", normalized).strip()
    payload = {
        "stage": stage,
        "executable": executable,
        "failure_class": failure_class,
        "returncode": returncode,
        "causal": normalized,
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def _missing_executable(exception: BaseException | None, command: Sequence[str]) -> bool:
    if not isinstance(exception, FileNotFoundError):
        return False
    filename = getattr(exception, "filename", None)
    return not filename or (command and os.path.basename(str(filename)) == os.path.basename(str(command[0])))


def describe_tool_failure(
    *,
    stage: str,
    accession: str,
    command: Sequence[str],
    returncode: int | None = None,
    exception: BaseException | None = None,
    stdout: str = "",
    stderr: str = "",
    timed_out: bool = False,
    stalled: bool = False,
    timeout_seconds: float | None = None,
    executable_identity: str | None = None,
    log_path: Path | None = None,
    log_dir: Path | None = None,
    record_path: str | None = None,
    max_excerpt_bytes: int = DEFAULT_MAX_EXCERPT_BYTES,
) -> dict[str, Any]:
    """Build a durable, bounded failure record and a message for the progress database.

    The message carries the same markers :func:`metainformant.rna.engine.progress_db.classify_sample_error`
    recognizes, plus ``failure-signature=`` so a later run can corroborate it.
    """

    command = [str(item) for item in command]
    missing = _missing_executable(exception, command)
    signal_info = signal_for_returncode(returncode)
    kind = termination_kind(returncode, timed_out=timed_out, missing_executable=missing)
    if exception is not None and returncode is None and not timed_out and not missing and signal_info is None:
        kind = "exception"
    combined = "\n".join(part for part in (stdout or "", stderr or "") if part)
    if exception is not None and not combined:
        combined = f"{type(exception).__name__}: {exception}"
    causal = causal_error_text(combined, min(400, max_excerpt_bytes))
    executable = executable_identity or (command[0] if command else "unknown")
    signature = failure_signature(
        stage=stage,
        executable=executable,
        failure_class=None,
        returncode=returncode,
        causal=causal,
    )
    log_ref: str | None = None
    if log_path is not None:
        try:
            log_ref = Path(log_path).resolve().relative_to(Path(log_dir).resolve()).as_posix()
        except (OSError, ValueError):
            log_ref = Path(log_path).name
    if missing:
        prefix = f"[Errno {getattr(exception, 'errno', None) or 2}] No such file or directory: '{command[0]}'"
    elif timed_out:
        label = "Quant stalled" if stalled else "Quant timeout"
        duration = f" after {timeout_seconds:g}s" if timeout_seconds is not None else ""
        prefix = f"{label}{duration}"
    elif signal_info is not None:
        details = f"return code {returncode}"
        if signal_info["shell_status"] is not None:
            details = f"shell status {signal_info['shell_status']}, {details}"
        prefix = f"command terminated by signal {signal_info['name']} ({details})"
    elif returncode is not None and returncode != 0:
        prefix = f"command exited with code {returncode}"
    elif exception is not None:
        prefix = f"exception: {type(exception).__name__}: {exception}"
    else:
        prefix = "command failed"

    stage_label = "Quantification" if stage == "quant" else stage.capitalize()
    parts = [
        f"{stage_label} Failed: {prefix}",
        f"stage={stage}",
        f"accession={accession}",
        f"failure-kind={kind}",
        f"failure-signature={signature}",
    ]
    if causal:
        parts.append(f"error={causal}")
    if record_path:
        parts.append(f"diagnostics={record_path}")
    if log_ref:
        parts.append(f"log={log_ref}")
    message = bounded_text(redact_credentials("; ".join(parts)), 1500)

    record: dict[str, Any] = {
        "schema": SCHEMA,
        "stage": stage,
        "accession": accession,
        "command": [bounded_text(redact_credentials(part), 256) for part in command[:32]],
        "command_truncated": len(command) > 32,
        "returncode": returncode,
        "termination": kind,
        "signal": signal_info,
        "failure_signature": signature,
        "causal_error": causal,
        "stdout_excerpt": bounded_text(redact_credentials(stdout or ""), max_excerpt_bytes),
        "stderr_excerpt": bounded_text(redact_credentials(stderr or ""), max_excerpt_bytes),
        "stdout_truncated": len((stdout or "").encode("utf-8", "replace")) > max_excerpt_bytes,
        "stderr_truncated": len((stderr or "").encode("utf-8", "replace")) > max_excerpt_bytes,
        "timed_out": timed_out,
        "stalled": stalled,
        "timeout_seconds": timeout_seconds,
        "executable_identity": executable,
        "log_ref": log_ref,
        "message": message,
    }
    if record_path is not None:
        record["record_path"] = record_path
    if exception is not None:
        record["exception"] = bounded_text(redact_credentials(f"{type(exception).__name__}: {exception}"), 512)
    inner = _INNER_SIGNAL.search(redact_credentials(combined))
    if inner is not None:
        # Amalgkit's Python wrapper may itself exit 1 after its Kallisto child died
        # by signal; keep that inner signal distinct from the outer return code.
        record["inner_signal"] = {
            "name": inner.group("name"),
            "number": int(inner.group("number")),
            "source": "inner_subprocess_text",
        }
    return record


def failure_class_for(record: Mapping[str, Any]) -> str:
    """Classify a record's failure message with the progress database's marker table."""

    from metainformant.rna.engine.progress_db import classify_sample_error

    return classify_sample_error(str(record.get("message") or ""))


def _durable_write(path: Path, payload: bytes) -> None:
    descriptor, temporary_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
        directory = os.open(path.parent, os.O_RDONLY)
        try:
            os.fsync(directory)
        finally:
            os.close(directory)
    finally:
        temporary.unlink(missing_ok=True)


class ToolFailureRecorder:
    """Write bounded, credential-redacted failure records under one log directory.

    Each record is one atomically replaced JSON file; the newest
    ``max_records`` are retained. The record path is a durable diagnostic
    reference suitable for a progress-database error message.
    """

    def __init__(
        self,
        directory: Path | str,
        *,
        max_records: int = DEFAULT_MAX_RECORDS,
        max_excerpt_bytes: int = DEFAULT_MAX_EXCERPT_BYTES,
        max_record_bytes: int = DEFAULT_MAX_RECORD_BYTES,
    ) -> None:
        if max_records < 1:
            raise ValueError("failure record retention must be at least one")
        if max_record_bytes < 512:
            raise ValueError("failure record size must be at least 512 bytes")
        self.directory = Path(directory)
        self.max_records = max_records
        self.max_excerpt_bytes = max_excerpt_bytes
        self.max_record_bytes = max_record_bytes
        self._counter = itertools.count(1)
        self._lock = threading.Lock()

    def record(
        self,
        *,
        stage: str,
        species: str,
        accession: str,
        command: Sequence[str],
        returncode: int | None = None,
        exception: BaseException | None = None,
        stdout: str = "",
        stderr: str = "",
        timed_out: bool = False,
        stalled: bool = False,
        timeout_seconds: float | None = None,
        executable_identity: str | None = None,
        log_path: Path | None = None,
        log_dir: Path | None = None,
    ) -> dict[str, Any]:
        """Persist one failure record and return it (with ``failure_class`` and ``record_path``)."""

        with self._lock:
            self.directory.mkdir(parents=True, exist_ok=True)
            stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
            safe_accession = re.sub(r"[^A-Za-z0-9_.-]", "_", accession)[:64] or "unknown"
            name = f"{stamp}_{os.getpid()}_{next(self._counter):06d}_{safe_accession}.json"
            record = describe_tool_failure(
                stage=stage,
                accession=accession,
                command=command,
                returncode=returncode,
                exception=exception,
                stdout=stdout,
                stderr=stderr,
                timed_out=timed_out,
                stalled=stalled,
                timeout_seconds=timeout_seconds,
                executable_identity=executable_identity,
                log_path=log_path,
                log_dir=log_dir,
                record_path=f"{self.directory.name}/{name}",
                max_excerpt_bytes=self.max_excerpt_bytes,
            )
            record["species"] = species
            record["failure_class"] = failure_class_for(record)
            payload = json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n"
            encoded = payload.encode("utf-8")
            if len(encoded) > self.max_record_bytes:
                # The excerpt bound is usually enough; a pathological command or exception still has to fit.
                record["stdout_excerpt"] = bounded_text(record["stdout_excerpt"], 256)
                record["stderr_excerpt"] = bounded_text(record["stderr_excerpt"], 256)
                record["message"] = bounded_text(record["message"], 512)
                record["command"] = record["command"][:8]
                encoded = (json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
            _durable_write(self.directory / name, encoded)
            self._prune()
            return record

    def _prune(self) -> None:
        records = sorted(self.directory.glob("*.json"))
        for stale in records[: max(0, len(records) - self.max_records)]:
            try:
                stale.unlink()
            except OSError:
                continue

    def recent(self, limit: int = 50) -> list[dict[str, Any]]:
        """Read the newest records, skipping unreadable or malformed files."""

        if limit < 0:
            raise ValueError("limit must be nonnegative")
        result: list[dict[str, Any]] = []
        for path in sorted(self.directory.glob("*.json"), reverse=True)[:limit]:
            try:
                payload = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError, UnicodeDecodeError):
                continue
            if isinstance(payload, dict):
                result.append(payload)
        return result


def bounded_append(path: Path | str, text: str, *, max_bytes: int = DEFAULT_MAX_LOG_BYTES) -> None:
    """Append redacted text, rotating to one ``.1`` backup before the log exceeds ``max_bytes``.

    Retention is bounded (the live log plus one previous file). Redaction
    happens before anything reaches the disk.
    """

    if max_bytes < 1024:
        raise ValueError("log bound must be at least 1024 bytes")
    destination = Path(path)
    payload = redact_credentials(text).encode("utf-8", "replace")
    with _LOG_LOCK:
        destination.parent.mkdir(parents=True, exist_ok=True)
        try:
            size = destination.stat().st_size
        except OSError:
            size = 0
        if size and size + len(payload) > max_bytes:
            try:
                os.replace(destination, destination.with_name(destination.name + ".1"))
            except OSError:
                pass
        with open(destination, "ab") as handle:
            handle.write(payload)
            handle.flush()
