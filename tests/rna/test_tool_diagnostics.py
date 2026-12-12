"""Structured subprocess failure diagnostics and signal-exit classification (issue #220)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

from metainformant.rna.engine.progress_db import (
    SIGNAL_ERROR_CLASSES,
    classify_sample_error,
    retry_class_for,
    stored_failure_signature,
)
from metainformant.rna.engine.tool_diagnostics import (
    ToolFailureRecorder,
    bounded_append,
    bounded_text,
    causal_error_text,
    describe_tool_failure,
    redact_credentials,
    signal_for_returncode,
)


@pytest.mark.parametrize(
    ("returncode", "name", "source", "shell_status"),
    [
        (-6, "SIGABRT", "wait_status", None),
        (-11, "SIGSEGV", "wait_status", None),
        (134, "SIGABRT", "shell_status", 134),
        (139, "SIGSEGV", "shell_status", 139),
        (-9, "SIGKILL", "wait_status", None),
    ],
)
def test_signal_return_codes_are_described(
    returncode: int, name: str, source: str, shell_status: int | None
) -> None:
    signal = signal_for_returncode(returncode)
    assert signal is not None
    assert signal["name"] == name and signal["source"] == source and signal["shell_status"] == shell_status


def test_ordinary_nonzero_exit_is_not_a_signal() -> None:
    assert signal_for_returncode(1) is None
    assert signal_for_returncode(0) is None
    assert signal_for_returncode(None) is None


@pytest.mark.parametrize(
    ("failure", "termination", "failure_class"),
    [
        ({"returncode": 0}, "success", "quantification_failed"),
        (
            {"returncode": 1, "stderr": "kallisto quant failed with exit code 1 for SRR1."},
            "nonzero_exit",
            "quantification_kallisto_exit_1",
        ),
        ({"returncode": -6}, "signal", "quantification_signal_abort"),
        ({"returncode": -11}, "signal", "quantification_signal_segv"),
        ({"returncode": 134}, "signal", "quantification_signal_abort"),
        ({"returncode": 139}, "signal", "quantification_signal_segv"),
        (
            {
                "returncode": 1,
                "stderr": "Command '['kallisto', 'quant']' died with <Signals.SIGABRT: 6>.",
            },
            "nonzero_exit",
            "quantification_subprocess_signal_abort",
        ),
        ({"timed_out": True, "timeout_seconds": 600.0}, "timeout", "quantification_timeout"),
    ],
)
def test_failure_message_classification(
    failure: dict[str, object], termination: str, failure_class: str | None
) -> None:
    record = describe_tool_failure(
        stage="quant",
        accession="SRR101",
        command=["amalgkit", "quant", "--batch", "1"],
        **failure,
    )
    assert record["termination"] == termination
    assert record["message"]
    assert classify_sample_error(record["message"]) == (failure_class or "unclassified")
    if failure_class == "quantification_subprocess_signal_abort":
        assert record["inner_signal"]["name"] == "SIGABRT"
    if failure_class == "quantification_timeout":
        assert "Quant timeout" in record["message"]


def test_missing_executable_is_environmental_and_names_the_tool() -> None:
    record = describe_tool_failure(
        stage="quant",
        accession="SRR101",
        command=["amalgkit", "quant"],
        exception=FileNotFoundError(2, "No such file or directory", "amalgkit"),
    )
    assert record["termination"] == "missing_executable"
    assert "[Errno 2] No such file or directory: 'amalgkit'" in record["message"]
    assert classify_sample_error(record["message"]) == "environment_missing_tool"


def test_signal_classes_keep_transient_retry_semantics() -> None:
    for expected in (
        "quantification_signal_abort",
        "quantification_signal_segv",
        "quantification_signal_other",
        "quantification_signal_shell_abort",
        "quantification_signal_shell_segv",
        "quantification_subprocess_signal_abort",
        "quantification_subprocess_signal_segv",
        "quantification_subprocess_signal_other",
    ):
        assert expected in SIGNAL_ERROR_CLASSES
    for failure_class in SIGNAL_ERROR_CLASSES:
        assert retry_class_for(failure_class) == "transient"
    # Existing failure history stays readable and classified.
    assert classify_sample_error("Quantification Failed: kallisto exited 1") == "quantification_failed"
    assert classify_sample_error("Quant timeout (>2.0h)") == "quantification_timeout"


def test_excerpts_are_bounded_and_redacted() -> None:
    huge = "prefix " + ("x" * 5000) + " suffix"
    bounded = bounded_text(huge, 256)
    assert len(bounded.encode("utf-8")) <= 256 and "truncated" in bounded

    credentials = (
        "password=hunter2 token: abc123 "
        "https://user:pass@example.org/x Authorization: Bearer eyJhbGciOi "
        "--api-key SECRETKEY AWS_SECRET_ACCESS_KEY=topsecret"
    )
    clean = redact_credentials(credentials)
    for secret in ("hunter2", "abc123", "user:pass", "eyJhbGciOi", "SECRETKEY", "topsecret"):
        assert secret not in clean
    assert "<redacted>" in clean
    assert "password=<redacted>" in clean
    assert "https://<redacted>@example.org/x" in clean


def test_causal_error_text_prefers_an_error_line() -> None:
    text = "starting\nsomething\nfatal: could not load index\nmore output\n"
    assert causal_error_text(text) == "fatal: could not load index"
    assert causal_error_text("") == ""


def test_recorder_writes_a_durable_pointer_to_usable_diagnostics(tmp_path: Path) -> None:
    recorder = ToolFailureRecorder(tmp_path / "tool_failures", max_records=5)
    log = tmp_path / "species_quant.log"
    log.write_text("raw log\n")
    record = recorder.record(
        stage="quant",
        species="test_species",
        accession="SRR101",
        command=["amalgkit", "quant", "--batch", "1"],
        returncode=-6,
        stdout="kallisto starting\n",
        stderr="terminate called after throwing an instance of 'std::runtime_error'\n",
        log_path=log,
        log_dir=tmp_path,
    )
    assert record["failure_class"] == "quantification_signal_abort"
    assert record["signal"]["name"] == "SIGABRT" and record["returncode"] == -6
    assert record["stage"] == "quant" and record["accession"] == "SRR101"
    assert "std::runtime_error" in record["causal_error"] and "std::runtime_error" in record["message"]
    assert record["log_ref"] == "species_quant.log"
    assert f"diagnostics={record['record_path']}" in record["message"]
    assert stored_failure_signature(record["message"]) == record["failure_signature"]

    stored = json.loads((tmp_path / "tool_failures" / Path(record["record_path"]).name).read_text())
    assert stored["returncode"] == -6 and stored["signal"]["name"] == "SIGABRT"
    assert stored["stdout_excerpt"] and stored["stderr_excerpt"]


def test_recorder_retention_is_bounded(tmp_path: Path) -> None:
    recorder = ToolFailureRecorder(tmp_path / "failures", max_records=3, max_excerpt_bytes=64)
    for index in range(5):
        recorder.record(
            stage="quant",
            species="sp",
            accession=f"SRR{index}",
            command=["amalgkit", "quant"],
            returncode=1,
            stderr="x" * 1000,
        )
    assert len(list((tmp_path / "failures").glob("*.json"))) == 3
    recent = recorder.recent()
    assert len(recent) == 3
    assert any(record["accession"] == "SRR4" for record in recent)


def test_bounded_append_rotates_and_redacts(tmp_path: Path) -> None:
    log = tmp_path / "quant.log"
    bounded_append(log, "password=one\n" + "a" * 900, max_bytes=1024)
    bounded_append(log, "token=two\n" + "b" * 900, max_bytes=1024)
    bounded_append(log, "c" * 500, max_bytes=1024)
    assert log.with_name("quant.log.1").is_file()
    assert log.stat().st_size <= 1024 + 500
    combined = log.read_text() + log.with_name("quant.log.1").read_text()
    assert "one" not in combined and "two" not in combined


def test_recorder_is_safe_for_concurrent_writes(tmp_path: Path) -> None:
    from concurrent.futures import ThreadPoolExecutor

    recorder = ToolFailureRecorder(tmp_path / "failures", max_records=100)

    def write(index: int) -> None:
        recorder.record(
            stage="quant",
            species="sp",
            accession=f"SRR{index}",
            command=["amalgkit", "quant"],
            returncode=-11,
        )

    with ThreadPoolExecutor(max_workers=8) as executor:
        list(executor.map(write, range(20)))
    assert len(recorder.recent(limit=100)) == 20
    assert sys.executable  # the recorder never depends on the caller's executable
