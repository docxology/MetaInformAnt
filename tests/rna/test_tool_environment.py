"""Exact quantification executable provenance (issue #221).

Every fixture is a real file on a real ``PATH``; Kallisto is a small shell
program so wrapper and interpreter resolution are exercised without a toolchain.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from metainformant.rna.engine.provenance import (
    REUSABLE_QUANT_STATUSES,
    classify_quantification,
    quantification_contract_id,
    write_quant_provenance,
)
from metainformant.rna.engine.tool_environment import (
    SCHEMA,
    build_environment_record,
    compact_environment_summary,
    environment_record_digest,
    environment_record_path,
    read_environment_record,
    write_environment_record,
)

KALLISTO_BODY = '#!/bin/sh\ncase "$1" in version) echo "kallisto, version 0.52.0" ;; *) exit 0 ;; esac\n'


def _tool(directory: Path, name: str, body: str = "#!/bin/sh\nexit 0\n") -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / name
    path.write_text(body)
    path.chmod(0o755)
    return path


def _quant_sample(base: Path) -> tuple[Path, Path]:
    sample = base / "quant" / "SRR101"
    sample.mkdir(parents=True)
    (sample / "SRR101_abundance.tsv").write_text("target_id\tlength\teff_length\test_counts\ttpm\nT1\t10\t10\t1\t1\n")
    (sample / "SRR101_run_info.json").write_text(json.dumps({"kallisto_version": "0.52.0"}))
    config = base / "config.yaml"
    config.write_text("species_list: [Test_species]\n")
    return sample, config


def test_two_binaries_reporting_the_same_version_have_different_identity(tmp_path: Path) -> None:
    first = _tool(tmp_path / "build_a", "kallisto", KALLISTO_BODY)
    second = _tool(tmp_path / "build_b", "kallisto", KALLISTO_BODY + "# bioconda build\n")

    record_a = build_environment_record(("kallisto",), search_path=str(first.parent))
    record_b = build_environment_record(("kallisto",), search_path=str(second.parent))

    identity_a = record_a["tools"]["kallisto"]
    identity_b = record_b["tools"]["kallisto"]
    assert identity_a["version"] == identity_b["version"] == "0.52.0"
    assert identity_a["sha256"] != identity_b["sha256"]
    assert environment_record_digest(record_a) != environment_record_digest(record_b)
    assert identity_a["package"]["source"] in {"unknown", "conda", "homebrew", "python-distribution"}


def test_wrapper_records_underlying_executable(tmp_path: Path) -> None:
    tools = tmp_path / "bin"
    underlying = _tool(tmp_path / "real", "kallisto-real", KALLISTO_BODY)
    _tool(tools, "kallisto", f'#!/bin/sh\nexec "{underlying}" "$@"\n')

    identity = build_environment_record(("kallisto",), search_path=str(tools))["tools"]["kallisto"]
    assert identity["kind"] == "script"
    assert identity["wrapper"]["kind"] == "script"
    assert identity["wrapper"]["sha256"] == identity["sha256"]
    assert identity["wrapper"]["interpreter"]["name"] == "sh"
    assert identity["underlying"]["status"] == "identified"
    assert identity["underlying"]["sha256"] == hashlib.sha256(underlying.read_bytes()).hexdigest()


def test_unknown_wrapper_says_unknown_instead_of_guessing(tmp_path: Path) -> None:
    tools = tmp_path / "bin"
    _tool(tools, "kallisto", '#!/bin/sh\nexec "$KALLISTO_REAL" "$@"\n')
    identity = build_environment_record(("kallisto",), search_path=str(tools))["tools"]["kallisto"]
    assert identity["underlying"]["status"] == "unknown"
    assert identity["underlying"]["reason"]


def test_symlink_chain_is_a_wrapper_with_a_known_target(tmp_path: Path) -> None:
    target = _tool(tmp_path / "real", "kallisto-0.52.0", KALLISTO_BODY)
    tools = tmp_path / "bin"
    tools.mkdir()
    (tools / "kallisto").symlink_to(target)
    identity = build_environment_record(("kallisto",), search_path=str(tools))["tools"]["kallisto"]
    assert identity["wrapper"]["kind"] == "symlink_chain"
    assert identity["underlying"]["status"] == "identified"
    assert identity["underlying"]["sha256"] == identity["sha256"]


def test_missing_tool_is_an_explicit_unknown_not_a_fabricated_identity(tmp_path: Path) -> None:
    identity = build_environment_record(("kallisto",), search_path=str(tmp_path))["tools"]["kallisto"]
    assert identity["status"] == "missing"
    assert identity["sha256"] is None
    assert identity["underlying"]["status"] == "unknown"


def test_environment_record_round_trips_and_is_content_stable(tmp_path: Path) -> None:
    tools = tmp_path / "bin"
    _tool(tools, "kallisto", KALLISTO_BODY)
    record = build_environment_record(("kallisto",), search_path=str(tools))
    assert record["schema"] == SCHEMA
    assert environment_record_digest(record) == environment_record_digest(
        build_environment_record(("kallisto",), search_path=str(tools))
    )
    destination = write_environment_record(tmp_path / "data", record)
    assert destination == environment_record_path(tmp_path / "data")
    assert read_environment_record(tmp_path / "data") == record
    # A malformed record is unavailable, never half-trusted.
    destination.write_text("{\"schema\": \"wrong\"}\n")
    assert read_environment_record(tmp_path / "data") is None


def test_public_quantification_summary_has_no_paths_or_credentials(tmp_path: Path) -> None:
    tools = tmp_path / "bin"
    _tool(tools, "kallisto", KALLISTO_BODY)
    record = build_environment_record(("kallisto",), search_path=str(tools))
    summary = compact_environment_summary(record)
    rendered = json.dumps(summary, sort_keys=True)
    assert str(tmp_path) not in rendered
    assert "resolved_path" not in rendered and "invoked_path" not in rendered
    assert summary["tools"]["kallisto"]["sha256"] == record["tools"]["kallisto"]["sha256"]
    assert summary["tools"]["kallisto"]["version"] == "0.52.0"
    assert summary["platform"] and summary["machine"]


def test_legacy_and_environment_bound_sidecars_share_the_contract(tmp_path: Path) -> None:
    sample, config = _quant_sample(tmp_path)
    legacy = write_quant_provenance(
        sample,
        species="Test_species",
        run_accession="SRR101",
        config_path=config,
        command=["amalgkit", "quant", "--batch", "1"],
        quantification_file="SRR101_abundance.tsv",
    )
    legacy_payload = json.loads(legacy.read_text())
    legacy_contract = legacy_payload["quant_contract_id"]

    bound = write_quant_provenance(
        sample,
        species="Test_species",
        run_accession="SRR101",
        config_path=config,
        command=["amalgkit", "quant", "--batch", "1"],
        quantification_file="SRR101_abundance.tsv",
        environment_record_sha256="a" * 64,
        environment={"schema": "metainformant.rna.tool_environment.summary.v1"},
        reference_index_sha256="b" * 64,
    )
    payload = json.loads(bound.read_text())
    assert payload["environment_record_sha256"] == "a" * 64
    assert payload["reference_index_sha256"] == "b" * 64
    assert payload["quant_contract_id"] == legacy_contract == quantification_contract_id(payload)
    verdict = classify_quantification(sample, "SRR101")
    assert verdict["status"] in REUSABLE_QUANT_STATUSES

    # A legacy sidecar without the optional fields remains readable and reusable.
    for field in ("environment_record_sha256", "environment", "reference_index_sha256"):
        payload.pop(field)
    bound.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    assert classify_quantification(sample, "SRR101")["status"] in REUSABLE_QUANT_STATUSES


def test_path_override_selects_the_resolved_executable(tmp_path: Path) -> None:
    first = _tool(tmp_path / "one", "kallisto", KALLISTO_BODY)
    second = _tool(tmp_path / "two", "kallisto", KALLISTO_BODY + "# second\n")
    record = build_environment_record(("kallisto",), search_path=f"{second.parent}")
    identity = record["tools"]["kallisto"]
    assert identity["sha256"] != build_environment_record(
        ("kallisto",), search_path=str(first.parent)
    )["tools"]["kallisto"]["sha256"]
    # The search path is recorded portably (home replaced), and no credentials are involved.
    assert len(record["executable_search_path"]) == 1
    assert Path(record["executable_search_path"][0]).name == "two"


@pytest.mark.parametrize("tool", ["kallisto", "amalgkit"])
def test_version_probe_failure_is_explicit(tmp_path: Path, tool: str) -> None:
    _tool(tmp_path / "bin", tool, "#!/bin/sh\nexit 1\n")
    identity = build_environment_record((tool,), search_path=str(tmp_path / "bin"))["tools"][tool]
    assert identity["version"] is None
    assert identity["version_source"].startswith("version probe")
