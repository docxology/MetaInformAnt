"""Regression tests for the piped tool stages in ``scripts/gwas/run_pbarbatus_gwas.py`` (issue #243)."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT_PATH = REPO_ROOT / "scripts" / "gwas" / "run_pbarbatus_gwas.py"


def _load_script():
    spec = importlib.util.spec_from_file_location("run_pbarbatus_gwas", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _python(code: str, *args: str) -> list[str]:
    return [sys.executable, "-c", code, *args]


@pytest.mark.parametrize("verbose", [False, True])
def test_failed_upstream_removes_partial_output(tmp_path: Path, verbose: bool) -> None:
    script = _load_script()
    output = tmp_path / "out.bam"
    warning = "import sys; sys.stderr.write('upstream exploded\\n' * 5000); " if verbose else ""
    upstream = _python(warning + "raise SystemExit(2)")
    downstream = _python("import sys; open(sys.argv[1], 'w').write('partial')", str(output))

    assert script._run_pipeline("Alignment", upstream, downstream, output) is False
    assert not output.exists()


def test_silent_upstream_failure_is_reported(tmp_path: Path) -> None:
    script = _load_script()
    output = tmp_path / "out.vcf"
    upstream = _python("raise SystemExit(1)")
    downstream = _python("import sys; open(sys.argv[1], 'w').write('partial')", str(output))

    assert script._run_pipeline("Variant calling", upstream, downstream, output) is False
    assert not output.exists()


def test_downstream_failure_removes_partial_output(tmp_path: Path) -> None:
    script = _load_script()
    output = tmp_path / "out.vcf"
    upstream = _python("print('records')")
    downstream = _python(
        "import sys; open(sys.argv[1], 'w').write('partial'); raise SystemExit(3)",
        str(output),
    )

    assert script._run_pipeline("Variant calling", upstream, downstream, output) is False
    assert not output.exists()


def test_successful_pipeline_keeps_output(tmp_path: Path) -> None:
    script = _load_script()
    output = tmp_path / "out.vcf"
    upstream = _python("print('records')")
    downstream = _python("import sys; open(sys.argv[1], 'w').write('complete')", str(output))

    assert script._run_pipeline("Variant calling", upstream, downstream, output) is True
    assert output.read_text() == "complete"
