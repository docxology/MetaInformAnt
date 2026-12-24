"""Regression tests for shell-free GWAS script subprocess calls (issue #230)."""

from __future__ import annotations

import importlib.util
import os
import sys
from pathlib import Path
from types import ModuleType

import pytest


def _load_script() -> ModuleType:
    script = Path(__file__).resolve().parents[2] / "scripts" / "gwas" / "pipelines" / "run_genome_scale_gwas.py"
    spec = importlib.util.spec_from_file_location("run_genome_scale_gwas", script)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules.setdefault("run_genome_scale_gwas", module)
    spec.loader.exec_module(module)
    return module


def _write_fake_tool(bin_dir: Path, name: str, body: str) -> None:
    bin_dir.mkdir(parents=True, exist_ok=True)
    tool = bin_dir / name
    tool.write_text(f"#!/usr/bin/env python3\n{body}", encoding="utf-8")
    tool.chmod(0o755)


def test_align_reads_handles_paths_with_spaces(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    fake_bin = tmp_path / "bin"
    _write_fake_tool(
        fake_bin,
        "bwa",
        "import sys\nsys.stdout.write('@HD\\tVN:1.6\\n')\n",
    )
    _write_fake_tool(
        fake_bin,
        "samtools",
        "import sys\n"
        "args = sys.argv[1:]\n"
        "if args and args[0] == 'sort':\n"
        "    out = args[args.index('-o') + 1]\n"
        "    sys.stdin.read()\n"
        "    open(out, 'w').write('fake-bam')\n"
        "sys.exit(0)\n",
    )
    monkeypatch.setenv("PATH", f"{fake_bin}{os.pathsep}{os.environ['PATH']}")

    reads_dir = tmp_path / "reads dir"
    reads_dir.mkdir()
    (reads_dir / "sample_1.fastq").write_text("@r1\nAAAA\n+\nIIII\n", encoding="utf-8")
    (reads_dir / "sample_2.fastq").write_text("@r1\nAAAA\n+\nIIII\n", encoding="utf-8")
    reference = tmp_path / "ref genome.fa"
    reference.write_text(">chr1\nACGT\n", encoding="utf-8")
    output_dir = tmp_path / "bam dir"

    bams = _load_script().align_reads(reads_dir, reference, output_dir)

    assert bams == [output_dir / "sample.sorted.bam"]
    assert bams[0].exists()


def test_call_variants_handles_paths_with_spaces(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    fake_bin = tmp_path / "bin"
    _write_fake_tool(
        fake_bin,
        "bcftools",
        "import sys\n"
        "args = sys.argv[1:]\n"
        "if args and args[0] == 'mpileup':\n"
        "    sys.stdout.write('BCF')\n"
        "    sys.exit(0)\n"
        "if args and args[0] == 'call':\n"
        "    out = args[args.index('-o') + 1]\n"
        "    open(out, 'w').write('##fileformat=VCFv4.2\\n#CHROM\\tPOS\\nchr1\\t10\\n')\n"
        "    sys.exit(0)\n"
        "if args and args[0] == 'view':\n"
        "    print('chr1\\t10')\n"
        "    sys.exit(0)\n"
        "sys.exit(0)\n",
    )
    monkeypatch.setenv("PATH", f"{fake_bin}{os.pathsep}{os.environ['PATH']}")

    out_dir = tmp_path / "out dir"
    out_vcf = out_dir / "variants.vcf"

    result = _load_script().call_variants(
        [tmp_path / "sample 1.bam"],
        tmp_path / "ref genome.fa",
        out_vcf,
    )

    assert result["status"] == "success"
    assert result["num_variants"] == 1
    assert out_vcf.exists()
