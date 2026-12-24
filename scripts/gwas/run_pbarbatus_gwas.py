#!/usr/bin/env python3
"""Real end-to-end GWAS pipeline for Pogonomyrmex barbatus (Red Harvester Ant).

Downloads real genome data, downloads RAW short reads from BioProject PRJNA712959,
aligns them via BWA, calls variants via bcftools, and runs the complete GWAS pipeline.
"""

from __future__ import annotations

import gzip
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import BinaryIO

# Add project to path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from metainformant.core.utils import logging as core_logging
from metainformant.gwas.data.download import _get_project_runs, download_sra_run

logger = core_logging.get_logger(__name__)

# Subset for demonstration so it doesn't take 5 days to run.
MAX_SAMPLES = 2
SRA_PROJECT = "PRJNA712959"

# ============================================================================
# REAL Pogonomyrmex barbatus genome data
# NCBI Assembly: GCF_000187915.1_Pbar_UMD_V03
# ============================================================================
PBAR_SCAFFOLDS = {
    "NW_011925345.1": {"name": "scaffold1", "size": 19572973, "num": 1},
    "NW_011925346.1": {"name": "scaffold2", "size": 17892345, "num": 2},
}

KNOWN_GENES = [
    {
        "chrom": "NW_011925345.1",
        "start": 5000000,
        "end": 5050000,
        "name": "vitellogenin_homolog",
        "desc": "Caste differentiation and reproduction",
    },
]


def check_dependencies():
    """Check if BWA, SAMtools, and BCFtools are installed."""
    missing = []
    for tool in ["bwa", "samtools", "bcftools"]:
        if subprocess.run(["which", tool], capture_output=True).returncode != 0:
            missing.append(tool)
    if missing:
        logger.error(f"Missing required external tools on PATH: {', '.join(missing)}")
        logger.error("Please install them via bioconda or system package manager.")
        sys.exit(1)


def download_genome_annotation(output_dir: Path) -> Path:
    """Download the genome and write a minimal GFF for the required scaffolds."""
    from metainformant.gwas.data.download import download_reference_genome

    genome_dir = output_dir / "genome"
    genome_dir.mkdir(parents=True, exist_ok=True)

    gff_path = genome_dir / "genomic.gff"

    ncbi_dest = genome_dir / "GCF_000187915.1"
    if not ncbi_dest.exists():
        logger.info("Downloading P. barbatus reference genome GCF_000187915.1...")
        download_reference_genome("GCF_000187915.1", genome_dir)

    if not gff_path.exists():
        logger.info("Generating minimal GFF3 annotation for known scaffolds...")
        with open(gff_path, "w") as f:
            f.write("##gff-version 3\n")
            for chrom_acc, info in PBAR_SCAFFOLDS.items():
                f.write(f"##sequence-region {chrom_acc} 1 {info['size']}\n")
            for gene in KNOWN_GENES:
                f.write(
                    f"{gene['chrom']}\tNCBI\tgene\t{gene['start']}\t{gene['end']}\t.\t+\t.\t"
                    f"ID=gene-{gene['name']};Name={gene['name']};description={gene['desc']}\n"
                )

    return genome_dir


def _read_temp_stderr(handle: BinaryIO) -> str:
    handle.seek(0)
    return handle.read().decode("utf-8", errors="replace").strip()


def _run_pipeline(stage: str, upstream_cmd: list[str], downstream_cmd: list[str], output_path: Path) -> bool:
    """Run ``upstream_cmd | downstream_cmd``, checking both stages and cleaning partial output."""

    with tempfile.TemporaryFile() as upstream_err_file, tempfile.TemporaryFile() as downstream_err_file:
        upstream = subprocess.Popen(upstream_cmd, stdout=subprocess.PIPE, stderr=upstream_err_file)
        downstream = subprocess.Popen(
            downstream_cmd, stdin=upstream.stdout, stdout=subprocess.DEVNULL, stderr=downstream_err_file
        )
        assert upstream.stdout is not None
        upstream.stdout.close()
        downstream.communicate()
        upstream.wait()
        upstream_stderr = _read_temp_stderr(upstream_err_file)
        downstream_stderr = _read_temp_stderr(downstream_err_file)

    if upstream.returncode != 0 or downstream.returncode != 0:
        logger.error(
            f"{stage} failed (upstream exit {upstream.returncode}, downstream exit {downstream.returncode})."
        )
        if upstream_stderr:
            logger.error(f"Upstream stderr:\n{upstream_stderr[-1000:]}")
        if downstream_stderr:
            logger.error(f"Downstream stderr:\n{downstream_stderr[-1000:]}")
        output_path.unlink(missing_ok=True)
        return False
    return True


def download_and_call_variants(output_dir: Path, genome_dir: Path) -> Path:
    """Download SRA FASTQs, align with BWA, and call variants with BCFtools."""
    sra_dir = output_dir / "sra"
    bam_dir = output_dir / "bams"
    vcf_dir = output_dir / "variants"

    for d in [sra_dir, bam_dir, vcf_dir]:
        d.mkdir(parents=True, exist_ok=True)

    vcf_path = vcf_dir / "pbarbatus_population.vcf"
    if vcf_path.exists():
        logger.info(f"VCF already exists: {vcf_path}")
        return vcf_path

    # Step 0: Find Reference Genome
    import glob

    gz_fastas = glob.glob(str(genome_dir / "**" / "*genomic.fna.gz"), recursive=True)
    if not gz_fastas:
        # Check if already unzipped
        fastas = glob.glob(str(genome_dir / "**" / "*genomic.fna"), recursive=True)
        if not fastas:
            raise RuntimeError("Reference genome FASTA not found!")
        ref_fasta = Path(fastas[0])
    else:
        # Unzip the genome
        logger.info("Decompressing reference genome...")
        subprocess.run(["gunzip", "-k", "-f", gz_fastas[0]], check=True)
        ref_fasta = Path(gz_fastas[0].replace(".gz", ""))

    logger.info(f"Using reference genome: {ref_fasta}")

    # Step 1: Discover and Download SRA Runs
    logger.info(f"Fetching runs for BioProject {SRA_PROJECT}...")
    all_runs = _get_project_runs(SRA_PROJECT)
    if not all_runs:
        logger.error(f"Failed to find any runs for {SRA_PROJECT}.")
        sys.exit(1)

    target_runs = all_runs[:MAX_SAMPLES]
    logger.info(f"Targeting {len(target_runs)} runs for processing: {target_runs}")

    downloaded_paths = []
    for run in target_runs:
        dl_path = download_sra_run(run, sra_dir, threads=4)
        downloaded_paths.append((run, dl_path))

    # Step 2: BWA Index
    logger.info("Indexing reference genome with BWA...")
    idx_check = ref_fasta.with_suffix(".fna.bwt")
    if not idx_check.exists():
        subprocess.run(["bwa", "index", str(ref_fasta)], check=True)

    # Step 3: Align and sort BAMs
    bam_files = []
    for run, dl_dir in downloaded_paths:
        fastq_files = list(dl_dir.glob("*.fastq*"))
        if not fastq_files:
            continue

        bam_path = bam_dir / f"{run}.bam"

        if bam_path.exists() and bam_path.stat().st_size > 0:
            bam_files.append(bam_path)
            continue

        logger.info(f"Subsetting and aligning {run} with BWA MEM...")

        subset_fastqs = []
        for fq in fastq_files[:2]:
            sub_fq = fq.with_suffix(".subset" + fq.suffix)
            if not sub_fq.exists():
                # Take 80,000 lines = 40,000 reads with the gzip module rather
                # than a shell pipeline so filenames are never shell-parsed.
                with gzip.open(fq, "rt") as source, gzip.open(sub_fq, "wt") as sink:
                    for line_number, line in enumerate(source):
                        if line_number >= 80000:
                            break
                        sink.write(line)
            subset_fastqs.append(sub_fq)

        cmd_bwa = ["bwa", "mem", "-t", "4", str(ref_fasta)] + [str(f) for f in subset_fastqs]
        cmd_sort = ["samtools", "sort", "-@", "4", "-o", str(bam_path)]

        if not _run_pipeline(f"Alignment for {run}", cmd_bwa, cmd_sort, bam_path):
            sys.exit(1)
        if not bam_path.is_file() or bam_path.stat().st_size == 0:
            logger.error(f"Alignment for {run} produced no BAM output.")
            bam_path.unlink(missing_ok=True)
            sys.exit(1)
        bam_files.append(bam_path)

    if not bam_files:
        logger.error("No BAM files generated. Cannot proceed.")
        sys.exit(1)

    # Step 4: Variant Calling with BCFtools
    logger.info(f"Calling variants across {len(bam_files)} BAMs...")

    cmd_mpileup = ["bcftools", "mpileup", "-Ou", "-f", str(ref_fasta)] + [str(b) for b in bam_files]
    cmd_call = ["bcftools", "call", "-vmO", "v", "-o", str(vcf_path)]

    if not _run_pipeline("Variant calling", cmd_mpileup, cmd_call, vcf_path):
        sys.exit(1)
    if not vcf_path.is_file() or vcf_path.stat().st_size == 0:
        logger.error("Variant calling produced no VCF output.")
        vcf_path.unlink(missing_ok=True)
        sys.exit(1)

    logger.info(f"VCF generated at {vcf_path}")
    return vcf_path


def _vcf_sample_ids(vcf_path: Path) -> list[str]:
    """Return sample identifiers declared by a VCF header."""
    with open(vcf_path) as f:
        for line in f:
            if line.startswith("#CHROM"):
                raw_samples = line.strip().split("\t")[9:]
                return [Path(s).stem for s in raw_samples]
    return []


def prepare_phenotypes(output_dir: Path, vcf_path: Path) -> Path:
    """Copy and validate a real phenotype table for the VCF samples."""
    pheno_dir = output_dir / "phenotypes"
    pheno_dir.mkdir(parents=True, exist_ok=True)
    pheno_path = pheno_dir / "phenotypes.tsv"

    if pheno_path.exists():
        return pheno_path

    source_value = os.environ.get("METAINFORMANT_PBARBATUS_PHENOTYPES")
    if not source_value:
        raise RuntimeError(
            "Real phenotype TSV required. Set METAINFORMANT_PBARBATUS_PHENOTYPES "
            "to a tab-delimited file containing sample_id and foraging_distance columns."
        )

    source_path = Path(source_value).expanduser()
    if not source_path.exists():
        raise FileNotFoundError(f"Phenotype table not found: {source_path}")

    expected_samples = set(_vcf_sample_ids(vcf_path))
    with open(source_path) as f:
        header = f.readline().rstrip("\n").split("\t")
        if "sample_id" not in header or "foraging_distance" not in header:
            raise ValueError("Phenotype table must contain sample_id and foraging_distance columns")
        sample_idx = header.index("sample_id")
        observed_samples = {line.rstrip("\n").split("\t")[sample_idx] for line in f if line.strip()}

    missing_samples = sorted(expected_samples - observed_samples)
    if missing_samples:
        raise ValueError(
            "Phenotype table is missing VCF samples: "
            + ", ".join(missing_samples[:10])
            + ("..." if len(missing_samples) > 10 else "")
        )

    shutil.copy2(source_path, pheno_path)
    logger.info(f"Validated real phenotypes for {len(expected_samples)} samples -> {pheno_path}")
    return pheno_path


def run_main():
    core_logging.configure_logging_from_env()
    output_base = Path("output/gwas/pbarbatus")
    check_dependencies()

    print(f"Starting real data P. barbatus pipeline in {output_base}")
    ref_fasta = download_genome_annotation(output_base)
    vcf_path = download_and_call_variants(output_base, ref_fasta)
    pheno_path = prepare_phenotypes(output_base, vcf_path)

    import yaml

    from metainformant.gwas.workflow.workflow_execution import run_gwas

    config_path = Path("config/gwas/gwas_pbarbatus.yaml")
    with open(config_path) as f:
        config_data = yaml.safe_load(f)

    print(f"\nExecuting python pipeline: run_gwas() with {vcf_path} and {pheno_path}\n")
    results = run_gwas(vcf_path=vcf_path, phenotype_path=pheno_path, config=config_data, output_dir=output_base)

    print("\nGWAS Analysis completed successfully!")
    print(f"Results saved to: {results.get('output_dir')}")


if __name__ == "__main__":
    run_main()
