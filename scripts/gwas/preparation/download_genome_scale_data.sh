#!/bin/bash
# Download real Apis mellifera samples for genome-scale GWAS
#
# Run from the repository root:
#   bash scripts/gwas/preparation/download_genome_scale_data.sh
#
# FASTQs are written to data/raw/sra under the repository root by default.
# Override METAINFORMANT_SRA_DIR for the output directory, or
# METAINFORMANT_WORK_DIR to relocate the whole work tree.

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEFAULT_WORK_DIR="$(cd "$SCRIPT_DIR/../../.." && pwd)"
WORK_DIR="${METAINFORMANT_WORK_DIR:-$DEFAULT_WORK_DIR}"
SRA_DIR="${METAINFORMANT_SRA_DIR:-$WORK_DIR/data/raw/sra}"
THREADS=8

# Target samples (Scout and Recruit behavioral phenotypes)
SAMPLES=("SRR2096937" "SRR2096938" "SRR2096939")

echo "╔════════════════════════════════════════════════════════════════════════════╗"
echo "║                                                                            ║"
echo "║           DOWNLOADING REAL APIS MELLIFERA GENOME-SCALE DATA               ║"
echo "║                                                                            ║"
echo "╚════════════════════════════════════════════════════════════════════════════╝"
echo ""
echo "BioProject: PRJNA292680 (Scout/Recruit Behavioral Study)"
echo "Samples: ${SAMPLES[@]}"
echo "Output directory: $SRA_DIR"
echo "Expected size: ~10-15 GB"
echo "Estimated time: 1-2 hours"
echo ""

mkdir -p "$SRA_DIR"
cd "$SRA_DIR"

for sample in "${SAMPLES[@]}"; do
    echo "════════════════════════════════════════════════════════════════"
    echo "Downloading: $sample"
    echo "════════════════════════════════════════════════════════════════"
    
    # Check if already downloaded
    if [ -f "${sample}_1.fastq" ] && [ -f "${sample}_2.fastq" ]; then
        echo "✓ $sample already downloaded, skipping"
        continue
    fi
    
    # Download with fasterq-dump
    echo "Starting download..."
    fasterq-dump $sample -e $THREADS --split-files -p || {
        echo "✗ Failed to download $sample"
        continue
    }
    
    # Check result
    if [ -f "${sample}_1.fastq" ] && [ -f "${sample}_2.fastq" ]; then
        SIZE1=$(du -h "${sample}_1.fastq" | cut -f1)
        SIZE2=$(du -h "${sample}_2.fastq" | cut -f1)
        echo "✓ Downloaded successfully:"
        echo "  Read 1: $SIZE1"
        echo "  Read 2: $SIZE2"
    else
        echo "✗ Download incomplete"
    fi
    echo ""
done

echo "════════════════════════════════════════════════════════════════"
echo "Download Summary"
echo "════════════════════════════════════════════════════════════════"
ls -lh "$SRA_DIR"/*.fastq 2>/dev/null || echo "No FASTQ files found"
echo ""
echo "Total size:"
du -sh "$SRA_DIR"

echo ""
echo "✓ Download complete! Next steps:"
echo "  1. Install BWA, SAMtools, bcftools (see docs/gwas/INSTALL_TOOLS.md)"
echo "  2. Align, call variants and run GWAS:"
echo "     uv run python scripts/gwas/pipelines/run_genome_scale_gwas.py --config config/gwas/gwas_amellifera.yaml --skip-download"

