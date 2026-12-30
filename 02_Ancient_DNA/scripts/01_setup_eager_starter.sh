#!/usr/bin/env bash
set -euo pipefail

# Track B: Download tiny real ancient DNA starter files (Mammoth mtDNA from nf-core/test-datasets)
# so you can immediately practice AdapterRemoval, BWA aln, mapDamage2 / DamageProfiler, or nf-core/eager!

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/data"
mkdir -p "$DATA/mammoth_ref" "$DATA/mammoth_fastq"

RAW="https://raw.githubusercontent.com/nf-core/test-datasets/eager"

echo "[1/3] Downloading ancient Mammoth mtDNA reference..."
curl -fL --retry 3 -o "$DATA/mammoth_ref/Mammoth_MT_Krause.fasta" "$RAW/reference/Mammoth/Mammoth_MT_Krause.fasta"

echo "[2/3] Downloading samplesheet..."
curl -fL --retry 3 -o "$DATA/mammoth_design_fastq.tsv" "$RAW/testdata/Mammoth/mammoth_design_fastq.tsv"

echo "[3/3] Previewing samplesheet (run nf-core/eager with Docker Desktop open to auto-fetch FASTQs):"
cat "$DATA/mammoth_design_fastq.tsv"
echo ""
echo "Ready! Open Docker Desktop, then run:"
echo "  nextflow run nf-core/eager -profile test,docker --outdir \"$ROOT/results/eager_test\""
