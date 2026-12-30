#!/usr/bin/env bash
set -euo pipefail

# Track B - Direct Ancient DNA Pipeline via Biocontainers on Mac M4 Docker Desktop
# Runs REAL ancient DNA QC & damage authentication (C-to-T 5' / G-to-A 3'):
#   1. AdapterRemoval (adapter trimming + short-read collapse) on ancient Mammoth paired reads
#   2. BWA aln (-l 1024 -n 0.01 -o 2, classic ancient DNA parameters!) -> samtools sort/rmdup
#   3. mapDamage2 (generates Fragmisincorporation_plot.pdf, 5pCtoT_freq.txt, 3pGtoA_freq.txt)
#   4. Also runs mapDamage2 / Damage check on real ancient Human BAM (JK2067) if desired.

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/data"
OUT="$ROOT/results/direct_adna"
PLOTS="$ROOT/plots"
mkdir -p "$OUT" "$PLOTS"

PLAT="--platform linux/amd64"
UIDGID="$(id -u):$(id -g)"

# Biocontainers quay.io images (exact verified tags) + native Mac M4 samtools
IMG_ADAPTER="quay.io/biocontainers/adapterremoval:2.3.4--pl5321haf24da9_2"
IMG_BWA="quay.io/biocontainers/bwa:0.7.19--h577a1d6_1"
IMG_MD="quay.io/biocontainers/mapdamage2:2.2.3--py312h4711d71_0"

echo "[1/4] AdapterRemoval on ancient Mammoth paired-end FASTQ (JK2782)..."
docker run --rm $PLAT -u "$UIDGID" -v "$ROOT:/work" -w /work "$IMG_ADAPTER" \
  AdapterRemoval \
    --file1 data/mammoth_fastq/JK2782_L007_R1.fq.gz \
    --file2 data/mammoth_fastq/JK2782_L007_R2.fq.gz \
    --basename results/direct_adna/JK2782_ar \
    --trimns --trimqualities --minlength 25 \
    --collapse --gzip

echo "[2/4] BWA index + BWA aln (aDNA settings: -l 1024 -n 0.01 -o 2)..."
docker run --rm $PLAT -u "$UIDGID" -v "$ROOT:/work" -w /work "$IMG_BWA" \
  bash -c "
    bwa index data/mammoth_ref/Mammoth_MT_Krause.fasta && \
    bwa aln -l 1024 -n 0.01 -o 2 data/mammoth_ref/Mammoth_MT_Krause.fasta results/direct_adna/JK2782_ar.collapsed.gz > results/direct_adna/JK2782.sai && \
    bwa samse data/mammoth_ref/Mammoth_MT_Krause.fasta results/direct_adna/JK2782.sai results/direct_adna/JK2782_ar.collapsed.gz > results/direct_adna/JK2782.sam
  "

echo "[3/4] Native samtools filter (MAPQ>=25), sort, markdup (-r), index, flagstat..."
samtools view -bS -q 25 -F 4 "$OUT/JK2782.sam" \
  | samtools sort -o "$OUT/JK2782.sorted.bam"
samtools markdup -r "$OUT/JK2782.sorted.bam" "$OUT/JK2782.dedup.bam"
samtools index "$OUT/JK2782.dedup.bam"
samtools flagstat "$OUT/JK2782.dedup.bam" | tee "$OUT/JK2782.flagstat.txt"

echo "[4/4] Running mapDamage2 (post-mortem C->T and G->A deamination check)..."
docker run --rm $PLAT -u "$UIDGID" -v "$ROOT:/work" -w /work "$IMG_MD" \
  mapDamage \
    -i results/direct_adna/JK2782.dedup.bam \
    -r data/mammoth_ref/Mammoth_MT_Krause.fasta \
    -d results/direct_adna/mapdamage_JK2782 \
    --no-stats

echo "DONE! Outputs in $OUT/mapdamage_JK2782"
ls -lh "$OUT/mapdamage_JK2782"
