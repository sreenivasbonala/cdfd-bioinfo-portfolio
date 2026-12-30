#!/usr/bin/env bash
set -euo pipefail

# Upgrade 2: Real Chromosome-wide Local Ancestry Inference using FLARE v0.6.1
# Admixed target: 1000G GRCh38 ASW (n=61 unrelated founders, 122 phased haplotypes)
# Reference panel: 1000G YRI (AFR, n=120) + CEU (EUR, n=122)
# Regions: 5 sampled slices spanning chr22: 20.0 - 50.5 Mb (21.3 - 83.5 cM)

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/data"
RESULTS="$ROOT/results"
mkdir -p "$RESULTS"

echo "[1/3] Subsetting ASW VCF strictly to exact reference bi-allelic SNP sites..."
# Compress & tabix-index targets.tsv? bcftools view -T works directly on plain TSV (CHROM POS REF,ALT)
bcftools view \
  -T "$DATA/targets.tsv" \
  -v snps -m2 -M2 \
  -Oz -o "$DATA/asw_matched_chr22.vcf.gz" \
  "$DATA/asw_raw_chr22.vcf.gz"
bcftools index -f -t "$DATA/asw_matched_chr22.vcf.gz"

echo "Matched ASW SNPs: $(bcftools view -H "$DATA/asw_matched_chr22.vcf.gz" | wc -l)"

# Keep only exact shared bi-allelic sites in both ref and ASW VCFs
bcftools isec -n=2 -w1 -Oz -o "$DATA/ref_matched_chr22.vcf.gz" \
  "$DATA/ref_yri_ceu_chr22.vcf.gz" "$DATA/asw_matched_chr22.vcf.gz"
bcftools index -f -t "$DATA/ref_matched_chr22.vcf.gz"
bcftools isec -n=2 -w2 -Oz -o "$DATA/asw_exact_chr22.vcf.gz" \
  "$DATA/ref_matched_chr22.vcf.gz" "$DATA/asw_matched_chr22.vcf.gz"
bcftools index -f -t "$DATA/asw_exact_chr22.vcf.gz"
echo "Shared REF SNPs: $(bcftools view -H "$DATA/ref_matched_chr22.vcf.gz" | wc -l)"
echo "Shared ASW SNPs: $(bcftools view -H "$DATA/asw_exact_chr22.vcf.gz" | wc -l)"

# Clean genetic map (unique positions AND strictly non-decreasing cM)
awk 'BEGIN{prev=-1} ($3+0 >= prev) && !seen[$4]++ {print $1 "\t" $2 "\t" $3 "\t" $4; prev=$3+0}' \
  "$DATA/chr22_genetic.map" > "$DATA/chr22_genetic_clean.map"

echo "[2/3] Running FLARE v0.6.1 (native Apple Silicon OpenJDK)..."
java -Xmx4g -jar "$ROOT/tools/flare.jar" \
  ref="$DATA/ref_matched_chr22.vcf.gz" \
  ref-panel="$DATA/ref_panel.txt" \
  gt="$DATA/asw_exact_chr22.vcf.gz" \
  map="$DATA/chr22_genetic_clean.map" \
  out="$RESULTS/asw_chr22_flare" \
  min-maf=0.01 \
  min-mac=2 \
  nthreads=4

echo "[3/3] FLARE outputs:"
ls -lh "$RESULTS"/asw_chr22_flare*
