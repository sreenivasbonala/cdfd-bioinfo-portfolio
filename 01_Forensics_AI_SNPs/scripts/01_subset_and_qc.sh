#!/usr/bin/env bash
set -euo pipefail

# Track A - Step 1: Subset 1000 Genomes 30x GRCh38 chr22 to unrelated
# South Asian (BEB, GIH, ITU, PJL, STU) + global contrast (CEU, YRI, CHB)
# samples, run QC, LD pruning, PCA, and Fst using bcftools + plink2.

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DATA="$ROOT/data"
RESULTS="$ROOT/results"
mkdir -p "$RESULTS"

PED="$DATA/20130606_g1k_3202_samples_ped_population.txt"
VCF="$DATA/1kGP_chr22.vcf.gz"

# Use genomic PLINK2 from popgen_env (NOT /opt/homebrew/bin/plink which is PuTTY!)
CONDA_BASE="$(conda info --base)"
PLINK2="$CONDA_BASE/envs/popgen_env/bin/plink2"
BCFTOOLS="$(command -v bcftools)"

if [[ ! -x "$PLINK2" ]]; then
  echo "ERROR: plink2 not found at $PLINK2" >&2
  exit 1
fi

echo "[1/5] Preparing unrelated founder metadata (SAS + CEU + YRI + CHB)..."
awk 'NR>1 && $3==0 && $4==0 && ($6=="BEB" || $6=="GIH" || $6=="ITU" || $6=="PJL" || $6=="STU" || $6=="CEU" || $6=="YRI" || $6=="CHB") {print $2}' "$PED" > "$RESULTS/keep_samples.txt"

awk 'NR>1 && $3==0 && $4==0 && ($6=="BEB" || $6=="GIH" || $6=="ITU" || $6=="PJL" || $6=="STU" || $6=="CEU" || $6=="YRI" || $6=="CHB") {print $2 "\t" $6 "\t" $7}' "$PED" > "$RESULTS/sample_metadata.tsv"

# Header for metadata file
(echo -e "SampleID\tPopulation\tSuperpopulation"; cat "$RESULTS/sample_metadata.tsv") > "$RESULTS/sample_metadata.tmp"
mv "$RESULTS/sample_metadata.tmp" "$RESULTS/sample_metadata.tsv"

# Also prepare cluster file (FID IID Population) for plink2 Fst
awk 'NR>1 {print $1 "\t" $1 "\t" $2}' "$RESULTS/sample_metadata.tsv" > "$RESULTS/within_pop.tsv"
awk 'NR>1 {print $1 "\t" $1 "\t" $3}' "$RESULTS/sample_metadata.tsv" > "$RESULTS/within_superpop.tsv"

echo "Selected samples: $(wc -l < "$RESULTS/keep_samples.txt")"

if [[ -s "$VCF" ]]; then
  echo "[2/5] Filtering full local chr22 VCF to bi-allelic SNPs (MAF >= 0.05, unrelated samples)..."
  "$BCFTOOLS" view \
    -S "$RESULTS/keep_samples.txt" \
    -v snps -m2 -M2 \
    -q 0.05:minor \
    --threads 4 \
    -Oz -o "$RESULTS/sas_global_chr22_maf05.vcf.gz" \
    "$VCF"
  "$BCFTOOLS" index -f -t "$RESULTS/sas_global_chr22_maf05.vcf.gz"
elif [[ -s "$RESULTS/sas_global_chr22_maf05.vcf.gz" ]]; then
  echo "[2/5] Using pre-sliced 1000G GRCh38 chr22 VCF at $RESULTS/sas_global_chr22_maf05.vcf.gz"
else
  echo "ERROR: Neither $VCF nor $RESULTS/sas_global_chr22_maf05.vcf.gz exists." >&2
  exit 1
fi

echo "Retained variants: $("$BCFTOOLS" view -H "$RESULTS/sas_global_chr22_maf05.vcf.gz" | wc -l)"

echo "[3/5] Converting to PLINK2 pfile, QC, and LD pruning..."
"$PLINK2" \
  --vcf "$RESULTS/sas_global_chr22_maf05.vcf.gz" \
  --set-all-var-ids '@:#:$r:$a' \
  --new-id-max-allele-len 50 truncate \
  --double-id \
  --geno 0.02 \
  --maf 0.05 \
  --make-pgen \
  --out "$RESULTS/chr22_qc"

"$PLINK2" \
  --pfile "$RESULTS/chr22_qc" \
  --indep-pairwise 200 50 0.2 \
  --out "$RESULTS/chr22_ld"

echo "[4/5] Running PCA (global + SAS-only)..."
"$PLINK2" \
  --pfile "$RESULTS/chr22_qc" \
  --extract "$RESULTS/chr22_ld.prune.in" \
  --pca 10 \
  --out "$RESULTS/pca_global_chr22"

awk 'NR>1 && $3=="SAS" {print $1 "\t" $1}' "$RESULTS/sample_metadata.tsv" > "$RESULTS/sas_only_keep.tsv"
"$PLINK2" \
  --pfile "$RESULTS/chr22_qc" \
  --keep "$RESULTS/sas_only_keep.tsv" \
  --extract "$RESULTS/chr22_ld.prune.in" \
  --maf 0.01 \
  --pca 10 \
  --out "$RESULTS/pca_sas_chr22"

echo "[5/5] Computing pairwise Hudson Fst (superpopulations & populations)..."
"$PLINK2" \
  --pfile "$RESULTS/chr22_qc" \
  --pheno "$RESULTS/within_superpop.tsv" \
  --fst PHENO1 method=hudson report-variants \
  --out "$RESULTS/fst_superpop"

"$PLINK2" \
  --pfile "$RESULTS/chr22_qc" \
  --pheno "$RESULTS/within_pop.tsv" \
  --fst PHENO1 method=hudson \
  --out "$RESULTS/fst_pop"

echo "Done! Outputs written to $RESULTS"
ls -lh "$RESULTS"
