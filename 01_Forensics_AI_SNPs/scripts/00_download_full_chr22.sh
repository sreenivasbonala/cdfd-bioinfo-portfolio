#!/usr/bin/env bash
set -euo pipefail

# Optional: download the full 425 MiB 1000 Genomes 30x GRCh38 chr22 VCF with resume (-C -)
DATA="$(cd "$(dirname "$0")/.." && pwd)/data"
URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"

echo "Downloading (with resume) full 1000G 30x chr22 VCF (~425 MiB)..."
curl -C - -fL --retry 5 -o "$DATA/1kGP_chr22.vcf.gz" "$URL"
curl -fL --retry 5 -o "$DATA/1kGP_chr22.vcf.gz.tbi" "${URL}.tbi"
ls -lh "$DATA/1kGP_chr22.vcf.gz" "$DATA/1kGP_chr22.vcf.gz.tbi"
