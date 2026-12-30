# CDFD Bioinformatics Portfolio — Forensic Genomics, Ancient DNA & Indian Salivary Microbiome

Hands-on, reproducible bioinformatics mini-projects aligned with the research themes of the **Laboratory of Genomics and Profiling Applications** (Dr. Madhusudan Reddy Nandineni, BRIC-CDFD, Hyderabad), developed and verified on Apple Silicon (Mac M4, 16 GB RAM).

---

## Summary of Real-World Analyses

| Track | Real Public Dataset | Methods & Tools | Key Verified Results |
|---|---|---|---|
| **A. Forensic AI-SNPs, LD, Microhaplotypes, DL & Kinship/DVI** | **1000 Genomes 30× GRCh38 `chr22`** (5 regions, 18 Mb, `n=859` unrelated founders, `50,553` phased SNPs, MAF ≥ 0.05) | `bcftools`, `PLINK v1.9/v2.0` (`--r2`, `--hardy`), PCA, Hudson `Fst`, Rosenberg's `In`, `He`/`PIC`/`RMP`/`PD`, Microhaplotype $A_e$, `scikit-learn` + **`PyTorch 2.14` MLP**, Haldane cM **Kinship/DVI sim** (`2,731` SNPs) | **6,346** microhaplotypes (top 20 `PD=0.94` vs SNP `0.43`); **Balanced 50 AI-SNP CV:** LogReg `98.14%`, RF `96.98%`, **PyTorch MLP `96.97%`** (`96.65%` at 20% dropout); `PLINK r²` caught **`chr22:41.48–42.13 Mb` LD block** (`r²=0.86–1.00`); **DVI (`LR≥10⁴`):** PO **`100.0%`**, UN **`0.00%`** FP. |
| **B. Ancient DNA & Local Ancestry** | **Ancient Mammoth (`JK2782`, `NC_007596.2`)** + **1000G `ASW` chr22** (`n=61`, 122 phased haplotypes, `YRI`+`CEU` refs, `49,782` SNPs, `21.3–83.5 cM`) | Docker Biocontainers: `AdapterRemoval 2.3.4` → `bwa aln 0.7.19` → `samtools 1.23.1` → `mapDamage2 2.2.3`; native **`FLARE v0.6.1`** (OpenJDK 26) | `JK2782`: **5' C→T = `17.89%`**, **3' G→A = `10.76%`**, mean **`82.9 bp`**. `ASW` `FLARE`: **AFR = `75.5%` / EUR = `24.5%`** (Delta SD `±0.031`, max `0.089`; `mu = 23.5%/76.5%`, purity `0.97–0.98`). |
| **C. Indian Salivary Microbiome** | **Sarkar, Stoneking & Nandineni (*PLOS ONE*, 2017)** (`n=92`: East=35, North=24, South=33; `2,163,495` reads, `785` OTUs, `165` genera) | Python (`scipy`, `scikit-learn`, `matplotlib`): Shannon & Observed OTUs (Kruskal-Wallis), Bray-Curtis MDS + 999-perm PERMANOVA, Core 37 OTUs | Shannon KW: **`H = 6.864, p = 0.0323`**; Bray-Curtis PERMANOVA: **`F = 2.791, R² = 0.0590, p = 0.0020`**; notable outlier: `AS08` (East) = `68.7%` *Chromobacterium*. |

---

## Visual Highlights

### Track A — Balanced Pairwise 50 AI-SNP Panel, LD (`r²`), Forensic Metrics & Degraded-DNA Dropout
![1000G Global PCA](01_Forensics_AI_SNPs/plots/01_pca_global.png)
![5-Fold Leak-Free CV Panel Comparison](01_Forensics_AI_SNPs/plots/07_panel_comparison_cv.png)
![LD r2 Heatmap in South Asians](01_Forensics_AI_SNPs/plots/08_ld_r2_heatmap_SAS_50_AI_SNPs.png)
![Forensic He/PIC/PD vs Microhaplotypes](01_Forensics_AI_SNPs/plots/09_forensic_he_pic_pd_and_mh.png)
![Degraded-DNA Dropout Curve](01_Forensics_AI_SNPs/plots/10_degraded_dna_dropout_curve.png)
![PyTorch MLP vs Classical ML](01_Forensics_AI_SNPs/plots/11_pytorch_mlp_vs_logreg_cv.png)
![Forensic Kinship & DVI Simulation](01_Forensics_AI_SNPs/plots/12_kinship_dvi_ibs_and_lr_SAS.png)

### Track B — Ancient DNA Damage & Chromosome-Wide Local Ancestry (`FLARE v0.6.1`)
![mapDamage2 Curves](02_Ancient_DNA/plots/01_adna_mapdamage_JK2782.png)
![ASW chr22 Delta Ancestry vs cM](02_Ancient_DNA/local_ancestry/plots/01_asw_chr22_delta_ancestry_vs_cM.png)
![ASW chr22 Painted Haplotype Tracts](02_Ancient_DNA/local_ancestry/plots/02_asw_chr22_haplotype_karyograms.png)

### Track C — Regional Diversity in the Indian Salivary Microbiome (`n=92`)
![Alpha Diversity by Region](03_Microbiome_PlantFungal/results/salivary_microbiome/plots/01_salivary_alpha_diversity_by_region.png)
![Top 12 Bacterial Genera](03_Microbiome_PlantFungal/results/salivary_microbiome/plots/03_salivary_top12_genera_by_region.png)

---

## Repository Structure

```text
CDFD_Bioinfo_Prep/
├── 01_Forensics_AI_SNPs/          # Scripts (00–05), summary CSVs, Fst, LD r², forensic, dropout, PyTorch & Kinship/DVI reports, 12 plots
├── 02_Ancient_DNA/                # aDNA Biocontainers (mapDamage2) + local_ancestry/ (FLARE v0.6.1, Delta Ancestry vs cM)
├── 03_Microbiome_PlantFungal/     # Salivary microbiome analysis script, stats report, 4 plots & Dual RNA-Seq guide
└── README.md
```

*(Raw VCFs, BAMs, FASTQs, PLINK binaries, and Figshare raw archives are intentionally excluded via `.gitignore`. See each folder's `README.md` or script headers for exact download/reproduction commands.)*

---

## Reproducing the Analyses

### Track A — Forensic AI-SNPs & Microhaplotypes
```bash
cd 01_Forensics_AI_SNPs
# Optional full chr22 (425 MiB): bash scripts/00_download_full_chr22.sh
bash scripts/01_subset_and_qc.sh
python scripts/02_ai_snps_microhaplotypes_ml.py
python scripts/03_balanced_ai_snps_ablation.py
python scripts/04_ld_forensic_metrics_dropout.py
python scripts/05_pytorch_dl_and_kinship_dvi.py
```

### Track B — Ancient DNA (`AdapterRemoval` → `bwa aln` → `samtools` → `mapDamage2`)
```bash
cd 02_Ancient_DNA
bash scripts/01_setup_eager_starter.sh
bash scripts/02_run_adna_mapdamage.sh   # Requires Docker Desktop
python scripts/03_plot_adna_damage.py
```

### Track C — Indian Salivary Microbiome
Download the dataset cited in *Sarkar, Stoneking & Nandineni (PLOS ONE, 2017)* into `03_Microbiome_PlantFungal/salivary_microbiome/`, then run:
```bash
cd 03_Microbiome_PlantFungal
python scripts/analyze_salivary_microbiome.py
```

---

## Known Limitations & Planned Extensions

1. **Track A scope:** Uses 5 slices covering **18 Mb of `chr22`** (`50,553` SNPs) from 1000 Genomes rather than genome-wide data or an independent Indian validation cohort. Top microhaplotypes require paralog/mappability checks before wet-lab primer design.
2. **Track B scope:** `mapDamage2` has been run on the ancient Mammoth mtDNA test sample (`JK2782`); running it on the downsampled human ancient BAM (`JK2067`) and adding `admixtools2` (`f3`/`f4`/`qpAdm`) with AADR are planned next steps. In `FLARE`, EM estimated `T = 46.9` generations for `ASW` (inflated vs. typical ~6–12 generations due to switch errors/gaps/short blips on 5 non-contiguous `chr22` chunks — documented in `local_ancestry_report.md`).
3. **Track C scope:** Uses the published OTU/genera summary tables without read-depth rarefaction prior to Observed OTUs comparison (min `8,815` vs. max `42,731` reads; Shannon and Bray-Curtis are relative-abundance-based). Re-denoising raw sequences (`QIIME 2`/`DADA2`) and adding *Colletotrichum truncatum* Dual RNA-Seq (`PRJNA800609`, `HISAT2` + `DESeq2` + `clusterProfiler`) are planned extensions.

---

## Apple Silicon (`arm64`) Note

On macOS with Homebrew PuTTY installed, `/opt/homebrew/bin/plink` may resolve to **PuTTY SSH `plink`**. Install genomic `plink`/`plink2`/`vcftools` in a dedicated Bioconda environment (`popgen_env`). Tools without native `osx-arm64` builds (e.g., `admixture`) can run via a Rosetta 2 (`CONDA_SUBDIR=osx-64`) environment or Docker (`--platform linux/amd64`).

## Data Sources & Citations

- **1000 Genomes Project (IGSR):** High-coverage 30× GRCh38 phased panel (`https://www.internationalgenome.org/`).
- **`nf-core/test-datasets` (`eager` branch):** Ancient Mammoth (`JK2782`, `NC_007596.2`) and human (`JK2067`) test data.
- **Sarkar A, Stoneking M, Nandineni MR (2017):** *Unraveling the human salivary microbiome diversity in Indian populations*, PLOS ONE (CC BY 4.0).
