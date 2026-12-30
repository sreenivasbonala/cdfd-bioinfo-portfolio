# Track C — Microbiome & Plant-Fungal Interactions Guide

You ALREADY have the exact heavy tools installed on this Mac M4!
- **`qiime2-amplicon-2026.7`** conda env (already installed!)
- **`rnaseq`** conda env + **`hisat2`**, **`fastqc`**, **`multiqc`**, **`samtools`** (already installed!)
- R packages **`DESeq2`**, **`clusterProfiler`**, **`ggplot2`** (already installed!)

---

## Part 1: Dr. Nandineni Lab's Own Published Indian Salivary Microbiome Dataset — COMPLETED!
- **Paper:** Sarkar, Stoneking & Nandineni (*PLOS ONE*, 2017) — *"Unraveling the human salivary microbiome diversity in Indian populations"* (Figshare `5263900`, `n=92` across `East=35`, `North=24`, `South=33`).
- **Run script:**
  ```bash
  /opt/homebrew/Caskroom/miniforge/base/envs/pytorch_env/bin/python ~/Desktop/CDFD_Bioinfo_Prep/03_Microbiome_PlantFungal/scripts/analyze_salivary_microbiome.py
  ```
- **Outputs:** `results/salivary_microbiome/microbiome_stats_report.md`, `alpha_diversity_92samples.csv`, and **4 plots** in `results/salivary_microbiome/plots/` (Alpha diversity + Kruskal-Wallis, Bray-Curtis MDS + PERMANOVA, Top 12 genera stacked bar by Region, Core 37 OTUs heatmap).
- **Optional raw-reads upgrade:** Extract `92samples_original_sequences.rar` (59 MB) and denoise in `conda activate qiime2-amplicon-2026.7` (`DADA2`).

---

## Part 2: Plant-Fungal Dual RNA-Seq (*Colletotrichum truncatum*)
- **Real Data (NCBI SRA — pick just 4–6 small `SRR` runs: Control vs Infected!):**
  - **`PRJNA800609`**: Soybean (*Glycine max*) + *Colletotrichum truncatum* infection RNA-seq
  - **`PRJNA563581`**: *Colletotrichum truncatum* genomics / transcriptomics
  - Browse runs: https://www.ncbi.nlm.nih.gov/sra
- **Low-RAM Mac M4 Workflow (16 GB RAM friendly — use `HISAT2`, NOT `STAR`!):**
  1. Download 4–6 small `SRR` runs (`fasterq-dump` / ENA FASTQ links) into `dual_rnaseq_colletotrichum/` (~2–6 GB total).
  2. QC: `fastqc` + `multiqc`
  3. Dual alignment:
     - Build `hisat2-build` index for host plant genome + *C. truncatum* genome (or concatenated dual reference).
     - Align reads with `hisat2 -p 4` (fits comfortably in 16 GB RAM!).
  4. Count matrix (`featureCounts` / `htseq-count`) -> Differential Expression in R using **`DESeq2`** (already installed!) -> GO/KEGG enrichment with **`clusterProfiler`** (already installed!).

---

## Part 3: Fungal ITS Amplicon Analysis
- Follow the official *Fungal ITS analysis tutorial* on [QIIME 2 Forum](https://forum.qiime2.org/) with `qiime2-amplicon-2026.7` + `ITSxpress` + **UNITE** fungal reference database.
