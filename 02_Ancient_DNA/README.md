# Track B — Ancient DNA (aDNA), Admixture & Local Ancestry Guide

## 1. Real Ancient DNA QC & Damage Curves (C-to-T / G-to-A) — COMPLETED!
*(Note: `nf-core/eager` 2.x threw a manifest config parse warning under Nextflow 26.04, so we run the exact same industry-standard tools directly via lightweight Biocontainers + native Mac M4 `samtools`!)*
- **Run script:**
  ```bash
  bash ~/Desktop/CDFD_Bioinfo_Prep/02_Ancient_DNA/scripts/02_run_adna_mapdamage.sh
  /opt/homebrew/Caskroom/miniforge/base/envs/pytorch_env/bin/python ~/Desktop/CDFD_Bioinfo_Prep/02_Ancient_DNA/scripts/03_plot_adna_damage.py
  ```
- **Pipeline:** `AdapterRemoval 2.3.4` → `bwa aln 0.7.19 (-l 1024 -n 0.01 -o 2)` → native `samtools 1.23.1` (`MAPQ >= 25`, `markdup -r`) → `mapDamage2 2.2.3`.
- **Outputs:** `results/direct_adna/mapdamage_JK2782/Fragmisincorporation_plot.pdf`, `Length_plot.pdf`, `5pCtoT_freq.txt`, `3pGtoA_freq.txt`, and `plots/01_adna_mapdamage_JK2782.png`.
- **Real Human Ancient DNA Raw Reads (1–2 small samples):**
  - Browse curated accessions in **SPAAM AncientMetagenomeDir**: https://github.com/SPAAM-community/AncientMetagenomeDir
  - Download 1–2 small FASTQs from **ENA**: https://www.ebi.ac.uk/ena
  - Or run `mapDamage2` on `data/human_bam/JK2067_downsampled_s0.1.bam` (12,473 real ancient human reads already downloaded!) against human chr/reference.

## 2. Population History, `f3`/`f4`, `qpAdm` (South Asia + Ancient Genomes)
- **Real Dataset:** **Allen Ancient DNA Resource (AADR)** on Harvard Dataverse:
  https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/FFIDCW
- **Storage tip (93 GB free on Mac):** Do NOT download all archive variants. Open the **Files** tab and download only **one** 1240k or HO (Human Origins) set (`.geno`, `.snp`, `.ind`, `.anno`).
- **Mac M4 friendly tool:** Install **`admixtools2`** inside R (much simpler than compiling legacy C `ADMIXTOOLS`):
  ```r
  install.packages("remotes")
  remotes::install_github("uqrmaie1/admixtools")
  ```

## 3. Chromosome-Wide Local Ancestry (Delta Ancestry vs Position in cM)
- Use your phased `chr22` VCF from `01_Forensics_AI_SNPs/results/` (or phase with **Beagle**).
- Run **RFMix** or **FLARE** (Java JAR — runs natively on Mac M4!) against reference panels (`AFR`, `EUR`, `SAS` / `EAS`).
- Plot ancestry tracts and Delta Ancestry vs genetic position (cM) with `ggplot2` (already installed!) or `matplotlib`.
- *(Bonus)* Landscape genomics in R: install `vegan` (RDA) and `LEA` (LFMM).

## Notes on Apple Silicon M4 (`arm64`)
If a legacy tool (`admixture`, `mapdamage2`, `schmutzi`, `rfmix`) lacks an `osx-arm64` build:
```bash
CONDA_SUBDIR=osx-64 conda create -n x86_bio python=3.10
conda activate x86_bio
conda config --env --set subdir osx-64
```
Or run it inside Docker Desktop (`--platform linux/amd64`).
