# Track B Upgrade 2 — Chromosome-Wide Local Ancestry (`FLARE v0.6.1`, 1000G `ASW` chr22)

- **Admixed target:** 1000 Genomes 30× GRCh38 **`ASW`** (`n=61` unrelated founders, `122` phased haplotypes)
- **Reference panel:** 1000 Genomes **`YRI` (AFR, `n=120`)** + **`CEU` (EUR, `n=122`)**
- **Markers analyzed by FLARE:** `49782` shared phased bi-allelic SNPs across `5` sampled `chr22` segments (`21.32–83.49 cM`)
- **Mean chr22 Ancestry (`FLARE`):** **AFR = `75.48%`**, **EUR = `24.52%`** (textbook ASW expectation: ~75–80% AFR / ~20–25% EUR!)
- **Global individual AFR range (`n=61`):** `4.6%` to `99.7%` (SD = `22.5%`)
- **Delta Ancestry SD (`Local − Mean`):** `±0.0311` | Max `|Delta|` = `0.0894`

## Per-Segment Summary

```
 segment  pos_start_Mb  pos_end_Mb  cM_start  cM_end  n_snps  mean_AFR  mean_EUR  max_abs_delta_AFR
       1          20.0        22.0     21.32   25.88    4174    0.8036    0.1964             0.0894
       2          25.0        29.0     32.87   43.04    9908    0.7570    0.2430             0.0566
       3          33.0        37.0     46.71   54.00   10598    0.7420    0.2580             0.0581
       4          41.0        45.0     59.12   66.36   10738    0.7317    0.2683             0.0663
       5          46.5        50.5     69.87   83.49   14364    0.7660    0.2340             0.0827
```

*(Note: gray bands on the Delta Ancestry plot mark unsampled inter-chunk gaps — lines are intentionally broken there rather than interpolated.)*

## Methodological QC Note (`asw_chr22_flare.model`)
- **EM-estimated global proportions:** `mu = 23.5% EUR / 76.5% AFR` (reference panel self-copying purity `p[EUR][EUR] = 0.980`, `p[AFR][AFR] = 0.971`).
- **Caveat on `T = 46.9` generations:** Real African-American admixture is typically ~6–12 generations ago. FLARE's EM inflated `T` here likely because of **switch errors, unsampled inter-chunk gaps, and very short single-segment blips** visible in the painted tracts — a classic QC reason to inspect `.model` files and use full-chromosome contiguous data + larger reference panels before drawing demographic timing conclusions!
