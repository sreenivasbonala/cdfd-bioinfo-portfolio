# Track C — Indian Salivary Microbiome Analysis (n=92)

Dataset: *Sarkar, Stoneking & Nandineni (PLOS ONE, 2017)* — Figshare `5263900`.

- **Samples:** 92 across 3 regions ({'East': np.int64(35), 'South': np.int64(33), 'North': np.int64(24)})
- **OTUs:** 785 (total reads = 2,163,495; core OTUs matched = 37)
- **Observed OTUs Kruskal-Wallis:** H = 5.016, p = 0.0814
- **Shannon Diversity Kruskal-Wallis:** H = 6.864, p = 0.0323
- **Bray-Curtis PERMANOVA (999 perm):** pseudo-F = 2.791, R² = 0.0590, p = 0.0020

## Mean Observed OTUs & Shannon by Region

```
       ObservedOTUs                Shannon             TotalReads                   
              count    mean    std   count  mean   std      count      mean      std
Region                                                                              
East             35  306.20  82.16      35  3.78  0.51         35  22938.43  7246.41
North            24  330.21  66.83      24  4.04  0.28         24  22695.54  7770.25
South            33  339.52  68.05      33  4.00  0.26         33  24725.97  8459.49
```


## Top 12 Bacterial Genera (Mean Relative Abundance %)

- **Streptococcus:** 39.14%
- **Prevotella:** 10.27%
- **Granulicatella:** 7.04%
- **Veillonella:** 6.73%
- **Porphyromonas:** 6.39%
- **Leptotrichia:** 6.04%
- **Fusobacterium:** 4.69%
- **Actinomyces:** 4.17%
- **Gemella:** 3.69%
- **Neisseria:** 2.08%
- **Stenotrophomonas:** 1.77%
- **Chromobacterium:** 1.10%
