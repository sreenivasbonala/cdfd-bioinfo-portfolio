# Track A Upgrade 1 — LD (r²), Forensic Utility (He/PIC/RMP/PD) & Degraded-DNA Stress Test

## 1. Linkage Disequilibrium (`PLINK --r2 square`) in South Asians (`n=514`)

- **Panel size:** 50 balanced AI-SNPs (`≥50 kb` spaced across 18 Mb of `chr22`)
- **Monomorphic SNPs inside SAS (`AF_SAS = 0`):** `1` (shown in gray on the LD heatmap)
- **Mean off-diagonal `r²` (polymorphic pairs):** `0.0133`
- **Max off-diagonal `r²`:** `1.0000`
- **Pairs with `r² ≥ 0.20`:** `14 / 1176`
- **High-LD pairs (`r² ≥ 0.20`):** 22:21410913:A:G–22:21488524:C:T (`r²=0.487`, 77.6 kb), 22:28741169:A:G–22:28820734:C:T (`r²=0.331`, 79.6 kb), 22:36359453:A:G–22:36421947:T:A (`r²=0.338`, 62.5 kb), 22:41476220:C:T–22:41656013:G:T (`r²=1.0`, 179.8 kb), 22:41476220:C:T–22:41965233:C:T (`r²=0.955`, 489.0 kb), 22:41476220:C:T–22:42038617:G:A (`r²=0.907`, 562.4 kb), 22:41476220:C:T–22:42125572:G:A (`r²=0.86`, 649.4 kb), 22:41656013:G:T–22:41965233:C:T (`r²=0.955`, 309.2 kb), 22:41656013:G:T–22:42038617:G:A (`r²=0.907`, 382.6 kb), 22:41656013:G:T–22:42125572:G:A (`r²=0.86`, 469.6 kb), 22:41965233:C:T–22:42038617:G:A (`r²=0.955`, 73.4 kb), 22:41965233:C:T–22:42125572:G:A (`r²=0.909`, 160.3 kb), 22:42038617:G:A–22:42125572:G:A (`r²=0.953`, 87.0 kb), 22:42499669:G:A–22:42571235:G:C (`r²=0.421`, 71.6 kb)

## 2. Forensic Utility Metrics in South Asians (`n=514`)

- **HWE exact test (`PLINK2 --hardy`):** nominal `p < 0.05` = `5/50`, Bonferroni (`p < 0.001`) = `1/50`
- **50 AI-SNPs (mean in SAS):** `He = 0.3067`, `PIC = 0.2442`, `PD = 0.4259`
- **Top 20 Microhaplotypes (≤250 bp, mean in SAS):** `He = 0.8098`, `PIC = 0.7852`, `PD = 0.9380`, `Ae = 5.50`
- **Illustrative product-rule RMP (50 AI-SNPs, SAS):** `3.538e-14` (~1 in `28,262,969,206,752`) *(assumes independence; see high-LD pairs note above — real forensic kits prune any pair with `r² > 0.1–0.2` and validate across all 22 autosomes)*

## 3. Degraded-DNA Dropout Curve (5-Fold Leak-Free CV, 10 Random Draws/Fold)

```
 dropout_pct                        strategy  accuracy_mean  accuracy_std  macro_f1_mean  macro_f1_std  eur_recall_mean  eur_recall_std
           0          Global In (Unweighted)         0.9243        0.0198         0.9125        0.0212           0.6810          0.0859
           0 Balanced Pairwise (Balanced ML)         0.9814        0.0100         0.9792        0.0106           0.9753          0.0201
          10          Global In (Unweighted)         0.9112        0.0248         0.8904        0.0310           0.6107          0.1110
          10 Balanced Pairwise (Balanced ML)         0.9765        0.0081         0.9728        0.0092           0.9480          0.0349
          20          Global In (Unweighted)         0.8825        0.0230         0.8473        0.0319           0.5221          0.1070
          20 Balanced Pairwise (Balanced ML)         0.9665        0.0107         0.9600        0.0131           0.9039          0.0453
          30          Global In (Unweighted)         0.8474        0.0267         0.7863        0.0406           0.4295          0.1144
          30 Balanced Pairwise (Balanced ML)         0.9336        0.0141         0.9170        0.0189           0.7878          0.0692
          40          Global In (Unweighted)         0.7994        0.0267         0.6977        0.0467           0.3345          0.1075
          40 Balanced Pairwise (Balanced ML)         0.8774        0.0176         0.8361        0.0263           0.6023          0.0985
          50          Global In (Unweighted)         0.7345        0.0240         0.5617        0.0492           0.2391          0.0860
          50 Balanced Pairwise (Balanced ML)         0.8008        0.0236         0.7062        0.0442           0.3659          0.1006
          60          Global In (Unweighted)         0.6709        0.0184         0.4107        0.0453           0.1207          0.0640
          60 Balanced Pairwise (Balanced ML)         0.7152        0.0177         0.5292        0.0419           0.1838          0.0822
          70          Global In (Unweighted)         0.6251        0.0124         0.2804        0.0366           0.0492          0.0493
          70 Balanced Pairwise (Balanced ML)         0.6454        0.0136         0.3412        0.0394           0.0569          0.0551
```
