# Track A Upgrade 3 — PyTorch Deep Learning & Forensic Kinship/DVI Simulation

## 1. PyTorch MLP (`50→64→32→4`, LayerNorm, Dropout, Class-Weighted CE) vs Classical ML

All models trained/evaluated on the **exact same 5-fold leak-free CV** (50 Balanced Pairwise AI-SNPs selected inside each train fold):

```
             model  accuracy_mean  accuracy_std  macro_f1_mean  macro_f1_std  eur_recall_mean  eur_recall_std
LogisticRegression         0.9814        0.0100         0.9792        0.0106           0.9753          0.0201
      RandomForest         0.9698        0.0158         0.9650        0.0176           0.9673          0.0301
       PyTorch MLP         0.9697        0.0153         0.9660        0.0163           0.9670          0.0165
```

*Key takeaway: On small tabular SNP datasets (`n=859`, 50 engineered informative markers), regularized linear `LogisticRegression` stays competitive with / slightly ahead of a deep MLP — a classic reason to benchmark simple linear baselines alongside deep learning.*

## 2. Forensic Kinship & DVI Simulation (Real SAS Haplotypes, `2731` Independent `chr22` SNPs)

300 pairs each simulated via **Haldane genetic-map (`cM`) meiosis** from real unrelated 1000G South Asian founders (`n=514`):

```
                      IBS0_frac         mean_IBS         log10_LR_PO_vs_UN          
                           mean     std     mean     std              mean       std
relationship                                                                        
Full-Sibling (FS)        0.0140  0.0163   1.7238  0.1214           63.0579  201.4052
Half-Sibling (HS)        0.0287  0.0206   1.6046  0.0644         -134.5469  205.2196
Parent-Offspring (PO)    0.0000  0.0000   1.6955  0.0100          154.0007   15.0480
Unrelated (UN)           0.0597  0.0104   1.5081  0.0178         -443.4205   71.7025
```

- **At `LR ≥ 10⁴` (`log10 LR ≥ 4.0`):** Parent-Offspring sensitivity = **`100.0%`**, Unrelated false-positive rate = **`0.00%`** (using `chr22` alone!).

*(Note: Real forensic DVI uses genome-wide independent markers across all 22 autosomes to cleanly separate Full-Siblings from Half-Siblings & 2nd/3rd-degree relatives too.)*
