# Track A Step 3 — Balanced Pairwise AI-SNP Panel Ablation (Leak-Free)

All panels use **50 LD-spaced SNPs (>=50 kb apart)** selected strictly inside each training split/fold.

## 5-Fold Stratified Cross-Validation Summary

| Strategy | Accuracy (mean ± std) | Macro-F1 (mean ± std) | EUR Recall (mean ± std) |
|---|---|---|---|
| Global In (Unweighted) | 0.9243 ± 0.0198 | 0.9125 ± 0.0212 | 0.6810 ± 0.0859 |
| Global In (Balanced ML) | 0.9139 ± 0.0268 | 0.9140 ± 0.0241 | 0.8527 ± 0.0321 |
| Balanced Pairwise (Balanced ML) | 0.9814 ± 0.0100 | 0.9792 ± 0.0106 | 0.9753 ± 0.0201 |

## Held-out 75/25 Split (Same Seed=42 as Step 2)

### 1. Baseline: Global In (Unweighted) — Acc=0.9302
```
              precision    recall  f1-score   support

         AFR       1.00      1.00      1.00        30
         EAS       1.00      0.96      0.98        26
         EUR       0.83      0.67      0.74        30
         SAS       0.92      0.97      0.94       129

    accuracy                           0.93       215
   macro avg       0.94      0.90      0.92       215
weighted avg       0.93      0.93      0.93       215
```

### 2. Global In + Balanced ML — Acc=0.9116
```
              precision    recall  f1-score   support

         AFR       1.00      1.00      1.00        30
         EAS       0.96      0.96      0.96        26
         EUR       0.70      0.77      0.73        30
         SAS       0.94      0.91      0.93       129

    accuracy                           0.91       215
   macro avg       0.90      0.91      0.90       215
weighted avg       0.91      0.91      0.91       215
```

### 3. Balanced Pairwise Panel + Balanced ML — Acc=0.9814
```
              precision    recall  f1-score   support

         AFR       1.00      1.00      1.00        30
         EAS       0.96      1.00      0.98        26
         EUR       0.94      0.97      0.95        30
         SAS       0.99      0.98      0.98       129

    accuracy                           0.98       215
   macro avg       0.97      0.99      0.98       215
weighted avg       0.98      0.98      0.98       215
```
