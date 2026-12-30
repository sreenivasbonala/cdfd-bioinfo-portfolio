#!/usr/bin/env python3
"""
Track A - Step 3: Balanced Pairwise Forensic AI-SNP Panel Design & Leak-Free Ablation.

Why?
In Step 2, ranking SNPs purely by 4-group global Rosenberg's In picked mostly
AFR-vs-nonAFR markers because AFR is most divergent (Fst ~0.14-0.19), leaving
EUR vs SAS (Fst ~0.037) under-represented -> EUR recall was only 0.67!

Here we compare 3 panel strategies (all 50 SNPs, >=50 kb spaced for LD independence,
evaluated strictly leak-free on BOTH a 75/25 split AND 5-fold stratified CV):
  1. Global In + Unweighted Logistic Regression (Baseline)
  2. Global In + class_weight='balanced' Logistic Regression
  3. Balanced Pairwise In Panel (EUR-SAS prioritized) + class_weight='balanced'
"""

from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.model_selection import StratifiedKFold, train_test_split
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score, recall_score, confusion_matrix, classification_report

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
PLOTS = ROOT / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)

VCF = RESULTS / "sas_global_chr22_maf05.vcf.gz"
META_PATH = RESULTS / "sample_metadata.tsv"
SUPERPOPS = ["AFR", "EAS", "EUR", "SAS"]
SAS_POPS = ["BEB", "GIH", "ITU", "PJL", "STU"]

# Real-world forensic quota: 50 LD-spaced SNPs emphasizing harder close pairs
PAIR_QUOTAS = [
    ("EUR", "SAS", 20),  # Closest pair (Fst ~ 0.037) -> needs the most markers!
    ("EAS", "SAS", 10),  # Intermediate pair (Fst ~ 0.073)
    ("EUR", "EAS", 8),   # Distant Eurasian pair (Fst ~ 0.115)
    ("AFR", "SAS", 4),
    ("AFR", "EUR", 4),
    ("AFR", "EAS", 4),
]  # Sum = 50


def rosenberg_in_matrix(freqs: np.ndarray) -> np.ndarray:
    """Vectorized Rosenberg's In across columns (populations). freqs: (n_snps, K)."""
    p = np.clip(np.asarray(freqs, dtype=np.float64), 1e-12, 1.0 - 1e-12)
    q = 1.0 - p
    p_bar = np.mean(p, axis=1)
    q_bar = np.mean(q, axis=1)
    term_avg = -p_bar * np.log(p_bar) - q_bar * np.log(q_bar)
    term_pops = np.mean(-p * np.log(p) - q * np.log(q), axis=1)
    return np.maximum(0.0, term_avg - term_pops)


def load_dosage(vcf_path: Path):
    samples = [s.strip() for s in subprocess.check_output(
        ["bcftools", "query", "-l", str(vcf_path)], text=True
    ).splitlines() if s.strip()]
    cmd = ["bcftools", "query", "-f", "%CHROM:%POS:%REF:%ALT\t%POS[\t%GT]\n", str(vcf_path)]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    n = len(samples)
    var_ids, positions, rows = [], [], []
    for line in proc.stdout:
        parts = line.rstrip("\n").split("\t")
        gts = parts[2:]
        if len(gts) != n:
            continue
        row = np.empty(n, dtype=np.int8)
        ok = True
        for i, gt in enumerate(gts):
            if len(gt) >= 3 and gt[0] in ("0", "1") and gt[2] in ("0", "1"):
                row[i] = (1 if gt[0] == "1" else 0) + (1 if gt[2] == "1" else 0)
            else:
                ok = False
                break
        if ok:
            var_ids.append(parts[0])
            positions.append(int(parts[1]))
            rows.append(row)
    proc.stdout.close()
    proc.wait()
    # Return X as (n_samples, n_snps) float32
    return samples, var_ids, np.array(positions, dtype=np.int64), np.vstack(rows).T.astype(np.float32)


def select_global_panel(X_tr, y_tr, positions, k=50, min_dist=50000):
    freqs = np.column_stack([X_tr[y_tr == sp].mean(axis=0) / 2.0 for sp in SUPERPOPS])
    scores = rosenberg_in_matrix(freqs)
    order = np.argsort(scores)[::-1]
    sel, sel_pos = [], []
    for idx in order:
        p = int(positions[idx])
        if all(abs(p - sp) >= min_dist for sp in sel_pos):
            sel.append(int(idx))
            sel_pos.append(p)
            if len(sel) == k:
                break
    return np.array(sel, dtype=np.int64), scores


def select_balanced_pairwise_panel(X_tr, y_tr, positions, min_dist=50000):
    freqs = {sp: X_tr[y_tr == sp].mean(axis=0) / 2.0 for sp in SUPERPOPS}
    sel, sel_pos, sel_pair, sel_score = [], [], [], []
    used = set()
    for p1, p2, quota in PAIR_QUOTAS:
        pair_mat = np.column_stack([freqs[p1], freqs[p2]])
        pair_in = rosenberg_in_matrix(pair_mat)
        order = np.argsort(pair_in)[::-1]
        picked = 0
        for idx in order:
            idx_i = int(idx)
            if idx_i in used:
                continue
            pos_i = int(positions[idx_i])
            if all(abs(pos_i - sp) >= min_dist for sp in sel_pos):
                sel.append(idx_i)
                sel_pos.append(pos_i)
                sel_pair.append(f"{p1}-{p2}")
                sel_score.append(float(pair_in[idx_i]))
                used.add(idx_i)
                picked += 1
                if picked == quota:
                    break
    return np.array(sel, dtype=np.int64), sel_pair, sel_score


def eval_strategy_cv(X, y, positions, mode: str, n_splits: int = 5):
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)
    accs, mf1s, eur_recs = [], [], []
    for tr_idx, te_idx in skf.split(X, y):
        X_tr, y_tr = X[tr_idx], y[tr_idx]
        X_te, y_te = X[te_idx], y[te_idx]
        if mode == "baseline":
            cols, _ = select_global_panel(X_tr, y_tr, positions)
            clf = LogisticRegression(max_iter=1000, random_state=42)
        elif mode == "global_balanced_ml":
            cols, _ = select_global_panel(X_tr, y_tr, positions)
            clf = LogisticRegression(max_iter=1000, class_weight="balanced", random_state=42)
        elif mode == "pairwise_balanced":
            cols, _, _ = select_balanced_pairwise_panel(X_tr, y_tr, positions)
            clf = LogisticRegression(max_iter=1000, class_weight="balanced", random_state=42)
        else:
            raise ValueError(mode)
        clf.fit(X_tr[:, cols], y_tr)
        preds = clf.predict(X_te[:, cols])
        accs.append(accuracy_score(y_te, preds))
        mf1s.append(f1_score(y_te, preds, average="macro"))
        eur_recs.append(recall_score(y_te, preds, labels=["EUR"], average="macro"))
    return (
        np.mean(accs), np.std(accs),
        np.mean(mf1s), np.std(mf1s),
        np.mean(eur_recs), np.std(eur_recs),
    )


def main():
    print("=== Track A Step 3: Balanced Pairwise AI-SNP Panel Ablation ===")
    samples, var_ids, positions, X = load_dosage(VCF)
    meta = pd.read_csv(META_PATH, sep="\t").set_index("SampleID").loc[samples].reset_index()
    y = meta["Superpopulation"].values
    print(f"Loaded matrix: {X.shape[0]} samples x {X.shape[1]} SNPs")

    # 1. Held-out 75/25 split (exact same seed=42 as Step 2 for direct apples-to-apples comparison!)
    X_tr, X_te, y_tr, y_te = train_test_split(X, y, test_size=0.25, random_state=42, stratify=y)

    g_cols, _ = select_global_panel(X_tr, y_tr, positions)
    p_cols, p_pairs, p_scores = select_balanced_pairwise_panel(X_tr, y_tr, positions)

    clf_base = LogisticRegression(max_iter=1000, random_state=42).fit(X_tr[:, g_cols], y_tr)
    pred_base = clf_base.predict(X_te[:, g_cols])

    clf_gbal = LogisticRegression(max_iter=1000, class_weight="balanced", random_state=42).fit(X_tr[:, g_cols], y_tr)
    pred_gbal = clf_gbal.predict(X_te[:, g_cols])

    clf_pair = LogisticRegression(max_iter=1000, class_weight="balanced", random_state=42).fit(X_tr[:, p_cols], y_tr)
    pred_pair = clf_pair.predict(X_te[:, p_cols])

    # 2. Save balanced 50-SNP panel table with frequencies across ALL groups
    panel_rows = []
    for idx_i, pair_lbl, pair_in in zip(p_cols, p_pairs, p_scores):
        row = {
            "var_id": var_ids[idx_i],
            "pos_GRCh38": int(positions[idx_i]),
            "target_pair": pair_lbl,
            "pair_In_train": round(pair_in, 4),
        }
        for sp in SUPERPOPS:
            row[f"AF_{sp}"] = round(float(X[y == sp, idx_i].mean() / 2.0), 4)
        for pop in SAS_POPS:
            row[f"AF_{pop}"] = round(float(X[meta["Population"].values == pop, idx_i].mean() / 2.0), 4)
        panel_rows.append(row)
    panel_df = pd.DataFrame(panel_rows)
    panel_df.to_csv(RESULTS / "balanced_50_AI_SNP_panel.csv", index=False)
    print(f"Saved balanced panel: {RESULTS / 'balanced_50_AI_SNP_panel.csv'} ({len(panel_df)} SNPs)")

    # 3. 5-fold stratified leak-free CV benchmark
    print("Running 5-fold leak-free stratified CV across all 3 strategies...")
    cv_results = {}
    for mode, label in [
        ("baseline", "Global In\n(Unweighted)"),
        ("global_balanced_ml", "Global In\n(Balanced ML)"),
        ("pairwise_balanced", "Balanced Pairwise\n(Balanced ML)"),
    ]:
        res = eval_strategy_cv(X, y, positions, mode, n_splits=5)
        cv_results[label] = res
        print(f"  {label.replace(chr(10), ' '):32s} | Acc={res[0]:.4f}±{res[1]:.4f} | MacroF1={res[2]:.4f}±{res[3]:.4f} | EUR Recall={res[4]:.4f}±{res[5]:.4f}")

    # 4. Write detailed comparison report
    lines = [
        "# Track A Step 3 — Balanced Pairwise AI-SNP Panel Ablation (Leak-Free)\n",
        "All panels use **50 LD-spaced SNPs (>=50 kb apart)** selected strictly inside each training split/fold.\n",
        "## 5-Fold Stratified Cross-Validation Summary\n",
        "| Strategy | Accuracy (mean ± std) | Macro-F1 (mean ± std) | EUR Recall (mean ± std) |",
        "|---|---|---|---|",
    ]
    for label, (am, asd, fm, fsd, em, esd) in cv_results.items():
        clean_lbl = label.replace("\n", " ")
        lines.append(f"| {clean_lbl} | {am:.4f} ± {asd:.4f} | {fm:.4f} ± {fsd:.4f} | {em:.4f} ± {esd:.4f} |")

    lines += [
        "\n## Held-out 75/25 Split (Same Seed=42 as Step 2)\n",
        f"### 1. Baseline: Global In (Unweighted) — Acc={accuracy_score(y_te, pred_base):.4f}\n```",
        classification_report(y_te, pred_base) + "```\n",
        f"### 2. Global In + Balanced ML — Acc={accuracy_score(y_te, pred_gbal):.4f}\n```",
        classification_report(y_te, pred_gbal) + "```\n",
        f"### 3. Balanced Pairwise Panel + Balanced ML — Acc={accuracy_score(y_te, pred_pair):.4f}\n```",
        classification_report(y_te, pred_pair) + "```\n",
    ]
    (RESULTS / "balanced_panel_ablation_report.md").write_text("\n".join(lines))

    # 5. Plot 06: Heatmap of the new balanced 50-SNP panel grouped by target pair
    freq_mat = panel_df[[f"AF_{sp}" for sp in SUPERPOPS]].values
    ylabels = [f"{r['target_pair']} | {r['var_id']}" for _, r in panel_df.iterrows()]
    fig, ax = plt.subplots(figsize=(7.2, 11.5), dpi=180)
    im = ax.imshow(freq_mat, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(len(SUPERPOPS)))
    ax.set_xticklabels(SUPERPOPS, fontweight="bold", fontsize=10)
    ax.set_yticks(range(len(ylabels)))
    ax.set_yticklabels(ylabels, fontsize=6.5)
    # Horizontal dividers between quota blocks
    cum = 0
    for _, _, q in PAIR_QUOTAS[:-1]:
        cum += q
        ax.axhline(cum - 0.5, color="white", linewidth=1.2)
    ax.set_title("Balanced Pairwise Forensic 50 AI-SNP Panel (chr22)\nContrast Across All 4 Superpopulations", fontsize=11, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, shrink=0.55)
    cbar.set_label("Alternate Allele Frequency")
    fig.tight_layout()
    fig.savefig(PLOTS / "06_balanced_panel_heatmap.png")
    plt.close(fig)

    # 6. Plot 07: Side-by-side confusion matrices + 5-fold CV bar comparison
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=180)

    for ax, preds, title in [
        (axes[0], pred_base, f"Baseline: Global In\nAcc={accuracy_score(y_te, pred_base):.3f}, EUR Rec={recall_score(y_te, pred_base, labels=['EUR'], average='macro'):.2f}"),
        (axes[1], pred_pair, f"Balanced Pairwise Panel\nAcc={accuracy_score(y_te, pred_pair):.3f}, EUR Rec={recall_score(y_te, pred_pair, labels=['EUR'], average='macro'):.2f}"),
    ]:
        cm = confusion_matrix(y_te, preds, labels=SUPERPOPS)
        im = ax.imshow(cm, cmap="Blues", vmin=0, vmax=130)
        ax.set_xticks(range(4)); ax.set_yticks(range(4))
        ax.set_xticklabels(SUPERPOPS, fontweight="bold"); ax.set_yticklabels(SUPERPOPS, fontweight="bold")
        ax.set_xlabel("Predicted"); ax.set_ylabel("True")
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        for r in range(4):
            for c in range(4):
                ax.text(c, r, str(cm[r, c]), ha="center", va="center",
                        color="white" if cm[r, c] > 65 else "black", fontsize=11)

    labels = list(cv_results.keys())
    x = np.arange(len(labels))
    w = 0.25
    acc_m = [cv_results[l][0] for l in labels]
    acc_s = [cv_results[l][1] for l in labels]
    f1_m = [cv_results[l][2] for l in labels]
    f1_s = [cv_results[l][3] for l in labels]
    eur_m = [cv_results[l][4] for l in labels]
    eur_s = [cv_results[l][5] for l in labels]

    axb = axes[2]
    axb.bar(x - w, acc_m, w, yerr=acc_s, capsize=3, label="Accuracy")
    axb.bar(x, f1_m, w, yerr=f1_s, capsize=3, label="Macro-F1")
    axb.bar(x + w, eur_m, w, yerr=eur_s, capsize=3, label="EUR Recall")
    axb.set_ylim(0.5, 1.05)
    axb.set_xticks(x)
    axb.set_xticklabels(labels, fontsize=8.5)
    axb.set_ylabel("5-Fold CV Score")
    axb.set_title("5-Fold Leak-Free CV Comparison\n(50 LD-Spaced chr22 SNPs)", fontsize=10.5, fontweight="bold")
    axb.legend(fontsize=8, loc="lower right")
    axb.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(PLOTS / "07_panel_comparison_cv.png")
    plt.close(fig)

    print("Saved plots: 06_balanced_panel_heatmap.png & 07_panel_comparison_cv.png")
    print("DONE!")


if __name__ == "__main__":
    main()
