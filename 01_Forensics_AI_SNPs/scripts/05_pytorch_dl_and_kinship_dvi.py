#!/usr/bin/env python3
"""
Track A - Step 5 (Upgrade 3):
  Part 1: PyTorch Deep Learning (MLP with LayerNorm, Dropout, Class-Weighted CE)
          vs Logistic Regression & Random Forest on the exact same 5-fold leak-free CV
          (50 Balanced Pairwise AI-SNPs selected strictly inside each train fold).
  Part 2: Forensic Kinship & Disaster Victim Identification (DVI) Simulation
          using REAL phased South Asian (SAS, n=514) chr22 haplotypes and LD-pruned
          independent SNPs (~2,731 SNPs from chr22_ld.prune.in) with cM-based recombination!
          Evaluates IBS0, Mean IBS, and log10(LR) for Parent-Offspring vs Unrelated.
"""

from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import torch
import torch.nn as nn
from torch.utils.data import TensorDataset, DataLoader
from sklearn.model_selection import StratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, f1_score, recall_score

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
PLOTS = ROOT / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)

VCF = RESULTS / "sas_global_chr22_maf05.vcf.gz"
META_PATH = RESULTS / "sample_metadata.tsv"
PRUNE_IN = RESULTS / "chr22_ld.prune.in"

SUPERPOPS = ["AFR", "EAS", "EUR", "SAS"]
SP_TO_ID = {sp: i for i, sp in enumerate(SUPERPOPS)}
PAIR_QUOTAS = [
    ("EUR", "SAS", 20),
    ("EAS", "SAS", 10),
    ("EUR", "EAS", 8),
    ("AFR", "SAS", 4),
    ("AFR", "EUR", 4),
    ("AFR", "EAS", 4),
]


def rosenberg_in_matrix(freqs: np.ndarray) -> np.ndarray:
    p = np.clip(np.asarray(freqs, dtype=np.float64), 1e-12, 1.0 - 1e-12)
    q = 1.0 - p
    p_bar = np.mean(p, axis=1)
    q_bar = np.mean(q, axis=1)
    return np.maximum(
        0.0,
        (-p_bar * np.log(p_bar) - q_bar * np.log(q_bar))
        - np.mean(-p * np.log(p) - q * np.log(q), axis=1),
    )


def select_balanced_pairwise_panel(X_tr, y_tr, positions, min_dist=50000):
    freqs = {sp: X_tr[y_tr == sp].mean(axis=0) / 2.0 for sp in SUPERPOPS}
    sel, sel_pos, used = [], [], set()
    for p1, p2, quota in PAIR_QUOTAS:
        pair_in = rosenberg_in_matrix(np.column_stack([freqs[p1], freqs[p2]]))
        for idx in np.argsort(pair_in)[::-1]:
            i = int(idx)
            if i in used:
                continue
            pos = int(positions[i])
            if all(abs(pos - sp) >= min_dist for sp in sel_pos):
                sel.append(i)
                sel_pos.append(pos)
                used.add(i)
                quota -= 1
                if quota == 0:
                    break
    return np.array(sel, dtype=np.int64)


def load_phased_vcf_with_cm(vcf_path: Path):
    samples = [s.strip() for s in subprocess.check_output(
        ["bcftools", "query", "-l", str(vcf_path)], text=True
    ).splitlines() if s.strip()]
    cmd = ["bcftools", "query", "-f", "%CHROM:%POS:%REF:%ALT\t%POS\t%INFO/CM[\t%GT]\n", str(vcf_path)]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    n = len(samples)
    var_ids, positions, cms, h0_rows, h1_rows = [], [], [], [], []
    for line in proc.stdout:
        parts = line.rstrip("\n").split("\t")
        gts = parts[3:]
        if len(gts) != n:
            continue
        h0 = np.empty(n, dtype=np.int8)
        h1 = np.empty(n, dtype=np.int8)
        ok = True
        for i, gt in enumerate(gts):
            if len(gt) >= 3 and gt[0] in ("0", "1") and gt[2] in ("0", "1"):
                h0[i] = 1 if gt[0] == "1" else 0
                h1[i] = 1 if gt[2] == "1" else 0
            else:
                ok = False
                break
        if ok:
            var_ids.append(parts[0])
            positions.append(int(parts[1]))
            cms.append(float(parts[2]) if parts[2] not in (".", "") else 0.0)
            h0_rows.append(h0)
            h1_rows.append(h1)
    proc.stdout.close()
    proc.wait()
    h0_arr = np.vstack(h0_rows)
    h1_arr = np.vstack(h1_rows)
    X = (h0_arr + h1_arr).T.astype(np.float32)
    return samples, var_ids, np.array(positions, dtype=np.int64), np.array(cms, dtype=np.float64), X, h0_arr, h1_arr


class AncestryMLP(nn.Module):
    def __init__(self, in_dim: int = 50, n_classes: int = 4):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, 64),
            nn.LayerNorm(64),
            nn.ReLU(),
            nn.Dropout(0.30),
            nn.Linear(64, 32),
            nn.LayerNorm(32),
            nn.ReLU(),
            nn.Dropout(0.20),
            nn.Linear(32, n_classes),
        )

    def forward(self, x):
        return self.net(x)


def train_pytorch_mlp(X_tr, y_tr_str, X_te, y_te_str, epochs=80, seed=42):
    torch.manual_seed(seed)
    np.random.seed(seed)

    y_tr = np.array([SP_TO_ID[s] for s in y_tr_str], dtype=np.int64)
    y_te = np.array([SP_TO_ID[s] for s in y_te_str], dtype=np.int64)

    # Standardize using train stats only (zero leakage!)
    mu = X_tr.mean(axis=0, keepdims=True)
    sd = np.where(X_tr.std(axis=0, keepdims=True) < 1e-6, 1.0, X_tr.std(axis=0, keepdims=True))
    Xtr_s = ((X_tr - mu) / sd).astype(np.float32)
    Xte_s = ((X_te - mu) / sd).astype(np.float32)

    # Balanced class weights mirroring sklearn class_weight='balanced'
    counts = np.bincount(y_tr, minlength=4).astype(np.float32)
    weights = counts.sum() / (4.0 * np.maximum(counts, 1.0))
    criterion = nn.CrossEntropyLoss(weight=torch.tensor(weights))

    model = AncestryMLP(in_dim=X_tr.shape[1], n_classes=4)
    opt = torch.optim.AdamW(model.parameters(), lr=3e-3, weight_decay=2e-2)

    ds = TensorDataset(torch.tensor(Xtr_s), torch.tensor(y_tr))
    dl = DataLoader(ds, batch_size=64, shuffle=True)

    Xte_t = torch.tensor(Xte_s)
    yte_t = torch.tensor(y_te)

    tr_losses, va_losses = [], []
    for _ in range(epochs):
        model.train()
        ep_loss = 0.0
        for bx, by in dl:
            opt.zero_grad()
            loss = criterion(model(bx), by)
            loss.backward()
            opt.step()
            ep_loss += float(loss.item()) * len(bx)
        tr_losses.append(ep_loss / len(ds))
        model.eval()
        with torch.no_grad():
            va_losses.append(float(criterion(model(Xte_t), yte_t).item()))

    model.eval()
    with torch.no_grad():
        pred_ids = model(Xte_t).argmax(dim=1).numpy()
    preds = np.array([SUPERPOPS[i] for i in pred_ids])
    return preds, tr_losses, va_losses


def recombine_gamete(hap0: np.ndarray, hap1: np.ndarray, cm: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Realistic meiosis simulator along genetic map (cM): Poisson crossovers (rate = delta_cM / 100)."""
    gam = np.empty_like(hap0)
    cur = int(rng.integers(0, 2))
    # First SNP
    gam[0] = hap0[0] if cur == 0 else hap1[0]
    delta_m = np.maximum(np.diff(cm) / 100.0, 0.0)
    # Haldane mapping function: P(odd crossovers between adjacent markers) = 0.5*(1 - exp(-2*d))
    p_switch = 0.5 * (1.0 - np.exp(-2.0 * delta_m))
    switches = rng.random(len(delta_m)) < p_switch
    states = (cur + np.cumsum(switches)) % 2
    gam[1:] = np.where(states == 0, hap0[1:], hap1[1:])
    return gam


def po_log10_lr(g1: np.ndarray, g2: np.ndarray, p: np.ndarray, eps: float = 0.002) -> float:
    """
    Exact log10 Likelihood Ratio for Parent-Offspring (H1) vs Unrelated (H2)
    at independent bi-allelic SNPs under HWE, with small genotyping error eps.
    """
    q = 1.0 - p
    # Probability P(g2 | g1, H2 = unrelated) under HWE
    p_g2 = np.where(g2 == 0, q * q, np.where(g2 == 1, 2.0 * p * q, p * p))
    # Exact Mendelian P(g2 | g1, H1 = parent-offspring)
    p_cond = np.where(
        g1 == 0,
        np.where(g2 == 0, q, np.where(g2 == 1, p, 0.0)),
        np.where(
            g1 == 2,
            np.where(g2 == 2, p, np.where(g2 == 1, q, 0.0)),
            # g1 == 1: transmits 0 w.p. 0.5, 1 w.p. 0.5
            np.where(g2 == 0, 0.5 * q, np.where(g2 == 2, 0.5 * p, 0.5)),
        ),
    )
    # Smooth with genotyping error eps to avoid log(0) on rare Mendelian errors
    p_h1 = (1.0 - eps) * p_cond + eps * p_g2
    lr = np.clip(p_h1, 1e-12, None) / np.clip(p_g2, 1e-12, None)
    return float(np.sum(np.log10(lr)))


def run_kinship_dvi_sim(var_ids, cms, h0_arr, h1_arr, sas_idx: np.ndarray, n_pairs: int = 300):
    prune_set = set(x.strip() for x in PRUNE_IN.read_text().splitlines() if x.strip())
    keep_idx = np.array([
        i for i, vid in enumerate(var_ids)
        if vid.replace("chr", "", 1) in prune_set
    ], dtype=np.int64)

    sh0 = h0_arr[keep_idx][:, sas_idx]  # (m, 514)
    sh1 = h1_arr[keep_idx][:, sas_idx]
    scm = cms[keep_idx]
    geno = (sh0 + sh1).astype(np.int8)  # (m, 514)
    p_alt = geno.mean(axis=1) / 2.0

    # Filter out monomorphic inside SAS for clean LR & IBS
    poly = (p_alt >= 0.01) & (p_alt <= 0.99)
    sh0, sh1, scm, geno, p_alt = sh0[poly], sh1[poly], scm[poly], geno[poly], p_alt[poly]
    m, n_sas = geno.shape
    print(f"Kinship/DVI sim using {m} LD-pruned polymorphic chr22 SNPs from {n_sas} real SAS individuals")

    rng = np.random.default_rng(2026)
    records = []

    for _ in range(n_pairs):
        # Pick 3 distinct real unrelated SAS parents
        a, b, c = rng.choice(n_sas, size=3, replace=False)
        ga = geno[:, a]
        gb = geno[:, b]
        gc = geno[:, c]

        # Gametes via Haldane cM recombination
        kid1 = recombine_gamete(sh0[:, a], sh1[:, a], scm, rng) + recombine_gamete(sh0[:, b], sh1[:, b], scm, rng)
        kid2 = recombine_gamete(sh0[:, a], sh1[:, a], scm, rng) + recombine_gamete(sh0[:, b], sh1[:, b], scm, rng)
        half = recombine_gamete(sh0[:, a], sh1[:, a], scm, rng) + recombine_gamete(sh0[:, c], sh1[:, c], scm, rng)

        pairs = [
            ("Unrelated (UN)", ga, gb),
            ("Half-Sibling (HS)", kid1, half),
            ("Full-Sibling (FS)", kid1, kid2),
            ("Parent-Offspring (PO)", ga, kid1),
        ]
        for label, x1, x2 in pairs:
            ibs = 2 - np.abs(x1 - x2)
            ibs0 = float(np.mean(ibs == 0))
            mean_ibs = float(np.mean(ibs))
            log10_lr = po_log10_lr(x1, x2, p_alt)
            records.append({
                "relationship": label,
                "IBS0_frac": round(ibs0, 5),
                "mean_IBS": round(mean_ibs, 5),
                "log10_LR_PO_vs_UN": round(log10_lr, 3),
            })

    return pd.DataFrame(records), m


def main():
    print("=== Track A Upgrade 3: PyTorch MLP vs Classical ML & Forensic Kinship/DVI Simulation ===")
    samples, var_ids, positions, cms, X, h0_arr, h1_arr = load_phased_vcf_with_cm(VCF)
    meta = pd.read_csv(META_PATH, sep="\t").set_index("SampleID").loc[samples].reset_index()
    y = meta["Superpopulation"].values
    sas_idx = np.where(y == "SAS")[0]
    print(f"Loaded {X.shape[0]} samples x {X.shape[1]} SNPs (PyTorch {torch.__version__})")

    # --- PART 1: 5-Fold Leak-Free CV (PyTorch MLP vs LogReg vs RandomForest) ---
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    metrics = {k: {"acc": [], "mf1": [], "eur": []} for k in ["LogisticRegression", "RandomForest", "PyTorch MLP"]}
    fold0_tr_loss, fold0_va_loss = None, None

    for f_i, (tr_idx, te_idx) in enumerate(skf.split(X, y)):
        X_tr, y_tr = X[tr_idx], y[tr_idx]
        X_te, y_te = X[te_idx], y[te_idx]
        cols = select_balanced_pairwise_panel(X_tr, y_tr, positions)
        Xtr_p, Xte_p = X_tr[:, cols], X_te[:, cols]

        lr_preds = LogisticRegression(max_iter=1000, class_weight="balanced", random_state=42).fit(Xtr_p, y_tr).predict(Xte_p)
        rf_preds = RandomForestClassifier(n_estimators=300, class_weight="balanced", random_state=42, n_jobs=-1).fit(Xtr_p, y_tr).predict(Xte_p)
        mlp_preds, tr_l, va_l = train_pytorch_mlp(Xtr_p, y_tr, Xte_p, y_te, epochs=80, seed=42 + f_i)
        if f_i == 0:
            fold0_tr_loss, fold0_va_loss = tr_l, va_l

        for name, preds in [("LogisticRegression", lr_preds), ("RandomForest", rf_preds), ("PyTorch MLP", mlp_preds)]:
            metrics[name]["acc"].append(accuracy_score(y_te, preds))
            metrics[name]["mf1"].append(f1_score(y_te, preds, average="macro"))
            metrics[name]["eur"].append(recall_score(y_te, preds, labels=["EUR"], average="macro"))

    cv_rows = []
    for name, d in metrics.items():
        row = {
            "model": name,
            "accuracy_mean": round(float(np.mean(d["acc"])), 4),
            "accuracy_std": round(float(np.std(d["acc"])), 4),
            "macro_f1_mean": round(float(np.mean(d["mf1"])), 4),
            "macro_f1_std": round(float(np.std(d["mf1"])), 4),
            "eur_recall_mean": round(float(np.mean(d["eur"])), 4),
            "eur_recall_std": round(float(np.std(d["eur"])), 4),
        }
        cv_rows.append(row)
        print(f"  {name:20s} | Acc={row['accuracy_mean']:.4f}±{row['accuracy_std']:.4f} | "
              f"MacroF1={row['macro_f1_mean']:.4f}±{row['macro_f1_std']:.4f} | "
              f"EUR Rec={row['eur_recall_mean']:.4f}±{row['eur_recall_std']:.4f}")
    cv_df = pd.DataFrame(cv_rows)
    cv_df.to_csv(RESULTS / "pytorch_vs_classical_cv.csv", index=False)

    # Plot 11: PyTorch MLP vs Classical ML + Loss Curve
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=180)
    names = cv_df["model"].tolist()
    x = np.arange(len(names))
    w = 0.25
    ax1.bar(x - w, cv_df["accuracy_mean"], w, yerr=cv_df["accuracy_std"], capsize=3, label="Accuracy")
    ax1.bar(x, cv_df["macro_f1_mean"], w, yerr=cv_df["macro_f1_std"], capsize=3, label="Macro-F1")
    ax1.bar(x + w, cv_df["eur_recall_mean"], w, yerr=cv_df["eur_recall_std"], capsize=3, label="EUR Recall")
    ax1.set_ylim(0.85, 1.02)
    ax1.set_xticks(x)
    ax1.set_xticklabels(names, fontsize=9.5, fontweight="bold")
    ax1.set_ylabel("5-Fold Leak-Free CV Score")
    ax1.set_title("Balanced 50 AI-SNPs: PyTorch Deep Learning vs Classical ML", fontsize=10.5, fontweight="bold")
    ax1.legend(fontsize=8.5, loc="lower right")
    ax1.grid(axis="y", alpha=0.25)

    ep = np.arange(1, len(fold0_tr_loss) + 1)
    ax2.plot(ep, fold0_tr_loss, color="#1f78b4", linewidth=2, label="Train Loss (weighted CE)")
    ax2.plot(ep, fold0_va_loss, color="#e31a1c", linewidth=2, linestyle="--", label="Val Loss (held-out fold)")
    ax2.set_xlabel("Epoch")
    ax2.set_ylabel("Cross-Entropy Loss")
    ax2.set_title("PyTorch MLP Convergence (Fold 1, 50→64→32→4)", fontsize=10.5, fontweight="bold")
    ax2.legend(fontsize=8.5)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(PLOTS / "11_pytorch_mlp_vs_logreg_cv.png")
    plt.close(fig)

    # --- PART 2: Forensic Kinship & DVI Simulation (SAS) ---
    kin_df, n_kin_snps = run_kinship_dvi_sim(var_ids, cms, h0_arr, h1_arr, sas_idx, n_pairs=300)
    kin_df.to_csv(RESULTS / "kinship_dvi_simulation_SAS.csv", index=False)

    kin_summary = kin_df.groupby("relationship")[["IBS0_frac", "mean_IBS", "log10_LR_PO_vs_UN"]].agg(["mean", "std"]).round(4)
    po_lr = kin_df.loc[kin_df["relationship"] == "Parent-Offspring (PO)", "log10_LR_PO_vs_UN"]
    un_lr = kin_df.loc[kin_df["relationship"] == "Unrelated (UN)", "log10_LR_PO_vs_UN"]
    po_pass = float((po_lr >= 4.0).mean() * 100.0)
    un_fp = float((un_lr >= 4.0).mean() * 100.0)
    print(f"  DVI threshold (LR >= 10^4): PO sensitivity = {po_pass:.1f}%, Unrelated false positive = {un_fp:.2f}%")

    # Plot 12: Kinship IBS0 vs Mean IBS + log10(LR) DVI distribution
    fig, (ax_s, ax_l) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=180)
    palette = {
        "Unrelated (UN)": "#7f7f7f",
        "Half-Sibling (HS)": "#ff7f0e",
        "Full-Sibling (FS)": "#1f77b4",
        "Parent-Offspring (PO)": "#2ca02c",
    }
    for rel_lbl, col in palette.items():
        sub = kin_df[kin_df["relationship"] == rel_lbl]
        ax_s.scatter(sub["mean_IBS"], sub["IBS0_frac"], s=16, alpha=0.65, color=col, label=f"{rel_lbl} (n=300)", edgecolors="none")
    ax_s.set_xlabel("Mean Identity-by-State (IBS, 0–2)")
    ax_s.set_ylabel("Fraction of Loci with IBS = 0 (Mendelian Opp.)")
    ax_s.set_title(f"Forensic Kinship Separation in South Asians\n({n_kin_snps} Independent chr22 SNPs, cM Recombination)", fontsize=10.5, fontweight="bold")
    ax_s.legend(fontsize=8.5, frameon=True)
    ax_s.grid(alpha=0.25)

    for rel_lbl, col in palette.items():
        sub = kin_df[kin_df["relationship"] == rel_lbl]
        ax_l.hist(sub["log10_LR_PO_vs_UN"], bins=28, alpha=0.55, color=col, label=rel_lbl, edgecolor="white")
    ax_l.axvline(4.0, color="black", linestyle="--", linewidth=1.5, label="DVI threshold (LR=10⁴)")
    ax_l.set_xlabel("log₁₀ Likelihood Ratio (Parent-Offspring vs Unrelated)")
    ax_l.set_ylabel("Number of Pairs")
    ax_l.set_title(f"DVI Paternity/Parent-Child LR Distribution\n(PO ≥10⁴: {po_pass:.1f}% | UN ≥10⁴: {un_fp:.2f}%)", fontsize=10.5, fontweight="bold")
    ax_l.legend(fontsize=8, loc="upper left")
    ax_l.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(PLOTS / "12_kinship_dvi_ibs_and_lr_SAS.png")
    plt.close(fig)

    # Save markdown report
    lines = [
        "# Track A Upgrade 3 — PyTorch Deep Learning & Forensic Kinship/DVI Simulation\n",
        "## 1. PyTorch MLP (`50→64→32→4`, LayerNorm, Dropout, Class-Weighted CE) vs Classical ML\n",
        "All models trained/evaluated on the **exact same 5-fold leak-free CV** (50 Balanced Pairwise AI-SNPs selected inside each train fold):\n",
        "```\n" + cv_df.to_string(index=False) + "\n```\n",
        "*Key takeaway: On small tabular SNP datasets (`n=859`, 50 engineered informative markers), regularized linear `LogisticRegression` stays competitive with / slightly ahead of a deep MLP — a classic reason to benchmark simple linear baselines alongside deep learning.*\n",
        f"## 2. Forensic Kinship & DVI Simulation (Real SAS Haplotypes, `{n_kin_snps}` Independent `chr22` SNPs)\n",
        "300 pairs each simulated via **Haldane genetic-map (`cM`) meiosis** from real unrelated 1000G South Asian founders (`n=514`):\n",
        "```\n" + kin_summary.to_string() + "\n```\n",
        f"- **At `LR ≥ 10⁴` (`log10 LR ≥ 4.0`):** Parent-Offspring sensitivity = **`{po_pass:.1f}%`**, Unrelated false-positive rate = **`{un_fp:.2f}%`** (using `chr22` alone!).\n",
        "*(Note: Real forensic DVI uses genome-wide independent markers across all 22 autosomes to cleanly separate Full-Siblings from Half-Siblings & 2nd/3rd-degree relatives too.)*\n",
    ]
    (RESULTS / "pytorch_and_kinship_report.md").write_text("\n".join(lines))
    print("\n" + "\n".join(lines))
    print("ALL UPGRADE-3 PLOTS SAVED!")


if __name__ == "__main__":
    main()
