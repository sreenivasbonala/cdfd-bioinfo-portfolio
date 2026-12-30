#!/usr/bin/env python3
"""
Track A - Step 2: Forensic AI-SNPs, Microhaplotypes (Ae & Entropy),
PCA Visualization, and Scikit-learn Ancestry Inference Classifier.

Designed to run in `pytorch_env` (numpy, pandas, scipy, scikit-learn, matplotlib)
on the real 1000 Genomes GRCh38 chr22 subset produced by 01_subset_and_qc.sh.
"""

from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.model_selection import StratifiedKFold, cross_val_predict, train_test_split
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import classification_report, confusion_matrix, accuracy_score

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
PLOTS = ROOT / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)

VCF = RESULTS / "sas_global_chr22_maf05.vcf.gz"
META_PATH = RESULTS / "sample_metadata.tsv"


def rosenberg_in(freqs: np.ndarray) -> float:
    """
    Rosenberg's Informativeness for Assignment (In) across K populations.
    freqs: shape (K,) alternate allele frequencies per population.
    """
    p = np.clip(np.asarray(freqs, dtype=np.float64), 1e-12, 1.0 - 1e-12)
    q = 1.0 - p
    p_bar = np.mean(p)
    q_bar = np.mean(q)
    term_avg = -p_bar * np.log(p_bar) - q_bar * np.log(q_bar)
    term_pops = np.mean(-p * np.log(p) - q * np.log(q))
    return float(max(0.0, term_avg - term_pops))


def load_vcf_genotypes(vcf_path: Path, sample_order: list[str], step: int = 1, max_snps: int = 25000):
    """
    Stream phased genotypes via bcftools query without blowing RAM.
    Returns positions (int array), var_ids (list), hap0/hap1 uint8 arrays (n_snps, n_samples).
    """
    cmd = [
        "bcftools", "query",
        "-f", "%CHROM:%POS:%REF:%ALT\t%POS[\t%GT]\n",
        str(vcf_path),
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    n_samples = len(sample_order)
    var_ids = []
    positions = []
    h0_list = []
    h1_list = []

    kept = 0
    for idx, line in enumerate(proc.stdout):
        if idx % step != 0:
            continue
        parts = line.rstrip("\n").split("\t")
        vid = parts[0]
        pos = int(parts[1])
        gts = parts[2:]
        if len(gts) != n_samples:
            continue
        h0 = np.empty(n_samples, dtype=np.int8)
        h1 = np.empty(n_samples, dtype=np.int8)
        valid = True
        for s_i, gt in enumerate(gts):
            if len(gt) >= 3 and gt[0] in ("0", "1") and gt[2] in ("0", "1"):
                h0[s_i] = 0 if gt[0] == "0" else 1
                h1[s_i] = 0 if gt[2] == "0" else 1
            else:
                valid = False
                break
        if not valid:
            continue
        var_ids.append(vid)
        positions.append(pos)
        h0_list.append(h0)
        h1_list.append(h1)
        kept += 1
        if kept >= max_snps:
            break

    proc.stdout.close()
    proc.wait()

    return (
        np.array(positions, dtype=np.int64),
        var_ids,
        np.vstack(h0_list),
        np.vstack(h1_list),
    )


def get_vcf_sample_order(vcf_path: Path) -> list[str]:
    out = subprocess.check_output(["bcftools", "query", "-l", str(vcf_path)], text=True)
    return [x.strip() for x in out.splitlines() if x.strip()]


def plot_pca():
    # Global PCA
    for prefix, group_col, title, fname in [
        ("pca_global_chr22", "Superpopulation", "1000G chr22 PCA: South Asian vs Global (Unrelated)", "01_pca_global.png"),
        ("pca_sas_chr22", "Population", "1000G chr22 PCA: Within South Asia (BEB, GIH, ITU, PJL, STU)", "02_pca_sas_only.png"),
    ]:
        vec_file = RESULTS / f"{prefix}.eigenvec"
        val_file = RESULTS / f"{prefix}.eigenval"
        if not vec_file.exists():
            continue
        df = pd.read_csv(vec_file, sep=r"\s+")
        df = df.rename(columns={"#IID": "SampleID", "IID": "SampleID"})
        vals = np.loadtxt(val_file)
        pct = 100.0 * vals / vals.sum()
        meta = pd.read_csv(META_PATH, sep="\t")
        merged = df.merge(meta, on="SampleID", how="left")

        fig, ax = plt.subplots(figsize=(8, 6), dpi=180)
        for grp, sub in merged.groupby(group_col):
            ax.scatter(sub["PC1"], sub["PC2"], s=28, alpha=0.8, label=f"{grp} (n={len(sub)})", edgecolors="none")
        ax.set_xlabel(f"PC1 ({pct[0]:.2f}% variance)")
        ax.set_ylabel(f"PC2 ({pct[1]:.2f}% variance)")
        ax.set_title(title, fontsize=12, fontweight="bold")
        ax.legend(frameon=True, fontsize=9)
        ax.grid(alpha=0.25)
        fig.tight_layout()
        fig.savefig(PLOTS / fname)
        plt.close(fig)
        print(f"Saved plot: {PLOTS / fname}")


def discover_microhaplotypes(positions, var_ids, h0, h1, pop_indices, window_bp=250, min_snps=2, max_snps=4):
    """
    Scan consecutive SNPs within window_bp (matching short-read/amplicon sequencing length)
    and compute forensic microhaplotype metrics:
      - Shannon Entropy (H)
      - Effective Number of Alleles (Ae = 1 / sum(p_i^2))
      - Average population In / Fst-like differentiation
    """
    n_snps = len(positions)
    rows = []
    i = 0
    while i < n_snps - 1:
        j = i + 1
        while j < n_snps and (positions[j] - positions[i]) <= window_bp and (j - i + 1) <= max_snps:
            j += 1
        count = j - i
        if count >= min_snps:
            # Build haplotype codes as integers (bit-packed across SNPs)
            block0 = h0[i:j, :]  # (count, n_samples)
            block1 = h1[i:j, :]
            weights = (1 << np.arange(count, dtype=np.int32))[:, None]
            code0 = (block0 * weights).sum(axis=0)
            code1 = (block1 * weights).sum(axis=0)
            all_haps = np.concatenate([code0, code1])
            _, counts = np.unique(all_haps, return_counts=True)
            probs = counts / counts.sum()
            ae = float(1.0 / np.sum(probs ** 2))
            entropy = float(-np.sum(probs * np.log2(probs)))

            # Mean within-SAS Ae
            sas_idx = pop_indices["__SAS__"]
            sas_haps = np.concatenate([code0[sas_idx], code1[sas_idx]])
            _, scounts = np.unique(sas_haps, return_counts=True)
            sprobs = scounts / scounts.sum()
            ae_sas = float(1.0 / np.sum(sprobs ** 2))

            span_bp = int(positions[j - 1] - positions[i])
            if ae >= 2.2:
                rows.append({
                    "mh_id": f"MH22:{positions[i]}-{positions[j-1]}",
                    "start_pos": int(positions[i]),
                    "end_pos": int(positions[j - 1]),
                    "span_bp": span_bp,
                    "n_snps": count,
                    "n_alleles_observed": len(counts),
                    "Ae_global": round(ae, 3),
                    "Ae_SAS": round(ae_sas, 3),
                    "entropy_bits": round(entropy, 3),
                    "snp_ids": ";".join(var_ids[i:j]),
                })
            i = j  # non-overlapping scan
        else:
            i += 1
    mh_df = pd.DataFrame(rows)
    if not mh_df.empty:
        mh_df = mh_df.sort_values(["Ae_global", "Ae_SAS"], ascending=False).reset_index(drop=True)
    return mh_df


def main():
    print("=== Track A: AI-SNPs, Microhaplotypes & ML Ancestry Classifier ===")
    plot_pca()

    meta = pd.read_csv(META_PATH, sep="\t")
    vcf_samples = get_vcf_sample_order(VCF)
    meta_idx = meta.set_index("SampleID").loc[vcf_samples].reset_index()

    print(f"Samples in VCF: {len(vcf_samples)}")
    print("Loading phased chr22 SNPs via bcftools (up to 60,000 SNPs across all chunks)...")
    positions, var_ids, h0, h1 = load_vcf_genotypes(VCF, vcf_samples, step=1, max_snps=60000)
    dosage = (h0 + h1).astype(np.float32)  # shape (n_snps, n_samples), values 0, 1, 2
    print(f"Loaded {dosage.shape[0]} SNPs x {dosage.shape[1]} unrelated samples")

    # Compute allele frequencies by Superpopulation (4 groups) and SAS sub-population (5 groups)
    superpops = ["AFR", "EAS", "EUR", "SAS"]
    sas_pops = ["BEB", "GIH", "ITU", "PJL", "STU"]

    sp_indices = {sp: np.where(meta_idx["Superpopulation"].values == sp)[0] for sp in superpops}
    sas_indices = {p: np.where(meta_idx["Population"].values == p)[0] for p in sas_pops}
    all_pop_indices = dict(sas_indices)
    all_pop_indices["__SAS__"] = sp_indices["SAS"]

    sp_freqs = np.column_stack([dosage[:, sp_indices[sp]].mean(axis=1) / 2.0 for sp in superpops])
    sas_freqs = np.column_stack([dosage[:, sas_indices[p]].mean(axis=1) / 2.0 for p in sas_pops])

    in_global = np.array([rosenberg_in(sp_freqs[i]) for i in range(sp_freqs.shape[0])])
    in_sas = np.array([rosenberg_in(sas_freqs[i]) for i in range(sas_freqs.shape[0])])

    ai_df = pd.DataFrame({
        "var_id": var_ids,
        "pos": positions,
        "In_global": np.round(in_global, 5),
        "In_SAS": np.round(in_sas, 5),
    })
    for k, sp in enumerate(superpops):
        ai_df[f"AF_{sp}"] = np.round(sp_freqs[:, k], 4)
    for k, p in enumerate(sas_pops):
        ai_df[f"AF_{p}"] = np.round(sas_freqs[:, k], 4)

    ai_global = ai_df.sort_values("In_global", ascending=False).head(100).reset_index(drop=True)
    ai_sas = ai_df.sort_values("In_SAS", ascending=False).head(100).reset_index(drop=True)
    ai_global.to_csv(RESULTS / "top100_AI_SNPs_global.csv", index=False)
    ai_sas.to_csv(RESULTS / "top100_AI_SNPs_SAS.csv", index=False)
    print(f"Saved top AI-SNP tables: top100_AI_SNPs_global.csv (max In={ai_global['In_global'].iloc[0]:.3f}), "
          f"top100_AI_SNPs_SAS.csv (max In={ai_sas['In_SAS'].iloc[0]:.3f})")

    # Plot heatmap of top 25 global AI-SNPs allele frequencies
    top25 = ai_global.head(25)
    freq_mat = top25[[f"AF_{sp}" for sp in superpops]].values
    fig, ax = plt.subplots(figsize=(6.5, 8), dpi=180)
    im = ax.imshow(freq_mat, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(len(superpops)))
    ax.set_xticklabels(superpops, fontweight="bold")
    ax.set_yticks(range(len(top25)))
    ax.set_yticklabels(top25["var_id"], fontsize=7)
    ax.set_title("Top 25 chr22 Global AI-SNPs (Alt Allele Freq)", fontsize=11, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, shrink=0.7)
    cbar.set_label("Alternate Allele Frequency")
    fig.tight_layout()
    fig.savefig(PLOTS / "03_top25_ai_snps_heatmap.png")
    plt.close(fig)

    # Scan candidate microhaplotypes on the exact same phased chr22 array (avoids reloading VCF!)
    print("Scanning contiguous phased chr22 SNPs (<=250 bp windows) for forensic microhaplotypes...")
    mh_df = discover_microhaplotypes(positions, var_ids, h0, h1, all_pop_indices, window_bp=250)
    mh_df.to_csv(RESULTS / "candidate_microhaplotypes_chr22.csv", index=False)
    print(f"Discovered {len(mh_df)} candidate microhaplotypes (Ae >= 2.2) across loaded chr22 SNPs")

    if not mh_df.empty:
        fig, ax = plt.subplots(figsize=(7.5, 4.8), dpi=180)
        ax.hist(mh_df["Ae_global"], bins=30, alpha=0.75, label="Global Ae", edgecolor="white")
        ax.hist(mh_df["Ae_SAS"], bins=30, alpha=0.65, label="South Asian Ae", edgecolor="white")
        ax.set_xlabel("Effective Number of Alleles (Ae)")
        ax.set_ylabel("Number of Candidate Microhaplotypes")
        ax.set_title("Candidate Forensic Microhaplotypes on chr22 (<=250 bp)", fontsize=11, fontweight="bold")
        ax.legend()
        ax.grid(alpha=0.25)
        fig.tight_layout()
        fig.savefig(PLOTS / "04_microhaplotype_Ae_distribution.png")
        plt.close(fig)

    # Train ML Ancestry Classifiers (leak-free: compute In on train split ONLY!)
    # Use LD-pruned SNPs? Even better: enforce >=50 kb spacing between selected AI-SNPs
    # so the 50-SNP forensic panel is genuinely independent across chr22!
    print("Training leak-free Scikit-learn ancestry classifiers (50 spaced AI-SNPs, min 50 kb apart)...")
    X_all = dosage.T  # (n_samples, n_snps)
    y_all = meta_idx["Superpopulation"].values

    X_train, X_test, y_train, y_test = train_test_split(
        X_all, y_all, test_size=0.25, random_state=42, stratify=y_all
    )

    # Compute In strictly on training split (avoids data leakage!)
    train_freqs = np.column_stack([X_train[y_train == sp].mean(axis=0) / 2.0 for sp in superpops])
    train_in = np.array([rosenberg_in(train_freqs[i]) for i in range(train_freqs.shape[0])])
    order = np.argsort(train_in)[::-1]
    selected = []
    selected_pos = []
    for idx in order:
        p = int(positions[idx])
        if all(abs(p - sp) >= 50000 for sp in selected_pos):
            selected.append(idx)
            selected_pos.append(p)
            if len(selected) == 50:
                break
    top50_idx = np.array(selected)

    X_tr_50 = X_train[:, top50_idx]
    X_te_50 = X_test[:, top50_idx]

    models = {
        "LogisticRegression": LogisticRegression(max_iter=1000, random_state=42),
        "RandomForest": RandomForestClassifier(n_estimators=300, random_state=42, n_jobs=-1),
    }

    summary_lines = ["# Track A - Forensic Ancestry Classifier Results (chr22, 50 AI-SNPs, Leak-Free Split)\n"]
    best_preds = None
    best_acc = -1.0
    best_name = ""

    for name, clf in models.items():
        clf.fit(X_tr_50, y_train)
        preds = clf.predict(X_te_50)
        acc = accuracy_score(y_test, preds)
        print(f"  {name} test accuracy (50 AI-SNPs): {acc:.4f}")
        summary_lines.append(f"## {name} (Test Accuracy = {acc:.4f})\n")
        summary_lines.append("```\n" + classification_report(y_test, preds) + "```\n")
        if acc > best_acc:
            best_acc = acc
            best_preds = preds
            best_name = name

    (RESULTS / "ml_ancestry_report.md").write_text("\n".join(summary_lines))

    # Plot confusion matrix for best model
    cm = confusion_matrix(y_test, best_preds, labels=superpops)
    fig, ax = plt.subplots(figsize=(5.8, 5.2), dpi=180)
    im = ax.imshow(cm, cmap="Blues")
    ax.set_xticks(range(len(superpops)))
    ax.set_yticks(range(len(superpops)))
    ax.set_xticklabels(superpops, fontweight="bold")
    ax.set_yticklabels(superpops, fontweight="bold")
    ax.set_xlabel("Predicted Ancestry")
    ax.set_ylabel("True Ancestry")
    ax.set_title(f"{best_name} (50 AI-SNPs, Acc={best_acc:.3f})", fontsize=11, fontweight="bold")
    for r in range(len(superpops)):
        for c in range(len(superpops)):
            ax.text(c, r, str(cm[r, c]), ha="center", va="center",
                    color="white" if cm[r, c] > cm.max() / 2 else "black", fontsize=12)
    fig.colorbar(im, ax=ax, shrink=0.75)
    fig.tight_layout()
    fig.savefig(PLOTS / "05_ancestry_confusion_matrix.png")
    plt.close(fig)

    print("ALL TRACK A ANALYSES & PLOTS COMPLETE!")


if __name__ == "__main__":
    main()
