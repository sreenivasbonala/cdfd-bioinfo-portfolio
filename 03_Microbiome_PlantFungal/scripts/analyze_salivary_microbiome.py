#!/usr/bin/env python3
"""
Track C - Part 1: Reproduce & Extend Dr. Madhusudan Reddy Nandineni Lab's
2017 Indian Salivary Microbiome Study (Sarkar, Stoneking & Nandineni, PLOS ONE 2017).

Handles extracted Figshare folder (salivary_microbiome/ or salivary_microbiome/5263900/).
Computes:
  1. Alpha diversity (Observed OTUs, Shannon H') by Indian Region + Kruskal-Wallis test
  2. Beta diversity (Bray-Curtis PCoA/MDS) by Region + 999-perm pseudo-F (PERMANOVA-style)
  3. Top 12 bacterial genera relative abundance stacked bar chart by Region
  4. Core 37 salivary OTUs log-relative-abundance heatmap across 92 Indian samples
"""

from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial.distance import pdist, squareform
from scipy.stats import kruskal
from sklearn.manifold import MDS

ROOT = Path(__file__).resolve().parent.parent
BASE_DATA = ROOT / "salivary_microbiome"
DATA = BASE_DATA / "5263900" if (BASE_DATA / "5263900").exists() else BASE_DATA
OUT = ROOT / "results" / "salivary_microbiome"
PLOTS = OUT / "plots"
OUT.mkdir(parents=True, exist_ok=True)
PLOTS.mkdir(parents=True, exist_ok=True)


def shannon_entropy(counts: np.ndarray) -> float:
    total = counts.sum()
    if total <= 0:
        return 0.0
    p = counts[counts > 0] / total
    return float(-np.sum(p * np.log(p)))


def permanova_pseudo_f(dist_mat: np.ndarray, groups: np.ndarray, n_perm: int = 999, seed: int = 42):
    """Exact Anderson (2001) one-way PERMANOVA pseudo-F and permutation p-value."""
    rng = np.random.default_rng(seed)
    n = dist_mat.shape[0]
    D2 = dist_mat ** 2
    ss_total = D2.sum() / (2.0 * n)

    def calc_f(g):
        uniq = np.unique(g)
        k = len(uniq)
        ss_w = 0.0
        for u in uniq:
            idx = np.where(g == u)[0]
            if len(idx) > 1:
                sub = D2[np.ix_(idx, idx)]
                ss_w += sub.sum() / (2.0 * len(idx))
        ss_a = ss_total - ss_w
        if ss_w <= 0:
            return 0.0, 0.0
        f_stat = (ss_a / (k - 1)) / (ss_w / (n - k))
        r2 = ss_a / ss_total if ss_total > 0 else 0.0
        return float(f_stat), float(r2)

    obs_f, obs_r2 = calc_f(groups)
    ge = 1
    for _ in range(n_perm):
        perm_f, _ = calc_f(rng.permutation(groups))
        if perm_f >= obs_f:
            ge += 1
    p_val = ge / (n_perm + 1)
    return obs_f, obs_r2, p_val


def parse_fasta_ids(path: Path) -> list[str]:
    ids = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            ids.append(line[1:].strip().split()[0])
    return ids


def main():
    otu_path = DATA / "92sampotus_table785otus.txt"
    gen_path = DATA / "Bacterial_genera_distribution.csv"
    core_path = DATA / "core37OTUs.txt"

    # Load genera CSV first to capture official Sample -> Region mapping
    gen_df = pd.read_csv(gen_path)
    gen_df["Sample"] = gen_df["Sample"].astype(str).str.strip()
    gen_df["Region"] = gen_df["Region"].astype(str).str.strip()
    region_map = dict(zip(gen_df["Sample"], gen_df["Region"]))
    print(f"Loaded genera table: {gen_df.shape[0]} samples x {gen_df.shape[1]-2} genera")
    print("Regions:", gen_df["Region"].value_counts().to_dict())

    # Load OTU table (samples x 785 OTUs)
    otu_df = pd.read_csv(otu_path, sep="\t", index_col=0)
    otu_df.index = otu_df.index.astype(str).str.strip()
    otu_df = otu_df.apply(pd.to_numeric, errors="coerce").fillna(0)
    # Remove trailing empty columns if any
    otu_df = otu_df.loc[:, [c for c in otu_df.columns if not str(c).startswith("Unnamed")]]
    print(f"Loaded OTU table: {otu_df.shape[0]} samples x {otu_df.shape[1]} OTUs (total reads={int(otu_df.values.sum())})")

    regions = otu_df.index.map(lambda s: region_map.get(s, "Unknown")).values
    region_order = sorted(pd.unique(regions))

    # Relative abundance
    rel_otu = otu_df.div(otu_df.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)

    # 1. Alpha Diversity + Kruskal-Wallis test across Indian regions
    alpha = pd.DataFrame({
        "SampleID": otu_df.index,
        "Region": regions,
        "StateCode": [re.sub(r"\d+", "", s) for s in otu_df.index],
        "TotalReads": otu_df.sum(axis=1).values.astype(int),
        "ObservedOTUs": (otu_df.values > 0).sum(axis=1),
        "Shannon": [shannon_entropy(row) for row in otu_df.values],
    })
    alpha.to_csv(OUT / "alpha_diversity_92samples.csv", index=False)

    obs_groups = [alpha.loc[alpha["Region"] == r, "ObservedOTUs"].values for r in region_order]
    sh_groups = [alpha.loc[alpha["Region"] == r, "Shannon"].values for r in region_order]
    kw_obs_h, kw_obs_p = kruskal(*obs_groups)
    kw_sh_h, kw_sh_p = kruskal(*sh_groups)

    # Color palette per region
    cmap = plt.get_cmap("Set2")
    reg_colors = {r: cmap(i % 8) for i, r in enumerate(region_order)}

    rng = np.random.default_rng(42)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8), dpi=180)
    for ax, col, ylabel, title in [
        (axes[0], "ObservedOTUs", "Observed OTUs", f"Observed OTUs by Region\n(Kruskal-Wallis H={kw_obs_h:.2f}, p={kw_obs_p:.4f})"),
        (axes[1], "Shannon", "Shannon Index (H')", f"Shannon Alpha Diversity by Region\n(Kruskal-Wallis H={kw_sh_h:.2f}, p={kw_sh_p:.4f})"),
    ]:
        data_list = [alpha.loc[alpha["Region"] == r, col].values for r in region_order]
        bp = ax.boxplot(data_list, patch_artist=True, showfliers=False)
        for patch, r in zip(bp["boxes"], region_order):
            patch.set_facecolor(reg_colors[r])
            patch.set_alpha(0.6)
        for i, vals in enumerate(data_list, start=1):
            jitter = rng.uniform(-0.14, 0.14, size=len(vals))
            ax.scatter(np.full_like(vals, i, dtype=float) + jitter, vals, s=18, color="#222222", alpha=0.65, zorder=3)
        ax.set_xticks(range(1, len(region_order) + 1))
        ax.set_xticklabels([f"{r}\n(n={len(alpha[alpha['Region']==r])})" for r in region_order], fontsize=9)
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(PLOTS / "01_salivary_alpha_diversity_by_region.png")
    plt.close(fig)

    # 2. Beta Diversity (Bray-Curtis on OTUs + PCoA/MDS + PERMANOVA)
    bc_dist = squareform(pdist(rel_otu.values, metric="braycurtis"))
    bc_dist = np.nan_to_num(bc_dist, nan=0.0)
    f_stat, r2, perm_p = permanova_pseudo_f(bc_dist, regions, n_perm=999)

    mds = MDS(n_components=2, metric="precomputed", init="random", random_state=42, normalized_stress="auto")
    coords = mds.fit_transform(bc_dist)

    fig, ax = plt.subplots(figsize=(7.6, 5.8), dpi=180)
    for r in region_order:
        idx = np.where(regions == r)[0]
        ax.scatter(coords[idx, 0], coords[idx, 1], color=reg_colors[r], s=55, edgecolor="k",
                   linewidth=0.45, alpha=0.9, label=f"{r} (n={len(idx)})")
    ax.set_xlabel("MDS1 (Bray-Curtis Dissimilarity)")
    ax.set_ylabel("MDS2 (Bray-Curtis Dissimilarity)")
    ax.set_title(f"Indian Salivary Microbiome Beta Diversity (n=92, 785 OTUs)\nPERMANOVA: F={f_stat:.2f}, R²={r2:.3f}, p={perm_p:.4f}",
                 fontsize=10.5, fontweight="bold")
    ax.legend(frameon=True, fontsize=9)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(PLOTS / "02_salivary_braycurtis_by_region.png")
    plt.close(fig)

    # 3. Top 12 Bacterial Genera Stacked Bar Chart (grouped by Region)
    gen_mat = gen_df.drop(columns=["Sample", "Region"]).apply(pd.to_numeric, errors="coerce").fillna(0)
    gen_rel = gen_mat.div(gen_mat.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    top12 = gen_rel.mean(axis=0).sort_values(ascending=False).head(12).index.tolist()

    plot_df = gen_rel[top12].copy()
    plot_df["Other"] = np.clip(1.0 - plot_df.sum(axis=1), 0, 1)
    plot_df["Region"] = gen_df["Region"].values
    plot_df["Sample"] = gen_df["Sample"].values
    plot_df = plot_df.sort_values(["Region", top12[0]], ascending=[True, False]).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(14, 5.4), dpi=180)
    bar_cols = top12 + ["Other"]
    plot_df[bar_cols].plot(kind="bar", stacked=True, width=0.92, ax=ax, colormap="tab20")
    # Vertical lines separating regions + region labels
    reg_vals = plot_df["Region"].values
    start = 0
    for i in range(1, len(reg_vals) + 1):
        if i == len(reg_vals) or reg_vals[i] != reg_vals[start]:
            mid = (start + i - 1) / 2.0
            ax.text(mid, 1.02, reg_vals[start], ha="center", va="bottom", fontsize=9, fontweight="bold")
            if i < len(reg_vals):
                ax.axvline(i - 0.5, color="black", linewidth=1.2)
            start = i
    ax.set_ylim(0, 1.09)
    ax.set_ylabel("Relative Abundance")
    ax.set_xlabel("Indian Salivary Samples (n=92, grouped by Region)")
    ax.set_title("Top 12 Bacterial Genera Across Indian Populations (Sarkar, Stoneking & Nandineni 2017)",
                 fontsize=11.5, fontweight="bold", pad=16)
    ax.set_xticks([])
    ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(PLOTS / "03_salivary_top12_genera_by_region.png")
    plt.close(fig)

    # 4. Core 37 Salivary OTUs Heatmap (ordered by Region)
    core_ids = [cid for cid in parse_fasta_ids(core_path) if cid in rel_otu.columns]
    core_sub = rel_otu[core_ids].copy()
    core_sub["Region"] = regions
    core_sub = core_sub.sort_values("Region")
    sorted_regions = core_sub["Region"].values
    core_mat = np.log10(core_sub[core_ids].values + 1e-4)  # shape (92, 37)

    fig, ax = plt.subplots(figsize=(13, 6.2), dpi=180)
    im = ax.imshow(core_mat.T, aspect="auto", cmap="magma")
    ax.set_yticks(range(len(core_ids)))
    ax.set_yticklabels(core_ids, fontsize=6.5)
    ax.set_xticks([])
    ax.set_xlabel("92 Indian Salivary Samples (grouped by Region)")
    ax.set_ylabel(f"Core {len(core_ids)} Salivary OTUs")
    start = 0
    for i in range(1, len(sorted_regions) + 1):
        if i == len(sorted_regions) or sorted_regions[i] != sorted_regions[start]:
            mid = (start + i - 1) / 2.0
            ax.text(mid, -0.9, sorted_regions[start], ha="center", va="bottom", fontsize=8.5, fontweight="bold")
            if i < len(sorted_regions):
                ax.axvline(i - 0.5, color="cyan", linewidth=1.0)
            start = i
    ax.set_title(f"Core {len(core_ids)} Indian Salivary Microbiome OTUs (log10 Relative Abundance)",
                 fontsize=11.5, fontweight="bold", pad=22)
    cbar = fig.colorbar(im, ax=ax, shrink=0.75)
    cbar.set_label("log10(Relative Abundance + 1e-4)")
    fig.tight_layout()
    fig.savefig(PLOTS / "04_salivary_core37_otus_heatmap.png")
    plt.close(fig)

    # Save concise summary report
    top_means = gen_rel[top12].mean(axis=0).sort_values(ascending=False)
    lines = [
        "# Track C — Indian Salivary Microbiome Analysis (n=92)\n",
        "Dataset: *Sarkar, Stoneking & Nandineni (PLOS ONE, 2017)* — Figshare `5263900`.\n",
        f"- **Samples:** {otu_df.shape[0]} across {len(region_order)} regions ({dict(alpha['Region'].value_counts())})",
        f"- **OTUs:** {otu_df.shape[1]} (total reads = {int(otu_df.values.sum()):,}; core OTUs matched = {len(core_ids)})",
        f"- **Observed OTUs Kruskal-Wallis:** H = {kw_obs_h:.3f}, p = {kw_obs_p:.4f}",
        f"- **Shannon Diversity Kruskal-Wallis:** H = {kw_sh_h:.3f}, p = {kw_sh_p:.4f}",
        f"- **Bray-Curtis PERMANOVA (999 perm):** pseudo-F = {f_stat:.3f}, R² = {r2:.4f}, p = {perm_p:.4f}\n",
        "## Mean Observed OTUs & Shannon by Region\n",
        "```\n" + alpha.groupby("Region")[["ObservedOTUs", "Shannon", "TotalReads"]].agg(["count", "mean", "std"]).round(2).to_string() + "\n```",
        "\n\n## Top 12 Bacterial Genera (Mean Relative Abundance %)\n",
    ]
    for g, val in top_means.items():
        lines.append(f"- **{g}:** {val*100:.2f}%")
    (OUT / "microbiome_stats_report.md").write_text("\n".join(lines) + "\n")

    print("\n".join(lines))
    print(f"\nALL 4 MICROBIOME PLOTS SAVED TO: {PLOTS}")


if __name__ == "__main__":
    main()
