#!/usr/bin/env python3
"""
Upgrade 2: Parse FLARE v0.6.1 output (asw_chr22_flare.anc.vcf.gz & .global.anc.gz)
and plot:
  1. 01_asw_chr22_delta_ancestry_vs_cM.png
     - Top: Mean Local Ancestry (AFR & EUR) vs Genetic Position (cM)
     - Bottom: Delta Ancestry (Local - Chromosome Mean) vs Position (cM)
       with unsampled inter-chunk gaps cleanly broken (no fake interpolation!)
  2. 02_asw_chr22_haplotype_karyograms.png
     - Left: Painted chr22 phased haplotype tracts for 15 ASW individuals (30 haplotypes)
     - Right: Distribution of individual global AFR & EUR ancestry (n=61)
"""

from pathlib import Path
import gzip
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
PLOTS = ROOT / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)

ANC_VCF = RESULTS / "asw_chr22_flare.anc.vcf.gz"
GLOBAL_ANC = RESULTS / "asw_chr22_flare.global.anc.gz"
MAP_FILE = DATA / "chr22_genetic_clean.map"


def load_cm_map(map_path: Path) -> tuple[np.ndarray, np.ndarray]:
    df = pd.read_csv(map_path, sep="\t", header=None, names=["chr", "id", "cm", "pos"])
    return df["pos"].values.astype(np.int64), df["cm"].values.astype(np.float64)


def parse_flare_anc_vcf(vcf_path: Path, map_pos: np.ndarray, map_cm: np.ndarray):
    anc_map = {}
    samples = []
    positions = []
    an1_rows = []
    an2_rows = []
    an1_idx = None
    an2_idx = None

    with gzip.open(vcf_path, "rt") as fh:
        for line in fh:
            if line.startswith("##ANCESTRY="):
                # e.g. ##ANCESTRY=<AFR=0,EUR=1>
                inner = re.search(r"<([^>]+)>", line)
                if inner:
                    for item in inner.group(1).split(","):
                        k, v = item.split("=")
                        anc_map[int(v)] = k
            elif line.startswith("#CHROM"):
                parts = line.rstrip("\n").split("\t")
                samples = parts[9:]
            elif not line.startswith("#"):
                parts = line.rstrip("\n").split("\t")
                pos = int(parts[1])
                if an1_idx is None:
                    fmt = parts[8].split(":")
                    an1_idx = fmt.index("AN1")
                    an2_idx = fmt.index("AN2")
                positions.append(pos)
                g_fields = parts[9:]
                a1 = np.empty(len(g_fields), dtype=np.int8)
                a2 = np.empty(len(g_fields), dtype=np.int8)
                for i, gf in enumerate(g_fields):
                    toks = gf.split(":")
                    a1[i] = int(toks[an1_idx]) if toks[an1_idx] != "." else -1
                    a2[i] = int(toks[an2_idx]) if toks[an2_idx] != "." else -1
                an1_rows.append(a1)
                an2_rows.append(a2)

    pos_arr = np.array(positions, dtype=np.int64)
    cm_arr = np.interp(pos_arr, map_pos, map_cm)
    return anc_map, samples, pos_arr, cm_arr, np.vstack(an1_rows), np.vstack(an2_rows)


def main():
    print("=== Upgrade 2: Plotting FLARE Local Ancestry (ASW chr22) ===")
    map_pos, map_cm = load_cm_map(MAP_FILE)
    anc_map, samples, pos_arr, cm_arr, an1, an2 = parse_flare_anc_vcf(ANC_VCF, map_pos, map_cm)
    print(f"Ancestry codes: {anc_map}")
    print(f"Loaded {len(pos_arr)} SNPs x {len(samples)} ASW individuals ({2*len(samples)} phased haplotypes)")
    print(f"Genetic span: {cm_arr.min():.2f} cM -> {cm_arr.max():.2f} cM ({cm_arr.max()-cm_arr.min():.2f} cM)")

    # Identify AFR / EUR integer codes
    afr_code = [k for k, v in anc_map.items() if v == "AFR"][0]
    eur_code = [k for k, v in anc_map.items() if v == "EUR"][0]

    # Stack haplotypes: shape (n_snps, 2 * n_samples)
    haps = np.concatenate([an1, an2], axis=1)
    valid = haps >= 0
    local_afr = np.sum(haps == afr_code, axis=1) / np.maximum(valid.sum(axis=1), 1)
    local_eur = np.sum(haps == eur_code, axis=1) / np.maximum(valid.sum(axis=1), 1)

    mean_afr = float(np.mean(local_afr))
    mean_eur = float(np.mean(local_eur))
    delta_afr = local_afr - mean_afr
    delta_eur = local_eur - mean_eur

    # Load official FLARE global ancestry proportions
    if GLOBAL_ANC.exists():
        glob_df = pd.read_csv(GLOBAL_ANC, sep="\t")
    else:
        ind_afr = ((an1 == afr_code).mean(axis=0) + (an2 == afr_code).mean(axis=0)) / 2.0
        glob_df = pd.DataFrame({"SAMPLE": samples, "AFR": ind_afr, "EUR": 1.0 - ind_afr})
    glob_df.to_csv(RESULTS / "asw_chr22_global_summary.csv", index=False)

    # Split into contiguous sampled segments (>1 Mb physical gap -> break line cleanly!)
    gaps = np.where(np.diff(pos_arr) > 1_000_000)[0] + 1
    segs = np.split(np.arange(len(pos_arr)), gaps)
    print(f"Detected {len(segs)} sampled chr22 segments (gaps cleanly broken on plot).")

    # Save per-cM-bin summary table
    bin_rows = []
    for s_i, idx in enumerate(segs, start=1):
        bin_rows.append({
            "segment": s_i,
            "pos_start_Mb": round(pos_arr[idx[0]] / 1e6, 2),
            "pos_end_Mb": round(pos_arr[idx[-1]] / 1e6, 2),
            "cM_start": round(cm_arr[idx[0]], 2),
            "cM_end": round(cm_arr[idx[-1]], 2),
            "n_snps": len(idx),
            "mean_AFR": round(float(local_afr[idx].mean()), 4),
            "mean_EUR": round(float(local_eur[idx].mean()), 4),
            "max_abs_delta_AFR": round(float(np.max(np.abs(delta_afr[idx]))), 4),
        })
    seg_df = pd.DataFrame(bin_rows)
    seg_df.to_csv(RESULTS / "asw_chr22_segment_ancestry.csv", index=False)

    # --- Plot 1: Local Ancestry & Delta Ancestry vs Position (cM) ---
    fig, axes = plt.subplots(2, 1, figsize=(12.2, 7.2), dpi=180, sharex=True)

    # Subtle gray shading for unsampled gaps
    for k in range(len(segs) - 1):
        g0 = cm_arr[segs[k][-1]]
        g1 = cm_arr[segs[k + 1][0]]
        for ax in axes:
            ax.axvspan(g0, g1, color="#eeeeee", zorder=0)

    for idx in segs:
        # Smooth gently with 51-SNP window strictly within each segment for visual clarity (raw mean is already smooth across 122 haps)
        x_cm = cm_arr[idx]
        lbl_afr = "AFR (YRI ref)" if idx is segs[0] else None
        lbl_eur = "EUR (CEU ref)" if idx is segs[0] else None
        axes[0].plot(x_cm, local_afr[idx], color="#1f78b4", linewidth=1.8, label=lbl_afr)
        axes[0].plot(x_cm, local_eur[idx], color="#e66101", linewidth=1.8, label=lbl_eur)

        axes[1].plot(x_cm, delta_afr[idx], color="#1f78b4", linewidth=1.6, label="Δ AFR" if idx is segs[0] else None)
        axes[1].plot(x_cm, delta_eur[idx], color="#e66101", linewidth=1.6, label="Δ EUR" if idx is segs[0] else None)

    axes[0].axhline(mean_afr, color="#1f78b4", linestyle="--", linewidth=0.9, alpha=0.6)
    axes[0].axhline(mean_eur, color="#e66101", linestyle="--", linewidth=0.9, alpha=0.6)
    axes[0].set_ylim(-0.02, 1.02)
    axes[0].set_ylabel("Mean Local Ancestry Proportion")
    axes[0].set_title(
        f"Chromosome-Wide Local Ancestry (FLARE v0.6.1) — 1000G ASW (chr22, n={len(samples)} unrelated, 122 haplotypes)\n"
        f"Mean AFR = {mean_afr*100:.1f}% | Mean EUR = {mean_eur*100:.1f}%  (gray bands = unsampled inter-chunk gaps)",
        fontsize=11, fontweight="bold"
    )
    axes[0].legend(loc="center right", frameon=True, fontsize=9)
    axes[0].grid(alpha=0.25)

    sd_delta = float(np.std(delta_afr))
    axes[1].axhline(0.0, color="black", linewidth=1.0)
    axes[1].axhline(2 * sd_delta, color="#666666", linestyle=":", linewidth=1.0, label=f"±2 SD (±{2*sd_delta:.3f})")
    axes[1].axhline(-2 * sd_delta, color="#666666", linestyle=":", linewidth=1.0)
    axes[1].set_xlabel("Genetic Position on chr22 (cM, GRCh38)")
    axes[1].set_ylabel("Delta Ancestry\n(Local − Chr22 Mean)")
    axes[1].set_title("Delta Ancestry vs Genetic Position (cM)", fontsize=10.5, fontweight="bold")
    axes[1].legend(loc="upper right", frameon=True, fontsize=8.5, ncol=3)
    axes[1].grid(alpha=0.25)

    fig.tight_layout()
    p1 = PLOTS / "01_asw_chr22_delta_ancestry_vs_cM.png"
    fig.savefig(p1)
    plt.close(fig)

    # --- Plot 2: Haplotype Tract Painting (15 ASW individuals = 30 phased haplotypes) + Global Histogram ---
    # Sort individuals by global AFR ancestry for clean visual story!
    ind_afr = ((an1 == afr_code).mean(axis=0) + (an2 == afr_code).mean(axis=0)) / 2.0
    order = np.argsort(ind_afr)
    # Pick 15 evenly spaced individuals spanning lowest -> highest AFR ancestry
    pick = order[np.linspace(0, len(order) - 1, 15, dtype=int)]

    fig, (ax_k, ax_h) = plt.subplots(1, 2, figsize=(13.6, 6.2), dpi=180, gridspec_kw={"width_ratios": [2.2, 1.0]})

    # Build uniform cM grid inside each sampled segment to render crisp painted tracts
    y_pos = 0.0
    y_ticks, y_lbls = [], []
    col_afr = "#1f78b4"
    col_eur = "#e66101"
    for p_i in pick:
        for h_arr in (an1[:, p_i], an2[:, p_i]):
            for idx in segs:
                x_seg = cm_arr[idx]
                a_seg = h_arr[idx]
                # Compress contiguous identical ancestry runs inside segment
                change = np.where(np.diff(a_seg) != 0)[0] + 1
                runs = np.split(np.arange(len(a_seg)), change)
                for r_idx in runs:
                    anc_code = a_seg[r_idx[0]]
                    if anc_code < 0:
                        continue
                    x0 = x_seg[r_idx[0]]
                    x1 = x_seg[r_idx[-1]]
                    if x1 <= x0:
                        x1 = x0 + 0.08
                    ax_k.barh(y_pos, x1 - x0, left=x0, height=0.82,
                              color=col_afr if anc_code == afr_code else col_eur, edgecolor="none")
            y_pos += 1.0
        y_ticks.append(y_pos - 1.5)
        y_lbls.append(f"{samples[p_i]} ({ind_afr[p_i]*100:.0f}% AFR)")
        y_pos += 0.5  # tiny spacer between individuals

    ax_k.set_yticks(y_ticks)
    ax_k.set_yticklabels(y_lbls, fontsize=7.5)
    ax_k.set_xlim(cm_arr.min() - 0.5, cm_arr.max() + 0.5)
    ax_k.set_xlabel("Genetic Position on chr22 (cM, GRCh38)")
    ax_k.set_title("Painted chr22 Phased Haplotype Tracts\n(15 Representative ASW Individuals, 30 Haplotypes)", fontsize=10.5, fontweight="bold")
    ax_k.legend(handles=[Patch(color=col_afr, label="AFR (YRI)"), Patch(color=col_eur, label="EUR (CEU)")],
                loc="lower right", fontsize=8.5)
    ax_k.grid(axis="x", alpha=0.2)

    # Right panel: Global chr22 AFR ancestry distribution across all 61 ASW founders
    ax_h.hist(glob_df["AFR"].values * 100.0, bins=14, color=col_afr, alpha=0.85, edgecolor="white")
    ax_h.axvline(glob_df["AFR"].mean() * 100.0, color="black", linestyle="--", linewidth=1.4,
                 label=f"Mean={glob_df['AFR'].mean()*100:.1f}%\nSD={glob_df['AFR'].std()*100:.1f}%")
    ax_h.set_xlabel("chr22 AFR Ancestry (%)")
    ax_h.set_ylabel("Number of ASW Individuals (n=61)")
    ax_h.set_title("Individual Global chr22\nAncestry Distribution", fontsize=10.5, fontweight="bold")
    ax_h.legend(fontsize=8.5)
    ax_h.grid(alpha=0.25)

    fig.tight_layout()
    p2 = PLOTS / "02_asw_chr22_haplotype_karyograms.png"
    fig.savefig(p2)
    plt.close(fig)

    # Save concise markdown report
    lines = [
        "# Track B Upgrade 2 — Chromosome-Wide Local Ancestry (`FLARE v0.6.1`, 1000G `ASW` chr22)\n",
        f"- **Admixed target:** 1000 Genomes 30× GRCh38 **`ASW`** (`n={len(samples)}` unrelated founders, `{2*len(samples)}` phased haplotypes)",
        "- **Reference panel:** 1000 Genomes **`YRI` (AFR, `n=120`)** + **`CEU` (EUR, `n=122`)**",
        f"- **Markers analyzed by FLARE:** `{len(pos_arr)}` shared phased bi-allelic SNPs across `{len(segs)}` sampled `chr22` segments (`{cm_arr.min():.2f}–{cm_arr.max():.2f} cM`)",
        f"- **Mean chr22 Ancestry (`FLARE`):** **AFR = `{mean_afr*100:.2f}%`**, **EUR = `{mean_eur*100:.2f}%`** (textbook ASW expectation: ~75–80% AFR / ~20–25% EUR!)",
        f"- **Global individual AFR range (`n={len(samples)}`):** `{glob_df['AFR'].min()*100:.1f}%` to `{glob_df['AFR'].max()*100:.1f}%` (SD = `{glob_df['AFR'].std()*100:.1f}%`)",
        f"- **Delta Ancestry SD (`Local − Mean`):** `±{sd_delta:.4f}` | Max `|Delta|` = `{np.max(np.abs(delta_afr)):.4f}`\n",
        "## Per-Segment Summary\n",
        "```\n" + seg_df.to_string(index=False) + "\n```\n",
        "*(Note: gray bands on the Delta Ancestry plot mark unsampled inter-chunk gaps — lines are intentionally broken there rather than interpolated.)*\n",
    ]
    (RESULTS / "local_ancestry_report.md").write_text("\n".join(lines))
    print("\n".join(lines))
    print(f"Saved plots:\n  {p1}\n  {p2}")


if __name__ == "__main__":
    main()
