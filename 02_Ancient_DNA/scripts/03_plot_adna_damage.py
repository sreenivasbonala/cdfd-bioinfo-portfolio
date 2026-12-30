#!/usr/bin/env python3
"""
Track B - Plot publication-ready Ancient DNA Post-Mortem Damage Curves
directly from mapDamage2 outputs (5pCtoT_freq.txt, 3pGtoA_freq.txt, lgdistribution.txt).
"""

from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
MD_DIR = ROOT / "results" / "direct_adna" / "mapdamage_JK2782"
PLOTS = ROOT / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)


def main():
    c2t = pd.read_csv(MD_DIR / "5pCtoT_freq.txt", sep="\t")
    g2a = pd.read_csv(MD_DIR / "3pGtoA_freq.txt", sep="\t")
    lg = pd.read_csv(MD_DIR / "lgdistribution.txt", sep="\t", comment="#")
    lg.columns = [c.strip() for c in lg.columns]

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), dpi=180)

    # 1. 5' C -> T deamination
    axes[0].plot(c2t.iloc[:, 0], c2t.iloc[:, 1] * 100.0, marker="o", color="#d73027", linewidth=2, markersize=4)
    axes[0].set_title("5' End C→T Deamination (JK2782 Mammoth)", fontsize=10.5, fontweight="bold")
    axes[0].set_xlabel("Position from 5' Read End (bp)")
    axes[0].set_ylabel("C→T Frequency (%)")
    axes[0].set_ylim(bottom=0)
    axes[0].grid(alpha=0.25)

    # 2. 3' G -> A deamination
    axes[1].plot(g2a.iloc[:, 0], g2a.iloc[:, 1] * 100.0, marker="o", color="#4575b4", linewidth=2, markersize=4)
    axes[1].set_title("3' End G→A Deamination (JK2782 Mammoth)", fontsize=10.5, fontweight="bold")
    axes[1].set_xlabel("Position from 3' Read End (bp)")
    axes[1].set_ylabel("G→A Frequency (%)")
    axes[1].set_ylim(bottom=0)
    axes[1].grid(alpha=0.25)

    # 3. Fragment length distribution (hallmark short fragmented aDNA!)
    tot_len = lg.groupby("Length")["Occurences"].sum().reset_index()
    axes[2].bar(tot_len["Length"], tot_len["Occurences"], color="#2ca25f", alpha=0.85, width=1.0)
    axes[2].set_title("Fragment Length Distribution (aDNA Hallmark)", fontsize=10.5, fontweight="bold")
    axes[2].set_xlabel("Aligned Fragment Length (bp)")
    axes[2].set_ylabel("Read Count")
    axes[2].grid(axis="y", alpha=0.25)

    fig.tight_layout()
    out_png = PLOTS / "01_adna_mapdamage_JK2782.png"
    fig.savefig(out_png)
    plt.close(fig)
    print(f"Saved: {out_png}")
    print(f"5' pos1 C->T = {c2t.iloc[0, 1]*100:.2f}% | 3' pos1 G->A = {g2a.iloc[0, 1]*100:.2f}%")
    if not tot_len.empty:
        mean_len = (tot_len["Length"] * tot_len["Occurences"]).sum() / tot_len["Occurences"].sum()
        print(f"Mean aligned fragment length = {mean_len:.1f} bp (n={int(tot_len['Occurences'].sum())} reads)")


if __name__ == "__main__":
    main()
