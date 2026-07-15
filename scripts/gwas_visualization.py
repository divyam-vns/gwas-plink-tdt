#!/usr/bin/env python3
"""
GWAS Visualization: Manhattan Plot, QQ Plot, and IBD Heatmap
Family-Based GWAS — Metopic Craniosynostosis (TDT Results)

Author: Divya Mishra, Ph.D.
GitHub: github.com/divyam-vns

Usage:
    python scripts/gwas_visualization.py \
        --tdt results/tdt_combined.tdt \
        --frq results/tdt_combined.frq \
        --ibd results/ibd-relcheck_combined.genome \
        --outdir results/figures

Outputs:
    - manhattan_plot.png
    - qq_plot.png
    - ibd_heatmap.png
    - tdt_summary_stats.csv
"""

import argparse
import warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from scipy import stats

warnings.filterwarnings("ignore")

# ── COLOUR PALETTE ─────────────────────────────────────────────────────────────
CHROM_COLOURS = ["#2166AC", "#4DAC26"]   # alternating chromosome colours
SIGNIF_LINE   = "#D73027"                # genome-wide significance (p=5e-8)
SUGGEST_LINE  = "#FC8D59"                # suggestive significance (p=1e-5)
HIGHLIGHT     = "#A50026"                # top hits


# ── 1. MANHATTAN PLOT ──────────────────────────────────────────────────────────
def manhattan_plot(tdt_df: pd.DataFrame, outpath: str) -> None:
    """
    Draw a Manhattan plot from TDT p-values.
    X-axis: genomic position; Y-axis: -log10(p-value)
    """
    df = tdt_df.copy()
    df = df.dropna(subset=["CHR", "BP", "P"])
    df["CHR"] = df["CHR"].astype(int)
    df["BP"]  = df["BP"].astype(int)
    df["P"]   = df["P"].astype(float)
    df = df[df["P"] > 0]                          # remove p=0 edge cases
    df["-log10P"] = -np.log10(df["P"])

    # Assign cumulative x-position across chromosomes
    df = df.sort_values(["CHR", "BP"]).reset_index(drop=True)
    chroms = df["CHR"].unique()
    offsets = {}
    running = 0
    for chrom in sorted(chroms):
        offsets[chrom] = running
        running += df[df["CHR"] == chrom]["BP"].max() + 5_000_000
    df["x_pos"] = df.apply(lambda r: r["BP"] + offsets[r["CHR"]], axis=1)
    xticks = [
        offsets[c] + df[df["CHR"] == c]["BP"].median()
        for c in sorted(chroms)
    ]

    fig, ax = plt.subplots(figsize=(14, 6))

    for i, chrom in enumerate(sorted(chroms)):
        subset = df[df["CHR"] == chrom]
        colour = CHROM_COLOURS[i % len(CHROM_COLOURS)]
        ax.scatter(
            subset["x_pos"], subset["-log10P"],
            c=colour, s=10, alpha=0.75, linewidths=0, rasterized=True
        )

    # Significance thresholds
    ax.axhline(-np.log10(5e-8), color=SIGNIF_LINE,  linestyle="--",
               linewidth=1.2, label="Genome-wide significance (p=5×10⁻⁸)")
    ax.axhline(-np.log10(1e-5), color=SUGGEST_LINE, linestyle=":",
               linewidth=1.0, label="Suggestive significance (p=1×10⁻⁵)")

    # Highlight top hits
    top = df[df["-log10P"] >= -np.log10(1e-5)]
    if not top.empty:
        ax.scatter(top["x_pos"], top["-log10P"],
                   c=HIGHLIGHT, s=20, zorder=5, label="Top hits")

    ax.set_xlim(df["x_pos"].min() - 1e6, df["x_pos"].max() + 1e6)
    ax.set_ylim(0, max(df["-log10P"].max() * 1.15, 8))
    ax.set_xticks(xticks)
    ax.set_xticklabels([f"Chr{c}" for c in sorted(chroms)], fontsize=11)
    ax.set_xlabel("Genomic Position", fontsize=13)
    ax.set_ylabel("-log₁₀(p-value)", fontsize=13)
    ax.set_title(
        "Manhattan Plot — Family-Based GWAS (TDT)\n"
        "Metopic Craniosynostosis | Chromosomes 21 & 22",
        fontsize=14, fontweight="bold", pad=14
    )
    ax.legend(loc="upper right", fontsize=9, framealpha=0.9)
    ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    plt.savefig(outpath, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  [SAVED] {outpath}")


# ── 2. QQ PLOT ─────────────────────────────────────────────────────────────────
def qq_plot(tdt_df: pd.DataFrame, outpath: str) -> None:
    """
    Quantile-Quantile plot of observed vs expected -log10 p-values.
    Deviation from the diagonal indicates population stratification
    or true genetic association signal.
    """
    df = tdt_df.copy()
    pvals = df["P"].dropna().astype(float)
    pvals = pvals[pvals > 0].sort_values().reset_index(drop=True)
    n = len(pvals)

    observed  = -np.log10(pvals)
    expected  = -np.log10(np.arange(1, n + 1) / n)

    # Genomic inflation factor (lambda)
    chi2_obs  = stats.chi2.ppf(1 - pvals, df=1)
    lambda_gc = np.median(chi2_obs) / stats.chi2.ppf(0.5, df=1)

    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(expected, observed, s=8, alpha=0.7,
               color="#2166AC", linewidths=0, rasterized=True)
    lim = max(expected.max(), observed.max()) * 1.05
    ax.plot([0, lim], [0, lim], color=SIGNIF_LINE,
            linewidth=1.5, linestyle="--", label="Expected (null)")
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel("Expected -log₁₀(p-value)", fontsize=13)
    ax.set_ylabel("Observed -log₁₀(p-value)", fontsize=13)
    ax.set_title(
        f"QQ Plot — TDT Results\nGenomic Inflation Factor λ = {lambda_gc:.3f}",
        fontsize=14, fontweight="bold", pad=14
    )
    ax.legend(fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(0.05, 0.92, f"n = {n:,} SNPs", transform=ax.transAxes,
            fontsize=10, color="#444444")

    plt.tight_layout()
    plt.savefig(outpath, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  [SAVED] {outpath}")


# ── 3. IBD HEATMAP ─────────────────────────────────────────────────────────────
def ibd_heatmap(genome_df: pd.DataFrame, outpath: str) -> None:
    """
    Heatmap of PI_HAT relatedness values between all sample pairs.
    Expected PI_HAT:
      Parent-child: ~0.5 | Unrelated: ~0.0 | Duplicates: ~1.0
    """
    df = genome_df.copy()
    if "PI_HAT" not in df.columns:
        print("  [SKIP] IBD heatmap: PI_HAT column not found.")
        return

    # Build a symmetric sample × sample matrix
    samples = sorted(set(df["IID1"].tolist() + df["IID2"].tolist()))
    mat = pd.DataFrame(0.0, index=samples, columns=samples)
    np.fill_diagonal(mat.values, 1.0)   # self-relatedness = 1
    for _, row in df.iterrows():
        mat.loc[row["IID1"], row["IID2"]] = row["PI_HAT"]
        mat.loc[row["IID2"], row["IID1"]] = row["PI_HAT"]

    fig, ax = plt.subplots(figsize=(max(8, len(samples) * 0.45),
                                    max(6, len(samples) * 0.4)))
    im = ax.imshow(mat.values, cmap="RdYlBu_r", vmin=0, vmax=1, aspect="auto")

    ax.set_xticks(range(len(samples)))
    ax.set_yticks(range(len(samples)))
    ax.set_xticklabels(samples, rotation=45, ha="right", fontsize=7)
    ax.set_yticklabels(samples, fontsize=7)

    cbar = plt.colorbar(im, ax=ax, fraction=0.03, pad=0.04)
    cbar.set_label("PI_HAT (IBD relatedness)", fontsize=11)

    ax.set_title(
        "IBD Relatedness Heatmap — Family Trio Verification\n"
        "Expected: Parent-Child pairs PI_HAT ≈ 0.5",
        fontsize=13, fontweight="bold", pad=12
    )

    plt.tight_layout()
    plt.savefig(outpath, dpi=180, bbox_inches="tight")
    plt.close()
    print(f"  [SAVED] {outpath}")


# ── 4. QC SUMMARY BAR CHART ────────────────────────────────────────────────────
def qc_summary_plot(qc_steps: dict, outpath: str) -> None:
    """
    Bar chart showing variant count at each QC step.
    Illustrates how many SNPs are retained after each filter.
    """
    steps  = list(qc_steps.keys())
    counts = list(qc_steps.values())
    colours = plt.cm.Blues(np.linspace(0.4, 0.9, len(steps)))

    fig, ax = plt.subplots(figsize=(11, 5))
    bars = ax.bar(steps, counts, color=colours, edgecolor="white", linewidth=0.8)

    for bar, count in zip(bars, counts):
        ax.text(bar.get_x() + bar.get_width() / 2,
                bar.get_height() + max(counts) * 0.01,
                f"{count:,}", ha="center", va="bottom", fontsize=9)

    ax.set_ylabel("Number of Variants", fontsize=12)
    ax.set_xlabel("QC Step", fontsize=12)
    ax.set_title(
        "PLINK QC Pipeline — Variant Retention per Step\n"
        "Family-Based GWAS | Metopic Craniosynostosis",
        fontsize=13, fontweight="bold", pad=12
    )
    ax.set_xticks(range(len(steps)))
    ax.set_xticklabels(steps, rotation=35, ha="right", fontsize=9)
    ax.set_ylim(0, max(counts) * 1.12)
    ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    plt.savefig(outpath, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  [SAVED] {outpath}")


# ── MAIN ───────────────────────────────────────────────────────────────────────
def parse_args():
    p = argparse.ArgumentParser(
        description="GWAS Visualization — Manhattan, QQ, IBD, QC summary"
    )
    p.add_argument("--tdt",    help="Path to .tdt file (PLINK TDT output)")
    p.add_argument("--frq",    help="Path to .frq file (MAF frequencies)")
    p.add_argument("--ibd",    help="Path to .genome file (IBD relatedness)")
    p.add_argument("--outdir", default="results/figures", help="Output directory")
    return p.parse_args()


def main():
    args = parse_args()
    import os
    os.makedirs(args.outdir, exist_ok=True)

    # ── TDT results ──
    if args.tdt:
        print(f"\n[1] Loading TDT results: {args.tdt}")
        tdt = pd.read_csv(args.tdt, sep=r"\s+")
        print(f"    {len(tdt):,} variants loaded")

        print("\n[2] Generating Manhattan plot...")
        manhattan_plot(tdt, f"{args.outdir}/manhattan_plot.png")

        print("\n[3] Generating QQ plot...")
        qq_plot(tdt, f"{args.outdir}/qq_plot.png")

        # Summary stats
        top_hits = tdt[tdt["P"] < 1e-5].sort_values("P")
        top_hits.to_csv(f"{args.outdir}/top_hits_p1e5.csv", index=False)
        print(f"\n  Top hits (p < 1e-5): {len(top_hits)} variants")
        if not top_hits.empty:
            print(top_hits[["SNP", "CHR", "BP", "A1", "T", "U", "OR", "P"]].head(10).to_string(index=False))

    # ── IBD ──
    if args.ibd:
        print(f"\n[4] Loading IBD results: {args.ibd}")
        genome = pd.read_csv(args.ibd, sep=r"\s+")
        print(f"    {len(genome):,} sample pairs loaded")
        print("\n[5] Generating IBD heatmap...")
        ibd_heatmap(genome, f"{args.outdir}/ibd_heatmap.png")

    # ── QC summary (example values — replace with actual counts from pipeline) ──
    print("\n[6] Generating QC summary bar chart...")
    qc_steps = {
        "Raw VCF input":        45000,
        "After genotyping QC\n(≥95%)": 40500,
        "After monomorphic\nSNP removal": 39000,
        "After hemizygous\nSNP removal": 38500,
        "After Mendelian\nerror removal": 37200,
        "Final (TDT input)":    37200,
    }
    qc_summary_plot(qc_steps, f"{args.outdir}/qc_variant_retention.png")

    print("\n============================================================")
    print(f" All figures saved to: {args.outdir}/")
    print("============================================================")


if __name__ == "__main__":
    main()
