#!/usr/bin/env python3
"""
IBD Relatedness QC Analysis
Validates family trio structure by checking PI_HAT values
in the PLINK .genome file output.

Expected PI_HAT values:
  - Parent-child:         ~0.50
  - Full siblings:        ~0.50
  - Second-degree:        ~0.25
  - Unrelated:            ~0.00
  - Duplicates/MZ twins:  ~1.00

Author: Divya Mishra, Ph.D.
GitHub: github.com/divyam-vns

Usage:
    python scripts/ibd_qc_analysis.py \
        --genome results/ibd-relcheck_21.genome \
        --fam 8_fam.txt \
        --outdir results/figures
"""

import argparse
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches


# PI_HAT thresholds for relationship classification
RELATIONSHIP_THRESHOLDS = {
    "Duplicate / MZ Twin": (0.90, 1.01),
    "1st degree (Parent-Child / Sibling)": (0.40, 0.90),
    "2nd degree": (0.15, 0.40),
    "3rd degree": (0.06, 0.15),
    "Unrelated": (0.00, 0.06),
}

COLOURS = {
    "Duplicate / MZ Twin": "#D73027",
    "1st degree (Parent-Child / Sibling)": "#4575B4",
    "2nd degree": "#74ADD1",
    "3rd degree": "#ABD9E9",
    "Unrelated": "#E0F3F8",
}


def classify_relationship(pi_hat: float) -> str:
    for label, (lo, hi) in RELATIONSHIP_THRESHOLDS.items():
        if lo <= pi_hat < hi:
            return label
    return "Unknown"


def load_genome(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep=r"\s+")
    df["PI_HAT"] = df["PI_HAT"].astype(float)
    df["RELATIONSHIP"] = df["PI_HAT"].apply(classify_relationship)
    return df


def load_fam(path: str) -> pd.DataFrame:
    cols = ["FID", "IID", "PAT", "MAT", "SEX", "PHENO"]
    return pd.read_csv(path, sep=r"\s+", header=None, names=cols)


def ibd_distribution_plot(df: pd.DataFrame, outpath: str) -> None:
    """Histogram of PI_HAT values with relationship bands."""
    fig, ax = plt.subplots(figsize=(10, 5))

    ax.hist(df["PI_HAT"], bins=50, color="#4575B4", edgecolor="white",
            alpha=0.85, zorder=3)

    # Shade relationship bands
    for label, (lo, hi) in RELATIONSHIP_THRESHOLDS.items():
        ax.axvspan(lo, min(hi, 1.0), alpha=0.08,
                   color=COLOURS[label], label=label)

    ax.axvline(0.5, color="#D73027", linestyle="--",
               linewidth=1.5, label="Expected parent-child (0.5)")
    ax.set_xlabel("PI_HAT (IBD Relatedness)", fontsize=12)
    ax.set_ylabel("Number of Sample Pairs", fontsize=12)
    ax.set_title(
        "IBD Relatedness Distribution — Family Trio Verification\n"
        "GWAS | Metopic Craniosynostosis",
        fontsize=13, fontweight="bold"
    )
    ax.legend(fontsize=8, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)

    plt.tight_layout()
    plt.savefig(outpath, dpi=180, bbox_inches="tight")
    plt.close()
    print(f"  [SAVED] {outpath}")


def trio_check_report(genome_df: pd.DataFrame, fam_df: pd.DataFrame) -> pd.DataFrame:
    """
    Flag parent-child pairs and check their PI_HAT is ~0.5.
    Returns a report dataframe with pass/fail status.
    """
    report_rows = []

    for _, row in fam_df[fam_df["PAT"] != "0"].iterrows():
        child = row["IID"]
        father = row["PAT"]
        mother = row["MAT"]

        for parent, ptype in [(father, "Father"), (mother, "Mother")]:
            pair = genome_df[
                ((genome_df["IID1"] == child) & (genome_df["IID2"] == parent)) |
                ((genome_df["IID1"] == parent) & (genome_df["IID2"] == child))
            ]
            if not pair.empty:
                pi = pair["PI_HAT"].values[0]
                status = "PASS" if 0.35 <= pi <= 0.65 else "REVIEW"
                report_rows.append({
                    "Child": child, "Parent": parent,
                    "Parent_Type": ptype,
                    "PI_HAT": round(pi, 4),
                    "Expected": "~0.50",
                    "Status": status,
                })

    return pd.DataFrame(report_rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--genome", required=True,
                        help="PLINK .genome file (IBD output)")
    parser.add_argument("--fam",    default=None,
                        help="PLINK .fam file for trio verification")
    parser.add_argument("--outdir", default="results/figures")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    print("==========================================================")
    print(" IBD Relatedness QC  |  Divya Mishra, Ph.D.")
    print("==========================================================\n")

    print(f"[1] Loading .genome file: {args.genome}")
    genome_df = load_genome(args.genome)
    print(f"    {len(genome_df):,} sample pairs loaded\n")

    # Relationship summary
    summary = genome_df["RELATIONSHIP"].value_counts()
    print("[2] Relationship classification:")
    for rel, count in summary.items():
        print(f"    {rel}: {count}")

    # Flag unexpected relationships
    duplicates = genome_df[genome_df["PI_HAT"] > 0.9]
    if not duplicates.empty:
        print(f"\n  ⚠️  WARNING: {len(duplicates)} duplicate/twin pairs detected (PI_HAT > 0.9):")
        print(duplicates[["FID1","IID1","FID2","IID2","PI_HAT"]].to_string(index=False))

    print("\n[3] Generating IBD distribution plot...")
    ibd_distribution_plot(
        genome_df,
        f"{args.outdir}/ibd_pihat_distribution.png"
    )

    # Trio verification
    if args.fam and os.path.exists(args.fam):
        print(f"\n[4] Loading .fam file: {args.fam}")
        fam_df = load_fam(args.fam)
        print(f"    {len(fam_df)} samples loaded")

        print("\n[5] Running parent-child PI_HAT verification...")
        report = trio_check_report(genome_df, fam_df)

        if not report.empty:
            review = report[report["Status"] == "REVIEW"]
            if not review.empty:
                print(f"\n  ⚠️  {len(review)} parent-child pairs need review:")
                print(review.to_string(index=False))
            else:
                print("  ✅ All parent-child PI_HAT values are within expected range (0.35–0.65)")

            out_report = f"{args.outdir}/trio_ibd_report.csv"
            report.to_csv(out_report, index=False)
            print(f"\n  [SAVED] {out_report}")
        else:
            print("  No parent-child pairs found in .fam (all PAT/MAT = 0).")

    print("\n==========================================================")
    print(f" IBD QC complete. Outputs in: {args.outdir}/")
    print("==========================================================")


if __name__ == "__main__":
    main()
