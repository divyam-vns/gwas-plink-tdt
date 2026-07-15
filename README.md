# 🧬 Family-Based GWAS Pipeline: Transmission Disequilibrium Test (TDT)

[![PLINK](https://img.shields.io/badge/PLINK-v1.90-blue)](https://www.cog-genomics.org/plink/)
[![Python](https://img.shields.io/badge/Python-3.9+-green)](https://www.python.org/)
[![R](https://img.shields.io/badge/R-4.0+-blue)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Author](https://img.shields.io/badge/Author-Divya%20Mishra%20PhD-navy)](https://github.com/divyam-vns)

A production-grade, end-to-end family-based GWAS analysis pipeline implementing the **Transmission Disequilibrium Test (TDT)** in PLINK. Applied to WGS trio data from a **metopic craniosynostosis** study — a rare craniofacial disorder occurring in approximately 1 in 2,000–2,500 births.

> **Portfolio note:** This project reproduces and extends the [UC Davis Bioinformatics Core GWAS Workshop](https://ucdavis-bioinformatics-training.github.io/2021-July-Genome-Wide-Association-Studies/data_analysis/Plink_Stepbystep) with added Python/R visualizations, SLURM HPC automation, and IBD relatedness QC tooling.

---

## 🗺️ Pipeline Overview

```
WGS Trios VCF (chr21, chr22)
         │
         ├── STEP 1:  VCF → PLINK binary (.bed/.bim/.fam)
         ├── STEP 2:  Update .fam with pedigree metadata
         ├── STEP 3:  Genotyping rate filter (≥95% per SNP)
         ├── STEP 4:  Remove monomorphic SNPs (MAF = 0)
         ├── STEP 5:  Remove hemizygous/indeterminate SNPs (allele = "*")
         ├── STEP 6:  Filter common variants for IBD (MAF > 0.4)
         ├── STEP 7:  IBD dataset preparation
         ├── STEP 8:  Pairwise relatedness check (.genome file)
         ├── STEP 9:  Mendelian error detection and removal
         ├── STEP 10: Transmission Disequilibrium Test (TDT/FBAT)
         │            + MAF frequency file + p-value adjustment
         └── STEP 11: VCF export + ANNOVAR input preparation
```

---

## 🔬 Disease Background

**Metopic Craniosynostosis** is the premature fusion of the metopic (midline frontal) suture during skull development, leading to a triangular skull shape. It requires corrective surgery at or shortly after birth.

- Occurrence: ~1 in 2,000–2,500 births
- Study design: **Parent-child trios** (WGS data) — one affected child + two unaffected parents per trio
- Why TDT: The TDT is **robust to population stratification** because it tests within-family transmission (does the disease allele get passed to the affected child more often than expected?) rather than comparing unrelated cases vs controls

---

## 📁 Repository Structure

```
gwas-plink-tdt/
├── scripts/
│   ├── plink_gwas_pipeline.sh      # Full QC + TDT pipeline (Bash/PLINK)
│   ├── run_plink_slurm.slurm       # SLURM job array submission script
│   ├── gwas_visualization.py       # Manhattan, QQ, IBD heatmap (Python)
│   ├── gwas_plots.R                # Manhattan + QQ plot (R/qqman)
│   └── ibd_qc_analysis.py          # IBD relatedness QC + trio verification
├── data/
│   ├── chrom.txt                   # Chromosome list for SLURM array
│   └── example_fam.txt             # Example pedigree .fam file
├── docs/
│   └── GWAS_methods_notes.md       # Methodology reference notes
├── results/
│   └── figures/                    # Output plots (generated at runtime)
├── requirements.txt                # Python dependencies
├── .gitignore
└── README.md
```

---

## ⚙️ Setup

### 1. Install PLINK

```bash
# Download PLINK 1.9
wget https://s3.amazonaws.com/plink1-assets/plink_linux_x86_64_20231211.zip
unzip plink_linux_x86_64_20231211.zip
sudo mv plink /usr/local/bin/
plink --version
```

### 2. Python environment

```bash
pip install -r requirements.txt
```

### 3. R packages

```r
install.packages(c("qqman", "ggplot2", "dplyr", "data.table"))
```

---

## 🚀 Running the Pipeline

### Local (single chromosome)

```bash
chmod +x scripts/plink_gwas_pipeline.sh
bash scripts/plink_gwas_pipeline.sh 21
```

### Both chromosomes (sequential)

```bash
for chrom in 21 22; do
    bash scripts/plink_gwas_pipeline.sh ${chrom}
done
```

### HPC Cluster (SLURM — both chromosomes in parallel)

```bash
# Edit chrom.txt if needed (one chromosome per line)
sbatch scripts/run_plink_slurm.slurm

# Monitor jobs
squeue -u ${USER}
```

---

## 📊 Visualisation

### Python (Manhattan + QQ + IBD heatmap + QC bar chart)

```bash
python scripts/gwas_visualization.py \
    --tdt  results/tdt_combined.tdt \
    --frq  results/tdt_combined.frq \
    --ibd  results/ibd-relcheck_combined.genome \
    --outdir results/figures
```

### R (Manhattan + QQ via qqman)

```bash
Rscript scripts/gwas_plots.R \
    results/tdt_combined.tdt \
    results/figures
```

### IBD QC + trio verification

```bash
python scripts/ibd_qc_analysis.py \
    --genome results/ibd-relcheck_21.genome \
    --fam    data/example_fam.txt \
    --outdir results/figures
```

---

## 🔍 Understanding Key QC Steps

| Step | Filter | Why |
|---|---|---|
| Genotyping rate | ≥95% per SNP | Exclude unreliable markers missing in >5% of samples |
| Monomorphic SNPs | MAF > 0 | Zero variation = zero statistical power for association |
| Hemizygous SNPs | Remove `*` allele | Indeterminate alternate allele — sequencing artifact |
| Common variants for IBD | MAF > 0.4 | Rare variants distort IBD estimates |
| Mendelian errors | Exclude | Variants incompatible with Mendelian inheritance (genotyping errors or de novo mutations) |

---

## 📋 Understanding IBD Relatedness (PI_HAT)

The `.genome` file contains PI_HAT values — the estimated proportion of alleles shared identical by descent:

| PI_HAT | Expected Relationship |
|---|---|
| ~1.00 | Monozygotic twins / duplicates |
| ~0.50 | Parent-child / full siblings |
| ~0.25 | Second-degree relatives |
| ~0.125 | Third-degree relatives |
| ~0.00 | Unrelated individuals |

In a correctly assembled trio dataset, every parent-child pair should show PI_HAT ≈ 0.5. Deviations indicate pedigree misassignment or sample swaps and must be investigated before Mendelian error calculation.

---

## 📖 Understanding the TDT

The Transmission Disequilibrium Test tests whether a specific allele is **transmitted more often than expected** from heterozygous parents to affected offspring.

**Key advantage over case-control GWAS:**  
The TDT is robust to population stratification because it uses within-family transmission information, not comparisons between unrelated individuals from different populations.

**Output interpretation:**
- `T` column: number of times the allele was transmitted to the affected child
- `U` column: number of times the allele was NOT transmitted
- `OR` column: transmission odds ratio (T/U)
- `P` column: p-value from chi-squared test
- Adjusted p-values correct for multiple testing (Bonferroni, FDR)

---

## 📚 References

1. Purcell S, et al. (2007). PLINK: A tool set for whole-genome association and population-based linkage analyses. *American Journal of Human Genetics*, 81(3):559–575.
2. Spielman RS, et al. (1993). Transmission test for linkage disequilibrium: the insulin gene region and insulin-dependent diabetes mellitus (IDDM). *American Journal of Human Genetics*, 52(3):506.
3. UC Davis Bioinformatics Core (2021). Genome-Wide Association Studies Workshop. https://ucdavis-bioinformatics-training.github.io/2021-July-Genome-Wide-Association-Studies/

---

## 👤 Author

**Divya Mishra, Ph.D.**  
Bioinformatics Scientist | Clinical Genomics | Population Genetics

- GitHub: [github.com/divyam-vns](https://github.com/divyam-vns)
- LinkedIn: [linkedin.com/in/divya-mishra-b60441aa](https://linkedin.com/in/divya-mishra-b60441aa)
- Publication: [Constitutional t(8;22) translocation — NGS-based breakpoint analysis. *Molecular Cytogenetics* 2014;7:55](https://doi.org/10.1186/s13039-014-0055-x)

---

## 📄 License

MIT License — see [LICENSE](LICENSE) for details.
