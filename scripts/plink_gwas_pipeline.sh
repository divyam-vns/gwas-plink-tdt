#!/usr/bin/env bash
# =============================================================================
# Family-Based GWAS Pipeline: Transmission Disequilibrium Test (TDT)
# Disease: Metopic Craniosynostosis (rare craniofacial disorder)
# Study Design: Parent-child trios (WGS data, chromosomes 21 & 22)
# Tool: PLINK v1.90p
#
# Author: Divya Mishra, Ph.D.
# GitHub: github.com/divyam-vns
#
# Pipeline Steps:
#   1.  VCF → PLINK binary format (.bed/.bim/.fam)
#   2.  Update .fam with pedigree/family metadata
#   3.  Genotyping rate filter (>95% per SNP)
#   4.  Remove monomorphic SNPs (MAF = 0)
#   5.  Remove hemizygous / indeterminate-alt SNPs (allele = "*")
#   6.  Filter common variants for IBD calculation (MAF > 0.4)
#   7.  Identity by Descent (IBD) calculation
#   8.  Pairwise relatedness check (genome file)
#   9.  Mendelian error detection and removal
#   10. Transmission Disequilibrium Test (TDT / FBAT)
#   11. MAF frequency file generation for downstream annotation
#   12. VCF export + ANNOVAR input preparation
# =============================================================================

set -euo pipefail

# ── CONFIGURATION ─────────────────────────────────────────────────────────────
SAMPLE="${1:-21}"                         # chromosome (default: 21)
OUTPATH="01-Plink_fam_fix"
INFILE="00-Fixed/chr${SAMPLE}.subset.vqsr.vcf"
FAM_FILE="8_fam.txt"

# ── SETUP ─────────────────────────────────────────────────────────────────────
echo "============================================================"
echo " Family-Based GWAS Pipeline  |  Chromosome: ${SAMPLE}"
echo " Author: Divya Mishra, Ph.D. | github.com/divyam-vns"
echo "============================================================"
echo ""

[[ -d "${OUTPATH}" ]] || mkdir -p "${OUTPATH}"
mkdir -p stderr stdout

# Load PLINK (HPC module; comment out for local installations)
# module load plink/1.90p

# ── STEP 1: VCF → PLINK BINARY FORMAT ────────────────────────────────────────
echo "[STEP 1] Converting VCF to PLINK binary format..."
plink \
    --vcf "${INFILE}" \
    --make-bed \
    --out "${OUTPATH}/all_${SAMPLE}"

echo ""
echo "  Generated files:"
echo "  .bed  — binary genotype data"
echo "  .bim  — variant information (chr, id, position, alleles)"
echo "  .fam  — sample/family information (FID, IID, parents, sex, phenotype)"
echo "  .log  — PLINK run log"
echo "  .nosex — samples with missing sex"
echo ""
echo "  Variants in .bim: $(wc -l < "${OUTPATH}/all_${SAMPLE}.bim")"

# ── STEP 2: UPDATE .FAM WITH PEDIGREE METADATA ───────────────────────────────
echo "[STEP 2] Updating .fam file with family/pedigree metadata..."
echo "  FAM file format: FID  IID  Father_IID  Mother_IID  Sex  Phenotype"
echo "  Sex codes: 1=male, 2=female, 0=unknown"
echo "  Phenotype codes: 1=control, 2=case, -9=missing"
echo ""

plink \
    --bfile "${OUTPATH}/all_${SAMPLE}" \
    --make-bed \
    --fam "${FAM_FILE}" \
    --out "${OUTPATH}/all_${SAMPLE}_fam"

# ── STEP 3: GENOTYPING RATE FILTER (≥95%) ─────────────────────────────────────
echo "[STEP 3] Removing SNPs with <95% genotyping rate (--geno 0.05)..."
echo "  Rationale: SNPs missing in >5% of individuals provide unreliable"
echo "  genotype information and are excluded from downstream analysis."
echo ""

plink \
    --bfile "${OUTPATH}/all_${SAMPLE}_fam" \
    --geno 0.05 \
    --make-bed \
    --out "${OUTPATH}/clean-missing_${SAMPLE}"

echo "  Variants remaining: $(wc -l < "${OUTPATH}/clean-missing_${SAMPLE}.bim")"

# ── STEP 4: REMOVE MONOMORPHIC SNPs ──────────────────────────────────────────
echo "[STEP 4] Removing monomorphic SNPs (MAF < 0.000000001)..."
echo "  Rationale: Monomorphic SNPs (all individuals carry the same allele)"
echo "  provide zero statistical power for association testing."
echo ""

plink \
    --bfile "${OUTPATH}/clean-missing_${SAMPLE}" \
    --maf 0.000000001 \
    --make-bed \
    --out "${OUTPATH}/clean-missing-monos_${SAMPLE}"

echo "  Variants remaining: $(wc -l < "${OUTPATH}/clean-missing-monos_${SAMPLE}.bim")"

# ── STEP 4b: CREATE TEMPORARY POSITION-BASED VARIANT IDENTIFIERS ─────────────
echo "[STEP 4b] Generating position-based variant identifiers in .bim..."
cp "${OUTPATH}/clean-missing-monos_${SAMPLE}.bim" \
   "${OUTPATH}/tempfile_${SAMPLE}.bim"

awk '{print $1"\t"$4"\t"$3"\t"$4"\t"$5"\t"$6}' \
    "${OUTPATH}/tempfile_${SAMPLE}.bim" \
    > "${OUTPATH}/clean-missing-monos_${SAMPLE}.bim"

# ── STEP 5: REMOVE HEMIZYGOUS / INDETERMINATE ALT SNPs ───────────────────────
echo "[STEP 5] Removing SNPs with indeterminate alternate allele (*)..."
echo "  Rationale: SNPs where the sequencer could not confidently determine"
echo "  the alternate allele (marked '*') are excluded. These represent"
echo "  multi-allelic sites or sequencing artifacts."
echo ""

grep "\*" "${OUTPATH}/clean-missing-monos_${SAMPLE}.bim" \
    | awk '{print $4}' \
    > "${OUTPATH}/allHemizgyous_${SAMPLE}.txt"

echo "  Hemizygous/indeterminate SNPs excluded: $(wc -l < "${OUTPATH}/allHemizgyous_${SAMPLE}.txt")"

plink \
    --bfile "${OUTPATH}/clean-missing-monos_${SAMPLE}" \
    --exclude "${OUTPATH}/allHemizgyous_${SAMPLE}.txt" \
    --make-bed \
    --out "${OUTPATH}/clean-basic-QC_${SAMPLE}"

echo "  Variants after basic QC: $(wc -l < "${OUTPATH}/clean-basic-QC_${SAMPLE}.bim")"

# ── STEP 6: FILTER COMMON VARIANTS FOR IBD (MAF > 0.4) ───────────────────────
echo "[STEP 6] Filtering for common variants (MAF > 0.4) for IBD calculation..."
echo "  Rationale: IBD should be calculated using common variants only."
echo "  Rare variants can inflate or distort IBD estimates."
echo ""

plink \
    --bfile "${OUTPATH}/clean-basic-QC_${SAMPLE}" \
    --maf 0.4 \
    --make-bed \
    --out "${OUTPATH}/common_${SAMPLE}"

echo "  Common variants retained: $(wc -l < "${OUTPATH}/common_${SAMPLE}.bim")"

# ── STEP 7: IDENTITY BY DESCENT (IBD) CALCULATION ────────────────────────────
echo "[STEP 7] Building IBD dataset..."
plink \
    --bfile "${OUTPATH}/common_${SAMPLE}" \
    --make-bed \
    --out "${OUTPATH}/ibd_${SAMPLE}"

# ── STEP 8: PAIRWISE RELATEDNESS CHECK ───────────────────────────────────────
echo "[STEP 8] Calculating IBD / pairwise relatedness across families..."
echo "  Output: .genome file with PI_HAT relatedness estimates"
echo "  PI_HAT interpretation:"
echo "    ~1.0 = monozygotic twins / duplicates"
echo "    ~0.5 = first-degree relatives (parent-child, full siblings)"
echo "    ~0.25 = second-degree relatives"
echo "    ~0.0 = unrelated"
echo ""

plink \
    --bfile "${OUTPATH}/ibd_${SAMPLE}" \
    --genome \
    --rel-check \
    --out "${OUTPATH}/ibd-relcheck_${SAMPLE}"

echo "  Relatedness check complete: ${OUTPATH}/ibd-relcheck_${SAMPLE}.genome"

# ── STEP 9a: DETECT MENDELIAN ERRORS ─────────────────────────────────────────
echo "[STEP 9a] Detecting Mendelian errors..."
echo "  Rationale: Mendelian errors are variants where the child's genotype"
echo "  could not have been inherited from either parent (e.g., both parents"
echo "  AA but child AG). These indicate de novo mutations or genotyping errors."
echo "  IMPORTANT: IBD curation must be completed before this step."
echo ""

plink \
    --bfile "${OUTPATH}/clean-basic-QC_${SAMPLE}" \
    --mendel \
    --out "${OUTPATH}/Mendelian_${SAMPLE}"

echo "  Mendelian errors detected. See: ${OUTPATH}/Mendelian_${SAMPLE}.mendel"

# ── STEP 9b: REMOVE MENDELIAN ERRORS ─────────────────────────────────────────
echo "[STEP 9b] Removing Mendelian error SNPs..."

plink \
    --bfile "${OUTPATH}/clean-basic-QC_${SAMPLE}" \
    --exclude "${OUTPATH}/Mendelian_${SAMPLE}.mendel" \
    --make-bed \
    --out "${OUTPATH}/cleanedME_${SAMPLE}"

echo "  Variants after Mendelian error removal: $(wc -l < "${OUTPATH}/cleanedME_${SAMPLE}.bim")"

# ── STEP 10: TRANSMISSION DISEQUILIBRIUM TEST (TDT / FBAT) ───────────────────
echo "[STEP 10] Running Transmission Disequilibrium Test (TDT)..."
echo "  The TDT is a family-based association test that tests whether"
echo "  disease-associated alleles are transmitted more often than expected"
echo "  from heterozygous parents to affected offspring."
echo "  Advantage: Robust to population stratification (uses within-family"
echo "  transmission rather than case-control comparisons)."
echo ""

plink \
    --bfile "${OUTPATH}/cleanedME_${SAMPLE}" \
    --tdt \
    --freq \
    --adjust \
    --out "${OUTPATH}/tdt_${SAMPLE}"

echo "  TDT output: ${OUTPATH}/tdt_${SAMPLE}.tdt"
echo "  Adjusted p-values: ${OUTPATH}/tdt_${SAMPLE}.tdt.adjusted"
echo "  MAF frequencies: ${OUTPATH}/tdt_${SAMPLE}.frq"

# ── STEP 11: EXPORT VCF + ANNOVAR PREP ────────────────────────────────────────
echo "[STEP 11] Exporting filtered VCF and preparing ANNOVAR input..."

cd "${OUTPATH}"

plink \
    --bfile "cleanedME_${SAMPLE}" \
    --recode vcf \
    --out "cleanedME_${SAMPLE}_vcf"

# convert2annovar.pl -format vcf4old --withfreq \
#     cleanedME_${SAMPLE}_vcf.vcf > chr${SAMPLE}_anno.avinput
# Note: Requires ANNOVAR installation. Uncomment when available.

cd ..

# ── SUMMARY ───────────────────────────────────────────────────────────────────
echo ""
echo "============================================================"
echo " Pipeline Complete  |  Chromosome: ${SAMPLE}"
echo "============================================================"
echo " Key Output Files:"
echo "   QC-filtered BED:  ${OUTPATH}/cleanedME_${SAMPLE}.bed/bim/fam"
echo "   TDT results:      ${OUTPATH}/tdt_${SAMPLE}.tdt"
echo "   Adjusted p-vals:  ${OUTPATH}/tdt_${SAMPLE}.tdt.adjusted"
echo "   IBD relatedness:  ${OUTPATH}/ibd-relcheck_${SAMPLE}.genome"
echo "   Mendelian errors: ${OUTPATH}/Mendelian_${SAMPLE}.mendel"
echo "============================================================"
echo ""
echo " Next steps:"
echo "   1. Review IBD relatedness: check PI_HAT values in .genome file"
echo "   2. Review TDT results for significant associations"
echo "   3. Annotate with ANNOVAR: see scripts/run_annovar.sh"
echo "   4. Visualise results: see notebooks/GWAS_visualization.ipynb"
echo "============================================================"
