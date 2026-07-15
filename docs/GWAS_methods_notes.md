# GWAS Methods Reference Notes
## Family-Based Association Testing — TDT / FBAT

*Author: Divya Mishra, Ph.D. | github.com/divyam-vns*

---

## 1. Study Design

**Design:** Family-based association study using parent-child trios  
**Disease:** Metopic craniosynostosis (rare craniofacial malformation)  
**Data type:** Whole-genome sequencing (WGS), chromosomes 21 & 22  
**Statistical test:** Transmission Disequilibrium Test (TDT)

### Why family-based design?

Family-based tests like TDT are preferred over population case-control designs when:
- The study population may be ethnically heterogeneous (risk of stratification bias)
- The disease is rare with limited case numbers
- Parental DNA is available
- Controls may be difficult to match appropriately

---

## 2. PLINK File Formats

### .bim (variant map file)
| Column | Content |
|---|---|
| 1 | Chromosome code (integer or X/Y/XY/MT) |
| 2 | Variant identifier (rsID or position-based) |
| 3 | Position in morgans/centimorgans (0 if unknown) |
| 4 | Base-pair coordinate (1-based) |
| 5 | Allele 1 (minor allele) |
| 6 | Allele 2 (major allele) |

### .fam (sample/pedigree file)
| Column | Content |
|---|---|
| 1 | Family ID (FID) |
| 2 | Individual ID (IID) |
| 3 | Father IID (0 if not in dataset) |
| 4 | Mother IID (0 if not in dataset) |
| 5 | Sex: 1=male, 2=female, 0=unknown |
| 6 | Phenotype: 1=control, 2=case, -9=missing |

---

## 3. QC Step Rationale

### Genotyping Rate Filter (--geno 0.05)
Removes SNPs missing in >5% of individuals. Low genotyping rates indicate poor probe performance or DNA quality issues at that locus.

### Monomorphic SNP Removal (--maf 0.000000001)
A monomorphic SNP has only one observed allele across the entire dataset (e.g., all samples are AA). These provide zero statistical power because there is no variation to associate with disease.

### Hemizygous SNP Removal (allele = "*")
In multi-allelic VCF sites, PLINK encodes indeterminate alternate alleles as "*". These arise from:
- Sites with >1 alternate allele (multi-allelic)
- Sites where the sequencer could not determine the alt allele
Exclusion prevents confounding of association tests.

### IBD Common Variant Filter (--maf 0.4)
IBD calculations are performed using only common variants (MAF > 0.4) because:
- Rare variants have high variance in IBD estimates
- Common variants provide more stable and reliable relatedness estimates

### Mendelian Error Removal
A Mendelian error occurs when a child's genotype is incompatible with their parents' genotypes (e.g., parents AA × AA → child cannot be AG unless de novo mutation or genotyping error). **IBD must be verified before this step** to ensure the pedigree structure is correct.

---

## 4. Identity by Descent (IBD)

IBD measures the probability that two alleles at a locus are identical because they were inherited from a common ancestor.

**PLINK .genome file columns:**
- `Z0`: P(IBD=0) — probability no alleles are IBD
- `Z1`: P(IBD=1) — probability exactly one allele is IBD
- `Z2`: P(IBD=2) — probability both alleles are IBD
- `PI_HAT`: overall proportion IBD = Z1/2 + Z2

**Expected values for trio relationships:**
| Relationship | Z0 | Z1 | Z2 | PI_HAT |
|---|---|---|---|---|
| Parent-child | 0.0 | 1.0 | 0.0 | 0.50 |
| Full siblings | 0.25 | 0.50 | 0.25 | 0.50 |
| Unrelated | ~1.0 | ~0.0 | ~0.0 | ~0.00 |

---

## 5. TDT Statistical Framework

The TDT counts how many times each allele was transmitted (T) vs not transmitted (U) from heterozygous parents to affected offspring.

**Chi-squared test statistic:**
```
χ² = (T - U)² / (T + U)
```

With 1 degree of freedom under the null hypothesis that each allele is equally likely to be transmitted (T = U expected under no association).

**Multiple testing correction:**
- Bonferroni: `p_adjusted = p × N_tests` (conservative)
- FDR (Benjamini-Hochberg): controls false discovery rate
- Genome-wide significance threshold: p < 5×10⁻⁸

---

## 6. Genomic Inflation Factor (λ)

λ (lambda) measures systematic inflation of test statistics due to population stratification, cryptic relatedness, or other confounders.

```
λ = median(observed χ²) / expected median χ² under null (0.455)
```

- λ = 1.0: no inflation (ideal)
- λ > 1.05: potential stratification — investigate
- λ < 1.0: deflation — possible over-correction or small sample size

The TDT is inherently robust to population stratification, so λ should be close to 1.0 in a clean family-based dataset.

---

## 7. Key Databases for Variant Annotation

| Database | Use |
|---|---|
| ClinVar | Clinical variant classifications |
| gnomAD | Population allele frequencies |
| HGMD | Human gene mutation database (germline) |
| COSMIC | Somatic mutation database (cancer) |
| OMIM | Gene-disease relationships |
| dbSNP | Variant rsID lookup |
| ANNOVAR | Functional annotation pipeline |

---

*Reference: Purcell S, et al. PLINK: A tool set for whole-genome association and population-based linkage analyses. AJHG 2007;81:559–575.*
