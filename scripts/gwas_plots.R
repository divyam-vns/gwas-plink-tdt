#!/usr/bin/env Rscript
# ============================================================================
# GWAS Visualization in R: Manhattan + QQ Plot
# Family-Based GWAS — Metopic Craniosynostosis (TDT Results)
#
# Author: Divya Mishra, Ph.D.
# GitHub: github.com/divyam-vns
#
# Requirements:
#   install.packages(c("qqman", "ggplot2", "dplyr", "data.table"))
#
# Usage:
#   Rscript scripts/gwas_plots.R \
#       --tdt results/tdt_combined.tdt \
#       --outdir results/figures
# ============================================================================

suppressPackageStartupMessages({
  library(qqman)
  library(ggplot2)
  library(dplyr)
  library(data.table)
})

# ── PARSE ARGUMENTS ───────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
tdt_file <- ifelse(length(args) >= 1, args[1], "results/tdt_combined.tdt")
outdir   <- ifelse(length(args) >= 2, args[2], "results/figures")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

cat("==========================================================\n")
cat(" GWAS Visualization (R)  |  Divya Mishra, Ph.D.\n")
cat("==========================================================\n\n")

# ── LOAD TDT RESULTS ──────────────────────────────────────────────────────────
cat(sprintf("[1] Loading TDT results: %s\n", tdt_file))
tdt <- fread(tdt_file)
cat(sprintf("    %s variants loaded\n", format(nrow(tdt), big.mark=",")))

# Rename columns to qqman-compatible format
# PLINK TDT output: CHR SNP BP A1 T U OR CHISQ DF P
colnames(tdt) <- toupper(colnames(tdt))

# Ensure required columns present and numeric
tdt <- tdt %>%
  filter(!is.na(P), P > 0) %>%
  mutate(
    CHR = as.integer(CHR),
    BP  = as.integer(BP),
    P   = as.numeric(P)
  )

cat(sprintf("    %s variants after filtering\n\n", format(nrow(tdt), big.mark=",")))

# ── 1. MANHATTAN PLOT (qqman) ─────────────────────────────────────────────────
cat("[2] Generating Manhattan plot...\n")
out_manhattan <- file.path(outdir, "manhattan_plot_R.png")

png(out_manhattan, width = 1400, height = 600, res = 120)
manhattan(
  tdt,
  chr        = "CHR",
  bp         = "BP",
  snp        = "SNP",
  p          = "P",
  main       = "Manhattan Plot — TDT | Metopic Craniosynostosis (Chr 21 & 22)",
  col        = c("#2166AC", "#4DAC26"),
  suggestiveline = -log10(1e-5),
  genomewideline = -log10(5e-8),
  highlight  = with(tdt, SNP[P < 1e-5]),
  cex        = 0.6,
  cex.axis   = 0.8,
  las        = 1
)
dev.off()
cat(sprintf("  [SAVED] %s\n", out_manhattan))

# ── 2. QQ PLOT (qqman) ────────────────────────────────────────────────────────
cat("[3] Generating QQ plot...\n")
out_qq <- file.path(outdir, "qq_plot_R.png")

# Genomic inflation factor
chi2_obs  <- qchisq(1 - tdt$P, df = 1)
lambda_gc <- median(chi2_obs, na.rm = TRUE) / qchisq(0.5, df = 1)
cat(sprintf("    Genomic inflation factor λ = %.4f\n", lambda_gc))

png(out_qq, width = 700, height = 700, res = 120)
qq(
  tdt$P,
  main = sprintf("QQ Plot — TDT Results\nλ (genomic inflation) = %.3f", lambda_gc),
  col  = "#2166AC",
  cex  = 0.6,
  las  = 1
)
dev.off()
cat(sprintf("  [SAVED] %s\n", out_qq))

# ── 3. TOP HITS TABLE ─────────────────────────────────────────────────────────
cat("\n[4] Extracting top hits (p < 1e-5)...\n")
top_hits <- tdt %>%
  filter(P < 1e-5) %>%
  arrange(P) %>%
  select(CHR, SNP, BP, A1, T, U, OR, P)

cat(sprintf("  %d top hits found\n\n", nrow(top_hits)))

if (nrow(top_hits) > 0) {
  cat("  Top 10 associations:\n")
  print(head(top_hits, 10), row.names = FALSE)

  out_top <- file.path(outdir, "top_hits_p1e5.csv")
  fwrite(top_hits, out_top)
  cat(sprintf("\n  [SAVED] %s\n", out_top))
}

# ── 4. P-VALUE DISTRIBUTION ───────────────────────────────────────────────────
cat("\n[5] Generating p-value distribution histogram...\n")
out_hist <- file.path(outdir, "pvalue_distribution_R.png")

p <- ggplot(tdt, aes(x = P)) +
  geom_histogram(bins = 50, fill = "#2166AC", colour = "white", alpha = 0.85) +
  geom_vline(xintercept = 5e-8, colour = "#D73027",
             linetype = "dashed", linewidth = 0.8) +
  geom_vline(xintercept = 1e-5, colour = "#FC8D59",
             linetype = "dotted", linewidth = 0.8) +
  labs(
    title    = "TDT P-value Distribution",
    subtitle = "Red dashed: genome-wide (5×10⁻⁸) | Orange dotted: suggestive (1×10⁻⁵)",
    x        = "P-value",
    y        = "Count"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(out_hist, p, width = 9, height = 5, dpi = 150)
cat(sprintf("  [SAVED] %s\n", out_hist))

# ── SUMMARY ───────────────────────────────────────────────────────────────────
cat("\n==========================================================\n")
cat(sprintf(" Total variants tested:      %s\n", format(nrow(tdt), big.mark=",")))
cat(sprintf(" Genome-wide hits (p<5e-8):  %d\n", sum(tdt$P < 5e-8, na.rm=TRUE)))
cat(sprintf(" Suggestive hits (p<1e-5):   %d\n", sum(tdt$P < 1e-5, na.rm=TRUE)))
cat(sprintf(" Genomic inflation (λ):      %.4f\n", lambda_gc))
cat(sprintf(" Output directory:           %s/\n", outdir))
cat("==========================================================\n")
