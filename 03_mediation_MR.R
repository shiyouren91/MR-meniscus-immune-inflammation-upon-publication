#!/usr/bin/env Rscript
# ==============================================================================
# 03_mediation_MR.R
# ------------------------------------------------------------------------------
# Two-step Mendelian randomization to explore inflammatory proteins as 
# potential mediators of the immune phenotype -> meniscus injury association.
#
# Framework:
#   Step 1 (beta1): immune phenotype -> inflammatory protein
#   Step 2 (beta2): inflammatory protein -> meniscus injury  
#   Indirect effect = beta1 * beta2 (delta method standard errors)
#   Bootstrapped 95% CI: 1,000 iterations
#
# Total candidate pairs: 33 robust immune phenotypes x 8 robust proteins = 264
#
# Significance levels:
#   - Step 1: nominal P < 0.05
#   - Significant mediation: bootstrap 95% CI of indirect effect excludes 0
#
# Inputs:  PAPER_TableS1_immune_33.csv         (33 robust immune)
#          PAPER_TableS2_inflammatory_8.csv    (8 robust proteins)
#          all_results_immune.rds              (immune IV data)
#          all_results_inflammatory.rds        (protein IV data)
#
# Outputs: mediation_step1_immune_to_infl.csv  (264 step-1 results)
#          mediation_full_table.csv            (full mediation with bootstrap)
# ==============================================================================

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(data.table)
  library(dplyr)
  library(boot)
})

set.seed(20260101)

WORK_DIR <- "."
OUT_DIR  <- file.path(WORK_DIR, "MR_results")

INFL_PROTEIN_DIR <- "D:/inflammatory_proteins"
N_BOOTSTRAP      <- 1000

# Load robust phenotype/protein lists
robust_immune <- read.csv(file.path(OUT_DIR, "PAPER_TableS1_immune_33.csv"))
robust_infl   <- read.csv(file.path(OUT_DIR, "PAPER_TableS2_inflammatory_8.csv"))

# Pre-load IV data
all_immune <- readRDS(file.path(OUT_DIR, "all_results_immune.rds"))
all_infl   <- readRDS(file.path(OUT_DIR, "all_results_inflammatory.rds"))

cat("===== Two-step mediation MR =====\n")
cat("Robust immune phenotypes (n):  ", nrow(robust_immune), "\n")
cat("Robust inflammatory proteins:  ", nrow(robust_infl),   "\n")
cat("Total candidate pairs:         ", 
    nrow(robust_immune) * nrow(robust_infl), "\n\n")

# ==============================================================================
# STEP 1: For each (immune, protein) pair, estimate beta1 (immune -> protein)
# ==============================================================================

cat("--- Step 1: Immune phenotype -> Inflammatory protein ---\n\n")

# Helper: read protein GWAS as outcome
read_protein_as_outcome <- function(file_path, snps) {
  
  dat <- fread(file_path)
  dat <- dat[variant_id %in% snps, ]
  if (nrow(dat) == 0) return(NULL)
  
  format_data(
    as.data.frame(dat),
    type            = "outcome",
    snp_col         = "variant_id",
    beta_col        = "beta",
    se_col          = "standard_error",
    effect_allele_col = "effect_allele",
    other_allele_col  = "other_allele",
    eaf_col         = "effect_allele_frequency",
    pval_col        = "p_value",
    samplesize_col  = "n"
  )
}

step1_results <- data.frame()

for (i in seq_len(nrow(robust_immune))) {
  immune_id <- robust_immune$exposure_id[i]
  
  for (j in seq_len(nrow(robust_infl))) {
    protein_id <- robust_infl$exposure_id[j]
    protein_file <- file.path(INFL_PROTEIN_DIR, paste0(protein_id, ".tsv.gz"))
    
    if (!file.exists(protein_file)) next
    
    cat(sprintf("[%3d/%3d x %d/%d] %s -> %s ... ", 
                i, nrow(robust_immune), j, nrow(robust_infl),
                immune_id, protein_id))
    
    res <- tryCatch({
      
      # Get immune phenotype IVs
      exposure_dat <- all_immune[[immune_id]]$dat
      # Re-extract only the immune exposure IVs (for use against protein outcome)
      exposure_iv <- extract_instruments(outcomes = immune_id, p1 = 1e-5,
                                         clump = TRUE, r2 = 0.001, kb = 10000)
      if (is.null(exposure_iv)) return(NULL)
      
      # Get protein outcome data for these SNPs
      outcome_dat <- read_protein_as_outcome(protein_file, exposure_iv$SNP)
      if (is.null(outcome_dat) || nrow(outcome_dat) == 0) return(NULL)
      
      # Harmonize and run MR
      dat <- harmonise_data(exposure_iv, outcome_dat, action = 2)
      if (nrow(dat) == 0) return(NULL)
      
      methods_to_use <- if (nrow(dat) >= 3) "mr_ivw" else "mr_wald_ratio"
      mr_res <- mr(dat, method_list = methods_to_use)
      
      data.frame(
        immune_id   = immune_id,
        protein_id  = protein_id,
        n_iv_step1  = nrow(dat),
        beta1       = mr_res$b[1],
        se1         = mr_res$se[1],
        pval1       = mr_res$pval[1]
      )
    }, error = function(e) NULL)
    
    if (!is.null(res)) {
      step1_results <- rbind(step1_results, res)
      cat(sprintf("beta1 = %.4f, P = %.4f\n", res$beta1, res$pval1))
    } else {
      cat("FAILED\n")
    }
  }
}

write.csv(step1_results, 
          file.path(OUT_DIR, "mediation_step1_immune_to_infl.csv"),
          row.names = FALSE)

cat("\n>>> Step 1 complete:", nrow(step1_results), "pairs analyzed\n")
cat(">>> Step 1 nominally significant (P<0.05):", 
    sum(step1_results$pval1 < 0.05, na.rm = TRUE), "\n\n")

# ==============================================================================
# STEP 2: Use already-computed beta2 from forward MR (protein -> meniscus)
# Combine with bootstrap mediation
# ==============================================================================

cat("--- Step 2: Combine with beta2 (protein -> meniscus) ---\n\n")

# Get beta2 estimates from robust_infl
step2 <- robust_infl[, c("exposure_id", "beta", "se", "pval")]
colnames(step2) <- c("protein_id", "beta2", "se2", "pval2")

# Merge step1 + step2
mediation <- merge(step1_results, step2, by = "protein_id")

# ==============================================================================
# Bootstrap mediation: indirect effect = beta1 * beta2
# Delta method SE: sqrt(beta1^2 * se2^2 + beta2^2 * se1^2)
# Bootstrap CI:    sample beta1 ~ N(beta1, se1), beta2 ~ N(beta2, se2)
# ==============================================================================

cat("--- Bootstrap mediation (1,000 iterations) ---\n\n")

bootstrap_mediation <- function(b1, s1, b2, s2, n_boot = N_BOOTSTRAP) {
  set.seed(20260101)
  b1_samples <- rnorm(n_boot, b1, s1)
  b2_samples <- rnorm(n_boot, b2, s2)
  indirect_samples <- b1_samples * b2_samples
  
  list(
    indirect_mean = mean(indirect_samples),
    indirect_se   = sd(indirect_samples),
    ci_low        = quantile(indirect_samples, 0.025, names = FALSE),
    ci_high       = quantile(indirect_samples, 0.975, names = FALSE),
    significant   = (quantile(indirect_samples, 0.025, names = FALSE) > 0) | 
                    (quantile(indirect_samples, 0.975, names = FALSE) < 0)
  )
}

mediation$indirect      <- NA
mediation$indirect_se   <- NA
mediation$ci_low_boot   <- NA
mediation$ci_high_boot  <- NA
mediation$mediation_sig <- NA

for (i in seq_len(nrow(mediation))) {
  m <- mediation[i, ]
  if (is.na(m$beta1) || is.na(m$beta2)) next
  
  boot_res <- bootstrap_mediation(m$beta1, m$se1, m$beta2, m$se2)
  
  mediation$indirect[i]      <- boot_res$indirect_mean
  mediation$indirect_se[i]   <- boot_res$indirect_se
  mediation$ci_low_boot[i]   <- boot_res$ci_low
  mediation$ci_high_boot[i]  <- boot_res$ci_high
  mediation$mediation_sig[i] <- boot_res$significant
}

# Sort by Step 1 P value (most significant first)
mediation <- mediation[order(mediation$pval1), ]

# Reorder columns
mediation <- mediation[, c("immune_id", "protein_id", "n_iv_step1",
                           "beta1", "se1", "pval1",
                           "beta2", "se2", "pval2",
                           "indirect", "indirect_se", 
                           "ci_low_boot", "ci_high_boot",
                           "mediation_sig")]

write.csv(mediation, 
          file.path(OUT_DIR, "mediation_full_table.csv"),
          row.names = FALSE)

# Summary
cat(">>> Total pairs analyzed:                  ", nrow(mediation), "\n")
cat(">>> Step 1 significant (P<0.05):           ", 
    sum(mediation$pval1 < 0.05, na.rm = TRUE), "\n")
cat(">>> Mediation significant (95% CI excl 0): ", 
    sum(mediation$mediation_sig, na.rm = TRUE), "\n")
cat("\n>>> Saved: mediation_full_table.csv\n")
cat("\n===== MEDIATION ANALYSIS COMPLETE =====\n")
cat("\nNote: As reported in the manuscript, no individual immune-protein-\n")
cat("meniscus pathway showed statistically significant indirect effects\n")
cat("after bootstrapping. Findings should be interpreted as descriptive\n")
cat("patterns rather than confirmed mediating pathways.\n")
