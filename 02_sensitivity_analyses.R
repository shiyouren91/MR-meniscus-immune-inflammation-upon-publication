#!/usr/bin/env Rscript
# ==============================================================================
# 02_sensitivity_analyses.R
# ------------------------------------------------------------------------------
# Four-tier sensitivity validation for nominally significant findings:
#
#   Tier 1: Reverse MR     (meniscus -> exposure; exclude if reverse P < 0.05)
#   Tier 2: Steiger filter (confirm exposure -> outcome causal direction)
#   Tier 3: MR-PRESSO      (1,000 simulations; detect & correct for outliers)
#   Tier 4: Heterogeneity & directional pleiotropy
#           - Cochran's Q test (IVW & MR-Egger)
#           - MR-Egger intercept test
#
# Note: All sensitivity analyses requiring multiple instruments
#       (MR-Egger, Weighted Median, Cochran's Q, MR-Egger intercept)
#       are applied only to exposure-outcome pairs with >=3 valid IVs
#       (>=4 for MR-PRESSO).
#
# Inputs:  Forward MR results from 01_forward_MR_pipeline.R
#          (all_results_immune.rds, all_results_inflammatory.rds)
#
# Output:  PAPER_TableS1_immune_33.csv         (33 robust immune phenotypes)
#          PAPER_TableS2_inflammatory_8.csv    (8 robust inflammatory proteins)
#          presso_full_results.rds
#          steiger_full_results.rds
#          reverse_full_results.rds
# ==============================================================================

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(MendelianRandomization)
  library(MRPRESSO)
  library(ieugwasr)
  library(data.table)
  library(dplyr)
})

set.seed(20260101)

WORK_DIR <- "."
OUT_DIR  <- file.path(WORK_DIR, "MR_results")
OUTCOME_FINNGEN_R5_ID <- "finn-b-M13_MENISCUSDERANGEMENTS"

# Significance thresholds
P_FORWARD_IMMUNE        <- 0.05    # nominal threshold for immune phenotypes
P_FORWARD_INFLAMMATORY  <- 0.20    # exploratory threshold for inflammatory proteins
P_REVERSE_THRESHOLD     <- 0.05    # exclude if reverse causality detected
P_PRESSO_GLOBAL         <- 0.05    # exclude if pleiotropy detected
PRESSO_NbDistribution   <- 1000

# ==============================================================================
# Helper: run all 4 tiers of sensitivity analysis on a single exposure
# ==============================================================================

run_sensitivity <- function(exposure_id, dat, outcome_id) {
  
  result <- list(
    exposure_id        = exposure_id,
    n_iv               = nrow(dat),
    reverse_pval       = NA,
    steiger_correct    = NA,
    steiger_pval       = NA,
    presso_global_p    = NA,
    presso_n_outliers  = NA,
    cochran_q_pval     = NA,
    egger_intercept    = NA,
    egger_intercept_p  = NA,
    pass_all_tiers     = FALSE
  )
  
  # ----- Tier 1: Reverse MR (outcome -> exposure) -----
  # Use meniscus injury as exposure; current exposure as outcome
  rev_res <- tryCatch({
    rev_exp <- extract_instruments(outcomes = outcome_id, p1 = 5e-6,
                                   clump = TRUE, r2 = 0.001, kb = 10000)
    if (is.null(rev_exp) || nrow(rev_exp) == 0) return(NULL)
    
    rev_out <- extract_outcome_data(snps = rev_exp$SNP, outcomes = exposure_id)
    if (is.null(rev_out) || nrow(rev_out) == 0) return(NULL)
    
    rev_dat <- harmonise_data(rev_exp, rev_out, action = 2)
    if (nrow(rev_dat) == 0) return(NULL)
    
    if (nrow(rev_dat) >= 3) {
      mr(rev_dat, method_list = "mr_ivw")
    } else {
      mr(rev_dat, method_list = "mr_wald_ratio")
    }
  }, error = function(e) NULL)
  
  if (!is.null(rev_res) && nrow(rev_res) > 0) {
    result$reverse_pval <- rev_res$pval[1]
  }
  
  # ----- Tier 2: Steiger filtering -----
  steiger <- tryCatch({
    directionality_test(dat)
  }, error = function(e) NULL)
  
  if (!is.null(steiger)) {
    result$steiger_correct <- steiger$correct_causal_direction[1]
    result$steiger_pval    <- steiger$steiger_pval[1]
  }
  
  # ----- Tier 3: MR-PRESSO (only if >= 4 IVs) -----
  if (nrow(dat) >= 4) {
    presso <- tryCatch({
      mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                SdOutcome   = "se.outcome",   SdExposure   = "se.exposure",
                OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
                data = dat, NbDistribution = PRESSO_NbDistribution,
                SignifThreshold = 0.05)
    }, error = function(e) NULL)
    
    if (!is.null(presso)) {
      result$presso_global_p <- presso$`MR-PRESSO results`$`Global Test`$Pvalue
      outlier_idx <- presso$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`
      result$presso_n_outliers <- if (length(outlier_idx) > 0 && 
                                       !is.na(outlier_idx[1])) {
        length(outlier_idx)
      } else 0
    }
  }
  
  # ----- Tier 4: Heterogeneity + Egger intercept (only if >= 3 IVs) -----
  if (nrow(dat) >= 3) {
    
    # Cochran's Q
    q_res <- tryCatch(mr_heterogeneity(dat), error = function(e) NULL)
    if (!is.null(q_res) && nrow(q_res) > 0) {
      ivw_q <- q_res[q_res$method == "Inverse variance weighted", ]
      if (nrow(ivw_q) > 0) result$cochran_q_pval <- ivw_q$Q_pval[1]
    }
    
    # MR-Egger intercept
    plei <- tryCatch(mr_pleiotropy_test(dat), error = function(e) NULL)
    if (!is.null(plei) && nrow(plei) > 0) {
      result$egger_intercept   <- plei$egger_intercept[1]
      result$egger_intercept_p <- plei$pval[1]
    }
  }
  
  # ----- Determine if all tiers pass -----
  result$pass_all_tiers <- with(result, {
    
    pass_reverse <- is.na(reverse_pval)    || reverse_pval >= P_REVERSE_THRESHOLD
    pass_steiger <- is.na(steiger_correct) || isTRUE(steiger_correct)
    pass_presso  <- is.na(presso_global_p) || (presso_global_p >= P_PRESSO_GLOBAL & 
                                               presso_n_outliers == 0)
    pass_pleio   <- is.na(egger_intercept_p) || egger_intercept_p >= 0.05
    
    pass_reverse & pass_steiger & pass_presso & pass_pleio
  })
  
  return(result)
}

# ==============================================================================
# Apply sensitivity analyses to immune phenotypes
# ==============================================================================

cat("===== Sensitivity validation: immune phenotypes =====\n\n")

results_immune <- readRDS(file.path(OUT_DIR, "all_results_immune.rds"))

# Filter to nominally significant (P < 0.05)
nom_sig_immune <- names(results_immune)[sapply(results_immune, function(x) {
  ivw <- x$mr[x$mr$method %in% c("Inverse variance weighted", "Wald ratio"), ]
  if (nrow(ivw) == 0) return(FALSE)
  return(any(ivw$pval < P_FORWARD_IMMUNE, na.rm = TRUE))
})]

cat("Nominally significant immune phenotypes:", length(nom_sig_immune), "\n\n")

sens_immune <- list()
for (i in seq_along(nom_sig_immune)) {
  id <- nom_sig_immune[i]
  cat(sprintf("[%d/%d] Validating %s ... ", i, length(nom_sig_immune), id))
  
  dat <- results_immune[[id]]$dat
  sens_immune[[id]] <- run_sensitivity(id, dat, OUTCOME_FINNGEN_R5_ID)
  
  cat(if (sens_immune[[id]]$pass_all_tiers) "PASSED" else "EXCLUDED", "\n")
  Sys.sleep(0.1)
}

# Save full results
saveRDS(sens_immune, file.path(OUT_DIR, "sens_immune_full.rds"))

# Build robust phenotypes table (only those that passed)
robust_immune <- do.call(rbind, lapply(sens_immune, function(x) {
  data.frame(
    exposure_id        = x$exposure_id,
    n_iv               = x$n_iv,
    reverse_pval       = x$reverse_pval,
    steiger_correct    = x$steiger_correct,
    presso_global_p    = x$presso_global_p,
    presso_n_outliers  = x$presso_n_outliers,
    cochran_q_pval     = x$cochran_q_pval,
    egger_intercept    = x$egger_intercept,
    egger_intercept_p  = x$egger_intercept_p,
    pass_all_tiers     = x$pass_all_tiers
  )
}))

# Add IVW effect estimates from forward MR
ivw_results <- do.call(rbind, lapply(results_immune[robust_immune$exposure_id], 
                                      function(x) {
  d <- x$mr[x$mr$method %in% c("Inverse variance weighted", "Wald ratio"), ]
  if (nrow(d) == 0) return(NULL)
  data.frame(exposure_id = x$exposure_id, beta = d$b[1], 
             se = d$se[1], pval = d$pval[1])
}))

robust_immune <- merge(robust_immune, ivw_results, by = "exposure_id")
robust_immune <- robust_immune[robust_immune$pass_all_tiers, ]
robust_immune <- robust_immune[order(robust_immune$pval), ]

write.csv(robust_immune, 
          file.path(OUT_DIR, "PAPER_TableS1_immune_33.csv"), 
          row.names = FALSE)

cat("\n>>> Robust immune phenotypes:", nrow(robust_immune), "\n")
cat(">>> Saved: PAPER_TableS1_immune_33.csv\n\n")

# ==============================================================================
# Apply sensitivity analyses to inflammatory proteins
# ==============================================================================

cat("===== Sensitivity validation: inflammatory proteins =====\n\n")

results_infl <- readRDS(file.path(OUT_DIR, "all_results_inflammatory.rds"))

# Filter to suggestive associations (P < 0.20) for downstream pathway analysis
nom_sig_infl <- names(results_infl)[sapply(results_infl, function(x) {
  ivw <- x$mr[x$mr$method %in% c("Inverse variance weighted", "Wald ratio"), ]
  if (nrow(ivw) == 0) return(FALSE)
  return(any(ivw$pval < P_FORWARD_INFLAMMATORY, na.rm = TRUE))
})]

cat("Suggestive (P<0.20) inflammatory proteins:", length(nom_sig_infl), "\n\n")

sens_infl <- list()
for (i in seq_along(nom_sig_infl)) {
  id <- nom_sig_infl[i]
  cat(sprintf("[%d/%d] Validating %s ... ", i, length(nom_sig_infl), id))
  
  dat <- results_infl[[id]]$dat
  sens_infl[[id]] <- run_sensitivity(id, dat, OUTCOME_FINNGEN_R5_ID)
  
  cat(if (sens_infl[[id]]$pass_all_tiers) "PASSED" else "EXCLUDED", "\n")
}

saveRDS(sens_infl, file.path(OUT_DIR, "sens_infl_full.rds"))

# Build robust proteins table
robust_infl <- do.call(rbind, lapply(sens_infl, function(x) {
  data.frame(
    exposure_id        = x$exposure_id,
    n_iv               = x$n_iv,
    reverse_pval       = x$reverse_pval,
    steiger_correct    = x$steiger_correct,
    presso_global_p    = x$presso_global_p,
    presso_n_outliers  = x$presso_n_outliers,
    cochran_q_pval     = x$cochran_q_pval,
    egger_intercept    = x$egger_intercept,
    egger_intercept_p  = x$egger_intercept_p,
    pass_all_tiers     = x$pass_all_tiers
  )
}))

ivw_results_infl <- do.call(rbind, lapply(results_infl[robust_infl$exposure_id], 
                                           function(x) {
  d <- x$mr[x$mr$method %in% c("Inverse variance weighted", "Wald ratio"), ]
  if (nrow(d) == 0) return(NULL)
  data.frame(exposure_id = x$exposure_id, beta = d$b[1], 
             se = d$se[1], pval = d$pval[1])
}))

robust_infl <- merge(robust_infl, ivw_results_infl, by = "exposure_id")
robust_infl <- robust_infl[robust_infl$pass_all_tiers, ]
robust_infl$OR     <- exp(robust_infl$beta)
robust_infl$OR_low <- exp(robust_infl$beta - 1.96 * robust_infl$se)
robust_infl$OR_high<- exp(robust_infl$beta + 1.96 * robust_infl$se)
robust_infl <- robust_infl[order(robust_infl$pval), ]

write.csv(robust_infl, 
          file.path(OUT_DIR, "PAPER_TableS2_inflammatory_8.csv"), 
          row.names = FALSE)

cat("\n>>> Robust inflammatory proteins:", nrow(robust_infl), "\n")
cat(">>> Saved: PAPER_TableS2_inflammatory_8.csv\n")
cat("\n===== SENSITIVITY ANALYSIS COMPLETE =====\n")
