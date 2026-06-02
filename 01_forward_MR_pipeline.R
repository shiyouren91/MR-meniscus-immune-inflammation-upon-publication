#!/usr/bin/env Rscript
# ==============================================================================
# 01_forward_MR_pipeline.R
# ------------------------------------------------------------------------------
# Forward Mendelian randomization analysis: 
#   - 731 immune cell phenotypes (Orru et al. 2020) -> meniscus injury
#   - 91 inflammatory proteins   (Zhao  et al. 2023) -> meniscus injury
#
# Outcome: FinnGen R5 M13_MENISCUSDERANGEMENTS (13,568 cases / 147,221 controls)
#
# Methods:
#   - Primary:  Inverse Variance Weighted (IVW), random effects
#   - Sensitivity: MR-Egger, Weighted Median, Simple Mode, Weighted Mode
#   - Single SNP cases: Wald ratio
#
# IV selection:
#   - Immune phenotypes: P < 1e-5
#   - Inflammatory proteins: P < 5e-6
#   - LD clumping: r2 < 0.001, kb = 10,000 (1000G EUR reference)
#
# Output: MR_results/forward_MR_immune.csv
#         MR_results/forward_MR_inflammatory.csv
# ==============================================================================

# ----- Setup -----
suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(data.table)
  library(dplyr)
})

set.seed(20260101)

# ----- Configuration -----
WORK_DIR              <- "."   # 修改为你的工作目录
INFL_PROTEIN_DIR      <- "D:/inflammatory_proteins"  # 91 protein GWAS .tsv.gz files
OUTCOME_FINNGEN_R5_ID <- "finn-b-M13_MENISCUSDERANGEMENTS"

OUT_DIR <- file.path(WORK_DIR, "MR_results")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# IV selection thresholds
P_THRESH_IMMUNE        <- 1e-5
P_THRESH_INFLAMMATORY  <- 5e-6
CLUMP_R2               <- 0.001
CLUMP_KB               <- 10000

# ==============================================================================
# PART 1: 731 Immune Cell Phenotypes -> Meniscus Injury
# ==============================================================================

cat("===== PART 1: Immune phenotypes (n = 731) -> Meniscus injury =====\n\n")

# Get all 731 immune cell GWAS IDs (GCST90001391 to GCST90002121)
immune_ids <- paste0("ebi-a-GCST", sprintf("%08d", 90001391:90002121))
cat("Total immune phenotypes to test:", length(immune_ids), "\n\n")

results_immune <- list()
failed_immune  <- character()

for (i in seq_along(immune_ids)) {
  id <- immune_ids[i]
  cat(sprintf("[%d/%d] Processing %s ... ", i, length(immune_ids), id))
  
  # Try-catch wrapper for robust batch processing
  res <- tryCatch({
    
    # Step 1: extract instruments
    exposure_dat <- extract_instruments(
      outcomes = id,
      p1       = P_THRESH_IMMUNE,
      clump    = TRUE,
      r2       = CLUMP_R2,
      kb       = CLUMP_KB
    )
    
    if (is.null(exposure_dat) || nrow(exposure_dat) == 0) {
      cat("no IVs\n"); return(NULL)
    }
    
    # Step 2: extract outcome
    outcome_dat <- extract_outcome_data(
      snps     = exposure_dat$SNP,
      outcomes = OUTCOME_FINNGEN_R5_ID
    )
    
    if (is.null(outcome_dat) || nrow(outcome_dat) == 0) {
      cat("no outcome SNPs\n"); return(NULL)
    }
    
    # Step 3: harmonize
    dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)
    if (nrow(dat) == 0) { cat("no SNPs after harmonization\n"); return(NULL) }
    
    # Step 4: MR analysis
    if (nrow(dat) >= 3) {
      methods_to_use <- c("mr_ivw", "mr_egger_regression", 
                          "mr_weighted_median", "mr_simple_mode", 
                          "mr_weighted_mode")
    } else {
      methods_to_use <- "mr_wald_ratio"
    }
    mr_res <- mr(dat, method_list = methods_to_use)
    
    cat("OK (", nrow(dat), "SNPs )\n")
    
    list(mr = mr_res, dat = dat, exposure_id = id)
    
  }, error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    failed_immune <<- c(failed_immune, id)
    return(NULL)
  })
  
  if (!is.null(res)) results_immune[[id]] <- res
  
  # Be polite to OpenGWAS API
  Sys.sleep(0.1)
}

cat("\nProcessed:", length(results_immune), "/", length(immune_ids), "\n")
cat("Failed:   ", length(failed_immune), "\n")

# Combine all IVW results into a single table
ivw_immune <- do.call(rbind, lapply(results_immune, function(x) {
  d <- x$mr[x$mr$method %in% c("Inverse variance weighted", "Wald ratio"), ]
  if (nrow(d) == 0) return(NULL)
  d$exposure_id <- x$exposure_id
  d
}))

# Save
saveRDS(results_immune, file.path(OUT_DIR, "all_results_immune.rds"))
write.csv(ivw_immune, file.path(OUT_DIR, "forward_MR_immune.csv"), 
          row.names = FALSE)

cat("\n>>> Saved: forward_MR_immune.csv (n =", nrow(ivw_immune), "rows)\n")
cat(">>> Nominally significant (P<0.05):", 
    sum(ivw_immune$pval < 0.05, na.rm = TRUE), "\n\n")

# ==============================================================================
# PART 2: 91 Inflammatory Proteins -> Meniscus Injury
# ==============================================================================

cat("===== PART 2: Inflammatory proteins (n = 91) -> Meniscus injury =====\n\n")

# List all 91 protein GWAS files (GCST90274758 to GCST90274848)
infl_files <- list.files(INFL_PROTEIN_DIR, pattern = "GCST.*\\.tsv\\.gz$", 
                         full.names = TRUE)
cat("Total inflammatory protein GWAS files found:", length(infl_files), "\n\n")

# Helper: read & format protein GWAS as exposure
read_protein_gwas <- function(file_path, p_thresh) {
  
  dat <- fread(file_path)
  
  # Standardize column names (Zhao et al. 2023 format)
  # Expected columns: chromosome, base_pair_location, effect_allele, 
  #                   other_allele, beta, standard_error, p_value, 
  #                   variant_id (rsID), effect_allele_frequency, n
  
  dat <- dat[p_value < p_thresh, ]
  if (nrow(dat) == 0) return(NULL)
  
  exposure_dat <- format_data(
    as.data.frame(dat),
    type            = "exposure",
    snp_col         = "variant_id",
    beta_col        = "beta",
    se_col          = "standard_error",
    effect_allele_col = "effect_allele",
    other_allele_col  = "other_allele",
    eaf_col         = "effect_allele_frequency",
    pval_col        = "p_value",
    samplesize_col  = "n",
    chr_col         = "chromosome",
    pos_col         = "base_pair_location"
  )
  
  exposure_dat
}

results_infl <- list()
failed_infl  <- character()

for (i in seq_along(infl_files)) {
  file_path  <- infl_files[i]
  protein_id <- gsub("\\.tsv\\.gz$", "", basename(file_path))
  
  cat(sprintf("[%d/%d] Processing %s ... ", i, length(infl_files), protein_id))
  
  res <- tryCatch({
    
    # Step 1: read & filter SNPs
    exposure_raw <- read_protein_gwas(file_path, P_THRESH_INFLAMMATORY)
    if (is.null(exposure_raw) || nrow(exposure_raw) == 0) {
      cat("no IVs\n"); return(NULL)
    }
    exposure_raw$exposure <- protein_id
    exposure_raw$id.exposure <- protein_id
    
    # Step 2: LD clumping (via OpenGWAS API)
    exposure_dat <- clump_data(exposure_raw, clump_r2 = CLUMP_R2, 
                               clump_kb = CLUMP_KB, pop = "EUR")
    if (nrow(exposure_dat) == 0) { cat("0 SNPs post-clump\n"); return(NULL) }
    
    # Step 3: extract outcome
    outcome_dat <- extract_outcome_data(
      snps = exposure_dat$SNP, outcomes = OUTCOME_FINNGEN_R5_ID
    )
    if (is.null(outcome_dat)) { cat("no outcome\n"); return(NULL) }
    
    # Step 4: harmonize & MR
    dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)
    if (nrow(dat) == 0) { cat("no SNPs post-harmonize\n"); return(NULL) }
    
    if (nrow(dat) >= 3) {
      methods_to_use <- c("mr_ivw", "mr_egger_regression", 
                          "mr_weighted_median", "mr_simple_mode", 
                          "mr_weighted_mode")
    } else {
      methods_to_use <- "mr_wald_ratio"
    }
    mr_res <- mr(dat, method_list = methods_to_use)
    
    cat("OK (", nrow(dat), "SNPs )\n")
    list(mr = mr_res, dat = dat, exposure_id = protein_id)
    
  }, error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    failed_infl <<- c(failed_infl, protein_id)
    return(NULL)
  })
  
  if (!is.null(res)) results_infl[[protein_id]] <- res
}

cat("\nProcessed:", length(results_infl), "/", length(infl_files), "\n")

# Combine IVW results
ivw_infl <- do.call(rbind, lapply(results_infl, function(x) {
  d <- x$mr[x$mr$method %in% c("Inverse variance weighted", "Wald ratio"), ]
  if (nrow(d) == 0) return(NULL)
  d$exposure_id <- x$exposure_id
  d
}))

saveRDS(results_infl, file.path(OUT_DIR, "all_results_inflammatory.rds"))
write.csv(ivw_infl, file.path(OUT_DIR, "forward_MR_inflammatory.csv"), 
          row.names = FALSE)

cat("\n>>> Saved: forward_MR_inflammatory.csv (n =", nrow(ivw_infl), "rows)\n")
cat(">>> Nominally significant (P<0.05):", 
    sum(ivw_infl$pval < 0.05, na.rm = TRUE), "\n")
cat(">>> Suggestive (P<0.20) for downstream pathway exploration:",
    sum(ivw_infl$pval < 0.20, na.rm = TRUE), "\n\n")

cat("===== PIPELINE COMPLETE =====\n")
