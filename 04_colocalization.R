#!/usr/bin/env Rscript
# ==============================================================================
# 04_colocalization.R
# ------------------------------------------------------------------------------
# Bayesian colocalization analysis to assess whether the inflammatory protein 
# pQTL signals share a single causal variant with meniscus injury at the lead
# pQTL locus.
#
# Method:    coloc.abf (single causal variant assumption)
# Window:    +/- 500 kb around the lead pQTL SNP
# Priors:    p1 = 1e-4, p2 = 1e-4, p12 = 1e-5 (defaults)
#
# Hypotheses:
#   H0: no causal variant for either trait
#   H1: causal variant for trait 1 only (protein)
#   H2: causal variant for trait 2 only (meniscus)
#   H3: distinct causal variants for each trait
#   H4: shared causal variant for both traits  <-- evidence of colocalization
#
# Thresholds:
#   PP.H4 > 0.8   : strong evidence of shared causal variant
#   PP.H4 > 0.5   : suggestive
#   PP.H4 <= 0.5  : no evidence
#
# Inputs:  PAPER_TableS2_inflammatory_8.csv  (8 robust proteins)
#          Full GWAS summary stats for each protein (.tsv.gz)
#          Full meniscus injury GWAS (FinnGen R5 finn-b-M13_MENISCUSDERANGEMENTS)
#
# Output:  coloc_protein_meniscus.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
  library(ieugwasr)
})

WORK_DIR <- "."
OUT_DIR  <- file.path(WORK_DIR, "MR_results")

INFL_PROTEIN_DIR <- "D:/inflammatory_proteins"
WINDOW_KB        <- 500   # +/- 500 kb around lead pQTL
OUTCOME_FINNGEN_R5_ID <- "finn-b-M13_MENISCUSDERANGEMENTS"

# Sample sizes for type = "cc" (case-control) and "quant"
N_PROTEIN  <- 14824   # Zhao et al. 2023 pQTL meta-analysis
N_OUTCOME  <- 13568 + 147221  # FinnGen R5
PROP_CASES <- 13568 / (13568 + 147221)

# Read robust protein list
robust_infl <- read.csv(file.path(OUT_DIR, "PAPER_TableS2_inflammatory_8.csv"))
cat("===== Bayesian colocalization analysis =====\n")
cat("Robust inflammatory proteins to test:", nrow(robust_infl), "\n\n")

# ==============================================================================
# Helper: extract +/- 500 kb window around lead pQTL from protein GWAS
# ==============================================================================

get_protein_region <- function(protein_id, window_kb = WINDOW_KB) {
  
  file_path <- file.path(INFL_PROTEIN_DIR, paste0(protein_id, ".tsv.gz"))
  if (!file.exists(file_path)) return(NULL)
  
  dat <- fread(file_path)
  
  # Find lead SNP (smallest P value)
  lead_idx <- which.min(dat$p_value)
  lead_snp <- dat[lead_idx, ]
  
  # Extract +/- window_kb around lead
  region <- dat[chromosome == lead_snp$chromosome &
                base_pair_location >= (lead_snp$base_pair_location - window_kb*1000) &
                base_pair_location <= (lead_snp$base_pair_location + window_kb*1000), ]
  
  list(
    lead_snp   = lead_snp$variant_id,
    lead_chr   = lead_snp$chromosome,
    lead_pos   = lead_snp$base_pair_location,
    lead_pval  = lead_snp$p_value,
    region_dat = region
  )
}

# ==============================================================================
# Helper: extract corresponding region from outcome GWAS via OpenGWAS
# ==============================================================================

get_outcome_region <- function(snps, outcome_id = OUTCOME_FINNGEN_R5_ID) {
  
  # Use ieugwasr::associations to get outcome data for SNPs
  res <- tryCatch({
    associations(variants = snps, id = outcome_id, proxies = 0)
  }, error = function(e) NULL)
  
  if (is.null(res) || nrow(res) == 0) return(NULL)
  return(as.data.table(res))
}

# ==============================================================================
# Run colocalization for each protein
# ==============================================================================

coloc_results <- data.frame()

for (i in seq_len(nrow(robust_infl))) {
  protein_id <- robust_infl$exposure_id[i]
  cat(sprintf("[%d/%d] %s ... ", i, nrow(robust_infl), protein_id))
  
  res <- tryCatch({
    
    # Get +/- 500 kb region from protein GWAS
    p_region <- get_protein_region(protein_id, window_kb = WINDOW_KB)
    if (is.null(p_region) || nrow(p_region$region_dat) < 50) {
      cat("region too small or missing\n"); return(NULL)
    }
    
    # Get matching SNPs from meniscus GWAS
    o_region <- get_outcome_region(p_region$region_dat$variant_id)
    if (is.null(o_region) || nrow(o_region) < 50) {
      cat("outcome region too small\n"); return(NULL)
    }
    
    # Merge protein and outcome data on SNP
    merged <- merge(
      p_region$region_dat[, c("variant_id", "beta", "standard_error", 
                              "p_value", "effect_allele_frequency")],
      o_region[, c("rsid", "beta", "se", "p", "eaf", "n")],
      by.x = "variant_id", by.y = "rsid", suffixes = c("_p", "_o")
    )
    
    if (nrow(merged) < 30) { cat("merged too few\n"); return(NULL) }
    
    # Build coloc input lists
    # Protein: quantitative trait
    p_dataset <- list(
      beta      = merged$beta_p,
      varbeta   = merged$standard_error^2,
      snp       = merged$variant_id,
      MAF       = pmin(merged$effect_allele_frequency, 
                       1 - merged$effect_allele_frequency),
      type      = "quant",
      N         = N_PROTEIN
    )
    
    # Meniscus: case-control
    o_dataset <- list(
      beta      = merged$beta_o,
      varbeta   = merged$se^2,
      snp       = merged$variant_id,
      MAF       = pmin(merged$eaf, 1 - merged$eaf),
      type      = "cc",
      s         = PROP_CASES,
      N         = N_OUTCOME
    )
    
    # Run coloc.abf
    coloc_res <- coloc.abf(dataset1 = p_dataset, dataset2 = o_dataset)
    
    pp <- coloc_res$summary
    
    cat(sprintf("PP.H4 = %.3f\n", pp["PP.H4.abf"]))
    
    data.frame(
      protein_id = protein_id,
      lead_snp   = p_region$lead_snp,
      lead_pval  = p_region$lead_pval,
      n_snps     = nrow(merged),
      PP.H0      = pp["PP.H0.abf"],
      PP.H1      = pp["PP.H1.abf"],
      PP.H2      = pp["PP.H2.abf"],
      PP.H3      = pp["PP.H3.abf"],
      PP.H4      = pp["PP.H4.abf"],
      coloc_evidence = ifelse(pp["PP.H4.abf"] > 0.8, "Strong",
                       ifelse(pp["PP.H4.abf"] > 0.5, "Suggestive", "None"))
    )
    
  }, error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    return(NULL)
  })
  
  if (!is.null(res)) coloc_results <- rbind(coloc_results, res)
}

# Sort by PP.H4 descending
coloc_results <- coloc_results[order(-coloc_results$PP.H4), ]

write.csv(coloc_results, 
          file.path(OUT_DIR, "coloc_protein_meniscus.csv"), 
          row.names = FALSE)

cat("\n===== Colocalization Summary =====\n")
cat("Total proteins tested: ", nrow(coloc_results), "\n")
cat("Strong colocalization (PP.H4 > 0.8): ", 
    sum(coloc_results$PP.H4 > 0.8, na.rm = TRUE), "\n")
cat("Suggestive (0.5 < PP.H4 <= 0.8):     ", 
    sum(coloc_results$PP.H4 > 0.5 & coloc_results$PP.H4 <= 0.8, na.rm = TRUE), "\n")
cat("No evidence (PP.H4 <= 0.5):          ", 
    sum(coloc_results$PP.H4 <= 0.5, na.rm = TRUE), "\n")
cat("\n>>> Saved: coloc_protein_meniscus.csv\n")
cat("\nNote: As reported in the manuscript, no protein-meniscus pair showed\n")
cat("evidence of colocalization at the conventional threshold (PP.H4 > 0.8).\n")
cat("This negative finding is presented in Section 3.5.2 of the main text.\n")
