#' Linear regression GWAS on transformed phenotype
#'
#' Perform genome-wide association analysis using the transformed phenotype.
#' Covariates can be included and will be regressed out before analysis.
#' This is the fourth and final step in the StratGWAS workflow.
#'
#' @useDynLib StratGWAS, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#'
#' @param trans Object returned from \code{\link{transform}}, containing the
#'   transformed phenotype and associated weights
#' @param filename Prefix of genotype .bed file (without the .bed extension)
#' @param outfile Name/path prefix for output files
#' @param nr_blocks Block size for reading in genotype data (default: 1000)
#' @param cov Optional: data frame with covariates in PLINK format (FID, IID,
#'   and covariate columns). Missing covariate values will be imputed to their
#'   column means. Covariates will be regressed out of the transformed phenotype
#'   before GWAS analysis.
#'
#' @param alpha Selection parameter for the dependency of SNP heritability on MAF, used for the
#'   global inflation criterion (default: -0.25)
#' @param p_cc Case-control p-value threshold used to flag potential false positives
#'   (default: 1e-5). SNPs significant for the transformed phenotype with case-control
#'   P >= p_cc have Pass_CaseControl = FALSE and should not be reported as associations.
#'
#' @return GWAS results are written to <outfile>.assoc, including case-control GWAS
#'   results (BETA_CaseControl, P_CaseControl), a Pass_CaseControl indicator
#'   (P_CaseControl < p_cc), and Cochran's Q heterogeneity p-values (P_Het_<variable>)
#'
#' @examples
#' \dontrun{
#' # Basic usage with covariates
#' data(pheno)
#' data(strat_cont)
#' data(cov)
#' filename_bed <- system.file("extdata", "data.bed", package = "StratGWAS")
#' filename <- gsub(".bed", "", filename_bed)
#' outfile <- tempfile("gwas")
#'
#' strata <- stratify(pheno, strat_cont = strat_cont, K = 5)
#' gencov <- compute_gencov(strata, filename, nr_blocks = 1000, outfile)
#' trans <- transform(strata, gencov)
#' linear(trans, filename, outfile, nr_blocks = 1000, cov = cov)
#'
#' gwas_results <- read.table(paste0(outfile,".assoc"))
#'
#' # View top hits
#' top_hits <- gwas_results$gwas_results[order(gwas_results$gwas_results$Pvalue), ]
#' head(top_hits, 20)
#' }
#'
#' @export
linear <- function(trans, filename, outfile, nr_blocks = 1000, cov = NULL,
                   alpha = -0.25, p_cc = 1e-5) {

  # Extract transformed phenotype
  trans_pheno <- trans$transformed_pheno

  # Read genotype IDs
  fam_ids <- as.character(read.table(paste0(filename, ".fam"))[, 2])

  # Match transformed phenotype to genotype file order
  pheno_matched <- rep(NA_real_, length(fam_ids))
  names(pheno_matched) <- fam_ids

  matched_idx <- match(trans_pheno[, 2], fam_ids)
  valid <- !is.na(matched_idx)
  pheno_matched[matched_idx[valid]] <- trans_pheno[valid, 3]

  # Regress out covariates if provided
  if (!is.null(cov)) {
    # Match covariates to genotype file order
    cov_ids <- as.character(cov[, 2])
    cov_data <- as.matrix(cov[, -(1:2), drop = FALSE])  # ensure matrix, not data.frame

    match_idx <- match(fam_ids, cov_ids)  # for each fam_id, find its row in cov

    cov_matched <- cov_data[match_idx, , drop = FALSE]   # reorder in one step
    cov_matched <- apply(cov_matched, 2, as.numeric)
    rownames(cov_matched) <- fam_ids

    # Impute missing covariate values with their means
    for (k in 1:ncol(cov_matched)) {
      missing_idx <- is.na(cov_matched[, k])
      if (any(missing_idx)) {
        mean_val <- mean(cov_matched[, k], na.rm = TRUE)
        cov_matched[missing_idx, k] <- mean_val
        cat(sprintf("Imputed %d missing values for covariate %s with mean (%.4f)\n", 
                    sum(missing_idx), colnames(cov_matched)[k], mean_val))
      }
    }

    # Regress out covariates from phenotype (only for non-missing phenotypes)
    non_missing <- !is.na(pheno_matched)

    if (sum(non_missing) > ncol(cov_matched)) {
      fit <- lm(pheno_matched[non_missing] ~ cov_matched[non_missing, , drop = FALSE])
      pheno_matched[non_missing] <- residuals(fit)
      
      cat(sprintf("Regressed out %d covariate(s) from transformed phenotype\n", 
                  ncol(cov_matched)))
    } else {
      warning("Not enough observations to regress out covariates")
    }
  }
  
  # Scale residualized phenotype
  non_missing <- !is.na(pheno_matched)
  if (sum(non_missing) > 1) {
    pheno_matched[non_missing] <- scale(pheno_matched[non_missing])
  }
  
  # Perform linear regression GWAS
  linear_pheno <- matrix(pheno_matched, ncol = 1)
  rownames(linear_pheno) <- fam_ids
  cat("Running linear regression GWAS on transformed phenotype...\n")
  outfile_trans <- paste0(outfile, ".assoc")
  linear_gwas(filename, linear_pheno,
              nr_blocks, outfile_trans)


  cat("\n")
  cat(sprintf("GWAS completed. Results written to %s\n\n", outfile_trans))

  # Now compute the global inflation criterion
  gwas_trans <- read.table(outfile_trans, header = TRUE)
  gwas_casecontrol <- read.table(paste0(outfile, ".casecontrol.assoc"), header = TRUE)
  ldscores <- read.table(paste0(outfile, ".ldscores"), header = TRUE)

  # Reduce to common first
  common <- Reduce(intersect, list(gwas_casecontrol$Predictor, gwas_trans$Predictor, ldscores$Predictor))
  gwas_casecontrol <- gwas_casecontrol[match(common, gwas_casecontrol$Predictor), ]
  gwas_trans       <- gwas_trans[match(common, gwas_trans$Predictor), ]
  sum_cov <- sumher_cov(gwas_casecontrol, gwas_trans,
                        ldscores$Tagging[match(common, ldscores$Predictor)], alpha = alpha)

  global_infl <- sum_cov$h2_2 * (1 - sum_cov$rg^2)
  cat("Global inflation criterion is", global_infl, ".\n")

  # Add case-control GWAS results and heterogeneity p values to output
  gwas_trans <- read.table(outfile_trans, header = TRUE, stringsAsFactors = FALSE)
  gwas_cc    <- read.table(paste0(outfile, ".casecontrol.assoc"), header = TRUE, stringsAsFactors = FALSE)

  idx_cc <- match(gwas_trans$Predictor, gwas_cc$Predictor)
  gwas_trans$BETA_CaseControl <- gwas_cc$BETA[idx_cc]
  gwas_trans$P_CaseControl    <- gwas_cc$P[idx_cc]
  gwas_trans$Pass_CaseControl <- gwas_trans$P_CaseControl < p_cc   # NA if SNP absent in case-control GWAS

  cochran_files <- list.files(dirname(outfile), full.names = TRUE,
                              pattern = paste0("^", basename(outfile), "_.*\\.cochran$"))
  for (f in cochran_files) {
    het <- read.table(f, header = TRUE, stringsAsFactors = FALSE)
    var_name <- sub("\\.cochran$", "", sub(paste0("^", basename(outfile), "_"), "", basename(f)))
    gwas_trans[[paste0("P_Het_", var_name)]] <- het$P_het[match(gwas_trans$Predictor, het$snp)]
  }

  write.table(gwas_trans, outfile_trans, quote = FALSE, row.names = FALSE, sep = "\t")

  # Summarise genome-wide significant SNPs that fail the case-control check
  gws <- which(gwas_trans$P < 5e-8)
  n_fail <- sum(!gwas_trans$Pass_CaseControl[gws], na.rm = TRUE)
  cat(sprintf("%d SNPs reach P < 5e-8 for the transformed phenotype; %d of these have case-control P >= %g (Pass_CaseControl = FALSE) and should be considered potential false positives.\n",
              length(gws), n_fail, p_cc))
}