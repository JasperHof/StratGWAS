#' Estimate genetic covariance of strata
#'
#' Compute genetic covariances and correlations between case strata using 
#' SumHer. This is the second step in the StratGWAS workflow.
#' 
#' @useDynLib StratGWAS, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#'
#' @param strata An object returned from \code{\link{stratify}}
#' @param filename Prefix of genotype .bed file (without the .bed extension)
#' @param nr_blocks Block size for reading in genotype data (default: 1000)
#' @param outfile Name/path prefix for output files
#' @param lds Optional: data frame containing LD scores. The first column should contain
#'   SNP IDs, while the second column contains LD scores. If NULL, LD scores will be 
#'   computed from genotype data (using a random subset of 1000 individuals if N > 1000).
#' @param ss_list Optional: list of previously computed summary statistics for strata 
#'   in strata$multi
#' @param alpha Selection parameter for dependency MAF on SNP heritability (default: -0.25)
#' @param jack Logical specifying whether jack-knife estimates are used to compute h2 standard errors (default: FALSE)
#' @param B Number of jackknife blocks for standard error of genetic covariance (default: 50)
#' @param cov Optional: covariates in PLINK format (FID, IID, then covariates). Missing values
#'   are imputed by the column mean, and covariates are regressed out of each stratum before the GWAS.
#'
#' @return Returns a list containing:
#'   \item{gencov}{Genetic covariance matrix between strata}
#'   \item{gencor}{Genetic correlation matrix between strata}
#'   \item{hers}{Vector of SNP heritabilities for each stratum}
#'   \item{var_names}{Names of variables/strata}
#'   \item{strat_details}{Detailed stratification information from input}
#'
#'   Summary statistics are written to <outfile>.<label>.assoc for the case-control
#'   phenotype (label "casecontrol"), each subgroup (e.g. "continuous_1_3" for the third
#'   quantile of the first continuous variable, "categorical_1_2" for the second category
#'   of the first categorical variable), and each continuous stratification variable
#'   itself (e.g. "continuous_1"). All are computed using linear regression. The file
#'   <outfile>.strata_info links each label to the stratification variable, subgroup,
#'   sample size and number of cases.
#'
#' @examples
#' \dontrun{
#' # Basic usage
#' data(pheno)
#' data(strat_cont)
#' filename_bed <- system.file("extdata", "data.bed", package = "StratGWAS")
#' filename <- gsub(".bed", "", filename_bed)
#' outfile <- tempfile("gencov")
#' 
#' strata <- stratify(pheno, strat_cont = strat_cont, K = 5)
#' gencov <- compute_gencov(strata, filename, nr_blocks = 1000, outfile)
#' 
#' # Examine results
#' print(gencov$gencov)  # Genetic covariance matrix
#' print(gencov$gencor)  # Genetic correlation matrix
#' print(gencov$hers)    # SNP heritabilities
#' 
#' 
#' }
#' 
#' @export
compute_gencov <- function(strata, filename, nr_blocks = 1000, outfile,
                           cov = NULL,
                           lds = NULL, ss_list = NULL,
                           alpha = -0.25, jack = TRUE, B = 50) {

  # Check input data
  # compute_gencov_checks(strata, filename, nr_blocks, outfile, SumHer, lds)

  # Get the multi phenotype matrix from strata
  multi_pheno <- strata$multi

  # Extract IDs from first two columns
  ids <- as.character(multi_pheno[, 2])

  # Get phenotype matrix (excluding first two ID columns)
  multi <- multi_pheno[, -(1:2), drop = FALSE]
  multi <- apply(multi, 2, as.numeric)
  K_tot <- ncol(multi)

  # Read genotype IDs
  fam_ids <- as.character(read.table(paste0(filename, ".fam"))[, 2])

  # Match multi to genotype file order
  multi_matched <- matrix(NA_real_, length(fam_ids), K_tot)
  rownames(multi_matched) <- fam_ids
  colnames(multi_matched) <- colnames(multi)

  for(k in 1:K_tot) {
    multi_matched[, k] <- multi[match(fam_ids, ids), k]
  }
  multi_matched_raw <- multi_matched

  # Scale phenotypes while preserving missing values
  for (k in 1:K_tot) {
    non_missing <- !is.na(multi_matched[, k])
    if (sum(non_missing) > 1) {
      multi_matched[non_missing, k] <- scale(as.numeric(multi_matched[non_missing, k]))
    }
  }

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
    for (m in 1:ncol(multi_matched)) {
      pheno_matched <- multi_matched[, m]
      non_missing <- !is.na(pheno_matched)

      if (sum(non_missing) > ncol(cov_matched)) {
        fit <- lm(pheno_matched[non_missing] ~ cov_matched[non_missing, , drop = FALSE])
        pheno_matched[non_missing] <- residuals(fit)
        pheno_matched <- as.numeric(scale(pheno_matched))

        multi_matched[, m] <- pheno_matched
        cat(sprintf("Regressed out %d covariate(s) from %s\n", 
                    ncol(cov_matched), colnames(multi_matched)[m]))
      } else {
        warning("Not enough observations to regress out covariates")
      }
    }
  }

  # Write phenotype file
  multi_pheno_out <- cbind(fam_ids, fam_ids, multi_matched)
  write.table(multi_pheno_out, paste0(outfile, ".strata"),
              quote = FALSE, row.names = FALSE, col.names = FALSE)

  # Labels for output files (as in .gencov, except the case-control phenotype)
  labels <- colnames(multi)
  labels[1] <- "casecontrol"
  colnames(multi_matched) <- labels

  # Key linking output files to stratification variables and subgroups
  info <- data.frame(Label = labels, File = paste0(outfile, ".", labels, ".assoc"),
                     Variable = NA, Stratum = NA, N = colSums(!is.na(multi_matched_raw)),
                     N_cases = colSums(multi_matched_raw == 1, na.rm = TRUE))
  for (k in seq_along(strata$strat_details)) {
    pre <- paste0(strata$strat_details[[k]]$type, "_", strata$strat_details[[k]]$var_index)
    info$Variable[labels == pre | startsWith(labels, paste0(pre, "_"))] <- strata$var_info[k, 1]
    info$N_cases[labels == pre] <- NA    # continuous stratification variable itself
    K_k <- strata$strat_details[[k]]$K
    info$Stratum[match(paste0(pre, "_", 1:K_k), labels)] <- if (strata$strat_details[[k]]$type == "categorical")
      as.character(strata$strat_details[[k]]$categories) else paste0("quantile ", 1:K_k, "/", K_k)
  }
  info$Variable[1] <- "case-control phenotype"
  write.table(info, paste0(outfile, ".strata_info"), quote = FALSE, row.names = FALSE, sep = "\t")

  # Perform linear regression on all phenotypes
  if (is.null(ss_list)) {
    cat("\n")
    linear_gwas_parallel(filename, multi_matched, nr_blocks, outfile)
    cat("\n")
    cat(sprintf("Summary statistics written to %s.<label>.assoc (see %s.strata_info)\n", outfile, outfile))

    # Read in linear regression results
    ss_list <- vector("list", K_tot)
    for (k in 1:K_tot) {
      cat(sprintf("Reading summary statistics of %s \n", labels[k]))
      ss_list[[k]] <- read.table(paste0(outfile, ".", labels[k], ".assoc"), header = TRUE)
    }
  }

  cat("\n")

  # Compute LD scores if not provided
  if (is.null(lds)) {
    if (length(fam_ids) > 1000) {
      set.seed(123)  # For reproducibility
      geno_set <- sort(sample(seq_len(length(fam_ids)), size = 1000))
    } else {
      geno_set <- seq_len(length(fam_ids))
    }

    lds <- computeLDscoresFromBED(filename, geno_set)
    write.table(lds, paste0(outfile, ".ldscores"), 
                quote = FALSE, row.names = FALSE, col.names = TRUE)
  }
  cat("\n")

  # Initialize results matrices
  hers <- rep(NA, K_tot)
  hers_se <- rep(NA, K_tot)
  co_hers <- NULL

  gencov <- matrix(NA, nrow = K_tot, ncol = K_tot)
  rownames(gencov) <- colnames(gencov) <- colnames(multi)

  # Harmonize SNPs across all strata and LD scores
  lds <- as.data.frame(lds)
  colnames(lds)[1:2] <- c("Predictor", "Tagging")      # use columns by position, as documented
  lds <- lds[!is.na(lds$Tagging) & !duplicated(lds$Predictor), ]

  common <- Reduce(intersect, c(lapply(ss_list, function(x) x$Predictor), list(lds$Predictor)))
  ref <- ss_list[[1]]
  ref <- ref[ref$Predictor %in% common & !duplicated(ref$Predictor) & ref$MAF > 0, ]
  if (all(c("Chromosome", "Basepair") %in% colnames(ref)))
    ref <- ref[order(ref$Chromosome, ref$Basepair), ]   # genomic order -> valid jackknife blocks
  snp_order <- ref$Predictor

  if (length(snp_order) == 0)
    stop("No SNPs shared between all strata and the LD scores - check that SNP IDs use the same format (e.g. rsID vs chr:pos)")
  cat(sprintf("Using %d SNPs present in all %d strata and in the LD scores\n",
              length(snp_order), K_tot))

  ss_list  <- lapply(ss_list, function(x) x[match(snp_order, x$Predictor), ])
  ldscores <- lds$Tagging[match(snp_order, lds$Predictor)]

  # Use SumHer implementation for genetic correlations
  jack_ests <- NULL
  if (jack) {
    jack_ests <- vector("list", B)
    for (b in 1:B) jack_ests[[b]] <- matrix(NA, K_tot, K_tot)
  }

  for (i in 1:K_tot) {
    for (j in i:K_tot) {
      if (i == j) {
        sum <- sumher(ss_list[[i]], ldscores, alpha = alpha)

        if (jack == TRUE) {
          jack_sum <- sumher_jack(ss_list[[i]], ldscores, alpha = alpha, B = B)
          for (b in 1:B) jack_ests[[b]][i, j] <- jack_ests[[b]][j, i] <- jack_sum$ests[b]
    
          # Store hers
          gencov[i, j] <- sum$h2_snp
          hers[i] <- sum$h2_snp
          hers_se[i] <- jack_sum$se
    
          # Store co-hers
          co_hers <- rbind(co_hers, c(colnames(multi)[i], colnames(multi)[j], sum$h2_snp, jack_sum$se))

          cat(sprintf("SNP heritability of %s: %.4f (SE = %.4f)\n",
                      colnames(multi)[i], sum$h2_snp, jack_sum$se))
        } else {
          # Store hers
          gencov[i, j] <- sum$h2_snp
          hers[i] <- sum$h2_snp
          hers_se[i] <- sum$se_h2
    
          # Store co-hers
          co_hers <- rbind(co_hers, c(colnames(multi)[i], colnames(multi)[j], sum$h2_snp, sum$se_h2))

          cat(sprintf("SNP heritability of %s: %.4f (SE = %.4f)\n",
                      colnames(multi)[i], sum$h2_snp, sum$se_h2))
        }
      } else {
        sum_cov <- sumher_cov(ss_list[[i]], ss_list[[j]], ldscores, alpha = alpha)

        if (jack == TRUE) {
          jack_cov <- sumher_cov_jack(ss_list[[i]], ss_list[[j]], ldscores, alpha = alpha, B = B)
          for (b in 1:B) jack_ests[[b]][i, j] <- jack_ests[[b]][j, i] <- jack_cov$ests[b]
    
          gencov[i, j] <- gencov[j, i] <- sum_cov$h2_AB

          # Store co-hers
          co_hers <- rbind(co_hers, c(colnames(multi)[i], colnames(multi)[j], sum_cov$h2_AB, jack_cov$se))

          cat(sprintf("Genetic covariance between %s and %s: %.4f (SE = %.4f)\n", 
                    colnames(multi)[i], colnames(multi)[j], sum_cov$h2_AB, jack_cov$se))
        } else {
          gencov[i, j] <- gencov[j, i] <- sum_cov$h2_AB

          # Store co-hers
          co_hers <- rbind(co_hers, c(colnames(multi)[i], colnames(multi)[j], sum_cov$h2_AB, sum_cov$se_h2_AB))

          cat(sprintf("Genetic covariance between %s and %s: %.4f (SE = %.4f)\n", 
                    colnames(multi)[i], colnames(multi)[j], sum_cov$h2_AB, sum_cov$se_h2_AB))
        }
      }
    }
  }

  if (jack && any(sapply(jack_ests, function(m) any(is.na(m)))))
    warning("Some jackknife estimates are NA - check for strata with very few cases")

  if (jack == TRUE) {
    for (b in 1:B){
      rownames(jack_ests[[b]]) <- colnames(jack_ests[[b]]) <- colnames(multi)
    }
  }

  cat("\n")

  # Compute genetic correlation matrix
  gencor <- gencov
  rownames(gencor) <- colnames(gencor) <- colnames(multi)
  
  for (k in 1:K_tot) {
    if (is.na(hers[k]) || hers[k] <= 0) {
      if (!is.na(hers[k]) && hers[k] < 0) {
        cat(sprintf("SNP heritability of %s is negative, so will not compute genetic correlation\n", 
                    colnames(multi)[k]))
      }
      gencor[k, ] <- NA
      gencor[, k] <- NA
    } else {
      gencor[k, ] <- gencor[k, ] / sqrt(hers[k])
      gencor[, k] <- gencor[, k] / sqrt(hers[k])
    }
  }

  # Compute Cochran's Q statistic for each stratifcation variable
  cochran <- vector("list", length(strata$strat_details))

  for (k in 1:length(strata$strat_details)) {
    idx <- which(grepl(paste0(strata$strat_details[[k]]$type, "_", strata$strat_details[[k]]$var_index, "_"), colnames(multi)))
    BETA <- do.call(cbind, lapply(ss_list[idx], function(x) x$BETA))
    SE <- do.call(cbind, lapply(ss_list[idx], function(x) x$SE))
    rownames(BETA) <- rownames(SE) <- ss_list[[1]]$Predictor

    # Compute Cochran's Q per SNP and test significance
    W        <- 1 / SE^2                                    # inverse-variance weights
    beta_bar <- rowSums(W * BETA) / rowSums(W)              # weighted mean effect per SNP
    Q        <- rowSums(W * (BETA - beta_bar)^2)            # Cochran's Q
    df       <- length(idx) - 1

    # Q ~ chi-square(df) under homogeneity ----------------
    P_het <- pchisq(Q, df = df, lower.tail = FALSE)
    I2    <- pmax(0, (Q - df) / Q) * 100

    # Return dataframe
    het <- data.frame("snp" = ss_list[[1]]$Predictor, "beta_bar" = beta_bar, "Q" = Q, "I2" = I2, "P_het" = P_het)
    rownames(het) <- NULL

    cochran[[k]] <- het
  }
  
  # Compute liability scale heritabilities + SE
  prevs <- colMeans(multi_matched_raw > 0, na.rm = TRUE)
  t <- qnorm(1 - prevs)
  z <- dnorm(t)

  hers_liab <- hers * (prevs * (1 - prevs)) / z^2
  hers_liab_se <- hers_se * (prevs * (1 - prevs)) / z^2
  hers_all <- data.frame("h2_obs" = hers, "h2_obs_SE" = hers_se, "h2_liab" = hers_liab, "h2_liab_SE" = hers_liab_se)
  rownames(hers_all) <- colnames(multi)
  hers_all[rownames(hers_all) %in% paste0("continuous_", 1:100), c("h2_liab", "h2_liab_SE")] <- NA

  # Adjust cohers dataframe
  co_hers <- as.data.frame(co_hers)
  colnames(co_hers) = c("Trait1", "Trait2", "Coheritability", "SE")

  # Write output files with row/column names
  for (k in 1:length(strata$strat_details)) {
    write.table(cochran[[k]], paste0(outfile, "_", paste0(strata$strat_details[[k]]$type, "_", strata$strat_details[[k]]$var_index), ".cochran"),
              quote = FALSE, row.names = FALSE, col.names = TRUE)
  }
  write.table(co_hers, paste0(outfile, ".cohers"),
              quote = FALSE, row.names = FALSE, col.names = TRUE)
  write.table(hers_all, paste0(outfile, ".hers"),
              quote = FALSE, row.names = TRUE, col.names = TRUE)
  write.table(gencov, paste0(outfile, ".gencov"),
              quote = FALSE, row.names = TRUE, col.names = TRUE)
  write.table(gencor, paste0(outfile, ".gencor"),
              quote = FALSE, row.names = TRUE, col.names = TRUE)

  # Return results with metadata
  result <- list(
    gencov = gencov,
    gencor = gencor,
    jack_ests = jack_ests,
    jack = jack,
    hers = hers,
    cochran = cochran,
    var_names = colnames(multi),
    strat_details = strata$strat_details
  )

  return(result)
}