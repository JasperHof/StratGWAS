#' SPARROW: region- and gene-based (co-)heritability analysis of rare variants
#'
#' Estimates the heritability explained by genes / regions (per variant category)
#' and tests it using a saddlepoint approximation. Phenotypes are matched to the
#' genotypes by IID, covariates are regressed out of the phenotypes here (and out
#' of the genotypes inside the C++ code), and all bookkeeping that used to be
#' manual (cov_df, binary_raw, the logistic null model) is done automatically.
#'
#' @param filename PLINK prefix (.bed/.bim/.fam) holding rare variants and common SNPs.
#' @param pheno Data frame or file: FID, IID, then one column per phenotype.
#' @param out_file Output prefix. Writes <out_file>.genes (with `genes`), or <out_file>
#'   (chunks of `chunk_size` SNPs, without `genes`).
#' @param covariates Optional data frame or file: FID, IID, then numeric covariates
#'   (an intercept is added automatically; do not include one).
#' @param annotation Optional 0/1 matrix or file (with header), one column per variant
#'   category (e.g. rare / common) and one row per .bim variant. A file may start with a
#'   column of variant IDs, which is matched to the .bim. NULL = one category with all variants.
#' @param annot_names Category names (default: column names of `annotation`).
#' @param genes Optional data frame or file: gene, chr, start, end (extra columns ignored).
#'   Must be on the same genome build as the .bim.
#' @param alpha Heritability models tested; alpha[1] is used for the estimates.
#' @param loco_prs Optional LDAK-KVIK Step 1 `.loco.prs` files: one per phenotype
#'   (character vector), or a matrix with one row per phenotype and one column per source.
#'   Quantitative traits only: with `binary = TRUE` (univariate) it is ignored with a warning.
#'   The Step 1 scores are in-sample predictions; for binary traits they are not valid case
#'   probabilities (they nearly separate cases from controls), so the binary null model uses
#'   the covariates only.
#' @param kvik_summaries Optional LDAK-KVIK Step 2 `.summaries` files, one per phenotype.
#' @param binary TRUE if the phenotypes are 0/1 (1/2 coding is converted).
#' @param coher TRUE to estimate co-heritability for all pairs of phenotypes.
#' @param h2_without_prs With `loco_prs`: estimate h2 from y (TRUE) and use y - LOCO
#'   only for p-values. Recommended; see the supplement.
#' @param chunk_size Without `genes`: the genome is tested in chunks of this many SNPs.
#' @param max_gene_snps,min_gene_snps Genes are split into blocks of at most
#'   `max_gene_snps` variants; genes with fewer than `min_gene_snps` are skipped.
#' @param acatv_mac Variants with MAC below this are collapsed into a burden in ACAT-V.
#' @param collapse_mac Variance-component test: variants with MAC <= collapse_mac are summed
#'   into one pseudo-variant per category of each gene (as SAIGE-GENE+). 0 = off (default).
#'   ACAT-V still uses all variants individually.
#' @param gene_flank Genes only: variants within this many bp of each gene (all variants in
#'   the genotype file, whatever their annotation) enter the model as a background variance
#'   component -- estimated, not tested. Absorbs signal of nearby common variants that rare
#'   variants of the gene tag through LD. 0 = no flanks (default).
#' @param flank_maf Only flanking variants with MAF >= flank_maf are used (default 0.01).
#' @param refine_p Tests with p below this are recomputed with the refined (slower) null --
#'   co-heritability: REML-GLS for blocks with > 512 columns, and for binary traits case
#'   probabilities refitted on the background genetic score; univariate binary traits with
#'   `conditional = TRUE`: the same refit. 1 = always (slowest).
#'   Independently of refine_p, co-heritability tests are always computed conditional on the
#'   LEAD background variants (MAF >= 1%, marginal p < 1e-4, at most 10 per trait; from the
#'   other categories of the gene and the flank) when there are any.
#' @param coher_bin_screen Binary x binary co-heritability only: the exact Bernoulli saddlepoint (slow) is
#'   computed only for tests whose Gaussian approximation of the same statistic gives p below this
#'   (default 0.01; 2x stricter on the light side of a skewed null, where the Gaussian p is conservative; env SPARROW_COHER_BIN_LIGHT);
#'   the other tests report the Gaussian p (spa_used = 10). Tests whose random trait has a lead background
#'   variant are never screened (they are always refitted). The Gaussian approximation is accurate in the
#'   bulk but anti-conservative in the tails at low prevalence. 0 = exact for every test.
#' @param conditional Univariate only (SPARROW-cond): compute every test conditional on the
#'   lead background variants (as above) when there are any. Quantitative traits: the lead
#'   variants are projected out of genotypes and phenotype and all components re-estimated;
#'   binary traits: the null case probabilities are refitted on the lead variants and the
#'   background score. Tests rare-variant signal beyond the nearby strong common associations;
#'   best combined with `gene_flank` and without `kvik_summaries` (ACAT-V is not conditional).
#' @param burden_groups Optional named list of extra burden tests on groups of categories, e.g.
#'   `list(deleterious = c("pLoF", "damaging_missense", "spliceai2_gt040"))`. Each group (at least
#'   two category names from `annot_names`) gets burden tests (one per alpha, with the alpha-model
#'   variant weights) over the union of its variants; the p-value (ACAT over alphas) is reported as
#'   its own row (category = group name) and enters the gene-level ACAT like a category. Every
#'   category also has its own burden test per alpha, which is part of its omnibus p-value. Genes
#'   split into blocks (`max_gene_snps`) also get gene-wide burdens per category and group over all
#'   blocks: rows with `block = 0`, included in the gene-level ACAT. Burden tests are univariate and
#'   marginal: not used with `coher = TRUE` or `conditional = TRUE`. NULL = no groups (default).
#' @param group_vc Names of the `burden_groups` that also get a variance-component test (or TRUE for
#'   all groups; NULL = none, the default). The group's categories are merged into one component and
#'   tested jointly with the unit's other categories, like a single category, at every alpha
#'   (unweighted); the group p-value is then the ACAT of its burden and variance-component p-values,
#'   and the VC p-values appear in the p_alpha_<alpha> columns of the group rows. A pooled variance
#'   component adds up evidence spread over the group's categories. Each group adds one joint fit per
#'   alpha (about 1.3x runtime for one group); the paper uses `group_vc = "coding"`, with
#'   coding = pLoF + damaging missense + splice + other missense. Univariate analyses only.
#' @param variant_scores Optional per-variant scores (e.g. SpliceAI DS_MAX, AlphaMissense, CADD):
#'   a data frame or a file with a header, variant IDs (as in the .bim) in the first column and
#'   one numeric column per score (NA = no score). Each score and each transform in
#'   `score_transform` gives a WEIGHTED model: the heritability model of variant j becomes
#'   [2f(1-f)]^(1+alpha) w_j, with w_j = score_floor + (1 - score_floor) g(s_j) and g the transformed
#'   score in [0, 1]. Variance-component and burden tests are run under every weighted model and
#'   alpha and enter the omnibus p-value next to the unweighted tests (which are always kept);
#'   estimates (vg, h2) stay unweighted. Variants without a score get the median weight of the
#'   scored variants of their category; a category whose variants all have the same weight is not
#'   re-tested. Univariate analyses only (ignored with coher = TRUE).
#' @param score_transform Transforms g of each score (scores are often very skewed):
#'   "rank" (percentile rank over the scored variants: robust, gentle contrast), "log"
#'   (log(1 + 99 z) / log(100) of the min-max scaled score z: concave, lifts small scores),
#'   "sqrt" (sqrt(z)), "linear" (z), "square" (z^2: emphasises the top) and "step:<t>"
#'   (1 if score >= t, else 0, e.g. "step:0.2" for SpliceAI). Each transform adds one weighted
#'   model per score (and per alpha), so keep the number small.
#'   FlexRV-type transforms (Schwartzentruber et al. 2025) for scores on [0, 1] such as within-gene
#'   percentiles: "cubic:<t>" (cubic-root step at transition t: (sign(s-t)|s-t|^(1/3) + t^(1/3)) /
#'   ((1-t)^(1/3) + t^(1/3))) and "beta:<b>" (dbeta(1-s, 1, b) / dbeta(0, 1, b) = s^(b-1)); these
#'   use the score as given (not min-max scaled) and act as soft masks at high scores.
#'   Default: the five FlexRV-type transforms used in the paper (cubic 0.5 / 0.7 / 0.9, beta 5 / 20),
#'   meant for a combined score on [0, 1] (pLoF = 1, missense = within-gene percentile of a
#'   pathogenicity predictor, splice = SpliceAI). For other score scales, set the transforms explicitly.
#' @param score_floor Weight of the lowest-scoring variants (0 < score_floor <= 1): variants are
#'   down-weighted, never removed. Default 0.001 (for the FlexRV-type transforms); use e.g. 0.1 with
#'   "rank" / "log".
#' @param score_targets "groups" (default): the weighted models are applied to the burden groups
#'   only (e.g. a pooled LoF + missense group with a combined score), so the category tests are
#'   unchanged and the weighting adds one row per group; "all": also to every category (variance
#'   component and burden). A pooled group of all coding categories (e.g. coding = pLoF + damaging
#'   missense + splice + other missense) only helps when it is weighted: without `variant_scores`
#'   it mostly dilutes the gene-level p-value, so leave it out of `burden_groups` in unweighted runs.
#' @param spa Compute saddlepoint p-values (FALSE = estimates only, much faster).
#' @param chr Optional single chromosome to analyse.
#' @param n_threads Number of threads (0 = RcppParallel default).
#' @param batch_size Units per parallel batch (affects progress reporting only).
#'
#' @return Invisibly, a list with the output file names, the analysed traits and
#'   number of individuals, and the summary returned by the C++ code.
#'
#' @examples
#' \donttest{
#' # example data shipped with the package
#' dir <- system.file("extdata", package = "StratGWAS")
#'
#' res <- sparrow(filename       = file.path(dir, "data"),
#'                pheno          = file.path(dir, "pheno_quant"),
#'                out_file       = file.path(tempdir(), "sparrow_example"),
#'                annotation     = file.path(dir, "annot"),
#'                genes          = file.path(dir, "genes"),
#'                loco_prs       = file.path(dir, "kvik.step1.loco.prs"),
#'                kvik_summaries = file.path(dir, "kvik.step2.summaries"),
#'                n_threads      = 2)
#'
#' genes <- read.table(res$files["genes"], header = TRUE)
#' head(genes[genes$category == "ACAT", ])          # one p-value per gene
#' }
#' @export
sparrow <- function(filename, pheno, out_file,
                    covariates = NULL,
                    annotation = NULL, annot_names = NULL,
                    genes = NULL,
                    alpha = c(-1, -0.5, 0),
                    loco_prs = NULL, kvik_summaries = NULL,
                    binary = FALSE, coher = FALSE,
                    h2_without_prs = TRUE, chunk_size = 256,
                    max_gene_snps = 512, min_gene_snps = 2,
                    acatv_mac = 10, collapse_mac = 5, min_category_mac = 5,
                    spa = TRUE, chr = NULL,
                    gene_flank = 0, flank_maf = 0.01, refine_p = 0.05, coher_bin_screen = 0.01, conditional = FALSE,
                    burden_groups = NULL,
                    variant_scores = NULL,
                    score_transform = c("cubic:0.5", "cubic:0.7", "cubic:0.9", "beta:5", "beta:20"),
                    score_floor = 0.001,
                    score_targets = c("groups", "all"),
                    group_vc = NULL,
                    n_threads = 0, batch_size = 64) {

  # ---- basic checks -----------------------------------------------------------
  for (ext in c(".bed", ".bim", ".fam"))
    if (!file.exists(paste0(filename, ext))) stop("File not found: ", filename, ext)
  if (!dir.exists(dirname(out_file))) stop("Output directory does not exist: ", dirname(out_file))
  alpha <- unique(as.numeric(alpha))
  if (length(alpha) == 0 || any(!is.finite(alpha))) stop("alpha must contain finite values")

  # ---- phenotypes, matched to the .fam by IID ---------------------------------
  fam <- read.table(paste0(filename, ".fam"), colClasses = "character")
  ph <- .sparrow_read_ids(pheno, "pheno")
  traits <- names(ph)[-(1:2)]
  P <- length(traits)
  if (coher && P < 2) stop("coher = TRUE needs at least two phenotypes")

  keep <- ph$IID %in% fam[[2]]
  message(sum(keep), " of ", nrow(ph), " individuals in `pheno` are in the .fam file")

  # ---- covariates ----------------------------------------------------------------
  C <- NULL
  if (!is.null(covariates)) {
    cv <- .sparrow_read_ids(covariates, "covariates")
    idx <- match(ph$IID, cv$IID)
    C <- as.matrix(cv[idx, -(1:2), drop = FALSE])
    ok <- !is.na(idx) & stats::complete.cases(C)
    message("Dropping ", sum(keep & !ok), " individuals with missing covariates")
    keep <- keep & ok
  }

  Y <- as.matrix(ph[, traits, drop = FALSE])
  # individuals without any phenotype are of no use; with a single phenotype, or
  # with co-heritability, require complete phenotypes (padding biases covariances)
  if (P == 1 || coher) ok <- stats::complete.cases(Y) else ok <- rowSums(!is.na(Y)) > 0
  message("Dropping ", sum(keep & !ok), " individuals with missing phenotypes")
  keep <- keep & ok

  Y <- Y[keep, , drop = FALSE]
  ids <- ph$IID[keep]
  if (!is.null(C)) C <- C[keep, , drop = FALSE]
  n <- nrow(Y)
  if (n < 100) stop("Only ", n, " individuals left after matching -- check the IDs")

  # raw values for quantitative co-heritability runs with 0/1 columns (mixed pairs, patch23)
  Yraw <- if (coher && !binary) Y else NULL

  # ---- binary phenotypes: 0/1 coding, keep the raw values -----------------------
  B <- NULL
  if (binary) {
    vals <- unique(as.vector(Y[!is.na(Y)]))
    if (all(vals %in% c(1, 2))) {
      message("Binary phenotypes coded 1/2: converting to 0/1 (2 = case)")
      Y <- Y - 1
    } else if (!all(vals %in% c(0, 1))) stop("binary = TRUE but the phenotypes are not 0/1 (or 1/2)")
    for (t in seq_len(P)) {
      prev <- mean(Y[, t], na.rm = TRUE)
      message(sprintf("  %s: %d cases, prevalence %.4f", traits[t], sum(Y[, t] == 1, na.rm = TRUE), prev))
      if (prev == 0 || prev == 1) stop("Phenotype ", traits[t], " has no cases or no controls")
    }
    B <- Y
  }

  # ---- regress covariates (plus intercept) out of every phenotype ---------------
  Z <- if (is.null(C)) matrix(1, n, 1) else cbind(1, C)
  cov_df <- qr(Z)$rank                           # intercept + linearly independent covariates
  if (cov_df < ncol(Z)) message("Covariates are collinear: using ", cov_df, " degrees of freedom")
  n_pad <- 0
  for (t in seq_len(P)) {
    obs <- !is.na(Y[, t])
    r <- stats::lm.fit(Z[obs, , drop = FALSE], Y[obs, t])$residuals
    Y[, t] <- 0                                  # missing values -> residual mean (padding)
    Y[obs, t] <- r
    n_pad <- n_pad + sum(!obs)
  }
  if (n_pad > 0) message("Padded ", n_pad, " missing phenotype values with the mean (after covariate adjustment)")

  # The phenotypes are NOT standardised: vg is on the phenotype scale and h2 = vg / Var(y),
  # so LDAK-KVIK polygenic scores (on the phenotype scale) can be subtracted directly.
  # Exception: binary co-heritability assumes y = residual / sd (the C++ code recovers the
  # gap between cases and controls from that), so those phenotypes are scaled.
  if (binary && coher) Y <- scale(Y, center = FALSE, scale = apply(Y, 2, stats::sd))

  for (t in seq_len(P))
    if (!(stats::var(Y[, t]) > 0)) stop("Phenotype ", traits[t], " has no variance after covariate adjustment")
  rownames(Y) <- ids
  colnames(Y) <- traits

  # binary traits: the raw 0/1 values and the logistic null model P(case | covariates),
  # used by the exact saddlepoint (padded values: b = 0, P(case) = 0, i.e. no information)
  binary_raw <- binary_pi <- NULL
  if (binary) {
    binary_raw <- B; binary_raw[is.na(binary_raw)] <- 0
    binary_pi <- matrix(0, n, P)
    for (t in seq_len(P)) {
      obs <- !is.na(B[, t])
      fit <- suppressWarnings(stats::glm.fit(Z[obs, , drop = FALSE], B[obs, t], family = stats::binomial()))
      if (!fit$converged) warning("Logistic null model did not converge for ", traits[t])
      binary_pi[obs, t] <- fit$fitted.values
    }
    rownames(binary_raw) <- rownames(binary_pi) <- ids
  }
  # quantitative co-heritability: columns that are 0/1 (or 1/2) are passed raw; pairs of a 0/1 and a quantitative
  # trait then get the exact Bernoulli test in the direction with the 0/1 trait random (SPARROW_COHER_MIXED=0: off)
  if (coher && !binary && !identical(Sys.getenv("SPARROW_COHER_MIXED"), "0")) {
    isb <- apply(Yraw, 2, function(v) { u <- unique(v[!is.na(v)]); length(u) == 2 && (all(u %in% c(0, 1)) || all(u %in% c(1, 2))) })
    if (any(isb) && !all(isb)) {
      binary_raw <- matrix(-1, n, P)
      for (t in which(isb)) { v <- Yraw[, t]; if (all(v[!is.na(v)] %in% c(1, 2))) v <- v - 1; v[is.na(v)] <- 0; binary_raw[, t] <- v }
      rownames(binary_raw) <- ids
      message("Co-heritability: ", sum(isb), " of ", P, " traits are 0/1 (", paste(traits[isb], collapse = " "), "): exact Bernoulli test for their pairs with quantitative traits")
    }
  }

  # ---- variant categories -------------------------------------------------------
  # A file (or data frame) with a header and one 0/1 column per category. If the first
  # column holds variant IDs, rows are matched to the .bim; otherwise they must be in
  # .bim order.
  if (!is.null(annotation)) {
    if (is.character(annotation) && length(annotation) == 1) {
      if (!file.exists(annotation)) stop("annotation file not found: ", annotation)
      annotation <- read.table(annotation, header = TRUE, check.names = FALSE)
    }
    if (is.data.frame(annotation) && !is.numeric(annotation[[1]])) {
      bim_id <- read.table(paste0(filename, ".bim"), colClasses = "character")[[2]]
      idx <- match(bim_id, as.character(annotation[[1]]))
      if (anyNA(idx)) message(sum(is.na(idx)), " variants not in the annotation: assigned to no category")
      annotation <- as.matrix(annotation[idx, -1, drop = FALSE])
      annotation[is.na(annotation)] <- 0
    }
    annotation <- as.matrix(annotation)
    if (anyNA(annotation) || !all(annotation %in% c(0, 1))) stop("annotation must contain only 0 and 1")
    if (any(rowSums(annotation) > 1))
      message("Note: some variants are in several categories; each is assigned to the first")
    storage.mode(annotation) <- "integer"
    if (is.null(annot_names)) annot_names <- colnames(annotation)
    if (is.null(annot_names)) annot_names <- paste0("cat", seq_len(ncol(annotation)))
    if (length(annot_names) != ncol(annotation)) stop("annot_names must have one name per annotation column")
  }

  # ---- burden groups: category names -> 0-based annotation columns ---------------------
  bg <- NULL
  if (!is.null(burden_groups)) {
    if (!is.list(burden_groups) || is.null(names(burden_groups)) || any(names(burden_groups) == ""))
      stop("burden_groups must be a named list of category-name vectors")
    if (is.null(annotation)) stop("burden_groups needs an annotation")
    if (any(names(burden_groups) %in% c(annot_names, "ACAT")))
      stop("burden_groups names must differ from the category names and from 'ACAT'")
    bg <- lapply(names(burden_groups), function(g) {
      cats <- unique(as.character(burden_groups[[g]]))
      bad <- setdiff(cats, annot_names)
      if (length(bad)) stop("burden_groups '", g, "': unknown categories: ", paste(bad, collapse = ", "))
      if (length(cats) < 2) stop("burden_groups '", g, "' needs at least two categories")
      as.integer(match(cats, annot_names) - 1L)
    })
    names(bg) <- names(burden_groups)
    if (coher || conditional)
      message("burden_groups are not used with coher = TRUE or conditional = TRUE (burden tests are marginal)")
  }

  # ---- burden groups that also get a variance-component test --------------------------
  gvc <- NULL
  if (!is.null(group_vc) && !is.null(burden_groups) && !coher && !conditional) {
    gvc <- if (isTRUE(group_vc)) names(burden_groups) else as.character(group_vc)
    bad <- setdiff(gvc, names(burden_groups))
    if (length(bad)) stop("group_vc: not in burden_groups: ", paste(bad, collapse = ", "))
  }

  # ---- variant scores -> weights (one column per score x transform) ------------------
  vw <- NULL
  if (!is.null(variant_scores)) {
    if (coher) message("variant_scores are ignored with coher = TRUE")
    else {
      if (!(is.numeric(score_floor) && length(score_floor) == 1 && score_floor > 0 && score_floor <= 1))
        stop("score_floor must be a single number in (0, 1]")
      if (is.character(variant_scores) && length(variant_scores) == 1) {
        if (!file.exists(variant_scores)) stop("variant_scores file not found: ", variant_scores)
        variant_scores <- read.table(variant_scores, header = TRUE, check.names = FALSE,
                                     na.strings = c("NA", "", "."), stringsAsFactors = FALSE)
      }
      variant_scores <- as.data.frame(variant_scores, stringsAsFactors = FALSE)
      if (ncol(variant_scores) < 2) stop("variant_scores needs variant IDs and at least one score column")
      bim_id <- scan(paste0(filename, ".bim"), what = list(NULL, "", NULL, NULL, NULL, NULL), quiet = TRUE)[[2]]
      idx <- match(bim_id, as.character(variant_scores[[1]]))
      S <- sapply(variant_scores[idx, -1, drop = FALSE], function(x) suppressWarnings(as.numeric(x)))
      S <- matrix(S, nrow = length(bim_id), dimnames = list(NULL, names(variant_scores)[-1]))
      cat_of <- if (!is.null(annotation)) ifelse(rowSums(annotation) > 0, max.col(annotation, "first"), 0L) else rep(0L, length(bim_id))
      message("variant_scores: ", sum(!is.na(idx)), " of ", length(bim_id), " .bim variants matched; scored (non-missing): ",
              paste(colnames(S), colSums(is.finite(S)), sep = " = ", collapse = ", "))
      vw <- .sparrow_score_weights(S, cat_of, score_transform, score_floor)
      if (!is.null(vw) && ncol(vw) == 0) vw <- NULL
      score_targets <- match.arg(score_targets)
      if (!is.null(vw) && score_targets == "groups" && is.null(bg))
        stop("score_targets = \"groups\" needs burden_groups (e.g. a pooled group of pLoF and missense categories)")
    }
  }

  # ---- genes ------------------------------------------------------------------------
  if (!is.null(genes)) {
    if (is.character(genes) && length(genes) == 1) {
      if (!file.exists(genes)) stop("genes file not found: ", genes)
      genes <- read.table(genes, header = .sparrow_has_header(genes), colClasses = "character")
    }
    genes <- as.data.frame(genes)
    if (ncol(genes) < 4) stop("genes needs 4 columns: gene, chr, start, end")
    num <- function(x) format(as.numeric(as.character(x)), scientific = FALSE, trim = TRUE)
    genes <- cbind(trimws(as.character(genes[[1]])), trimws(as.character(genes[[2]])),
                   num(genes[[3]]), num(genes[[4]]))
  }

  # ---- LDAK-KVIK inputs -------------------------------------------------------------
  if (binary && !coher && !is.null(loco_prs)) {
    warning("loco_prs is ignored for binary traits: the LDAK-KVIK Step 1 scores are in-sample ",
            "predictions and not valid case probabilities; the null model uses the covariates only ",
            "(kvik_summaries are still used)")
    loco_prs <- NULL
  }
  if (!is.null(loco_prs)) {
    loco_prs <- as.matrix(loco_prs)
    if (ncol(loco_prs) == P && nrow(loco_prs) == 1 && P > 1) loco_prs <- t(loco_prs)   # vector given
    if (nrow(loco_prs) != P) stop("loco_prs needs one file per phenotype")
    miss <- loco_prs[!file.exists(loco_prs)]
    if (length(miss)) stop("loco_prs file(s) not found: ", paste(miss, collapse = ", "))
  }
  if (!is.null(kvik_summaries)) {
    kvik_summaries <- as.character(kvik_summaries)
    if (length(kvik_summaries) != P) stop("kvik_summaries needs one file per phenotype")
    miss <- kvik_summaries[!file.exists(kvik_summaries)]
    if (length(miss)) stop("kvik_summaries file(s) not found: ", paste(miss, collapse = ", "))
  }
  if (gene_flank > 0 && is.null(genes)) warning("gene_flank only applies to genes; no genes given")
  if (conditional && coher) message("conditional = TRUE is for univariate tests; co-heritability tests ",
                                    "are always conditional on lead variants when there are any")
  if (conditional && !coher && !is.null(kvik_summaries))
    warning("conditional = TRUE: the ACAT-V part (kvik_summaries) uses marginal single-variant ",
            "statistics and is NOT conditional; leave kvik_summaries out for SPARROW-cond")

  message(sprintf("SPARROW: %d individuals, %d phenotype(s), %d covariate df, alpha = %s",
                  n, P, cov_df, paste(alpha, collapse = ", ")))

  # ---- run ----------------------------------------------------------------------------
  res <- stratgwas_run(
    filename = filename, pheno_mat = Y,
    annotation = annotation, annot_names = annot_names,
    loco_prs = loco_prs,
    chunk_size = chunk_size,
    genes = genes, max_gene_snps = max_gene_snps, min_gene_snps = min_gene_snps,
    alpha = alpha, kvik_summaries = kvik_summaries, acatv_mac = acatv_mac,
    collapse_mac = as.integer(collapse_mac), min_category_mac = as.integer(min_category_mac),
    h2_without_prs = h2_without_prs,
    covariates = C, cov_df = cov_df,
    SPA = spa, binary = binary, binary_raw = binary_raw, binary_pi = binary_pi, coher = coher,
    gene_flank = gene_flank, flank_maf = flank_maf, refine_p = refine_p,
    conditional = conditional,
    chr = chr, out_file = out_file, batch_size = batch_size,
    n_threads = n_threads, burden_groups = bg, variant_weights = vw,
    weights_groups_only = !is.null(vw) && identical(match.arg(score_targets), "groups"),
    group_vc = gvc, coher_bin_screen = coher_bin_screen)

  files <- c(regions = if (is.null(genes)) out_file else NA,
             genes = if (!is.null(genes)) paste0(out_file, ".genes") else NA)
  invisible(list(files = files[!is.na(files)], traits = traits, n = n, info = res))
}


# ---- internal helpers -------------------------------------------------------------------

# Variant weights from scores: one column per score x transform, w = floor + (1 - floor) g(s),
# g in [0, 1]; missing scores get the median weight of the scored variants of their category
# (all scored variants if the category has none).
.sparrow_score_weights <- function(S, cat_of, transform, floor) {
  out <- list()
  for (j in seq_len(ncol(S))) {
    s <- S[, j]; ok <- is.finite(s)
    if (sum(ok) < 2 || length(unique(s[ok])) < 2) { warning("score '", colnames(S)[j], "' has fewer than two distinct values: skipped"); next }
    x <- s[ok]; z <- (x - min(x)) / (max(x) - min(x))
    for (tf in transform) {
      num <- function(p) { v <- suppressWarnings(as.numeric(sub(p, "", tf)))
        if (!is.finite(v)) stop("score_transform '", tf, "': give a number after the ':'"); v }
      if (grepl("^(cubic|beta):", tf) && (min(x) < 0 || max(x) > 1))
        stop("score_transform '", tf, "' needs scores on [0, 1] (e.g. within-gene percentiles)")
      g <- if (tf == "rank") (rank(x, ties.method = "average") - 0.5) / length(x)
           else if (grepl("^cubic:", tf)) { t <- num("^cubic:"); (sign(x - t) * abs(x - t)^(1/3) + t^(1/3)) / ((1 - t)^(1/3) + t^(1/3)) }
           else if (grepl("^beta:", tf)) x^(num("^beta:") - 1)
           else if (tf == "linear") z
           else if (tf == "sqrt") sqrt(z)
           else if (tf == "log") log1p(99 * z) / log(100)
           else if (tf == "square") z^2
           else if (grepl("^step:", tf)) {
             thr <- suppressWarnings(as.numeric(sub("^step:", "", tf)))
             if (!is.finite(thr)) stop("score_transform '", tf, "': give a number after 'step:'")
             as.numeric(x >= thr)
           } else stop("unknown score_transform '", tf, "' (rank, log, sqrt, linear, square, step:<t>, cubic:<t>, beta:<b>)")
      w <- rep(NA_real_, length(s)); w[ok] <- floor + (1 - floor) * g
      allmed <- stats::median(w[ok])
      for (c in unique(cat_of[!ok])) {
        m <- stats::median(w[ok & cat_of == c])
        w[!ok & cat_of == c] <- if (is.finite(m)) m else allmed
      }
      out[[paste0(colnames(S)[j], "_", gsub("[^A-Za-z0-9.]", "", tf))]] <- w
    }
  }
  if (!length(out)) return(NULL)
  do.call(cbind, out)
}

# Does a whitespace-delimited file have a header? (third field of line 1 not a number)
.sparrow_has_header <- function(path) {
  f <- strsplit(trimws(readLines(path, n = 1)), "[[:space:]]+")[[1]]
  length(f) >= 3 && f[3] != "NA" && is.na(suppressWarnings(as.numeric(f[3])))
}

# Read a FID / IID / values table (data frame or file) and check it.
.sparrow_read_ids <- function(x, what) {
  if (is.character(x) && length(x) == 1) {
    if (!file.exists(x)) stop(what, " file not found: ", x)
    hdr <- .sparrow_has_header(x)
    x <- read.table(x, header = hdr, colClasses = "character",
                    na.strings = c("NA", "-9", ""), check.names = FALSE)
    if (!hdr && ncol(x) >= 3)                    # no header: Pheno1, Pheno2, ... / Cov1, ...
      names(x)[-(1:2)] <- paste0(if (what == "pheno") "Pheno" else "Cov", seq_len(ncol(x) - 2))
  }
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (ncol(x) < 3) stop(what, " needs columns FID, IID and at least one value column")
  names(x)[1:2] <- c("FID", "IID")
  x$FID <- trimws(as.character(x$FID)); x$IID <- trimws(as.character(x$IID))
  if (anyDuplicated(x$IID)) stop(what, ": duplicated IIDs (", sum(duplicated(x$IID)), ")")
  for (j in 3:ncol(x)) {
    v <- suppressWarnings(as.numeric(as.character(x[[j]])))
    bad <- is.na(v) & !is.na(x[[j]]) & !(as.character(x[[j]]) %in% c("NA", "-9", ""))
    if (any(bad)) stop(what, " column '", names(x)[j], "' is not numeric",
                       if (what == "covariates") " (code categorical covariates as 0/1 dummies)" else "")
    x[[j]] <- v
  }
  x
}
