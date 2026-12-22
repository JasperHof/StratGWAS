# SPARROW: region- and gene-based (co-)heritability analysis of rare variants

Estimates the heritability explained by genes / regions (per variant
category) and tests it using a saddlepoint approximation. Phenotypes are
matched to the genotypes by IID, covariates are regressed out of the
phenotypes here (and out of the genotypes inside the C++ code), and all
bookkeeping that used to be manual (cov_df, binary_raw, the logistic
null model) is done automatically.

## Usage

``` r
sparrow(
  filename,
  pheno,
  out_file,
  covariates = NULL,
  annotation = NULL,
  annot_names = NULL,
  genes = NULL,
  alpha = c(-1, -0.5, 0),
  loco_prs = NULL,
  kvik_summaries = NULL,
  binary = FALSE,
  coher = FALSE,
  h2_without_prs = TRUE,
  chunk_size = 256,
  max_gene_snps = 512,
  min_gene_snps = 2,
  acatv_mac = 10,
  collapse_mac = 5,
  min_category_mac = 5,
  spa = TRUE,
  chr = NULL,
  gene_flank = 0,
  flank_maf = 0.01,
  refine_p = 0.05,
  coher_bin_screen = 0.01,
  conditional = FALSE,
  burden_groups = NULL,
  variant_scores = NULL,
  score_transform = c("cubic:0.5", "cubic:0.7", "cubic:0.9", "beta:5", "beta:20"),
  score_floor = 0.001,
  score_targets = c("groups", "all"),
  group_vc = NULL,
  n_threads = 0,
  batch_size = 64
)
```

## Arguments

- filename:

  PLINK prefix (.bed/.bim/.fam) holding rare variants and common SNPs.

- pheno:

  Data frame or file: FID, IID, then one column per phenotype.

- out_file:

  Output prefix. Writes \<out_file\>.genes (with `genes`), or
  \<out_file\> (chunks of `chunk_size` SNPs, without `genes`).

- covariates:

  Optional data frame or file: FID, IID, then numeric covariates (an
  intercept is added automatically; do not include one).

- annotation:

  Optional 0/1 matrix or file (with header), one column per variant
  category (e.g. rare / common) and one row per .bim variant. A file may
  start with a column of variant IDs, which is matched to the .bim. NULL
  = one category with all variants.

- annot_names:

  Category names (default: column names of `annotation`).

- genes:

  Optional data frame or file: gene, chr, start, end (extra columns
  ignored). Must be on the same genome build as the .bim.

- alpha:

  Heritability models tested; alpha1 is used for the estimates.

- loco_prs:

  Optional LDAK-KVIK Step 1 `.loco.prs` files: one per phenotype
  (character vector), or a matrix with one row per phenotype and one
  column per source. Quantitative traits only: with `binary = TRUE`
  (univariate) it is ignored with a warning. The Step 1 scores are
  in-sample predictions; for binary traits they are not valid case
  probabilities (they nearly separate cases from controls), so the
  binary null model uses the covariates only.

- kvik_summaries:

  Optional LDAK-KVIK Step 2 `.summaries` files, one per phenotype.

- binary:

  TRUE if the phenotypes are 0/1 (1/2 coding is converted).

- coher:

  TRUE to estimate co-heritability for all pairs of phenotypes.

- h2_without_prs:

  With `loco_prs`: estimate h2 from y (TRUE) and use y - LOCO only for
  p-values. Recommended; see the supplement.

- chunk_size:

  Without `genes`: the genome is tested in chunks of this many SNPs.

- max_gene_snps, min_gene_snps:

  Genes are split into blocks of at most `max_gene_snps` variants; genes
  with fewer than `min_gene_snps` are skipped.

- acatv_mac:

  Variants with MAC below this are collapsed into a burden in ACAT-V.

- collapse_mac:

  Variance-component test: variants with MAC \<= collapse_mac are summed
  into one pseudo-variant per category of each gene (as SAIGE-GENE+). 0
  = off (default). ACAT-V still uses all variants individually.

- spa:

  Compute saddlepoint p-values (FALSE = estimates only, much faster).

- chr:

  Optional single chromosome to analyse.

- gene_flank:

  Genes only: variants within this many bp of each gene (all variants in
  the genotype file, whatever their annotation) enter the model as a
  background variance component – estimated, not tested. Absorbs signal
  of nearby common variants that rare variants of the gene tag through
  LD. 0 = no flanks (default).

- flank_maf:

  Only flanking variants with MAF \>= flank_maf are used (default 0.01).

- refine_p:

  Tests with p below this are recomputed with the refined (slower) null
  – co-heritability: REML-GLS for blocks with \> 512 columns, and for
  binary traits case probabilities refitted on the background genetic
  score; univariate binary traits with `conditional = TRUE`: the same
  refit. 1 = always (slowest). Independently of refine_p,
  co-heritability tests are always computed conditional on the LEAD
  background variants (MAF \>= 1%, marginal p \< 1e-4, at most 10 per
  trait; from the other categories of the gene and the flank) when there
  are any.

- coher_bin_screen:

  Binary x binary co-heritability only: the exact Bernoulli saddlepoint
  (slow) is computed only for tests whose Gaussian approximation of the
  same statistic gives p below this (default 0.01; 2x stricter on the
  light side of a skewed null, where the Gaussian p is conservative; env
  SPARROW_COHER_BIN_LIGHT); the other tests report the Gaussian p
  (spa_used = 10). Tests whose random trait has a lead background
  variant are never screened (they are always refitted). The Gaussian
  approximation is accurate in the bulk but anti-conservative in the
  tails at low prevalence. 0 = exact for every test.

- conditional:

  Univariate only (SPARROW-cond): compute every test conditional on the
  lead background variants (as above) when there are any. Quantitative
  traits: the lead variants are projected out of genotypes and phenotype
  and all components re-estimated; binary traits: the null case
  probabilities are refitted on the lead variants and the background
  score. Tests rare-variant signal beyond the nearby strong common
  associations; best combined with `gene_flank` and without
  `kvik_summaries` (ACAT-V is not conditional).

- burden_groups:

  Optional named list of extra burden tests on groups of categories,
  e.g.
  `list(deleterious = c("pLoF", "damaging_missense", "spliceai2_gt040"))`.
  Each group (at least two category names from `annot_names`) gets
  burden tests (one per alpha, with the alpha-model variant weights)
  over the union of its variants; the p-value (ACAT over alphas) is
  reported as its own row (category = group name) and enters the
  gene-level ACAT like a category. Every category also has its own
  burden test per alpha, which is part of its omnibus p-value. Genes
  split into blocks (`max_gene_snps`) also get gene-wide burdens per
  category and group over all blocks: rows with `block = 0`, included in
  the gene-level ACAT. Burden tests are univariate and marginal: not
  used with `coher = TRUE` or `conditional = TRUE`. NULL = no groups
  (default).

- variant_scores:

  Optional per-variant scores (e.g. SpliceAI DS_MAX, AlphaMissense,
  CADD): a data frame or a file with a header, variant IDs (as in the
  .bim) in the first column and one numeric column per score (NA = no
  score). Each score and each transform in `score_transform` gives a
  WEIGHTED model: the heritability model of variant j becomes
  2f(1-f)^(1+alpha) w_j, with w_j = score_floor + (1 - score_floor)
  g(s_j) and g the transformed score in 0, 1. Variance-component and
  burden tests are run under every weighted model and alpha and enter
  the omnibus p-value next to the unweighted tests (which are always
  kept); estimates (vg, h2) stay unweighted. Variants without a score
  get the median weight of the scored variants of their category; a
  category whose variants all have the same weight is not re-tested.
  Univariate analyses only (ignored with coher = TRUE).

- score_transform:

  Transforms g of each score (scores are often very skewed): "rank"
  (percentile rank over the scored variants: robust, gentle contrast),
  "log" (log(1 + 99 z) / log(100) of the min-max scaled score z:
  concave, lifts small scores), "sqrt" (sqrt(z)), "linear" (z), "square"
  (z^2: emphasises the top) and "step:" (1 if score \>= t, else 0, e.g.
  "step:0.2" for SpliceAI). Each transform adds one weighted model per
  score (and per alpha), so keep the number small. FlexRV-type
  transforms (Schwartzentruber et al. 2025) for scores on 0, 1 such as
  within-gene percentiles: "cubic:" (cubic-root step at transition t:
  (sign(s-t)\|s-t\|^(1/3) + t^(1/3)) / ((1-t)^(1/3) + t^(1/3))) and
  "beta:**" (dbeta(1-s, 1, b) / dbeta(0, 1, b) = s^(b-1)); these use the
  score as given (not min-max scaled) and act as soft masks at high
  scores. Default: the five FlexRV-type transforms used in the paper
  (cubic 0.5 / 0.7 / 0.9, beta 5 / 20), meant for a combined score on 0,
  1 (pLoF = 1, missense = within-gene percentile of a pathogenicity
  predictor, splice = SpliceAI). For other score scales, set the
  transforms explicitly.**

- score_floor:

  Weight of the lowest-scoring variants (0 \< score_floor \<= 1):
  variants are down-weighted, never removed. Default 0.001 (for the
  FlexRV-type transforms); use e.g. 0.1 with "rank" / "log".

- score_targets:

  "groups" (default): the weighted models are applied to the burden
  groups only (e.g. a pooled LoF + missense group with a combined
  score), so the category tests are unchanged and the weighting adds one
  row per group; "all": also to every category (variance component and
  burden). A pooled group of all coding categories (e.g. coding = pLoF +
  damaging missense + splice + other missense) only helps when it is
  weighted: without `variant_scores` it mostly dilutes the gene-level
  p-value, so leave it out of `burden_groups` in unweighted runs.

- group_vc:

  Names of the `burden_groups` that also get a variance-component test
  (or TRUE for all groups; NULL = none, the default). The group's
  categories are merged into one component and tested jointly with the
  unit's other categories, like a single category, at every alpha
  (unweighted); the group p-value is then the ACAT of its burden and
  variance-component p-values, and the VC p-values appear in the
  p_alpha\_ columns of the group rows. A pooled variance component adds
  up evidence spread over the group's categories. Each group adds one
  joint fit per alpha (about 1.3x runtime for one group); the paper uses
  `group_vc = "coding"`, with coding = pLoF + damaging missense +
  splice + other missense. Univariate analyses only.

- n_threads:

  Number of threads (0 = RcppParallel default).

- batch_size:

  Units per parallel batch (affects progress reporting only).

## Value

Invisibly, a list with the output file names, the analysed traits and
number of individuals, and the summary returned by the C++ code.

## Examples

``` r
# \donttest{
# example data shipped with the package
dir <- system.file("extdata", package = "StratGWAS")

res <- sparrow(filename       = file.path(dir, "data"),
               pheno          = file.path(dir, "pheno_quant"),
               out_file       = file.path(tempdir(), "sparrow_example"),
               annotation     = file.path(dir, "annot"),
               genes          = file.path(dir, "genes"),
               loco_prs       = file.path(dir, "kvik.step1.loco.prs"),
               kvik_summaries = file.path(dir, "kvik.step2.summaries"),
               n_threads      = 2)
#> 5000 of 5000 individuals in `pheno` are in the .fam file
#> Dropping 0 individuals with missing phenotypes
#> SPARROW: 5000 individuals, 1 phenotype(s), 1 covariate df, alpha = -1, -0.5, 0
#> StratGWAS C++ build: Dec 22 2026 07:09:29   (p-values: one-sided VC / two-sided coher [conditional REML-GLS test; binary exact+lattice, exact Bernoulli rest, mode-centred lattice, RANDOM-EFFECTS null (trait-2 heritability in the tested component, s averaged over 8 t_{m-1} quantiles for p < refine_p); quantitative: joint nuisance covariates + delta method for trait-1 components], gene_flank (MAF-filtered flank component; two-stage: REML-GLS / background refit for p < refine_p; conditional on lead variants (p<1e-4) whenever present [quant: projected + re-estimated, spa_used 8; binary refit on top-10 background variants, no threshold]; univariate conditional=TRUE (spa_used 8/9); capped cross-covariances, fewer NA), binary LOCO: null P(case) refitted on the LOCO PRS, scores from delta (b - pi_LOCO) (not y - PRS), exact binary SPA + lattice, binary_pi, ACAT-V via KVIK, h2 without PRS, collapse_mac, lead r2 < 0.99, no cumulant fallback (binary: NA if exact fails), coher vg_t1/vg_t2 in .genes; no window pass)
#> Genotype file: 5000 individuals, 9071 SNPs
#> Fast .bed reader calibrated for genotype (codes 0/1/2/3 -> 2/-1/1/0; verified on 3 extra blocks)
#> Categories: pLoF=3098 missense=2935 synonymous=3038
#> Individuals with complete data: 5000
#> Collapsing: per tested unit and category, variants with MAC <= 5 are summed into one pseudo-marker (ACAT-V still uses them individually).
#> Multi-alpha: association p-values are the ACAT combination over alpha = {-1, -0.5, 0}; vg / se / h2 use alpha = -1.
#> Gene definitions: 114 read. NOTE: these coordinates must be on the same genome build as the .bim.
#> Variance-component p-values: one-sided (upper tail).
#> Environment moment: T(env,env) = n - 1
#> Burden test: per category and alpha (the VC test's columns and alpha weights), included in the omnibus p-value (p_burden, p_burden_<alpha>); genes split into blocks also get gene-wide burdens per category and group (rows with block = 0).
#> LOCO PRS /home/runner/work/_temp/Library/StratGWAS/extdata/kvik.step1.loco.prs: 10 chromosome columns, 5000 rows matched, 10 columns map onto the .bim chromosomes.
#>   full PRS = sum(LOCO)/9;  sd(full) per column: 0.582672
#> LOCO PRS used for p-values only: vg / se_vg / h2 are estimated on y itself
#>   (an in-sample PRS shrinks heritability estimates).
#> KVIK summaries /home/runner/work/_temp/Library/StratGWAS/extdata/kvik.step2.summaries: 9070 variants, 9070 matched to the .bim
#> ACAT-V: KVIK single-variant tests, weights [2f(1-f)]^(1+alpha) for each alpha, variants with MAC < 10 collapsed into a burden.
#>   p_spa per category = ACAT over the variance-component, ACAT-V and burden p-values (equal weights).
#> Genes: 113 with >= 2 SNPs -> 113 blocks (split at 512 SNPs), no flanks, phenotype = y - LOCO PRS.
#>   1 genes skipped: fewer than 2 SNPs in the genotype file.
#> 
[genes] 11/113  9%  elapsed 0s  eta 0s     
[genes] 24/113  21%  elapsed 0s  eta 0s     
[genes] 35/113  30%  elapsed 0s  eta 0s     
[genes] 46/113  40%  elapsed 0s  eta 0s     
[genes] 57/113  50%  elapsed 0s  eta 0s     
[genes] 68/113  60%  elapsed 0s  eta 0s     
[genes] 81/113  71%  elapsed 0s  eta 0s     
[genes] 91/113  80%  elapsed 0s  eta 0s     
[genes] 102/113  90%  elapsed 0s  eta 0s     
[genes] 113/113  100%  elapsed 0s  eta 0s     
#> Genes tested: 113 of 113
#> Gene-wide burdens (block 0 rows) for 0 genes split into blocks.

genes <- read.table(res$files["genes"], header = TRUE)
head(genes[genes$category == "ACAT", ])          # one p-value per gene
#>     gene chr start end block n_blocks category m_cat phenotype vg se_vg h2
#> 4  GENE1   1    25 111    NA        1     ACAT    87     Phen1 NA    NA NA
#> 8  GENE2   1   128 147    NA        1     ACAT    20     Phen1 NA    NA NA
#> 12 GENE3   1   159 220    NA        1     ACAT    62     Phen1 NA    NA NA
#> 16 GENE4   1   244 321    NA        1     ACAT    78     Phen1 NA    NA NA
#> 20 GENE5   1   350 389    NA        1     ACAT    40     Phen1 NA    NA NA
#> 24 GENE6   1   409 481    NA        1     ACAT    73     Phen1 NA    NA NA
#>    vg_env       p_spa spa_used p_alpha_.1 p_alpha_.0.5 p_alpha_0 p_vc p_acatv
#> 4      NA 5.60887e-06       NA         NA           NA        NA   NA      NA
#> 8      NA 2.62089e-05       NA         NA           NA        NA   NA      NA
#> 12     NA 2.73528e-04       NA         NA           NA        NA   NA      NA
#> 16     NA 1.78028e-02       NA         NA           NA        NA   NA      NA
#> 20     NA 7.16135e-01       NA         NA           NA        NA   NA      NA
#> 24     NA 7.03435e-01       NA         NA           NA        NA   NA      NA
#>    p_acatv_.1 p_acatv_.0.5 p_acatv_0 p_burden p_burden_.1 p_burden_.0.5
#> 4          NA           NA        NA       NA          NA            NA
#> 8          NA           NA        NA       NA          NA            NA
#> 12         NA           NA        NA       NA          NA            NA
#> 16         NA           NA        NA       NA          NA            NA
#> 20         NA           NA        NA       NA          NA            NA
#> 24         NA           NA        NA       NA          NA            NA
#>    p_burden_0 se_fixed se_model
#> 4          NA       NA       NA
#> 8          NA       NA       NA
#> 12         NA       NA       NA
#> 16         NA       NA       NA
#> 20         NA       NA       NA
#> 24         NA       NA       NA
# }
```
