# StratGWAS

StratGWAS is an R package for constructing more powerful phenotypes for
genome-wide association studies (GWAS) by including heterogeneity of
measures of binary traits. StratGWAS can leverage secondary phenotypes
(e.g. age at diagnosis, comorbidities) as continuous and/or categorical
variables to stratify cases, estimate genetic covariance between strata,
and construct a transformed phenotype with increased power to detect
genetic associations.

The StratGWAS preprint is now on
[medRxiv](https://www.medrxiv.org/content/10.64898/2026.03.26.26349370v1.full-text).

Below is a brief description on how to run StratGWAS. For more details,
please visit the [Wiki](https://github.com/JasperHof/StratGWAS/wiki).

------------------------------------------------------------------------

## System Requirements

**Operating systems:** macOS, Linux and Windows. Tested locally on macOS
26.6.2, and using automated checks on the latest macOS, Windows and
Ubuntu versions provided by GitHub Actions.

**Software dependencies:**

| Software                  | Required         | Tested version |
|---------------------------|------------------|----------------|
| R                         | \>= 3.5          | 4.5.0          |
| Rcpp                      | any              | 1.1.1          |
| RcppEigen                 | any              | 0.3.4.0.2      |
| RcppParallel              | any              | 5.1.11.2       |
| C++ compiler and GNU make | see Installation |                |

The R packages are installed automatically when installing StratGWAS.

**Hardware:** no non-standard hardware is required. The example below
runs on a standard desktop computer. For large datasets, StratGWAS
requires approximately 6 GB of memory for 100,000 individuals and 20 GB
for 368,000 individuals.

------------------------------------------------------------------------

## Installation

StratGWAS can be installed from GitHub:

``` r

# install.packages("devtools")
devtools::install_github("JasperHof/StratGWAS")
```

Then load the package:

``` r

library(StratGWAS)
```

StratGWAS contains C++ code that is compiled during installation. This
requires a C++ compiler, which should be installed prior to installing
StratGWAS:

- **Windows:** [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
- **macOS:** Xcode Command Line Tools (run `xcode-select --install` in
  the terminal)
- **Linux:** a C++ compiler such as `g++`, and `make`

Installation takes approximately 35 seconds on a standard desktop
computer when the R package dependencies are already installed, and a
few minutes otherwise.

------------------------------------------------------------------------

## Input Data Format

All phenotype, covariate, and stratification variables must follow
**PLINK-style format**:

| Column | Description                                       |
|--------|---------------------------------------------------|
| 1      | Family ID (FID)                                   |
| 2      | Individual ID (IID)                               |
| 3+     | Phenotype / covariates / stratification variables |

Additional requirements:

- Binary phenotypes coded as `0 = control`, `1 = case`
- Missing values coded as `NA`
- Genotypes supplied in PLINK `.bed/.bim/.fam` format

------------------------------------------------------------------------

## Workflow Overview

StratGWAS consists of four main steps:

1.  **Stratification** (`stratify`) Divide cases into subgroups based on
    stratification variables.

2.  **Genetic Covariance Estimation** (`compute_gencov`) Estimate
    genetic covariances between strata using SumHer.

3.  **Phenotype Transformation** (`transform`) Create a transformed
    phenotype based on the covariance structure.

4.  **GWAS Analysis** (`linear`) Perform GWAS on the transformed
    phenotype.

------------------------------------------------------------------------

## Example Workflow

The package includes a small simulated dataset (5,000 individuals and
9,071 SNPs), with a binary phenotype, one continuous and one categorical
stratification variable, and covariates. The example below can be copied
directly into R, and takes approximately 20 seconds on a standard
desktop computer.

``` r

library(StratGWAS)

# Load example data
data(pheno)
data(strat_cont)
data(strat_cat)
data(cov)

# Genotype file (PLINK)
filename_bed <- system.file("extdata", "data.bed", package = "StratGWAS")
filename <- gsub(".bed", "", filename_bed)

outfile <- tempfile("stratgwas_output")

# Step 1: Stratify
strata <- stratify(pheno, strat_cont = strat_cont, strat_cat = strat_cat, K = 5)

# Step 2: Genetic covariance
gencov <- compute_gencov(strata, filename, nr_blocks = 1000, outfile)

# Step 3: Transform phenotype
trans <- transform(strata, gencov, outfile)

# Step 4: Run GWAS
linear(trans, filename, outfile, nr_blocks = 1000, cov = cov)

# Read GWAS results
results <- read.table(paste0(outfile, ".assoc"), header = TRUE)
head(results)
```

To analyse your own data, replace the example phenotype, stratification
variables and covariates with data frames in the format described under
[Input Data Format](#input-data-format), set `filename` to the prefix of
your PLINK files, and set `outfile` to the desired output prefix.

### Expected Output

The StratGWAS weights (`trans$weights`) should be similar to:

     continuous_1_1  continuous_1_2  continuous_1_3  continuous_1_4  continuous_1_5
          0.2151480       0.2949945       0.2946651       0.3767245       0.5057689
    categorical_1_1 categorical_1_2 categorical_1_3
          0.3787860       0.3536929       0.3369881

The inflation criterion of the continuous stratification variable is
approximately 0, and the global inflation criterion is approximately
0.0015. Both are below the recommended threshold of 0.01. No SNPs reach
genome-wide significance in this small example.

The first rows of the GWAS results (`head(results)`) should be similar
to:

      Chromosome Predictor Basepair A1 A2         BETA        SE       Chisq
    1          1      snp0        1  A  B  5.95304e-03 0.0141447 1.77129e-01
    2          1      snp1        2  A  B -1.68133e-02 0.0141430 1.41327e+00
    3          1      snp2        3  B  A -2.12866e-02 0.0141418 2.26571e+00
    4          1      snp3        4  A  B  8.52811e-03 0.0141445 3.63524e-01
    5          1      snp4        5  A  B -2.84353e-06 0.0141450 4.04122e-08
    6          1      snp5        6  A  B  1.27567e-02 0.0141438 8.13471e-01
             P    N    MAF Miss BETA_CaseControl P_CaseControl Pass_CaseControl
    1 0.673852 5000 0.1599    0       0.01042870      0.460933            FALSE
    2 0.234514 5000 0.3351    0      -0.01579370      0.264122            FALSE
    3 0.132265 5000 0.3346    0      -0.02089720      0.139493            FALSE
    4 0.546555 5000 0.3778    0       0.01078390      0.445805            FALSE
    5 0.999840 5000 0.3795    0       0.00223145      0.874649            FALSE
    6 0.367096 5000 0.3830    0       0.01003500      0.478028            FALSE
      P_Het_categorical_1 P_Het_continuous_1
    1           0.9150438          0.1973528
    2           0.4498091          0.9791509
    3           0.6641852          0.9826614
    4           0.6934634          0.6578707
    5           0.5843274          0.4466357
    6           0.9703392          0.8061877

------------------------------------------------------------------------

## Output Files

The workflow produces several files using the provided output prefix:

### From `compute_gencov()`

- `<outfile>.strata` – Multi-phenotype file for all analysed phenotypes
- `<outfile>.strata_info` – Key linking each label to its stratification
  variable, subgroup, sample size and number of cases
- `<outfile>.<label>.assoc` – GWAS results for each analysed phenotype
- `<outfile>.ldscores` – LD scores (if not provided by the user)
- `<outfile>.hers` – SNP heritabilities on observed and liability scale
- `<outfile>.gencov` – Genetic covariance matrix
- `<outfile>.gencor` – Genetic correlation matrix
- `<outfile>.cohers` – Heritabilities and genetic covariances with
  standard errors
- `<outfile>_<variable>.cochran` – Cochran’s Q statistics per SNP, for
  each stratification variable

The analysed phenotypes are labelled as follows:

| Label | Phenotype |
|----|----|
| `casecontrol` | Case-control phenotype |
| `continuous_j_k` | Subgroup `k` (quantile) of continuous stratification variable `j` |
| `categorical_j_k` | Subgroup `k` (category) of categorical stratification variable `j` |
| `continuous_j` | Continuous stratification variable `j` itself (used for the inflation criterion) |

For example, one continuous stratification variable with five subgroups
and one categorical stratification variable with three categories
results in ten sets of summary statistics. The same labels are used for
the rows and columns of the `.hers`, `.gencov` and `.gencor` files
(where the case-control phenotype is labelled `pheno`) and for the rows
of the `.weights` file. All summary statistics are computed using linear
regression.

### From `transform()`

- `<outfile>.weights` – StratGWAS weights per subgroup
- `<outfile>.transformed` – Transformed phenotype file

### From `linear()`

- `<outfile>.assoc` – Final GWAS results

Besides the results for the transformed phenotype, `<outfile>.assoc`
contains:

| Column | Description |
|----|----|
| `BETA_CaseControl` | Effect size from case-control GWAS |
| `P_CaseControl` | P value from case-control GWAS |
| `Pass_CaseControl` | `TRUE` if `P_CaseControl` is below the threshold `p_cc` (default: 1e-5) |
| `P_Het_<variable>` | P value of Cochran’s Q test for each stratification variable |

------------------------------------------------------------------------

## Screening for False Positives

If a stratification variable has imperfect genetic correlation with the
binary trait, StratGWAS can produce false positives. We recommend to:

- Only use transformed phenotypes with inflation criterion below 0.01
  (reported by [`transform()`](reference/transform.md) and
  [`linear()`](reference/linear.md)).
- Only consider SNPs significant in StratGWAS as associated with the
  binary trait if they reach P \< 1e-5 in case-control GWAS
  (`Pass_CaseControl = TRUE`). The threshold can be changed using the
  `p_cc` argument of [`linear()`](reference/linear.md).
- Inspect the Cochran’s Q p values (`P_Het_<variable>`), which indicate
  heterogeneous SNP effects across subgroups.

------------------------------------------------------------------------

## Performance Notes

- Ensure sufficient sample size per stratum.
- Quality control of genotypes is recommended before running StratGWAS.
- StratGWAS can benefit from multithreading

------------------------------------------------------------------------

## License

StratGWAS is available under the GNU General Public License v3.0 or
later (GPL \>= 3).
