
# ExpoMet

<!-- README.md is generated from README.Rmd. Please edit README.Rmd, not README.md. -->

`ExpoMet` is a lightweight R package for exposome-wide and
metabolome-wide association studies (ExWAS and MWAS). It provides a
standardized workflow for quality control, preprocessing, exploratory
analysis, association modeling, and interpretation of high-dimensional
molecular data.

The package provides tools for:

- reformatting mass-spectrometry feature tables and generating feature
  keys;
- reviewing data quality and covariate-associated missingness;
- calculating detection rates and filtering features;
- replacing values below the limit of detection;
- transforming and scaling features;
- exploring outliers, principal components, covariate associations, and
  correlated feature groups;
- fitting feature-wise generalized linear, mixed-effects, and Cox
  regression models;
- conducting stratified and category-level association analyses;
- examining association diagnostics and comparing model results;
- combining results across independent cohorts using fixed-effect
  meta-analysis;
- preparing results for downstream mummichog pathway analysis.

## Installation

`ExpoMet` is currently distributed through GitHub and is not available
on CRAN.

### Install directly from GitHub

``` r
install.packages("remotes")

remotes::install_github("haotianwu17/ExpoMet")
```

Then load the package:

``` r
library(ExpoMet)
```

### Install from a downloaded source package

A `.tar.gz` source package can also be downloaded from the GitHub
Releases page and installed locally.

``` r
install.packages(
  "ExpoMet_0.2.0.tar.gz",
  repos = NULL,
  type = "source"
)
```

For example, on Windows:

``` r
install.packages(
  "C:/Users/YourName/Downloads/ExpoMet_0.2.0.tar.gz",
  repos = NULL,
  type = "source"
)
```

Replace the version number and file path as appropriate.

## Main functions

| Function                   | Purpose                                                                                                     |
|----------------------------|-------------------------------------------------------------------------------------------------------------|
| `format_ms()`              | Convert a mass-spectrometry feature table to sample-by-feature format and generate a feature annotation key |
| `preview()`                | Review data quality, including missingness and its associations with covariates                             |
| `detection()`              | Calculate detection rates and optionally remove features below a specified threshold                        |
| `replace_below_lod()`      | Replace non-detects and measurements below the limit of detection                                           |
| `transform_features()`     | Transform and scale numeric features                                                                        |
| `exp_eda()`                | Explore outliers, PCA, covariate-PC associations, and correlated feature groups                             |
| `run_regression()`         | Fit feature-wise generalized linear models, optionally stratified                                           |
| `run_cox()`                | Fit feature-wise Cox proportional hazards models                                                            |
| `run_mixed()`              | Fit feature-wise linear or generalized linear mixed-effects models                                          |
| `run_category()`           | Test feature categories summarized using PC1 or mean standardized scores                                    |
| `model_diagnostics()`      | Generate Q-Q plots, assess statistical inflation, and compare association results                           |
| `meta_analysis()`          | Perform fixed-effect inverse-variance weighted meta-analysis                                                |
| `format_mummichog_input()` | Prepare association results and feature annotations for external mummichog analysis                         |

Detailed documentation for each function is available in R using:

``` r
?format_ms
?preview
?detection
?replace_below_lod
?transform_features
?exp_eda
?run_regression
?run_cox
?run_mixed
?run_category
?model_diagnostics
?meta_analysis
?format_mummichog_input
```

## Worked example

See the ExpoMet vignette for a complete worked example using untargeted
metabolomics data. The tutorial covers data formatting, quality control,
detection filtering, transformation, exploratory analysis, feature-wise
and category-level regression, model diagnostics, and preparation for
pathway analysis. Additional examples demonstrate survival analysis and
meta-analysis.

## Typical ExpoMet workflow

1.  **Format:** use `format_ms()` when raw data contain features in rows
    and samples in columns; retain the generated feature annotation key.
2.  **Review quality:** use `preview()` to inspect data quality and,
    optionally, covariate-associated missingness.
3.  **Filter:** use `detection()` to calculate detection rates and
    remove features below a chosen threshold before replacing
    non-detects.
4.  **Preprocess:** use `replace_below_lod()` and `transform_features()`
    as appropriate for the measurement platform and analysis.
5.  **Explore:** use `exp_eda()` to investigate outliers, principal
    components, covariate associations, and correlated feature groups.
6.  **Model:** select `run_regression()`, `run_mixed()`, or `run_cox()`
    according to the study design; use `run_category()` for
    grouped-feature analyses.
7.  **Evaluate:** use `model_diagnostics()` to examine association
    results and compare alternative models.
8.  **Extend:** prepare inputs for external pathway analysis with
    `format_mummichog_input()`, or combine independent cohort results
    using `meta_analysis()`.

The exact preprocessing steps required will depend on the study design,
exposure platform, and scientific question.

## Association analysis and interpretation

### Generalized linear models

Use `run_regression()` for exposure-wide generalized linear regression,
including continuous, binary, and count outcomes as supported by the
function.

``` r
?run_regression
```

### Cox proportional hazards models

Use:

``` r
?run_cox
```

for time-to-event analyses.

The `survival` package is an optional dependency and is required when
using Cox regression functionality.

If needed:

``` r
install.packages("survival")
```

### Mixed-effects models

Use:

``` r
?run_mixed
```

for analyses requiring mixed-effects models.

The `lme4` package is an optional dependency and is required for the
corresponding mixed-model functionality.

If needed:

``` r
install.packages("lme4")
```

### Category-level models

Use `run_category()` to analyze groups of features, including
correlation blocks identified by `exp_eda()`. Categories can be
summarized using their first principal component
(`summary_method = "pc1"`) or the mean of their standardized feature
values (`summary_method = "zscore"`).

### Diagnostics and model comparisons

Use `model_diagnostics()` to examine Q-Q plots and statistical
inflation, or compare effect estimates and p-values from two sets of
association results.

### Meta-analysis

Use `meta_analysis()` to combine harmonized effect estimates and
standard errors across independent cohorts using fixed-effect
inverse-variance weighting. Its output includes pooled estimates and
heterogeneity statistics.

## Reproducibility

For reproducible analyses, we recommend recording the versions of R and
ExpoMet used in an analysis:

``` r
packageVersion("ExpoMet")
sessionInfo()
```

## Development

ExpoMet is under active development.

Issues, bug reports, and suggestions can be submitted through the GitHub
repository:

<https://github.com/haotianwu17/ExpoMet>

## Authors

ExpoMet is developed collaboratively by the ExpoMet team.
