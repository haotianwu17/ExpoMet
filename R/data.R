#' Trichloroethylene (TCE) metabolome example dataset 
#'
#' A metabolome dataset used to demonstrate the
#' ExpoMet workflow. The raw feature table uses the standard 
#' mass-spectrometry format in which samples are stored in columns
#' and molecular features are stored in rows. This is a 1,000 feature subset
#' of the full 7,830 feature table.
#'
#' @format A data frame with 1,000 rows (molecular features) and 177 columns:
#'   \code{mz} (mass-to-charge ratio), \code{time} (retention time), and
#'   175 columns of relative intensities, one per sample.
#' @seealso \code{\link{feature_metadata}}
"raw_feature_table"

#' Trichloroethylene (TCE) cleaned metabolome example dataset 
#'
#' A metabolome dataset used to demonstrate the
#' ExpoMet workflow. The cleaned feature table stores sample IDs as rows and 
#' features as columns that can be matched to \code{feature_metadata} by 
#' \code{sample_id}. Values below the limit of detection were replaced
#' with LOD/sqrt(2).
#'
#' @format A data frame with 175 rows (samples) and 50 columns: a
#'   \code{sample_id} column and 49 columns of molecular feature relative
#'   intensities.
#' @seealso \code{\link{feature_metadata}}
"feature_data_imputed"

#' Trichloroethylene phenotype example dataset
#'
#' Sample metadata for the TCE metabolome subset, including a 
#' sample ID column, participant characteristics and the primary
#' exposure variable.
#'
#' @format A data frame with 175 rows and 9 columns:
#' \describe{
#'   \item{sample_id}{Sample identifier (character).}
#'   \item{TCE_Exp_Category}{TCE exposure concentration category. Can be
#'   low, moderate, or high (character).}
#'   \item{TCE_Exp_Conc}{TCE exposure concentration (numeric).}
#'   \item{Age}{Age in years (numeric).}
#'   \item{Sex}{Sex (character: "Male" or "Female").}
#'   \item{Smoking_Status}{Whether or not the individual smokes 
#'   (character: "Yes" or "No")}
#'   \item{Alcohol_Use}{Whether or not the individual drinks alcohol
#'   (character: "Yes" or "No")}
#'   \item{BMI}{Body mass index (numeric).}
#'   \item{Batch}{Processing batch (numeric).}
#' }
#' @seealso \code{\link{raw_feature_table}}
"feature_metadata"


#' Example phenotype data for survival analysis
#'
#' A small simulated phenotype dataset designed to demonstrate the
#' \code{run_cox()} function. Contains survival outcome variables and
#' participant characteristics for 50 samples aligned to
#' \code{transform_example} by \code{sample_id}.
#'
#' @format A data frame with 50 rows and 7 variables:
#' \describe{
#'   \item{sample_id}{Sample identifier (character). Matches
#'     \code{transform_example}.}
#'   \item{time_to_event}{Simulated time to event in days (numeric).}
#'   \item{event}{Event indicator (integer, 1 = event occurred,
#'     0 = censored).}
#'   \item{Age}{Age in years (numeric).}
#'   \item{BMI}{Body mass index (numeric).}
#'   \item{Sex}{Sex (character: "Male" or "Female").}
#'   \item{TCE_Exp_Conc}{Simulated TCE exposure concentration (numeric).}
#' }
#' @seealso \code{\link{feature_metadata}}
"cox_pheno_example"

#' Example regression results: cohort 1
#'
#' Output of \code{run_regression()} fit to one random half of the TCE
#' metabolome example dataset. Used together with \code{results_cohort2}
#' to demonstrate \code{meta_analysis()}, with each half treated as an
#' independent cohort.
#'
#' @format A data frame with one row per feature and the standard
#'   \code{run_regression()} output columns: \code{variable} (feature ID),
#'   \code{term} (coefficient name), \code{estimate}, \code{std_error},
#'   \code{lcl} and \code{ucl} (95\% confidence limits), \code{p_value},
#'   \code{fdr}, and \code{significant}.
#' @seealso \code{\link{results_cohort2}}, \code{\link{meta_analysis}},
#'   \code{\link{run_regression}}
"results_cohort1"

#' Example regression results: cohort 2
#'
#' Output of \code{run_regression()} fit to the other random half of the
#' TCE metabolome example dataset. See \code{results_cohort1}.
#'
#' @format A data frame with the same structure as
#'   \code{results_cohort1}.
#' @seealso \code{\link{results_cohort1}}, \code{\link{meta_analysis}}
"results_cohort2"

#' Example log2-transformed feature data
#'
#' A small simulated feature dataset of log2-transformed intensities, used
#' to demonstrate \code{run_cox()}. Samples are aligned to
#' \code{cox_pheno_example} by \code{sample_id}.
#'
#' @format A data frame with 50 rows (samples) and 12 columns: a
#'   \code{sample_id} column and 11 columns of log2-transformed
#'   feature intensities.
#' @seealso \code{\link{cox_pheno_example}}, \code{\link{run_cox}}
"transform_example"

