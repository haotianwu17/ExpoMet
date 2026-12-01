#' Fixed-effect inverse-variance meta-analysis
#'
#' Performs a fixed-effect inverse-variance weighted meta-analysis across
#' multiple model-result data frames. Results are calculated separately for
#' each exposure and feature combination.
#'
#' @param model_list Named list of base R \code{data.frame}s containing
#'   regression results from individual studies or cohorts. Each data frame
#'   must contain columns identifying the exposure and feature, as well as
#'   the effect estimate and its standard error. The names of
#'   \code{model_list} are used as study identifiers.
#'
#' @param exposure_col Character string giving the name of the column
#'   containing exposure identifiers. Defaults to \code{"Exposure"}.
#'
#' @param feature_col Character string giving the name of the column
#'   containing feature identifiers, such as CpG IDs. Defaults to
#'   \code{"CPG.Labels"}.
#'
#' @param estimate_col Character string giving the name of the column
#'   containing regression effect estimates. Defaults to
#'   \code{"effect.size"}.
#'
#' @param se_col Character string giving the name of the column containing
#'   standard errors for the regression estimates. Defaults to
#'   \code{"std.error"}.
#'
#' @param p_adjust_method Character string specifying the method used for
#'   multiple-testing correction of the meta-analysis p-values. Defaults to
#'   \code{"BH"}.
#'
#' @param alpha Numeric significance threshold used for the summary output.
#'   Defaults to \code{0.05}.
#'
#' @param verbose Logical indicating whether a summary of the meta-analysis
#'   should be printed during execution. Defaults to \code{TRUE}.
#'
#' @return An object of class \code{"meta_analysis"} containing:
#' \itemize{
#'   \item \code{results}: A base R \code{data.frame} containing the
#'   meta-analysis results for each exposure-feature combination.
#'
#'   \item \code{n_studies}: The number of input studies/cohorts.
#'
#'   \item \code{studies}: A character vector containing the names of the
#'   input studies/cohorts.
#'
#'   \item \code{n_combinations}: The number of exposure-feature
#'   combinations analyzed.
#'
#'   \item \code{settings}: A list containing the column names,
#'   multiple-testing adjustment method, and alpha threshold used.
#' }
#'
#' The \code{results} data frame contains the following columns:
#' \itemize{
#'   \item \code{Exposure}: Exposure identifier.
#'   \item \code{CPG.Labels}: Feature identifier.
#'   \item \code{n_studies}: Number of studies contributing to the
#'   meta-analysis.
#'   \item \code{meta_effect}: Fixed-effect inverse-variance weighted
#'   pooled effect estimate.
#'   \item \code{meta_se}: Standard error of the pooled effect estimate.
#'   \item \code{z}: Z statistic for the pooled effect.
#'   \item \code{P.value}: Two-sided p-value for the pooled effect.
#'   \item \code{Q}: Cochran's Q statistic for heterogeneity.
#'   \item \code{I2}: I-squared statistic representing the percentage of
#'   total variability attributable to between-study heterogeneity.
#'   \item \code{FDR}: Multiple-testing adjusted meta-analysis p-value.
#' }
#'
#' @details
#' The function performs a fixed-effect meta-analysis using inverse-variance
#' weighting. For each exposure-feature combination, studies are weighted
#' according to the inverse of the squared standard error:
#'
#' \deqn{
#' w_i = \frac{1}{SE_i^2}
#' }
#'
#' The pooled effect estimate is:
#'
#' \deqn{
#' \hat{\beta}_{meta} =
#' \frac{\sum_i w_i\hat{\beta}_i}
#'      {\sum_i w_i}
#' }
#'
#' and the standard error of the pooled estimate is:
#'
#' \deqn{
#' SE_{meta} =
#' \sqrt{\frac{1}{\sum_i w_i}}
#' }
#'
#' The pooled Z statistic is calculated as the pooled effect divided by its
#' standard error, and the corresponding two-sided p-value is calculated
#' using the standard normal distribution.
#'
#' Cochran's Q is calculated to assess between-study heterogeneity:
#'
#' \deqn{
#' Q = \sum_i w_i(\hat{\beta}_i-\hat{\beta}_{meta})^2
#' }
#'
#' I-squared is calculated as:
#'
#' \deqn{
#' I^2 =
#' \max\left(0,\frac{Q-(k-1)}{Q}\right)\times100
#' }
#'
#' where \code{k} is the number of contributing studies. When Q is zero,
#' I-squared is set to zero.
#'
#' Exposure-feature combinations with fewer than two studies containing
#' valid effect estimates and standard errors are not meta-analyzed.
#'
#' Studies with missing effect estimates or standard errors are excluded
#' from the corresponding exposure-feature meta-analysis.
#'
#' @examples
#' \dontrun{
#' # Meta-analyze two cohorts
#' meta_results <- meta_analysis(
#'   model_list = list(
#'     cohort1 = model_1,
#'     cohort2 = model_2
#'   )
#' )
#'
#' # Use custom column names
#' meta_results <- meta_analysis(
#'   model_list = list(
#'     cohort1 = cohort1_results,
#'     cohort2 = cohort2_results,
#'     cohort3 = cohort3_results
#'   ),
#'   exposure_col = "Exposure",
#'   feature_col = "CPG.Labels",
#'   estimate_col = "effect.size",
#'   se_col = "std.error",
#'   p_adjust_method = "BH"
#' )
#'
#' # View the meta-analysis summary
#' meta_results
#'
#' # Access the full results
#' meta_results$results
#' }
#'
#' @export
meta_analysis <- function(
    model_list,
    exposure_col = "Exposure",
    feature_col = "CPG.Labels",
    estimate_col = "effect.size",
    se_col = "std.error",
    p_adjust_method = "BH",
    alpha = 0.05,
    verbose = TRUE
) {

  # ---------------------------------------------------------------------------
  # Validate model_list
  # ---------------------------------------------------------------------------

  if (!is.list(model_list) || length(model_list) < 2L) {

    stop(
      "'model_list' must be a list containing at least two data.frames."
    )
  }

  # Require every element to be a base R data.frame
  is_base_df <- vapply(
    model_list,
    function(x) identical(class(x), "data.frame"),
    logical(1)
  )

  if (!all(is_base_df)) {

    stop(
      "All elements of 'model_list' must be base R data.frames. ",
      "Tibbles are not supported."
    )
  }

  # ---------------------------------------------------------------------------
  # Validate study names
  # ---------------------------------------------------------------------------

  if (is.null(names(model_list)) ||
      any(names(model_list) == "") ||
      anyNA(names(model_list))) {

    stop(
      "'model_list' must be a named list. ",
      "Each data.frame must have a unique study or cohort name."
    )
  }

  if (anyDuplicated(names(model_list)) > 0) {

    stop(
      "Study/cohort names in 'model_list' must be unique."
    )
  }

  # ---------------------------------------------------------------------------
  # Validate arguments
  # ---------------------------------------------------------------------------

  if (!is.character(exposure_col) ||
      length(exposure_col) != 1L) {

    stop(
      "'exposure_col' must be a single character string."
    )
  }

  if (!is.character(feature_col) ||
      length(feature_col) != 1L) {

    stop(
      "'feature_col' must be a single character string."
    )
  }

  if (!is.character(estimate_col) ||
      length(estimate_col) != 1L) {

    stop(
      "'estimate_col' must be a single character string."
    )
  }

  if (!is.character(se_col) ||
      length(se_col) != 1L) {

    stop(
      "'se_col' must be a single character string."
    )
  }

  if (!is.numeric(alpha) ||
      length(alpha) != 1L ||
      is.na(alpha) ||
      alpha <= 0 ||
      alpha >= 1) {

    stop(
      "'alpha' must be a single numeric value between 0 and 1."
    )
  }

  # ---------------------------------------------------------------------------
  # Check required columns
  # ---------------------------------------------------------------------------

  required_cols <- c(
    exposure_col,
    feature_col,
    estimate_col,
    se_col
  )

  for (i in seq_along(model_list)) {

    missing_cols <- setdiff(
      required_cols,
      names(model_list[[i]])
    )

    if (length(missing_cols) > 0) {

      stop(
        "Study '",
        names(model_list)[i],
        "' is missing required column(s): ",
        paste(
          missing_cols,
          collapse = ", "
        )
      )
    }
  }

  # ---------------------------------------------------------------------------
  # Validate numeric columns
  # ---------------------------------------------------------------------------

  for (i in seq_along(model_list)) {

    if (!is.numeric(
      model_list[[i]][[estimate_col]]
    )) {

      stop(
        "'",
        estimate_col,
        "' in study '",
        names(model_list)[i],
        "' must be numeric."
      )
    }

    if (!is.numeric(
      model_list[[i]][[se_col]]
    )) {

      stop(
        "'",
        se_col,
        "' in study '",
        names(model_list)[i],
        "' must be numeric."
      )
    }
  }

  # ---------------------------------------------------------------------------
  # Add study identifier
  # ---------------------------------------------------------------------------

  combined <- do.call(
    rbind,
    lapply(
      seq_along(model_list),
      function(i) {

        df <- model_list[[i]]

        df$.meta_study <- names(model_list)[i]

        df
      }
    )
  )

  rownames(combined) <- NULL

  # ---------------------------------------------------------------------------
  # Meta-analysis for one exposure-feature combination
  # ---------------------------------------------------------------------------

  meta_one <- function(df) {

    # Remove missing estimates and SEs
    df <- df[
      !is.na(df[[estimate_col]]) &
        !is.na(df[[se_col]]),
      ,
      drop = FALSE
    ]

    # Remove invalid or zero standard errors
    df <- df[
      is.finite(df[[estimate_col]]) &
        is.finite(df[[se_col]]) &
        df[[se_col]] > 0,
      ,
      drop = FALSE
    ]

    # Require at least two studies
    if (nrow(df) < 2L) {
      return(NULL)
    }

    # Inverse-variance weights
    weights <- 1 / df[[se_col]]^2

    # Pooled estimate
    beta_meta <- sum(
      weights * df[[estimate_col]]
    ) / sum(weights)

    # Pooled SE
    se_meta <- sqrt(
      1 / sum(weights)
    )

    # Z statistic
    z_meta <- beta_meta / se_meta

    # Two-sided p-value
    p_meta <- 2 * stats::pnorm(
      -abs(z_meta)
    )

    # Cochran's Q
    Q <- sum(
      weights *
        (df[[estimate_col]] - beta_meta)^2
    )

    # Degrees of freedom
    df_Q <- nrow(df) - 1L

    # I-squared
    if (Q <= 0 || !is.finite(Q)) {

      I2 <- 0

    } else {

      I2 <- max(
        0,
        (Q - df_Q) / Q
      ) * 100
    }

    # Return result
    result <- data.frame(
      Exposure = df[[exposure_col]][1],
      CPG.Labels = df[[feature_col]][1],
      n_studies = nrow(df),
      meta_effect = beta_meta,
      meta_se = se_meta,
      z = z_meta,
      P.value = p_meta,
      Q = Q,
      I2 = I2,
      stringsAsFactors = FALSE
    )

    return(result)
  }

  # ---------------------------------------------------------------------------
  # Split into exposure-feature combinations
  # ---------------------------------------------------------------------------

  groups <- split(
    combined,
    interaction(
      combined[[exposure_col]],
      combined[[feature_col]],
      drop = TRUE,
      lex.order = TRUE
    )
  )

  # ---------------------------------------------------------------------------
  # Run meta-analysis
  # ---------------------------------------------------------------------------

  results_list <- lapply(
    groups,
    meta_one
  )

  # Remove combinations with insufficient studies
  results_list <- Filter(
    Negate(is.null),
    results_list
  )

  if (length(results_list) == 0L) {

    stop(
      "No exposure-feature combinations had at least two ",
      "studies with valid effect estimates and standard errors."
    )
  }

  results <- do.call(
    rbind,
    results_list
  )

  rownames(results) <- NULL

  # ---------------------------------------------------------------------------
  # Multiple-testing correction
  # ---------------------------------------------------------------------------

  results$FDR <- stats::p.adjust(
    results$P.value,
    method = p_adjust_method
  )

  # ---------------------------------------------------------------------------
  # Summary
  # ---------------------------------------------------------------------------

  n_combinations <- nrow(results)

  n_significant <- sum(
    results$FDR < alpha,
    na.rm = TRUE
  )

  # ---------------------------------------------------------------------------
  # Console output
  # ---------------------------------------------------------------------------

  if (verbose) {

    message(
      "\nMeta-analysis"
    )

    message(
      "Studies: ",
      length(model_list)
    )

    message(
      "Studies included: ",
      paste(
        names(model_list),
        collapse = ", "
      )
    )

    message(
      "Exposure-feature combinations analyzed: ",
      format(
        n_combinations,
        big.mark = ","
      )
    )

    message(
      "Significant combinations (FDR < ",
      alpha,
      "): ",
      format(
        n_significant,
        big.mark = ","
      )
    )
  }

  # ---------------------------------------------------------------------------
  # Create output object
  # ---------------------------------------------------------------------------

  output <- list(

    results = results,

    n_studies = length(model_list),

    studies = names(model_list),

    n_combinations = n_combinations,

    n_significant = n_significant,

    settings = list(
      exposure_col = exposure_col,
      feature_col = feature_col,
      estimate_col = estimate_col,
      se_col = se_col,
      p_adjust_method = p_adjust_method,
      alpha = alpha
    )
  )

  class(output) <- "meta_analysis"

  return(invisible(output))
}
