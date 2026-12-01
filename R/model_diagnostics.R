#' Model diagnostics and comparison
#'
#' Performs diagnostic checks and comparisons for regression model results.
#' The function supports one or two model-result data frames and can perform
#' genomic inflation factor (lambda) calculations, quantile-quantile (QQ)
#' plots, and comparisons of regression coefficients and p-values between
#' two models.
#'
#' @param model1 A base R \code{data.frame} containing results from the first
#'   model. Each row should represent one feature within an analysis group.
#'   Tibbles are not supported.
#'
#' @param model2 Optional base R \code{data.frame} containing results from
#'   a second model. Defaults to \code{NULL}. If supplied, results are
#'   compared between \code{model1} and \code{model2}.
#'
#' @param compare Character string specifying which model results to compare.
#'   Must be one of \code{"estimate"}, \code{"p_value"}, or \code{"both"}.
#'   Defaults to \code{"both"}.
#'
#' @param model1_name Optional character string giving the name of the first
#'   model. Defaults to the object name supplied to \code{model1}.
#'
#' @param model2_name Optional character string giving the name of the second
#'   model. Defaults to the object name supplied to \code{model2}.
#'
#' @param feature_col Character string giving the name of the column
#'   containing feature identifiers, such as miRNA, protein, metabolite,
#'   or CpG identifiers. Defaults to \code{"variable"}.
#'
#' @param estimate_col Character string giving the name of the column
#'   containing regression coefficient estimates. Defaults to
#'   \code{"estimate"}.
#'
#' @param se_col Character string giving the name of the column containing
#'   standard errors. Defaults to \code{"std_error"}. This argument is
#'   retained for compatibility with model-result data frames but is not
#'   currently used in the diagnostics.
#'
#' @param p_col Character string giving the name of the column containing
#'   p-values. Defaults to \code{"p_value"}.
#'
#' @param fdr_col Character string giving the name of the column containing
#'   FDR-adjusted p-values. Defaults to \code{"fdr"}. This argument is
#'   retained for compatibility with model-result data frames but is not
#'   currently used in the diagnostics.
#'
#' @param n_col Optional character string giving the name of the column
#'   containing sample size. Defaults to \code{NULL}. This argument is
#'   retained for compatibility with model-result data frames but is not
#'   currently used in the diagnostics.
#'
#' @param alpha Numeric significance threshold used for console summaries.
#'   Defaults to \code{0.05}.
#'
#' @param plot Logical indicating whether diagnostic and comparison plots
#'   should be generated. Defaults to \code{TRUE}.
#'
#' @param verbose Logical indicating whether diagnostic information should
#'   be printed to the console. Defaults to \code{TRUE}.
#'
#' @return An object of class \code{"model_diagnostics"} containing the
#'   requested diagnostics and, when two models are supplied, the model
#'   comparison results.
#'
#'   The returned object is a list containing:
#'   \itemize{
#'     \item \code{lambda}: A named numeric vector containing the genomic
#'       inflation factor for each model.
#'
#'     \item \code{n_features}: A named numeric vector containing the number
#'       of rows/features in each model.
#'
#'     \item \code{n_features_compared}: The number of feature-group
#'       combinations present in both models. This is \code{NULL} when only
#'       one model is supplied.
#'
#'     \item \code{correlations}: A list containing correlations between
#'       model estimates and p-values. The list contains \code{coefficient}
#'       and \code{p_value} elements. These are \code{NULL} when only one
#'       model is supplied.
#'
#'     \item \code{comparison}: A base R \code{data.frame} containing the
#'       matched results from the two models. The feature
#'       columns are retained along with the regression coefficients and
#'       p-values from each model.
#'
#'     \item \code{qq_plot_model1}: An object containing the
#'       QQ plot for the first model when \code{plot = TRUE}.
#'
#'     \item \code{qq_plot_model2}: An object containing the
#'       QQ plot for the second model when \code{plot = TRUE} and
#'       \code{model2} is supplied.
#'
#'     \item \code{coefficient_plot}: An object containing the
#'       regression coefficient comparison when two models are supplied and
#'       \code{compare} includes \code{"estimate"}.
#'
#'     \item \code{pvalue_plot}: An object containing the
#'       p-value comparison when two models are supplied and \code{compare}
#'       includes \code{"p_value"}.
#'
#'     \item \code{model1_name}: Name supplied for the first model.
#'
#'     \item \code{model2_name}: Name supplied for the second model, or
#'       \code{NULL} when only one model is supplied.
#'   }
#'
#' @details
#' The function is designed for high-dimensional regression results in which
#' each row represents an analyzed feature. Examples include PWAS, MWAS,
#' EWAS, methylation, metabolomics, proteomics, and miRNA analyses.
#'
#' At most two models can be supplied. When only \code{model1} is supplied,
#' the function calculates the genomic inflation factor and generates a QQ
#' plot. When \code{model2} is also supplied, the function additionally
#' matches features between the two models and compares their regression
#' coefficients and p-values.
#'
#' \strong{Feature identification}
#'
#' Each feature is identified using \code{feature_col}. Therefore, each
#' feature must occur only once within each model.
#'
#'
#' \strong{Genomic inflation factor}
#'
#' Lambda is calculated from two-sided p-values using one degree of freedom:
#'
#' \deqn{
#' \lambda =
#' \frac{\mathrm{median}(\chi^2_1)}
#'      {\mathrm{median}(\chi^2_{1,\mathrm{null}})}
#' }
#'
#' The null median is approximately 0.456. Lambda values close to 1 indicate
#' that the observed distribution of test statistics is broadly consistent
#' with the expected null distribution. Values substantially greater than 1
#' can indicate inflation, whereas values substantially below 1 can indicate
#' deflation.
#'
#' \strong{QQ plots}
#'
#' The QQ plot compares observed \code{-log10(p)} values with expected
#' \code{-log10(p)} values under the null distribution. The diagonal line
#' represents the expected relationship under the null.
#'
#' \strong{Model comparison}
#'
#' When two models are supplied, only feature-group combinations present in
#' both models are included in the comparison. The function reports the
#' number of matched feature-group combinations.
#'
#' Regression coefficients are compared using Pearson correlation of the
#' coefficient estimates.
#'
#' P-values are transformed to \code{-log10(p)} before calculating their
#' Pearson correlation. This corresponds to the scale displayed in the
#' p-value scatterplot and reduces the influence of the strong right
#' skew typically present in p-value distributions.
#'
#' \strong{Plots}
#'
#' The coefficient comparison plot displays the regression coefficient from
#' \code{model1} on the x-axis and the corresponding coefficient from
#' \code{model2} on the y-axis. The dashed diagonal line represents
#' agreement between the two models.
#'
#' The p-value comparison plot displays \code{-log10(p)} from \code{model1}
#' on the x-axis and \code{-log10(p)} from \code{model2} on the y-axis.
#' The dashed diagonal line represents perfect agreement between models.
#'
#' @examples
#' \dontrun{
#' # Single-model diagnostics
#' diagnostics <- model_diagnostics(
#'   model1 = model_results,
#'   model1_name = "Adjusted model",
#'   feature_col = "miRNA",
#'   p_col = "p.value",
#'   estimate_col = "estimate"
#' )
#'
#' # Compare two models when each feature occurs only once
#' diagnostics <- model_diagnostics(
#'   model1 = model_1,
#'   model2 = model_2,
#'   model1_name = "Unadjusted",
#'   model2_name = "Adjusted",
#'   feature_col = "miRNA",
#'   estimate_col = "estimate",
#'   se_col = "std.error",
#'   p_col = "p.value",
#'   compare = "both"
#' )
#'
#'
#' # Access correlations
#' diagnostics$correlations$coefficient
#' diagnostics$correlations$p_value
#'
#' # Access the matched comparison data.frame
#' diagnostics$comparison
#'
#' # Display plots
#' diagnostics$qq_plot_model1
#' diagnostics$qq_plot_model2
#' diagnostics$coefficient_plot
#' diagnostics$pvalue_plot
#' }
#'
#' @export
model_diagnostics <- function(
    model1,
    model2 = NULL,
    compare = "both",
    model1_name = NULL,
    model2_name = NULL,
    feature_col = "variable",
    estimate_col = "estimate",
    se_col = "std_error",
    p_col = "p_value",
    fdr_col = "fdr",
    n_col = NULL,
    alpha = 0.05,
    plot = TRUE,
    verbose = TRUE
) {
  
  # Use object names by default
  if (is.null(model1_name)) {
    model1_name <- deparse(substitute(model1))
  }
  
  if (!is.null(model2)) {
    if (is.null(model2_name)) {
      model2_name <- deparse(substitute(model2))
    }
  }
  
  compare <- match.arg(
    compare,
    choices = c(
      "estimate",
      "p_value",
      "both"
    )
  )
  
  # Require base R data.frame
  if (!identical(class(model1), "data.frame")) {
    stop(
      "'model1' must be a base R data.frame. ",
      "Tibbles are not supported."
    )
  }
  
  if (!is.null(model2) &&
      !identical(class(model2), "data.frame")) {
    
    stop(
      "'model2' must be a base R data.frame. ",
      "Tibbles are not supported."
    )
  }
  
  # Check that model1 is not empty
  if (nrow(model1) == 0) {
    stop("'model1' must not be an empty data.frame.")
  }
  
  # Check that model2 is not empty
  if (!is.null(model2) && nrow(model2) == 0) {
    stop("'model2' must not be an empty data.frame.")
  }
  
  comparison_cols <- feature_col
  
  # Check required columns
  required_cols <- unique(
    c(
      comparison_cols,
      estimate_col,
      p_col
    )
  )
  
  missing_model1 <- setdiff(
    required_cols,
    names(model1)
  )
  
  if (length(missing_model1) > 0) {
    stop(
      "'model1' is missing required column(s): ",
      paste(missing_model1, collapse = ", ")
    )
  }
  
  if (!is.null(model2)) {
    
    missing_model2 <- setdiff(
      required_cols,
      names(model2)
    )
    
    if (length(missing_model2) > 0) {
      stop(
        "'model2' is missing required column(s): ",
        paste(missing_model2, collapse = ", ")
      )
    }
  }
  
  # Check duplicate feature/group combinations
  if (anyDuplicated(
    model1[, comparison_cols, drop = FALSE]
  ) > 0) {
    
    stop(
      "'model1' contains duplicate values in '",
      feature_col,
      "'. Each feature must occur only once."
    )
  }
  
  if (!is.null(model2) &&
      anyDuplicated(
        model2[, comparison_cols, drop = FALSE]
      ) > 0) {
    stop(
      "'model2' contains duplicate values in '",
      feature_col,
      "'. Each feature must occur only once."
    )
  }
  
  # Validate p-values
  validate_pvalues <- function(
    p_values,
    model_name
  ) {
    
    invalid <- !is.na(p_values) &
      (!is.finite(p_values) |
         p_values <= 0 |
         p_values > 1)
    
    if (any(invalid)) {
      
      stop(
        model_name,
        " contains invalid p-values. ",
        "P-values must be > 0 and <= 1."
      )
    }
  }
  
  validate_pvalues(
    model1[[p_col]],
    model1_name
  )
  
  if (!is.null(model2)) {
    
    validate_pvalues(
      model2[[p_col]],
      model2_name
    )
  }
  
  # Calculate lambda
  calculate_lambda <- function(p_values) {
    
    p_values <- p_values[
      !is.na(p_values) &
        is.finite(p_values) &
        p_values > 0 &
        p_values <= 1
    ]
    
    if (length(p_values) == 0) {
      return(NA_real_)
    }
    
    chi_square <- stats::qchisq(
      1 - p_values,
      df = 1
    )
    
    stats::median(
      chi_square,
      na.rm = TRUE
    ) / stats::qchisq(
      0.5,
      df = 1
    )
  }
  
  # uses baseR
  record_scatter <- function(
    x,
    y,
    main,
    sub = NULL,
    xlab,
    ylab
  ) {
    
    grDevices::pdf(NULL)
    grDevices::dev.control("enable")
    on.exit(grDevices::dev.off())
    
    graphics::plot(
      x,
      y,
      pch  = 16,
      col  = grDevices::adjustcolor("black", alpha.f = 0.6),
      main = main,
      sub  = sub,
      xlab = xlab,
      ylab = ylab,
      las  = 1,
      bty  = "l"
    )
    
    graphics::abline(
      a   = 0,
      b   = 1,
      lty = 2
    )
    
    grDevices::recordPlot()
  }
  
  # Create QQ plot
  make_qq_plot <- function(
    results,
    model_name
  ) {
    
    if (!plot) {
      return(NULL)
    }
    
    p_values <- results[[p_col]]
    
    p_values <- p_values[
      !is.na(p_values) &
        is.finite(p_values) &
        p_values > 0 &
        p_values <= 1
    ]
    
    if (length(p_values) == 0) {
      return(NULL)
    }
    
    n <- length(p_values)
    
    record_scatter(
      x    = -log10(stats::ppoints(n)),
      y    = -log10(sort(p_values)),
      main = paste("QQ plot:", model_name),
      xlab = expression(Expected ~ -log[10](p)),
      ylab = expression(Observed ~ -log[10](p))
    )
  }
  
  # Single model diagnostics
  lambda1 <- calculate_lambda(
    model1[[p_col]]
  )
  
  qq_plot1 <- make_qq_plot(
    model1,
    model1_name
  )
  
  if (verbose) {
    
    message(
      "\nModel diagnostics: ",
      model1_name
    )
    
    message(
      "Number of features: ",
      nrow(model1)
    )
    
    message(
      "Lambda: ",
      ifelse(
        is.na(lambda1),
        "NA",
        format(
          round(lambda1, 3),
          nsmall = 3
        )
      )
    )
    
    message(
      "Features with p < ",
      alpha,
      ": ",
      sum(
        model1[[p_col]] < alpha,
        na.rm = TRUE
      )
    )
  }
  
  # Initialize output
  output <- list(
    lambda = stats::setNames(
      lambda1,
      model1_name
    ),
    n_features = stats::setNames(
      nrow(model1),
      model1_name
    ),
    n_features_compared = NULL,
    correlations = NULL,
    comparison = NULL,
    qq_plot_model1 = qq_plot1,
    qq_plot_model2 = NULL,
    coefficient_plot = NULL,
    pvalue_plot = NULL,
    model1_name = model1_name,
    model2_name = NULL
  )
  
  # Return single-model diagnostics
  if (is.null(model2)) {
    
    class(output) <- "model_diagnostics"
    
    return(output)
  }
  
  # Second model lambda and QQ plot
  lambda2 <- calculate_lambda(
    model2[[p_col]]
  )
  
  qq_plot2 <- make_qq_plot(
    model2,
    model2_name
  )
  
  # Prepare model comparison data
  model1_compare <- model1[
    ,
    c(
      comparison_cols,
      estimate_col,
      p_col
    ),
    drop = FALSE
  ]
  
  model2_compare <- model2[
    ,
    c(
      comparison_cols,
      estimate_col,
      p_col
    ),
    drop = FALSE
  ]
  
  names(model1_compare)[
    (length(comparison_cols) + 1):
      (length(comparison_cols) + 2)
  ] <- c(
    "estimate_1",
    "p_value_1"
  )
  
  names(model2_compare)[
    (length(comparison_cols) + 1):
      (length(comparison_cols) + 2)
  ] <- c(
    "estimate_2",
    "p_value_2"
  )
  
  # Match model results
  comparison <- merge(
    model1_compare,
    model2_compare,
    by = comparison_cols,
    all = FALSE,
    sort = FALSE
  )
  
  n_compared <- nrow(comparison)
  
  # Coefficient correlation
  estimate_cor <- NA_real_
  
  if (
    compare %in% c(
      "estimate",
      "both"
    )
  ) {
    
    complete_estimate <- stats::complete.cases(
      comparison$estimate_1,
      comparison$estimate_2
    )
    
    if (sum(complete_estimate) >= 2) {
      
      estimate_cor <- stats::cor(
        comparison$estimate_1[
          complete_estimate
        ],
        comparison$estimate_2[
          complete_estimate
        ],
        method = "spearman"
      )
    }
  }
  
  # P-value correlation
  pvalue_cor <- NA_real_
  
  if (
    compare %in% c(
      "p_value",
      "both"
    )
  ) {
    
    complete_p <- stats::complete.cases(
      comparison$p_value_1,
      comparison$p_value_2
    )
    
    if (sum(complete_p) >= 2) {
      
      p1 <- comparison$p_value_1[
        complete_p
      ]
      
      p2 <- comparison$p_value_2[
        complete_p
      ]
      
      pvalue_cor <- stats::cor(
        -log10(p1),
        -log10(p2),
        method = "spearman"
      )
    }
  }
  
  # Coefficient plot
  coefficient_plot <- NULL
  
  if (
    plot &&
    compare %in% c(
      "estimate",
      "both"
    ) &&
    n_compared > 0
  ) {
    
    coefficient_plot <- record_scatter(
      x    = comparison$estimate_1,
      y    = comparison$estimate_2,
      main = "Regression coefficient comparison",
      sub  = paste0(
        "Spearman r = ",
        ifelse(
          is.na(estimate_cor),
          "NA",
          round(
            estimate_cor,
            3
          )
        )
      ),
      xlab = model1_name,
      ylab = model2_name
    )
  }
  
  # P-value plot
  pvalue_plot <- NULL
  
  if (
    plot &&
    compare %in% c(
      "p_value",
      "both"
    )
  ) {
    
    pvalue_data <- comparison[
      comparison$p_value_1 > 0 &
        comparison$p_value_2 > 0,
      ,
      drop = FALSE
    ]
    
    if (nrow(pvalue_data) > 0) {
      
      pvalue_plot <- record_scatter(
        x    = -log10(pvalue_data$p_value_1),
        y    = -log10(pvalue_data$p_value_2),
        main = "P-value comparison",
        sub  = paste0(
          "Spearman r = ",
          ifelse(
            is.na(pvalue_cor),
            "NA",
            round(
              pvalue_cor,
              3
            )
          )
        ),
        xlab = paste0(
          model1_name,
          ": -log10(p)"
        ),
        ylab = paste0(
          model2_name,
          ": -log10(p)"
        )
      )
    }
  }
  
  # Console output
  if (verbose) {
    
    message(
      "\nModel comparison: ",
      model1_name,
      " vs ",
      model2_name
    )
    
    message(
      "Number of features compared: ",
      n_compared
    )
    
    if (
      compare %in% c(
        "estimate",
        "both"
      )
    ) {
      
      message(
        "Coefficient correlation: ",
        ifelse(
          is.na(estimate_cor),
          "NA",
          format(
            round(
              estimate_cor,
              3
            ),
            nsmall = 3
          )
        )
      )
    }
    
    if (
      compare %in% c(
        "p_value",
        "both"
      )
    ) {
      
      message(
        "P-value correlation: ",
        ifelse(
          is.na(pvalue_cor),
          "NA",
          format(
            round(
              pvalue_cor,
              3
            ),
            nsmall = 3
          )
        )
      )
    }
    
    message(
      model1_name,
      " lambda: ",
      ifelse(
        is.na(lambda1),
        "NA",
        format(
          round(
            lambda1,
            3
          ),
          nsmall = 3
        )
      )
    )
    
    message(
      model2_name,
      " lambda: ",
      ifelse(
        is.na(lambda2),
        "NA",
        format(
          round(
            lambda2,
            3
          ),
          nsmall = 3
        )
      )
    )
  }
  
  # Final output
  output$lambda <- c(
    stats::setNames(
      lambda1,
      model1_name
    ),
    stats::setNames(
      lambda2,
      model2_name
    )
  )
  
  output$n_features <- c(
    stats::setNames(
      nrow(model1),
      model1_name
    ),
    stats::setNames(
      nrow(model2),
      model2_name
    )
  )
  
  output$n_features_compared <- n_compared
  output$correlations <- list(
    coefficient = estimate_cor,
    p_value = pvalue_cor
  )
  output$comparison <- comparison
  output$qq_plot_model2 <- qq_plot2
  output$coefficient_plot <- coefficient_plot
  output$pvalue_plot <- pvalue_plot
  output$model2_name <- model2_name
  
  class(output) <- "model_diagnostics"
  
  return(output)
}


#' Print model diagnostics
#'
#' Prints a concise summary of a \code{model_diagnostics} object.
#'
#' @param x An object of class \code{"model_diagnostics"}.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return Invisibly returns the supplied object.
#'
#' @export
print.model_diagnostics <- function(x, ...) {
  
  cat("\n")
  cat("Model Diagnostics\n")
  cat("=================\n\n")
  
  # Model names
  model1_name <- x$model1_name
  model2_name <- x$model2_name
  
  # ---------------------------------------------------------------------------
  # Model information
  # ---------------------------------------------------------------------------
  
  cat("Models:\n")
  cat("  ", model1_name, "\n", sep = "")
  
  if (!is.null(model2_name)) {
    cat("  ", model2_name, "\n", sep = "")
  }
  
  cat("\n")
  
  # ---------------------------------------------------------------------------
  # Feature counts
  # ---------------------------------------------------------------------------
  
  cat("Features:\n")
  
  if (!is.null(x$n_features)) {
    
    for (i in seq_along(x$n_features)) {
      
      cat(
        "  ",
        names(x$n_features)[i],
        ": ",
        format(x$n_features[i], big.mark = ","),
        "\n",
        sep = ""
      )
    }
  }
  
  if (!is.null(x$n_features_compared)) {
    
    cat(
      "  Features compared: ",
      format(
        x$n_features_compared,
        big.mark = ","
      ),
      "\n",
      sep = ""
    )
  }
  
  cat("\n")
  
  # ---------------------------------------------------------------------------
  # Lambda
  # ---------------------------------------------------------------------------
  
  cat("Lambda:\n")
  
  if (!is.null(x$lambda)) {
    
    for (i in seq_along(x$lambda)) {
      
      lambda_value <- x$lambda[i]
      
      if (is.na(lambda_value)) {
        lambda_display <- "NA"
      } else {
        lambda_display <- format(
          round(lambda_value, 3),
          nsmall = 3
        )
      }
      
      cat(
        "  ",
        names(x$lambda)[i],
        ": ",
        lambda_display,
        "\n",
        sep = ""
      )
    }
  }
  
  # ---------------------------------------------------------------------------
  # Correlations
  # ---------------------------------------------------------------------------
  
  if (!is.null(x$correlations)) {
    
    cat("\n")
    cat("Model correlations:\n")
    
    if (!is.null(x$correlations$coefficient)) {
      
      coefficient_cor <- x$correlations$coefficient
      
      if (is.na(coefficient_cor)) {
        coefficient_display <- "NA"
      } else {
        coefficient_display <- format(
          round(coefficient_cor, 3),
          nsmall = 3
        )
      }
      
      cat(
        "  Coefficients: ",
        coefficient_display,
        "\n",
        sep = ""
      )
    }
    
    if (!is.null(x$correlations$p_value)) {
      
      pvalue_cor <- x$correlations$p_value
      
      if (is.na(pvalue_cor)) {
        pvalue_display <- "NA"
      } else {
        pvalue_display <- format(
          round(pvalue_cor, 3),
          nsmall = 3
        )
      }
      
      cat(
        "  P-values:     ",
        pvalue_display,
        "\n",
        sep = ""
      )
    }
  }
  
  cat("\n")
  
  # ---------------------------------------------------------------------------
  # Available plots
  # ---------------------------------------------------------------------------
  
  cat("Available plots:\n")
  
  plot_names <- c(
    qq_model1 = "QQ plot (Model 1)",
    qq_model2 = "QQ plot (Model 2)",
    coefficients = "Coefficient comparison",
    p_values = "P-value comparison"
  )
  
  available_plots <- c(
    !is.null(x$qq_plot_model1),
    !is.null(x$qq_plot_model2),
    !is.null(x$coefficient_plot),
    !is.null(x$pvalue_plot)
  )
  
  if (any(available_plots)) {
    
    for (i in which(available_plots)) {
      
      cat(
        "  - ",
        plot_names[i],
        "\n",
        sep = ""
      )
    }
    
  } else {
    
    cat("  None\n")
  }
  
  cat("\n")
  
  # ---------------------------------------------------------------------------
  # Object information
  # ---------------------------------------------------------------------------
  
  cat(
    "Use ",
    deparse(substitute(x)),
    "$comparison to view the matched results.\n",
    sep = ""
  )
  
  cat("\n")
  
  invisible(x)
}
