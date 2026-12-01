#' Univariate Regression Model Analysis
#'
#' `run_regression` runs regression models across all feature variables in the
#' \code{omic_features} data frame. This function expects two dataframes; one
#' data frame containing the omic features data, specifying an ID column and omic feature
#' columns, and one phenotype data frame, containing the same ID column and
#' any covariates. Multiple testing correction is applied using the
#' Benjamini-Hochberg False Discovery Rate (FDR) method to identify significant
#' exposure-outcome associations.
#'
#'
#' @param formula A formula specifying the model. Variables from \code{pheno}
#' are referenced directly by column name. The keyword \code{omic_features} is used
#' as a placeholder for the feature variables in \code{omic_features} data frame,
#' which are automatically looped over. Only the first predictor on the right-hand
#' side is extracted as the coefficient of interest. Remaining predictors are
#' treated as covariates to adjust for. A typical formula takes one of two forms:
#' \itemize{
#'   \item Omic features on right: \code{outcome ~ omic_features + covariates}
#'   \item Omic features on left: \code{omic_features ~ predictor + covariates}
#' }
#' Interactions between omic_features and phenotype variables can be specified
#' using \code{*} or \code{:} e.g. \code{outcome ~ omic_features * covariate}.
#' When specifying an interaction, the main coefficient of interest should always
#' be listed first in the formula. When the coefficient of interest is part of an
#' interaction, only the interaction term coefficient(s) are returned in the
#' results, not the main effect. If the coefficient of interest is a factor,
#' one row is returned per non-reference level.
#' @param pheno A data frame containing the outcome/predictor variable and
#' covariates. Must contain the ID column specified in \code{id_col}.
#' @param omic_features A data frame containing the feature variables. Must
#' contain the ID column specified in \code{id_col}. Each column (excluding
#' the ID column) is treated as a separate feature variable.
#' @param id_col A character string specifying the name of the ID column present
#' in both \code{pheno} and \code{omic_features} used to match participants
#' across the two data frames.
#' @param family A character string specifying the error distribution and link
#' function to be used in the function.
#' Use \code{"gaussian"} for an identity link, \code{"binomial"} for
#' a logit link, and \code{"poisson"} for a log link. Defaults to
#' \code{"gaussian"}.
#' @param fdr_thresh A numeric value specifying the Benjamini-Hochberg False
#' Discovery Rate (FDR) significance threshold.
#' Defaults to 0.05.
#' @param weights An optional character string specifying the
#' regression weights. Defaults to NULL (no weights).
#' @param stratify An optional character string specifying the name of a column
#' in \code{pheno} to stratify models by. If the stratification variable is also
#' used as a covariate in the formula, it should be removed to avoid colinearity
#' within strata. Defaults to \code{NULL} (no stratification).
#' @param progress_bar An optional logical indicating whether to display a progress
#' bar during model fitting. Defaults to \code{TRUE}.
#' @param plot A logical indicating whether to display the volcano plot after
#' model fitting. Defaults to \code{TRUE}.
#' @param output_file An optional character string specifying a file path to
#' save the results table as a CSV file. Defaults to NULL (no file saved).
#'
#' @return A named list containing:
#' \describe{
#'   \item{results}{A data frame with the following columns:
#'   \itemize{
#'     \item \code{variable} - Name of the feature variable from the
#'     \code{omic_features} data frame used in this regression model
#'     \item \code{term} - Name of main coefficient of interest extracted from
#'     the model
#'     \item \code{estimate} - Regression coefficient from the fitted model
#'     \item \code{std_error} - Standard error of the estimate
#'     \item \code{lcl} - Lower bound of the 95\% confidence interval
#'     \item \code{ucl} - Upper bound of the 95\% confidence interval
#'     \item \code{p_value} - Nominal p-value from the regression model
#'     \item \code{fdr} - Benjamini-Hochberg FDR adjusted p-value
#'     \item \code{significant} - Logical indicating FDR significance
#'   }}
#'   \item{plot}{A volcano plot displaying -log10(nominal p-value) on the
#'   y-axis against the effect estimate on the x-axis, with a Bonferroni
#'   threshold line indicated by a dashed horizontal line. The Bonferroni
#'   threshold is 0.05 divided by the number of tests that were successfully
#'   fitted.}
#' }
#'
#' @examples
#'
#' data(feature_data_imputed)
#' data(feature_metadata)
#'
#' # gaussian family, feature as outcome, categorical exposure as predictor
#' results1 <- run_regression(
#'   omic_features ~ TCE_Exp_Category + Age + factor(Sex),
#'   feature_metadata,
#'   feature_data_imputed,
#'   id_col       = "sample_id",
#'   progress_bar = FALSE
#' )
#' head(results1$results, 5)
#'
#' # stratified by sex
#' results2 <- run_regression(
#'   TCE_Exp_Conc ~ omic_features + Age + BMI,
#'   feature_metadata,
#'   feature_data_imputed,
#'   id_col       = "sample_id",
#'   stratify     = "Sex",
#'   progress_bar = FALSE, 
#'   plot         = FALSE
#' )
#' head(results2[["Female"]]$results, 5)
#' head(results2[["Male"]]$results, 5)
#'
#' @export

run_regression <- function(formula,
                           pheno,
                           omic_features,
                           id_col,
                           family       = "gaussian",
                           fdr_thresh   = 0.05,
                           weights      = NULL,
                           stratify     = NULL,
                           progress_bar = TRUE,
                           plot         = TRUE,
                           output_file  = NULL) {
  
  # Step 1: Validate the inputs and merge data frames
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula object")
  }
  if (length(formula) != 3) {
    stop("'formula' must be two-sided, e.g. outcome ~ omic_features + covariates")
  }
  if (!"omic_features" %in% all.vars(formula)) {
    stop("'formula' must contain the placeholder 'omic_features', either as ",
         "the outcome (omic_features ~ exposure + ...) or as a predictor ",
         "(outcome ~ omic_features + ...)")
  }
  if (!is.data.frame(pheno)) {
    stop("'pheno' must be a data frame")
  }
  if (!is.data.frame(omic_features)) {
    stop("'omic_features' must be a data frame")
  }
  if (!id_col %in% colnames(pheno)) {
    stop("ID column '", id_col, "' not found in 'pheno'")
  }
  if (!id_col %in% colnames(omic_features)) {
    stop("ID column '", id_col, "' not found in 'omic_features'")
  }
  if (!family %in% c("gaussian", "binomial", "poisson")) {
    stop("'family' must be either 'gaussian', 'binomial', or 'poisson'")
  }
  if (!is.numeric(fdr_thresh) || fdr_thresh <= 0 || fdr_thresh >= 1) {
    stop("'fdr_thresh' must be a number between 0 and 1")
  }
  
  # merge pheno and omic_features by shared ID column
  data <- merge(pheno, omic_features, by = id_col)
  
  # extract feature variable names (not ID column)
  exposures <- setdiff(colnames(omic_features), id_col)
  
  if (length(exposures) == 0) {
    stop("'omic_features' must contain at least one feature column besides the ID")
  }
  
  # validate and resolve weights
  if (!is.null(weights)) {
    if (is.character(weights) && length(weights) == 1) {
      if (!weights %in% colnames(data)) {
        stop("Weights column '", weights, "' not found in 'pheno'. ")
      }
    } else {
      stop("'weights' must be a column name (character string) ",
           "present in 'pheno'")
    }
  }
  
  if (!is.null(stratify)) {
    if (!is.character(stratify) || length(stratify) != 1) {
      stop("'stratify' must be a single character string specifying ",
           "a column name in 'pheno'")
    }
    if (!stratify %in% colnames(pheno)) {
      stop("Stratification variable '", stratify, "' not found in 'pheno'.")
    }
  }
  
  if (!is.logical(plot) || length(plot) != 1 || is.na(plot)) {
    stop("'plot' must be TRUE or FALSE")
  }
  if (!is.logical(progress_bar) || length(progress_bar) != 1 || is.na(progress_bar)) {
    stop("'progress_bar' must be TRUE or FALSE")
  }
  
  if (nrow(data) == 0) {
    stop("no matching participants found between 'pheno' and 'omic_features' ",
         "-- check that the ID column values match")
  }
  message(nrow(data), " participants matched across pheno and omic_features data frames")
  message(length(exposures), " feature variables identified in omic_features")
  
  # Step 2: Run regression models
  
  formula_check <- deparse(formula)
  
  # which side of the formula is omic_features on?
  omic_features_on_left <- identical(all.vars(formula[[2]]), "omic_features")
  
  # when omic_features is the outcome, the coefficient of interest is the
  # first variable on the right-hand side
  if (omic_features_on_left) {
    first_predictor <- deparse(attr(terms(formula), "variables")[[3]])
  }
  
  # stratification setup
  if (!is.null(stratify)) {
    strat_levels <- sort(unique(data[[stratify]][!is.na(data[[stratify]])]))
    message("Stratifying by '", stratify, "': ",
            length(strat_levels), " strata detected (",
            paste(strat_levels, collapse = ", "), ")")
  } else {
    strat_levels <- "all"
  }
  
  # loop over strata
  all_strat_results <- lapply(strat_levels, function(strat_val) {
    
    if (!is.null(stratify)) {
      strat_data <- data[data[[stratify]] == strat_val &
                           !is.na(data[[stratify]]), ]
      message("\nStratum: ", stratify, " = ", strat_val,
              " (n = ", nrow(strat_data), ")")
    } else {
      strat_data <- data
    }
    
    if (nrow(strat_data) == 0) {
      warning("Stratum '", strat_val, "' has no observations -- skipping.")
      return(NULL)
    }
    
    w_strat <- if (!is.null(weights)) strat_data[[weights]] else NULL
    
    errors  <- list()
    results <- vector("list", length(exposures))
    
    if (progress_bar) {
      show_progress <- txtProgressBar(min = 0, max = length(exposures), style = 3)
    }
    
    for (i in seq_along(exposures)) {
      exp <- exposures[i]
      
      results[[i]] <- tryCatch({
        
        formula_str   <- gsub("omic_features", exp, formula_check)
        model_formula <- as.formula(formula_str)
        
        model <- glm(model_formula,
                     data    = strat_data,
                     family  = family,
                     weights = w_strat)
        
        coef_summary <- summary(model)$coefficients
        p_col        <- ifelse(family == "gaussian", "Pr(>|t|)", "Pr(>|z|)")
        
        # variable whose coefficient we want
        target_var <- if (omic_features_on_left) first_predictor else exp
        
        coef_name <- get_coef_names(model, target_var)
        coef_name <- intersect(coef_name, rownames(coef_summary))
        
        if (length(coef_name) == 0) {
          stop("no coefficient found for: ", target_var,
               " (the term may have been dropped as collinear)")
        }
        
        # extract results 
        data.frame(
          variable  = exp,
          term      = coef_name,
          estimate  = coef_summary[coef_name, "Estimate"],
          std_error = coef_summary[coef_name, "Std. Error"],
          lcl       = coef_summary[coef_name, "Estimate"] -
            1.96 * coef_summary[coef_name, "Std. Error"],
          ucl       = coef_summary[coef_name, "Estimate"] +
            1.96 * coef_summary[coef_name, "Std. Error"],
          p_value   = coef_summary[coef_name, p_col],
          row.names = NULL
        )
        
      }, error = function(e) {
        errors[[exp]] <<- conditionMessage(e)
        NULL
      })
      
      if (progress_bar) {
        setTxtProgressBar(show_progress, i)
      }
    }   # closes for loop
    
    if (progress_bar) {
      close(show_progress)
    }
    
    # report errors for this stratum
    if (length(errors) > 0) {
      message("\n", length(errors), " of ", length(exposures),
              " features failed in stratum '", strat_val, "' and were skipped:")
      for (exp_name in names(errors)) {
        message("  - ", exp_name, ": ", errors[[exp_name]])
      }
    }
    
    # combine results
    results <- do.call(rbind, Filter(Negate(is.null), results))
    
    if (is.null(results) || nrow(results) == 0) {
      warning("No valid results for stratum '", strat_val, "'")
      return(NULL)
    }
    
    # FDR correction
    results$fdr         <- p.adjust(results$p_value, method = "fdr")
    results$significant <- results$fdr < fdr_thresh
    results             <- results[order(results$p_value), ]
    rownames(results)   <- NULL
    
    if (!is.null(stratify)) {
      results[[stratify]] <- strat_val
    }
    
    # Bonferroni threshold: based on the number of tests performed
    n_tests           <- sum(!is.na(results$p_value))
    bonferroni_thresh <- 0.05 / n_tests
    n_significant     <- sum(results$p_value < bonferroni_thresh, na.rm = TRUE)
    
    message("Bonferroni threshold based on ", n_tests, " test(s) in stratum '",
            strat_val, "' (threshold = ", signif(bonferroni_thresh, 3), ").")
    if (n_significant == 0) {
      message("No features survived Bonferroni correction in stratum '",
              strat_val, "'.")
    } else {
      message(n_significant, " feature(s) survived Bonferroni correction ",
              "in stratum '", strat_val, "'.")
    }
    
    # volcano plot
    volcano_plot <- NULL
    if (plot) {
      if (all(is.na(results$p_value))) {
        warning("All p-values are NA in stratum '", strat_val,
                "' -- volcano plot cannot be displayed")
      } else {
        plot_results <- results[!is.na(results$p_value), ]
        log10_p_plot <- -log10(plot_results$p_value)
        point_cols   <- ifelse(plot_results$p_value < bonferroni_thresh,
                               "red",
                               adjustcolor("black", alpha.f = 0.3))
        plot(
          x    = plot_results$estimate,
          y    = log10_p_plot,
          pch  = 16,
          col  = point_cols,
          xlab = "Effect Estimate (Regression Coefficient)",
          ylab = expression(-log[10]*group("(", nominal~p-value, ")")),
          main = if (!is.null(stratify)) {
            paste0("Volcano Plot -- ", stratify, " = ", strat_val)
          } else {
            "Volcano Plot"
          }
        )
        abline(h = -log10(bonferroni_thresh), col = "black",
               lty = 2, xpd = FALSE)
        volcano_plot <- recordPlot()
      }
    }
    
    # save output if requested
    if (!is.null(output_file)) {
      if (!is.null(stratify)) {
        # add the stratum label before the extension
        ext       <- tools::file_ext(output_file)
        base      <- tools::file_path_sans_ext(output_file)
        strat_tag <- gsub("[^A-Za-z0-9]+", "-", as.character(strat_val))
        strat_file <- paste0(base, "_", strat_tag,
                             if (nzchar(ext)) paste0(".", ext) else "")
      } else {
        strat_file <- output_file
      }
      dir.create(dirname(strat_file), showWarnings = FALSE, recursive = TRUE)
      write.csv(results, file = strat_file, row.names = FALSE)
      message("Results saved to: ", strat_file)
    }
    
    list(results = results, plot = volcano_plot)
    
  })   # closes lapply over strat_levels
  
  names(all_strat_results) <- as.character(strat_levels)
  
  if (is.null(stratify)) {
    return(all_strat_results[["all"]])
  } else {
    return(all_strat_results)
  }
}
