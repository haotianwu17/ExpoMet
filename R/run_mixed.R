#' Linear Mixed-Effects Model Analysis
#'
#' `run_mixed` runs mixed-effects models across all feature variables in the
#' \code{omic_features} data frame, accounting for random intercepts and/or
#' random slopes (e.g. \code{(1 | batch)}). See \code{lme4} for the appropriate
#' formula structure and syntax. Models are fit using \code{lme4::lmer} for a
#' Gaussian family or \code{lme4::glmer} for binomial/Poisson families.
#' This function expects two dataframes; one data frame containing the omic
#' features data, specifying an ID column and omics columns, and one phenotype
#' data frame, containing the same ID column and any covariates. Multiple
#' testing correction is applied using the Benjamini-Hochberg False Discovery
#' Rate (FDR) method to identify significant exposure-outcome associations.
#'
#' @param formula A formula specifying the model, including fixed effects and
#' random effects in \code{lme4} syntax. Variables from \code{pheno} are
#' referenced directly by column name. The keyword \code{omic_features} is used
#' as a placeholder for the feature variables in the \code{omic_features} data
#' frame, which are automatically looped over. Only the first fixed-effect
#' predictor on the right-hand side is extracted as the coefficient of interest.
#' The formula must include at least one random effect term specified using
#' \code{lme4} syntax, e.g. \code{(1 | batch)} for a random intercept by batch,
#' or \code{(1 + age | batch)} for a random slope. Random effects account for
#' clustering or grouping structure in the data (e.g. samples processed in the
#' same batch sharing systematic measurement variation). A typical formula
#' takes one of two forms:
#' \itemize{
#'   \item Omic features on right: \code{outcome ~ omic_features + covariates + (1 | batch)}
#'   \item Omic features on left: \code{omic_features ~ predictor + covariates + (1 | batch)}
#' }
#' Interactions between omic_features and phenotype variables can be
#' specified using \code{*} or \code{:}, e.g.
#' \code{outcome ~ omic_features * covariate + (1 | batch)}. When specifying
#' an interaction, the coefficient of interest should always be listed first.
#' When the coefficient of interest is part of an interaction, only the
#' interaction term coefficient(s) are returned in the results, not the main
#' effect. If the coefficient of interest is a factor, one row is returned per
#' non-reference level.
#' @param pheno A data frame containing the outcome/predictor variable,
#' covariates, and the grouping variable(s) used in the random effects (e.g. a
#' \code{batch} column). Must contain the ID column specified in \code{id_col}.
#' @param omic_features A data frame containing the feature variables. Must
#' contain the ID column specified in \code{id_col}. Each column (excluding
#' the ID column) is treated as a separate feature variable.
#' @param id_col A character string specifying the name of the ID column present
#' in both \code{pheno} and \code{omic_features} used to match participants
#' across the two data frames.
#' @param family A character string specifying the error distribution and link
#' function to be used in the function.
#' Use \code{"gaussian"} for an identity link (\code{lmer}), \code{"binomial"}
#' for a logit link, and \code{"poisson"} for a log link (\code{glmer}).
#' Defaults to \code{"gaussian"}.
#' @param fdr_thresh A numeric value specifying the Benjamini-Hochberg False
#' Discovery Rate (FDR) significance threshold. Defaults to 0.05.
#' @param weights An optional character string specifying the column name to be
#' used as regression weights. Defaults to NULL (no weights).
#' @param stratify An optional character string specifying the name of a column
#' in \code{pheno} to stratify models by. If the stratification variable is also
#' used as a covariate in the formula, it should be removed to avoid collinearity
#' within strata. Defaults to \code{NULL} (no stratification).
#' @param progress_bar An optional logical indicating whether to display a
#' progress bar during model fitting. Defaults to \code{TRUE}.
#' @param plot A logical indicating whether to display the volcano plot after
#' model fitting. Defaults to \code{TRUE}.
#' @param output_file An optional character string specifying a file path to
#' save the results table as a CSV file. Defaults to NULL (no file saved).
#'
#' @details
#' Because \code{lme4::lmer} does not report p-values, p-values for Gaussian
#' models are computed from the Wald t statistic using a t distribution with
#' residual degrees of freedom. For binomial and Poisson models, the Wald
#' z-test p-values from \code{lme4::glmer} are used.
#' 
#' @return A named list containing:
#' \describe{
#'   \item{results}{A data frame with the following columns:
#'   \itemize{
#'     \item \code{variable} - Name of the feature variable from the
#'     \code{omic_features} data frame used in this regression model
#'     \item \code{term} - Name of main coefficient of interest extracted from
#'     the model
#'     \item \code{estimate} - Fixed-effect coefficient from the fitted model
#'     \item \code{std_error} - Standard error of the estimate
#'     \item \code{lcl} - Lower bound of the 95\% confidence interval
#'     \item \code{ucl} - Upper bound of the 95\% confidence interval
#'     \item \code{p_value} - Nominal (Wald) p-value from the model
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
#' data(feature_data_imputed)
#' data(feature_metadata)
#'
#' \donttest{
#' # random intercept by batch
#' results_mixed <- run_mixed(
#'   omic_features ~ TCE_Exp_Conc + Age + BMI + (1 | Batch),
#'   feature_metadata,
#'   feature_data_imputed,
#'   id_col       = "sample_id",
#'   progress_bar = FALSE
#' )
#' head(results_mixed$results, 5)
#' }
#'
#' @export

run_mixed <- function(formula,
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
  
  # check lme4 package is available
  if (!requireNamespace("lme4", quietly = TRUE)) {
    stop("The 'lme4' package is required for run_mixed() but is not ",
         "installed. Install it with: install.packages('lme4')")
  }
  
  # Step 1: Validate inputs
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula object")
  }
  if (length(formula) != 3) {
    stop("'formula' must be two-sided, e.g. outcome ~ omic_features + (1 | batch)")
  }
  if (is.null(reformulas::findbars(formula))) {
    stop("'formula' must include at least one random effect term, e.g. ",
         "(1 | batch). For models without random effects use run_regression().")
  }
  if (!"omic_features" %in% all.vars(formula)) {
    stop("'formula' must contain the 'omic_features' placeholder")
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
  
  # collapse formula to a single string in case it is long
  formula_check <- paste(deparse(formula, width.cutoff = 500L), collapse = "")
  
  # merge pheno and omic_features by shared ID column
  data      <- merge(pheno, omic_features, by = id_col)
  exposures <- setdiff(colnames(omic_features), id_col)
  if (length(exposures) == 0) {
    stop("'omic_features' must contain at least one feature column besides the ID")
  }
  
  # validate weights
  if (!is.null(weights)) {
    if (is.character(weights) && length(weights) == 1) {
      if (!weights %in% colnames(data)) {
        stop("Weights column '", weights, "' not found in 'pheno'.")
      }
    } else {
      stop("'weights' must be a column name (character string) ",
           "present in 'pheno'")
    }
  }
  
  # validate stratify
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
  
  # which side of the formula is omic_features on?
  omic_on_left <- identical(all.vars(formula[[2]]), "omic_features")
  
  # when omic_features is the outcome, the coefficient of interest is the
  # first fixed-effect variable on the right-hand side
  if (omic_on_left) {
    fixed_formula   <- reformulas::nobars(formula)
    first_predictor <- deparse(attr(terms(fixed_formula), "variables")[[3]])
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
    
    errors     <- list()        # models that failed (skipped)
    warnings   <- list()        # models that ran but raised warnings (kept)
    singular   <- character(0)  # models with singular fits (kept)
    results    <- vector("list", length(exposures))
    
    if (progress_bar) {
      show_progress <- txtProgressBar(min = 0, max = length(exposures), style = 3)
    }
    
    for (i in seq_along(exposures)) {
      exp <- exposures[i]
      
      results[[i]] <- withCallingHandlers(
        tryCatch({
          
          formula_str   <- gsub("omic_features", exp, formula_check)
          model_formula <- as.formula(formula_str)
          
          if (family == "gaussian") {
            model <- lme4::lmer(model_formula, data = strat_data,
                                weights = w_strat)
          } else {
            model <- lme4::glmer(model_formula, data = strat_data,
                                 family = family, weights = w_strat)
          }
          
          # singular fits are reported by lme4 as a message, not a warning,
          # so check the fitted model directly
          if (lme4::isSingular(model)) {
            singular <- c(singular, exp)
          }
          
          coef_summary <- summary(model)$coefficients
          
          # coefficient(s) of interest -- see R/utils.R
          target_var <- if (omic_on_left) first_predictor else exp
          coef_name  <- get_coef_names(model, target_var)
          coef_name  <- intersect(coef_name, rownames(coef_summary))
          
          if (length(coef_name) == 0) {
            stop("no coefficient found for: ", target_var,
                 " (the term may have been dropped as collinear)")
          }
          
          est <- coef_summary[coef_name, "Estimate"]
          se  <- coef_summary[coef_name, "Std. Error"]
          
          # lmer does not report p-values
          p_val <- if (family == "gaussian") {
            df_resid <- stats::nobs(model) - length(lme4::fixef(model))
            2 * stats::pt(-abs(coef_summary[coef_name, "t value"]), df = df_resid)
          } else {
            coef_summary[coef_name, "Pr(>|z|)"]
          }
          
          data.frame(
            variable  = exp,
            term      = coef_name,
            estimate  = est,
            std_error = se,
            lcl       = est - 1.96 * se,
            ucl       = est + 1.96 * se,
            p_value   = p_val,
            row.names = NULL
          )
          
        }, error = function(e) {
          errors[[exp]] <<- conditionMessage(e)
          NULL
        }),
        warning = function(w) {
          warnings[[exp]] <<- conditionMessage(w)
          invokeRestart("muffleWarning")
        },
        message = function(m) {
          # silence lme4's per-model "boundary (singular) fit" message;
          # singular fits are counted via isSingular() above
          if (grepl("singular", conditionMessage(m), ignore.case = TRUE)) {
            invokeRestart("muffleMessage")
          }
        }
      )
      
      if (progress_bar) {
        setTxtProgressBar(show_progress, i)
      }
    }   # closes for loop
    
    if (progress_bar) {
      close(show_progress)
    }
    
    # report singular fits, failures (skipped) and warnings (kept) separately
    singular <- setdiff(singular, names(errors))
    if (length(singular) > 0) {
      message("\n", length(singular), " of ", length(exposures),
              " feature(s) produced singular fits in stratum '", strat_val,
              "' -- a random-effect variance was estimated as zero. ",
              "Results are included but should be interpreted with caution.")
    }
    if (length(errors) > 0) {
      message("\n", length(errors), " of ", length(exposures),
              " features failed in stratum '", strat_val, "' and were skipped:")
      for (exp_name in names(errors)) {
        message("  - ", exp_name, ": ", errors[[exp_name]])
      }
    }
    warned <- setdiff(names(warnings), names(errors))
    if (length(warned) > 0) {
      message("\n", length(warned), " feature(s) raised warnings in stratum '",
              strat_val, "' but were kept in the results -- inspect these ",
              "estimates before interpreting them:")
      for (exp_name in warned) {
        message("  - ", exp_name, ": ", warnings[[exp_name]])
      }
    }
    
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
    
    # Bonferroni threshold: based on the number of tests actually performed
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
            paste0("Volcano Plot (Mixed-Effects) -- ",
                   stratify, " = ", strat_val)
          } else {
            "Volcano Plot (Mixed-Effects)"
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
        ext        <- tools::file_ext(output_file)
        base       <- tools::file_path_sans_ext(output_file)
        strat_tag  <- gsub("[^A-Za-z0-9]+", "-", as.character(strat_val))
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

