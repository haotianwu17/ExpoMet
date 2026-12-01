#' Cox Proportional Hazard Model Analysis
#'
#' `run_cox` runs Cox proportional hazard regression models across all
#' feature variables in the \code{omic_features} data frame. Models are fit
#' using \code{survival::coxph}. This function expects two dataframes: one data
#' frame containing the omic features data, specifying an ID column and omic
#' columns, and one phenotype data frame, containing the same ID column, a
#' time-to-event column, an event indicator column, and any covariates.
#' Multiple testing correction is applied using the Benjamini-Hochberg False
#' Discovery Rate (FDR) method to identify significant exposure-outcome
#' associations.
#'
#' @param formula A two-sided formula specifying the full model, including the
#' survival outcome on the left-hand side using \code{Surv()}, e.g.
#' \code{Surv(time_to_event, event) ~ omic_features + age}. Variables from
#' \code{pheno} are referenced directly by column name. The keyword
#' \code{omic_features} is used as a placeholder for the feature variables in
#' the \code{omic_features} data frame, which are automatically looped over,
#' and must appear on the right-hand side. Interactions between omic features
#' and phenotype variables can be specified using \code{*} or \code{:}, e.g.
#' \code{Surv(time, event) ~ omic_features * covariate}. When the feature is
#' part of an interaction, only the interaction term coefficient(s) are
#' returned in the results, not the main effect. \code{cluster()} (robust
#' standard errors) and \code{strata()} (separate baseline hazards) terms can
#' be included in the formula.
#' @param pheno A data frame containing the time-to-event column, event
#' indicator column, covariates, and optionally a column for clustering.
#' Must contain the ID column specified in \code{id_col}.
#' @param omic_features A data frame containing the feature variables. Must
#' contain the ID column specified in \code{id_col}. Each column (excluding
#' the ID column) is treated as a separate feature variable.
#' @param id_col A character string specifying the name of the ID column
#' present in both \code{pheno} and \code{omic_features} used to match
#' participants across the two data frames.
#' @param ties An optional character string specifying how to handle tied event
#' times. One of \code{"efron"} (default and recommended), \code{"breslow"},
#' or \code{"exact"}. See \code{?survival::coxph} for details. The exact method
#' is computationally expensive and not recommended for large datasets.
#' @param fdr_thresh A numeric value specifying the Benjamini-Hochberg False
#' Discovery Rate (FDR) significance threshold. Defaults to 0.05.
#' @param weights An optional character string specifying the name of a column
#' in \code{pheno} containing regression weights. Defaults to NULL (no weights).
#' @param stratify An optional character string specifying the name of a column
#' in \code{pheno} to stratify models by. Models are fit separately within each
#' level. If the stratification variable is also used as a covariate in the
#' formula, it should be removed to avoid collinearity within strata. To
#' instead allow separate baseline hazards within a single model, use
#' \code{strata()} in the formula. Defaults to \code{NULL} (no stratification).
#' @param progress_bar An optional logical indicating whether to display a
#' progress bar during model fitting. Defaults to \code{TRUE}.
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
#'     \code{omic_features} data frame used in this model
#'     \item \code{term} - Name of main coefficient of interest extracted from
#'     the model
#'     \item \code{estimate} - Log hazard ratio (coefficient) from the fitted model
#'     \item \code{hazard_ratio} - Exponentiated estimate (hazard ratio)
#'     \item \code{std_error} - Standard error of the estimate (robust
#'     standard error when \code{cluster()} is used)
#'     \item \code{lcl} - Lower bound of the 95\% confidence interval (log scale)
#'     \item \code{ucl} - Upper bound of the 95\% confidence interval (log scale)
#'     \item \code{p_value} - Nominal p-value from the model
#'     \item \code{fdr} - Benjamini-Hochberg FDR adjusted p-value
#'     \item \code{significant} - Logical indicating FDR significance
#'   }}
#'   \item{plot}{A volcano plot displaying -log10(nominal p-value) on the
#'   y-axis against the log hazard ratio on the x-axis, with a Bonferroni
#'   threshold line indicated by a dashed horizontal line. The Bonferroni
#'   threshold is 0.05 divided by the number of tests that were successfully
#'   fitted.}
#' }
#' Features whose models raise a warning (e.g. non-convergence, which can
#' indicate an infinite coefficient) are kept in the results but reported in
#' a message so they can be inspected.
#'
#' @examples
#' data(transform_example)
#' data(cox_pheno_example)
#'
#' \donttest{
#' # basic Cox model
#' results_cox <- run_cox(
#'   Surv(time_to_event, event) ~ omic_features + Age + BMI,
#'   cox_pheno_example,
#'   transform_example,
#'   id_col       = "sample_id",
#'   progress_bar = FALSE
#' )
#' head(results_cox$results, 5)
#'
#' # separate hazards for each sex
#' results_cox_strata <- run_cox(
#'   Surv(time_to_event, event) ~ omic_features + Age + BMI + strata(Sex),
#'   cox_pheno_example,
#'   transform_example,
#'   id_col       = "sample_id",
#'   progress_bar = FALSE
#' )
#' head(results_cox_strata$results, 5)
#' }
#'
#' @export

run_cox <- function(formula,
                    pheno,
                    omic_features,
                    id_col,
                    ties         = "efron",
                    fdr_thresh   = 0.05,
                    weights      = NULL,
                    stratify     = NULL,
                    progress_bar = TRUE,
                    plot         = TRUE,
                    output_file  = NULL) {
  
  # check survival package is available
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("The 'survival' package is required for run_cox() but is not ",
         "installed. Install it with: install.packages('survival')")
  }
  
  # Step 1: Validate the inputs and merge data frames
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula object")
  }
  if (length(formula) != 3) {
    stop("'formula' must be two-sided, with the survival outcome specified ",
         "on the left-hand side, e.g. Surv(time_to_event, event) ~ omic_features + age")
  }
  lhs_str <- paste(deparse(formula[[2]], width.cutoff = 500L), collapse = "")
  if (!grepl("^Surv\\(", trimws(lhs_str))) {
    stop("The left-hand side of 'formula' must be a Surv() call, e.g. ",
         "Surv(time_to_event, event) ~ omic_features + age. Do not prefix Surv() ",
         "with survival:: inside the formula.")
  }
  if (!"omic_features" %in% all.vars(formula[[3]])) {
    stop("'omic_features' must appear on the right-hand side of 'formula'")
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
  if (!ties %in% c("efron", "breslow", "exact")) {
    stop("'ties' must be one of 'efron', 'breslow', or 'exact'")
  }
  if (!is.numeric(fdr_thresh) || fdr_thresh <= 0 || fdr_thresh >= 1) {
    stop("'fdr_thresh' must be a number between 0 and 1")
  }
  
  # merge pheno and omic data by shared ID column
  data <- merge(pheno, omic_features, by = id_col)
  
  # extract feature variable names (not ID column)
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
  
  # collapse formula to a single string in case it is long
  formula_check <- paste(deparse(formula, width.cutoff = 500L), collapse = "")
  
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
    
    errors   <- list()   # models that failed (skipped)
    warnings <- list()   # models that ran but raised warnings (kept)
    results  <- vector("list", length(exposures))
    
    if (progress_bar) {
      show_progress <- txtProgressBar(min = 0, max = length(exposures), style = 3)
    }
    
    for (i in seq_along(exposures)) {
      exp <- exposures[i]
      
      results[[i]] <- withCallingHandlers(
        tryCatch({
          
          formula_str   <- gsub("omic_features", exp, formula_check)
          model_formula <- as.formula(formula_str)
          
          model <- survival::coxph(model_formula,
                                   data    = strat_data,
                                   weights = w_strat,
                                   ties    = ties)
          
          coef_summary <- summary(model)$coefficients
          se_col <- if ("robust se" %in% colnames(coef_summary)) "robust se" else "se(coef)"
          p_col  <- colnames(coef_summary)[grepl("^Pr", colnames(coef_summary))]
          
          # coefficient(s) belonging to this feature
          coef_name <- get_coef_names(model, exp)
          coef_name <- intersect(coef_name, rownames(coef_summary))
          
          if (length(coef_name) == 0) {
            stop("no coefficient found for: ", exp,
                 " (the term may have been dropped as collinear)")
          }
          
          # unlike glm, coxph keeps non-estimable (NA) coefficients in the
          # summary instead of dropping them
          coef_name <- coef_name[!is.na(coef_summary[coef_name, "coef"])]
          if (length(coef_name) == 0) {
            stop("coefficient for ", exp, " could not be estimated (NA) -- ",
                 "the feature may be constant or collinear with covariates")
          }
          
          est <- coef_summary[coef_name, "coef"]
          se  <- coef_summary[coef_name, se_col]
          data.frame(
            variable     = exp,
            term         = coef_name,
            estimate     = est,
            hazard_ratio = exp(est),
            std_error    = se,
            lcl          = est - 1.96 * se,
            ucl          = est + 1.96 * se,
            p_value      = coef_summary[coef_name, p_col],
            row.names    = NULL
          )
          
        }, error = function(e) {
          errors[[exp]] <<- conditionMessage(e)
          NULL
        }),
        warning = function(w) {
          warnings[[exp]] <<- conditionMessage(w)
          invokeRestart("muffleWarning")
        }
      )
      
      if (progress_bar) {
        setTxtProgressBar(show_progress, i)
      }
    }   # closes for loop
    
    if (progress_bar) {
      close(show_progress)
    }
    
    # report failed models (skipped) and warnings (kept) separately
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
          xlab = "Log Hazard Ratio",
          ylab = expression(-log[10]*group("(", nominal~p-value, ")")),
          main = if (!is.null(stratify)) {
            paste0("Volcano Plot (Cox) -- ", stratify, " = ", strat_val)
          } else {
            "Volcano Plot (Cox Proportional Hazards)"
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
