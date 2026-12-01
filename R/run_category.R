#' Category-Level Regression Analysis
#'
#' @description
#' `run_category` performs category-level association testing by summarizing
#' groups of correlated features into a single representative score and
#' testing each category score against the outcome using a generalized linear
#' model (GLM). Categories can be supplied by the user (e.g. chemical classes,
#' pathway memberships) or passed directly from the correlation blocks
#' identified by \code{exp_eda()}. Two summary methods are available:
#' the z-score method standardizes and averages feature values within each
#' category, and the PC1 method extracts the first principal component of the
#' category or block features. This approach reduces the multiple testing burden from
#' thousands of individual feature tests to the number of identified categories.
#' Multiple testing correction is applied using the Benjamini-Hochberg False 
#' Discovery Rate (FDR) method to identify significant associations.
#'
#' @param formula A formula specifying the model. Variables from \code{pheno}
#'   are referenced directly by column name. The keyword \code{omic_features}
#'   is used as a placeholder for the category summary scores, which are
#'   automatically looped over. A typical formula takes the form:
#'   \code{outcome ~ omic_features + covariate1 + covariate2}.
#'   Interactions between the category score and a phenotype variable can be
#'   specified using \code{*}, e.g.
#'   \code{outcome ~ omic_features * covariate + age}.
#'   When specifying an interaction, only the interaction term coefficient
#'   is returned in the results.
#' @param pheno A data frame containing the outcome variable and covariates.
#'   Must contain the ID column specified in \code{id_col}.
#' @param omic_features A data frame containing the feature variables. Must
#'   contain the ID column specified in \code{id_col}. Each column (excluding
#'   the ID column) is treated as a separate feature. Feature names must
#'   match the names used in \code{categories}.
#' @param id_col A character string specifying the name of the ID column
#'   present in both \code{pheno} and \code{omic_features}, used to match
#'   participants across the two data frames.
#' @param categories A named list of character vectors specifying the features
#'   belonging to each category. Each element name identifies the category (e.g.
#'   a correlation category ID, chemical class, or pathway name) and each
#'   element contains the names of the features in that category. Feature names
#'   must match column names in \code{omic_features}. The correlation blocks
#'   returned by \code{exp_eda()} can be passed directly:
#'   \code{categories = eda$correlation_blocks}. User-defined groupings such as
#'   chemical classes or pathway memberships are also supported.
#' @param summary_method A character string specifying the method used to
#'   summarize features within each category into a single representative score.
#'   Must be one of \code{"pc1"} or \code{"zscore"}. The \code{"zscore"}
#'   method standardizes each feature to mean 0 and standard deviation 1,
#'   then averages the standardized values across category features, producing
#'   a composite score that represents the overall activity level of the
#'   category. The \code{"pc1"} method runs PCA on the category features and
#'   extracts the first principal component score, capturing the dominant
#'   source of co-variation among category features. Defaults to \code{"pc1"}.
#' @param family A character string specifying the regression family.
#'   One of \code{"gaussian"}, \code{"binomial"}, or \code{"poisson"}.
#'   Defaults to \code{"gaussian"}.
#' @param fdr_thresh A numeric value specifying the Benjamini-Hochberg
#'   False Discovery Rate (FDR) significance threshold. Must be between
#'   0 and 1. Defaults to \code{0.05}.
#' @param stratify An optional character string specifying the name of a
#'   column in \code{pheno} to stratify models by. When supplied, separate
#'   models are run for each unique level of the stratification variable
#'   and results are returned as a named list. Defaults to \code{NULL}
#'   (no stratification).
#' @param progress_bar A logical indicating whether to display a progress
#'   bar during model fitting. Defaults to \code{TRUE}.
#' @param output_file An optional character string specifying a file path
#'   to save the results table as a CSV file. Defaults to \code{NULL}
#'   (no file saved).
#'
#' @return A named list containing:
#' \describe{
#'   \item{results}{A data frame with one row per category tested, containing:
#'   \itemize{
#'     \item \code{category} - Name of the category (from \code{names(categories)})
#'     \item \code{term} - Name of main coefficient of interest extracted from
#'     the model
#'     \item \code{n_features} - Number of features in the category
#'     \item \code{summary_method} - Summary method used (\code{"pc1"}
#'       or \code{"zscore"})
#'     \item \code{estimate} - Regression coefficient for the category score
#'     \item \code{std_error} - Standard error of the estimate
#'     \item \code{lcl} - Lower 95% confidence limit
#'     \item \code{ucl} - Upper 95% confidence limit
#'     \item \code{p_value} - Nominal p-value from the regression model
#'     \item \code{fdr} - Benjamini-Hochberg FDR adjusted p-value
#'     \item \code{significant} - Logical indicating FDR significance
#'   }}
#'   
#' }
#'
#' @export
#'
#' @examples
#' data(feature_data_imputed)
#' data(feature_metadata)
#'
#' # user-defined categories
#' my_categories <- list(
#'   lipids = names(feature_data_imputed)[2:11],
#'   amino_acids = names(feature_data_imputed)[12:21],
#'   nucleic_acids = names(feature_data_imputed)[22:31]
#' )
#'
#' \donttest{
#' # PC1 summary method
#' results_cat <- run_category(
#'   omic_features ~ TCE_Exp_Conc + Age + BMI,
#'   feature_metadata,
#'   feature_data_imputed,
#'   id_col         = "sample_id",
#'   categories     = my_categories,
#'   summary_method = "pc1",
#'   progress_bar   = FALSE
#' )
#' results_cat$results
#'
#' # z-score summary method
#' results_cat_z <- run_category(
#'   omic_features ~ TCE_Exp_Conc + Age + BMI,
#'   feature_metadata,
#'   feature_data_imputed,
#'   id_col         = "sample_id",
#'   categories     = my_categories,
#'   summary_method = "zscore",
#'   progress_bar   = FALSE
#' )
#' results_cat_z$results
#' }
#'

run_category <- function(formula,
                         pheno,
                         omic_features,
                         id_col,
                         categories,
                         summary_method = "pc1",
                         family         = "gaussian",
                         fdr_thresh     = 0.05,
                         stratify       = NULL,
                         progress_bar   = TRUE,
                         output_file    = NULL) {
  
  # Step 1: Validate inputs
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula object")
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
  if (!is.list(categories) || length(categories) == 0) {
    stop("'categories' must be a non-empty named list of character vectors. ",
         "Each element should contain the feature names belonging to ",
         "that group. You can pass 'eda$correlation_blocks' directly ",
         "from exp_eda(), or supply your own named list.")
  }
  if (is.null(names(categories)) || any(names(categories) == "")) {
    stop("'categories' must be a named list -- each element name identifies ",
         "the group (e.g. a category ID, chemical class, or pathway name)")
  }
  not_char <- !vapply(categories, is.character, logical(1))
  if (any(not_char)) {
    stop("Each element of 'categories' must be a character vector of feature ",
         "names. Not character: ",
         paste(names(categories)[not_char], collapse = ", "))
  }
  if (!summary_method %in% c("pc1", "zscore")) {
    stop("'summary_method' must be one of 'pc1' or 'zscore'")
  }
  if (!family %in% c("gaussian", "binomial", "poisson")) {
    stop("'family' must be one of 'gaussian', 'binomial', or 'poisson'")
  }
  if (!is.numeric(fdr_thresh) || fdr_thresh <= 0 || fdr_thresh >= 1) {
    stop("'fdr_thresh' must be a number between 0 and 1")
  }
  if (!is.logical(progress_bar) || length(progress_bar) != 1 ||
      is.na(progress_bar)) {
    stop("'progress_bar' must be TRUE or FALSE")
  }
  if (!is.null(stratify)) {
    if (!is.character(stratify) || length(stratify) != 1) {
      stop("'stratify' must be a single character string")
    }
    if (!stratify %in% colnames(pheno)) {
      stop("Stratification variable '", stratify,
           "' not found in 'pheno'")
    }
  }
  
  # which side of the formula the category score is on
  omic_on_left <- length(formula) == 3 &&
    identical(formula[[2]], as.name("omic_features"))
  
  # category scores are continuous, so they can only be modeled as gaussian
  if (omic_on_left && family != "gaussian") {
    stop("When 'omic_features' is the outcome, 'family' must be 'gaussian' ",
         "because category summary scores are continuous")
  }
  
  # Step 2: Validate categories against omic_features
  available_features <- setdiff(names(omic_features), id_col)
  
  cats_filtered <- lapply(categories, function(b) {
    b[b %in% available_features]
  })
  
  n_missing <- sapply(seq_along(categories), function(i) {
    length(categories[[i]]) - length(cats_filtered[[i]])
  })
  if (any(n_missing > 0)) {
    message(sum(n_missing), " feature(s) across ",
            sum(n_missing > 0), " categories not found in ",
            "'omic_features' and will be excluded.")
  }
  valid <- sapply(cats_filtered, length) >= 2
  if (!all(valid)) {
    message(sum(!valid), " categories had fewer than 2 valid features ",
            "after filtering and will be skipped.")
  }
  cats_filtered <- cats_filtered[valid]
  
  if (length(cats_filtered) == 0) {
    stop("No valid categories remain after filtering. Check that feature ",
         "names in 'categories' match column names in 'omic_features'.")
  }
  
  # preserve original names, create unique R variable names
  original_names       <- names(cats_filtered)
  safe_names           <- make.names(original_names, unique = TRUE)
  names(cats_filtered) <- safe_names
  
  # a category named like a pheno column would be overwritten in the merge
  name_clash <- intersect(safe_names, colnames(pheno))
  if (length(name_clash) > 0) {
    stop("Category name(s) clash with column names in 'pheno': ",
         paste(name_clash, collapse = ", "),
         ". Rename these categories before running.")
  }
  
  cat("Running category-level regression on", length(cats_filtered),
      "categories using", summary_method, "summary method.\n\n")
  
  # Step 3: Compute category summary scores
  cat("Computing category summary scores...\n")
  
  cat_scores <- do.call(cbind, lapply(safe_names, function(cat_name) {
    cat_features <- cats_filtered[[cat_name]]
    cat_data     <- omic_features[, cat_features, drop = FALSE]
    
    if (summary_method == "zscore") {
      scaled <- scale(cat_data)
      score  <- rowMeans(scaled, na.rm = TRUE)
      
    } else {
      complete_rows <- complete.cases(cat_data)
      col_vars      <- apply(cat_data[complete_rows, , drop = FALSE],
                             2, var, na.rm = TRUE)
      cat_data_pca  <- cat_data[complete_rows,
                                col_vars > 0 & !is.na(col_vars),
                                drop = FALSE]
      
      if (ncol(cat_data_pca) < 2) {
        score <- rep(NA_real_, nrow(cat_data))
      } else {
        pca <- prcomp(cat_data_pca, center = TRUE, scale. = TRUE)
        pc1 <- pca$x[, 1]
        
        # PC1 sign is arbitrary -- orient it so higher scores mean higher
        # average feature levels, making estimate direction interpretable
        mean_z <- rowMeans(scale(cat_data_pca))
        if (isTRUE(cor(pc1, mean_z) < 0)) pc1 <- -pc1
        
        score <- rep(NA_real_, nrow(cat_data))
        score[complete_rows] <- pc1
      }
    }
    score
  }))
  
  colnames(cat_scores) <- safe_names
  cat_scores           <- as.data.frame(cat_scores)
  cat_scores[[id_col]] <- omic_features[[id_col]]
  
  # Step 4: Merge category scores with pheno
  data <- merge(pheno, cat_scores, by = id_col)
  
  if (nrow(data) == 0) {
    stop("No matching participants found between 'pheno' and ",
         "'omic_features' -- check that ID column values match")
  }
  
  message(nrow(data), " participants matched across pheno and ",
          "omic_features\n")
  
  formula_check <- paste(deparse(formula), collapse = " ")
  cat_names     <- safe_names
  
  # swap one component of an interaction label (a:b) for another name
  relabel_term <- function(x, from, to) {
    vapply(strsplit(x, ":", fixed = TRUE), function(parts) {
      parts[parts == from] <- to
      paste(parts, collapse = ":")
    }, character(1))
  }
  
  # Step 5: Stratification setup
  if (!is.null(stratify)) {
    strat_levels <- sort(unique(data[[stratify]][!is.na(data[[stratify]])]))
    message("Stratifying by '", stratify, "': ",
            length(strat_levels), " strata detected (",
            paste(strat_levels, collapse = ", "), ")")
  } else {
    strat_levels <- "all"
  }
  
  # Step 6: Loop over strata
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
      warning("Stratum '", strat_val,
              "' has no observations -- skipping.")
      return(NULL)
    }
    
    errors  <- list()
    results <- vector("list", length(cat_names))
    
    if (progress_bar) {
      show_progress <- txtProgressBar(min   = 0,
                                      max   = length(cat_names),
                                      style = 3)
    }
    
    for (i in seq_along(cat_names)) {
      cat_var <- cat_names[i]
      
      results[[i]] <- tryCatch({
        
        formula_str   <- gsub("\\bomic_features\\b", cat_var, formula_check)
        model_formula <- as.formula(formula_str)
        
        model        <- glm(model_formula,
                            data   = strat_data,
                            family = family)
        coef_summary <- summary(model)$coefficients
        p_col        <- if (family == "gaussian") "Pr(>|t|)" else "Pr(>|z|)"
        
        # main variable: the category score when it is a predictor,
        # otherwise the first predictor on the right-hand side
        tt  <- terms(model)
        fac <- attr(tt, "factors")
        focal_var <- if (omic_on_left) rownames(fac)[2] else cat_var
        
        if (is.null(fac) || is.na(focal_var) || !focal_var %in% rownames(fac)) {
          stop("could not identify the variable of interest -- ",
               "check formula specification")
        }
        
        focal_terms <- which(fac[focal_var, ] > 0)
        term_order  <- attr(tt, "order")[focal_terms]
        if (any(term_order > 1)) {
          focal_terms <- focal_terms[term_order > 1]
        }
        mm          <- model.matrix(model)
        coef_names  <- colnames(mm)[attr(mm, "assign") %in% focal_terms]
        coef_names  <- intersect(coef_names, rownames(coef_summary))
        
        if (length(coef_names) == 0) {
          stop("no estimable coefficients for '", focal_var,
               "' -- check formula specification")
        }
        
        est <- coef_summary[coef_names, "Estimate"]
        se  <- coef_summary[coef_names, "Std. Error"]
        
        # show the original category name in the term label
        term_label <- if (omic_on_left) {
          coef_names
        } else {
          relabel_term(coef_names, cat_var, original_names[i])
        }
        
        data.frame(
          category       = original_names[i],
          term           = term_label,
          n_features     = length(cats_filtered[[cat_var]]),
          summary_method = summary_method,
          estimate       = est,
          std_error      = se,
          lcl            = est - 1.96 * se,
          ucl            = est + 1.96 * se,
          p_value        = coef_summary[coef_names, p_col],
          row.names      = NULL
        )
        
      }, error = function(e) {
        errors[[original_names[i]]] <<- conditionMessage(e)
        NULL
      })
      
      if (progress_bar) setTxtProgressBar(show_progress, i)
    }   # closes for loop
    
    if (progress_bar) close(show_progress)
    
    if (length(errors) > 0) {
      message("\nThe following categories failed in stratum '",
              strat_val, "' and were skipped:")
      for (b in names(errors)) {
        message("  - ", b, ": ", errors[[b]])
      }
    }
    
    results <- do.call(rbind, Filter(Negate(is.null), results))
    
    if (is.null(results) || nrow(results) == 0) {
      warning("No valid results for stratum '", strat_val, "'")
      return(NULL)
    }
    
    # FDR correction across all rows (matches run_regression())
    results$fdr         <- p.adjust(results$p_value, method = "fdr")
    results$significant <- results$fdr < fdr_thresh
    results             <- results[order(results$p_value), ]
    rownames(results)   <- NULL
    
    if (!is.null(stratify)) {
      results[[stratify]] <- strat_val
    }
    
    # save output if requested
    if (!is.null(output_file)) {
      if (!is.null(stratify)) {
        # add the stratum label before the extension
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
    
    list(results = results)
    
  })   # closes lapply over strat_levels
  
  names(all_strat_results) <- as.character(strat_levels)
  
  if (is.null(stratify)) {
    return(all_strat_results[["all"]])
  } else {
    return(all_strat_results)
  }
}
