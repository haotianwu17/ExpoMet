#' Exploratory Data Analysis Summary
#'
#'@description
#' `exp_eda` is designed to provide a summary of common exploratory data
#' analysis steps for exposome-wide or metabolomic-wide association studies. This function identifies
#' outliers in sample intensities for each feature, performs
#' Principal Component analysis across the omic features, optionally displays visual
#' differences by batch and tests their differences using ANOVA, and identifies correlated
#' features. If \code{pheno} and \code{covariates} are supplied, the function tests
#' for associations between the covariates and the top principal components of
#' the omic features using either linear regression or ANOVA depending on the
#' covariate type, and displays the results as a heatmap.
#' 
#' @param omic_features A dataframe with an id column and omic features columns.
#' @param id_col A character string specifying the name of the id column
#' in \code{omic_features}.
#' @param rho_thresh A numeric value specifying the minimum Spearman correlation
#' threshold for two features to be grouped in the same correlation block. The value
#' must be between 0 and 1. The default is \code{0.5}.
#' @param min_block_size An integer specifying the minimum number of features required
#' for a correlation block to be created and reported. Blocks with fewer than this
#' threshold are discarded. Default is \code{5}.
#' @param batch An optional vector of batch assignments, one per row in
#'   \code{omic_features}. If provided, stacked boxplots of PC1 and PC2 colored by batch
#'   will be displayed. The PCA scatterplot will be colored by batch, and ANOVA
#'   will be used to test for significant batch effects on PC1 and PC2. Default is
#'   \code{NULL} (no batch coloring or testing).
#' @param pheno An optional dataframe containing covariate columns. Must be supplied
#'  if \code{covariates} is specified. Must contain the same participant IDs as
#'  \code{omic_features} via \code{id_col}. Defaults to \code{NULL}.
#' @param covariates An optional character vector of covariate column names
#'   in \code{pheno} to evaluate. For each covariate, two analyses are performed:
#'   (1) association with the top principal components of the omic_features using
#'   either linear regression or ANOVA depending on the covariate type, with FDR
#'   correction applied, and (2) a covariate-wide association scan testing each
#'   covariate against all exposure features, reporting the number of FDR-significant
#'   hits. Results are summarized in a table. Defaults to \code{NULL}.
#' @param n_pcs An integer between 1 and 5 specifying the number of top PCs to
#'   evaluate covariate associations against in the covariate exporation step.
#'   Defaults to \code{5}.
#' @param p_thresh A numeric value between 0 and 1 specifying the unadjusted
#'   p-value threshold used to flag significant batch effects on PC1 and PC2 and
#'   significant covariate-PC associations. Default is \code{0.05}.
#' @param run_correlation Logical indicating whether to compute pairwise
#'   Spearman correlations and detect correlation blocks. Defaults to
#'   \code{TRUE}. Set to \code{FALSE} to skip this step when working with
#'   large feature sets where computation time is a concern. When
#'   \code{FALSE}, the \code{correlation_blocks} and
#'   \code{correlation_summary} elements of the returned object will be
#'   empty.
#' @return A combination of printed summaries and plots, including:
#'
#' \describe{
#' \item{sample_severity}{A data frame of samples with at least one
#'   cross-sample outlier feature (> 3 SD from the feature mean across
#'   all samples), ordered by number of outlier features. Columns include
#'   \code{sample} (sample identifier), \code{n_outliers} (number of
#'   features flagged as outliers), and \code{max_abs_z} (maximum absolute
#'   z-score across all features for that sample).}
#'   \item{PCA Variance Table}{A printed table showing the proportion of
#'     variance and cumulative variance explained by the top 5 principal
#'     components, computed on complete cases across non-zero-variance
#'     exposure columns.}
#'     \item{PCA Top 10 Absolute Loadings Table}{A table showing the top 10
#'     absolute loadings for the top 5 principal components, identifying which
#'     individual features have the strongest overall influence on the component.
#'     The first five rows are shown in the console and the full table is available
#'     in the returned object.}
#'     \item{Batch Effect Assessment}{An assessment of significant batch effects using ANOVA
#'     (significant defined as p < 0.05).}
#'     \item{PC1 and PC2 Boxplots}{If a batch vector is provided, stacked boxplots
#'     showing the distribution of relative intensity by batch for PC1 and PC2 will
#'     be displayed.}
#'   \item{Scree Plot}{A bar chart showing the percentage of variance
#'     explained by each of the first 15 principal components, if applicable.}
#'   \item{PCA Scatterplot}{A scatterplot of the first two principal
#'     components, with axis labels showing the percent variance each
#'     explains. If a batch vector is provided, the scatterplot is colored by batch.}
#'  \item{Covariate-PC Association Heatmap}{A heatmap evaluating each
#'  supplied covariate's relationship with the top PCS and the PC's with p-values 
#'  below the supplied `p_thresh` are shaded in the color blue.
#'
#'  Note that this covariate association summary is exploratory by nature and an
#'  association with the omic profile does not by itself establish that a variable is
#'  a confounder or should be included in an outcome model.
#'   }
#'   \item{Correlation Blocks Table}{A printed table of the top correlated features,
#'    calculated using Spearman rank correlation, identified through hierarchical
#'    clustering. The first five blocks are shown in the console and the full
#'    table is available in the returned object.}
#'
#' }
#'
#'
#' @examples
#' data(feature_data_imputed)
#' data(feature_metadata)
#'
#' # basic example with batch
#' exp_eda(feature_data_imputed,
#'         id_col         = "sample_id",
#'         rho_thresh     = 0.5,
#'         min_block_size = 3,
#'         batch          = feature_metadata$Batch)
#'         
#' # example with covariate exploration
#' exp_eda(feature_data_imputed,
#'         id_col     = "sample_id",
#'         pheno      = feature_metadata,
#'         covariates = c("Age", "BMI", "Sex"),
#'         n_pcs      = 3,
#'         run_correlation = FALSE)
#' 
#'
#' @export

exp_eda <- function(omic_features, id_col, rho_thresh = 0.5,
                    min_block_size = 5, batch = NULL,
                    pheno = NULL, covariates = NULL,
                    n_pcs = 5, p_thresh = 0.05,
                    run_correlation = TRUE) {
  
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  
  if (!is.data.frame(omic_features)) {
    stop("'omic_features' must be a data frame")
  }
  
  if (nrow(omic_features) == 0) {
    stop("'omic_features' contains no rows")
  }
  
  if (!id_col %in% names(omic_features)) {
    stop("ID column '", id_col, "' not found in 'omic_features'. ")
  }
  
  if (!is.numeric(rho_thresh) || rho_thresh <= 0 || rho_thresh >= 1) {
    stop("'rho_thresh' must be a number between 0 and 1")
  }
  if (!is.numeric(min_block_size) || min_block_size < 2) {
    stop("'min_block_size' must be an integer of at least 2")
  }
  
  if (!is.numeric(p_thresh) || length(p_thresh) != 1 ||
      p_thresh <= 0 || p_thresh >= 1) {
    stop("'p_thresh' must be a single number between 0 and 1")
  }
  
  if (!is.null(batch)) {
    if (!is.vector(batch) && !is.factor(batch)) {
      stop("'batch' must be a vector of batch assignments, ",
           "one entry per row in 'omic_features'")
    }
    if (length(batch) != nrow(omic_features)) {
      stop("'batch' vector length (", length(batch), ") must match ",
           "the number of rows in 'omic_features' (", nrow(omic_features), ")")
    }
    batch <- as.factor(batch)
    
    if (nlevels(batch) < 2) {
      warning("'batch' contains only one unique value. ANOVA and coloring ",
              "by batch require at least 2 batches. Batch will be ignored.")
      batch <- NULL
    }
  }
  
  if (!is.null(covariates) && is.null(pheno)) {
    stop("'pheno' must be supplied when 'covariates' is specified")
  }
  if (!is.null(pheno)) {
    if (!is.data.frame(pheno)) stop("'pheno' must be a data frame")
    if (!is.null(covariates)) {
      missing_covs <- setdiff(covariates, names(pheno))
      if (length(missing_covs) > 0) {
        stop("The following covariates were not found in 'pheno': ",
             paste(missing_covs, collapse = ", "))
      }
    }
  }
  
  if (!is.numeric(n_pcs) || !n_pcs %in% 1:5) {
    stop("'n_pcs' must be an integer between 1 and 5")
  }
  
  if (!is.logical(run_correlation) || length(run_correlation) != 1 ||
      is.na(run_correlation)) {
    stop("'run_correlation' must be TRUE or FALSE")
  }
  
  exposure_cols <- setdiff(names(omic_features), id_col)
  numeric_df <- omic_features[exposure_cols]
  numeric_df <- numeric_df[sapply(numeric_df, is.numeric)]
  
  if (length(exposure_cols) == 0) {
    stop("No exposure columns found after removing ID column '", id_col, "'")
  }
  
  if (ncol(numeric_df) == 0) {
    stop("No numeric exposure columns found in 'omic_features' after ",
         "removing ID column '", id_col, "'")
  }
  
  # Step 1: Cross-Sample Outlier Detection
  
  # detect outliers per feature across all samples
  sample_ids_all <- omic_features[[id_col]]
  
  # asks: is this sample's value unusual for this feature?
  sample_z        <- scale(numeric_df)   # samples x features, scaled per column
  sample_outliers <- abs(sample_z) > 3
  sample_outliers[is.na(sample_outliers)] <- FALSE
  
  # count outlier features per sample
  n_outliers_sample <- rowSums(sample_outliers, na.rm = TRUE)
  names(n_outliers_sample) <- sample_ids_all
  
  # max absolute z-score per sample
  max_abs_z_sample <- apply(abs(sample_z), 1, max, na.rm = TRUE)
  names(max_abs_z_sample) <- sample_ids_all
  
  sample_severity <- data.frame(
    sample     = sample_ids_all,
    n_outliers = n_outliers_sample,
    max_abs_z  = max_abs_z_sample,
    row.names  = NULL
  )
  sample_severity <- sample_severity[sample_severity$n_outliers > 0, ]
  sample_severity <- sample_severity[order(-sample_severity$max_abs_z), ]
  rownames(sample_severity) <- NULL
  
  cat("Outlier Detection (> 3 SD from feature mean across samples)\n")
  cat(nrow(sample_severity), "sample(s) with at least one outlier feature detected.\n")
  
  if (nrow(sample_severity) > 0) {
    cat("Top samples by outlier count:\n")
    print(head(sample_severity, 5))
    if (nrow(sample_severity) > 5) {
      cat("See `sample_severity` in the returned object for all results.\n")
    }
  }
  cat("\n")
  
  # Step 2: PCA - Variance Explained, Scree, Loadings, Batch Assessment
  
  # drop incomplete rows
  complete_rows <- complete.cases(numeric_df)
  pca_input <- numeric_df[complete_rows, ]
  
  cat("Samples used in PCA (complete cases):", nrow(pca_input),
      "out of", nrow(numeric_df), "\n")
  
  # check variance on those rows
  col_variances <- apply(pca_input, 2, var, na.rm = TRUE)
  pca_input <- pca_input[, col_variances > 0 & !is.na(col_variances), drop = FALSE]
  
  pca_result <- prcomp(pca_input, center = TRUE, scale. = TRUE)
  
  # variance explained table for top 5 PCs
  var_summary <- summary(pca_result)$importance
  n_pcs_available <- ncol(pca_result$rotation)
  
  # show up to 5 or less if necessary
  pca_variance <- data.frame(
    PC                  = colnames(var_summary),
    proportion_variance = round(var_summary["Proportion of Variance", ], 4),
    cumulative_variance = round(var_summary["Cumulative Proportion", ], 4)
  )
  n_pcs_variance <- min(5, n_pcs_available)
  pca_variance   <- head(pca_variance, n_pcs_variance)
  
  cat("\nVariance Explained by Top", n_pcs_variance, "Principal Components:\n")
  print(pca_variance)
  
  # up to top 10 absolute loadings per PC, for up to top 5 PCs
  n_pcs_show <- min(5, n_pcs_available)
  top_n_loadings <- 10
  loadings <- pca_result$rotation
  
  loading_table <- do.call(rbind, lapply(seq_len(n_pcs_show), function(i) {
    pc_loadings <- loadings[, i]
    n_top       <- min(top_n_loadings, nrow(loadings))
    top_idx <- order(abs(pc_loadings), decreasing = TRUE)[seq_len(n_top)]
    data.frame(
      PC      = paste0("PC", i),
      feature = rownames(loadings)[top_idx],
      loading = round(pc_loadings[top_idx], 4),
      row.names = NULL
    )
  }))
  rownames(loading_table) <- NULL
  
  cat("\nTop", top_n_loadings, "Absolute Loadings for Top", n_pcs_show, "PCs:\n")
  cat("Showing first 5 rows. Full table available in returned object.\n")
  print(head(loading_table, 5))
  
  n_pcs_label <- min(2, n_pcs_available)
  var_explained <- round(var_summary[2, seq_len(n_pcs_label)] * 100, 1)
  
  # batch setup and run ANOVA if batch is defined by user
  anova_pc1            <- NULL
  anova_pc2            <- NULL
  p_pc1                <- NULL
  p_pc2                <- NULL
  point_colors         <- "steelblue"
  batch_levels         <- NULL
  batch_colors_palette <- NULL
  
  if (!is.null(batch)) {
    batch_pca    <- as.factor(batch[complete_rows])
    batch_levels <- levels(batch_pca)
    
    # Okabe-Ito palette
    okabe_ito <- c(
      "#E69F00", "#56B4E9", "#009E73", "#F0E442",
      "#0072B2", "#D55E00", "#CC79A7", "#999999"
    )
    
    # fallback to hcl.colors if > 8 batches
    if (length(batch_levels) <= 8) {
      batch_colors_palette <- okabe_ito[seq_along(batch_levels)]
    } else {
      batch_colors_palette <- hcl.colors(length(batch_levels), palette = "Dark 3")
    }
    
    point_colors <- batch_colors_palette[match(batch_pca, batch_levels)]
    
    # build dataframe for ANOVA
    pca_df_batch <- data.frame(
      PC1   = pca_result$x[, 1],
      PC2   = pca_result$x[, 2],
      batch = batch_pca
    )
    
    # ANOVA: PC1 ~ batch
    anova_pc1 <- aov(PC1 ~ batch, data = pca_df_batch)
    p_pc1     <- summary(anova_pc1)[[1]][["Pr(>F)"]][1]
    
    # ANOVA: PC2 ~ batch
    anova_pc2 <- aov(PC2 ~ batch, data = pca_df_batch)
    p_pc2     <- summary(anova_pc2)[[1]][["Pr(>F)"]][1]
    
    cat("\nBatch Effect Assessment (ANOVA):\n")
    if (!is.na(p_pc1)) {
      if (p_pc1 < p_thresh) {
        cat("SIGNIFICANT batch effect on PC1 (p =", signif(p_pc1, 3), ")\n")
      } else {
        cat("No significant batch effect on PC1 (p =", signif(p_pc1, 3), ")\n")
      }
    }
    if (!is.na(p_pc2)) {
      if (p_pc2 < p_thresh) {
        cat("SIGNIFICANT batch effect on PC2 (p =", signif(p_pc2, 3), ")\n")
      } else {
        cat("No significant batch effect on PC2 (p =", signif(p_pc2, 3), ")\n")
      }
    }
  }
  
  if (!is.null(batch)) {
    
    # stacked boxplots of PC1 and PC2 by batch
    par(mfrow = c(2, 1), mar = c(4, 4, 3, 1))
    
    # PC1 boxplot
    boxplot(PC1 ~ batch, data = pca_df_batch,
            main  = paste0("PC1 by Batch (p = ", signif(p_pc1, 3), ")"),
            xlab  = "Batch",
            ylab  = "PC1",
            col   = batch_colors_palette,
            border = "black")
    
    stripchart(PC1 ~ batch, data = pca_df_batch,
               vertical = TRUE,
               method   = "jitter",
               add      = TRUE,
               pch      = 16,
               col      = "black",
               cex      = 0.6)
    
    # PC2 boxplot
    boxplot(PC2 ~ batch, data = pca_df_batch,
            main  = paste0("PC2 by Batch (p = ", signif(p_pc2, 3), ")"),
            xlab  = "Batch",
            ylab  = "PC2",
            col   = batch_colors_palette,
            border = "black")
    
    stripchart(PC2 ~ batch, data = pca_df_batch,
               vertical = TRUE,
               method   = "jitter",
               add      = TRUE,
               pch      = 16,
               col      = "black",
               cex      = 0.6)
  }
  
  # scree plot + PCA scatterplot
  par(mfrow = c(1, 2))
  
  n_pcs_scree <- min(15, n_pcs_available)
  
  barplot(var_summary["Proportion of Variance", seq_len(n_pcs_scree)] * 100,
          names.arg = colnames(var_summary)[seq_len(n_pcs_scree)],
          las  = 2,
          col  = "steelblue",
          main = "Scree Plot",
          ylab = "% Variance Explained")
  
  plot(pca_result$x[, 1], pca_result$x[, 2],
       col  = point_colors,
       pch  = 16,
       xlab = paste0("PC1 (", var_explained[1], "%)"),
       ylab = paste0("PC2 (", var_explained[2], "%)"),
       main = if (!is.null(batch)) "PCA (colored by batch)" else "PC1 vs PC2")
  
  # Step 3: Covariate Exploration
  if (!is.null(pheno) && !is.null(covariates)) {
    cat("\nCovariate Exploration\n")
    
    # align pheno to complete_rows
    pca_ids   <- omic_features[[id_col]][complete_rows]
    pheno_pca <- pheno[match(pca_ids, pheno[[id_col]]), ]
    
    # number of PCs to test — up to 5
    n_pcs_test <- min(n_pcs, n_pcs_available)
    pc_scores  <- as.data.frame(pca_result$x[, seq_len(n_pcs_test), drop = FALSE])
    
    # classify covariates as categorical or continuous
    n_unique_per_cov <- sapply(covariates, function(col) {
      length(unique(pheno_pca[[col]][!is.na(pheno_pca[[col]])]))
    })
    
    # covariate × PC association tests
    cat("Testing covariate-PC associations against", n_pcs_test,
        "principal component(s) (p <", p_thresh, ") ...\n")
    
    test_results <- do.call(rbind, lapply(covariates, function(cov) {
      cov_vals  <- pheno_pca[[cov]]
      is_factor <- n_unique_per_cov[cov] <= 10
      
      do.call(rbind, lapply(seq_len(n_pcs_test), function(pc) {
        pc_vals  <- pc_scores[[pc]]
        complete <- is.finite(pc_vals) & !is.na(cov_vals)
        if (sum(complete) < 10) return(NULL)
        
        y <- pc_vals[complete]
        x <- cov_vals[complete]
        
        tryCatch({
          if (is_factor) {
            fit   <- lm(y ~ as.factor(x))
            p_val <- anova(fit)$`Pr(>F)`[1]
          } else {
            fit   <- lm(y ~ x)
            p_val <- summary(fit)$coefficients[2, "Pr(>|t|)"]
          }
          data.frame(
            covariate = cov,
            PC        = paste0("PC", pc),
            p_value   = p_val,
            type      = if (is_factor) "categorical" else "continuous",
            row.names = NULL
          )
        }, error = function(e) NULL)
      }))
    }))
    
    # guard: no tests could be run
    if (is.null(test_results) || nrow(test_results) == 0) {
      cat("No covariate-PC associations could be tested (all tests failed",
          "or had fewer than 10 complete cases) -- skipping.\n")
    } else {
      
      # p-val for each covariate × PC tests
      test_results$significant <- test_results$p_value < p_thresh
      test_results             <- test_results[order(test_results$p_value), ]
      rownames(test_results)   <- NULL
      
      # only summarize covariates that have at least one test result
      tested_covs <- covariates[covariates %in% test_results$covariate]
      
      # internal summary used only to order heatmap rows (not returned)
      covariate_summary <- do.call(rbind, lapply(tested_covs, function(cov) {
        cov_results <- test_results[test_results$covariate == cov, ]
        
        # number of significantly associated PCs
        n_sig_pcs <- sum(cov_results$significant, na.rm = TRUE)
        
        # strongest PC with lowest p-value
        best_idx     <- which.min(cov_results$p_value)
        strongest_pc <- if (length(best_idx) > 0 &&
                            !is.na(cov_results$p_value[best_idx])) {
          cov_results$PC[best_idx]
        } else {
          NA_character_
        }
        
        # smallest p-value across all PCs
        min_p <- signif(min(cov_results$p_value, na.rm = TRUE), 3)
        
        data.frame(
          covariate       = cov,
          significant_PCs = n_sig_pcs,
          strongest_PC    = strongest_pc,
          min_p_value     = min_p,
          row.names       = NULL
        )
      }))
      
      # order by number of significant PCs then by min p-value
      covariate_summary <- covariate_summary[
        order(-covariate_summary$significant_PCs,
              covariate_summary$min_p_value), ]
      rownames(covariate_summary) <- NULL
      
      # heatmap of covariate × PC p-values
      pc_levels <- paste0("PC", seq_len(n_pcs_test))
      p_mat <- tapply(test_results$p_value,
                      list(factor(test_results$covariate,
                                  levels = covariate_summary$covariate),
                           factor(test_results$PC, levels = pc_levels)),
                      function(x) x[1])
      
      n_cov <- nrow(p_mat)
      z     <- t(p_mat[n_cov:1, , drop = FALSE])   # PCs on x, first covariate on top
      
      par(mfrow = c(1, 1),
          mar   = c(4, max(nchar(rownames(p_mat))) * 0.5 + 2, 3, 1))
      
      image(seq_len(n_pcs_test), seq_len(n_cov), z,
            col    = c("#9ecae1", "white"),
            breaks = c(0, p_thresh, 1),
            axes   = FALSE, xlab = "", ylab = "",
            main   = "Covariate-PC Association")
      
      axis(1, at = seq_len(n_pcs_test), labels = pc_levels, tick = FALSE)
      axis(2, at = seq_len(n_cov), labels = rev(rownames(p_mat)),
           las = 1, tick = FALSE)
      abline(h = seq(0.5, n_cov + 0.5), v = seq(0.5, n_pcs_test + 0.5),
             col = "grey80")
      box()
      
      text(rep(seq_len(n_pcs_test), n_cov),
           rep(seq_len(n_cov), each = n_pcs_test),
           labels = ifelse(is.na(z), "", formatC(z, format = "g", digits = 2)),
           cex = 0.8)
      
      cat("Covariate-PC association heatmap plotted",
          paste0("(shaded cells: p < ", p_thresh, ").\n"))
      
      message("\nNOTE: Association with the omic profile does not by itself ",
              "establish that a variable is a confounder or should be included ",
              "in an outcome model. Covariate selection should also consider ",
              "subject-matter knowledge and causal structure.\n")
    }
  }
  
  # Step 4: Correlation Blocks via Hierarchical Clustering
  if (run_correlation) {
    
    cat("\nComputing correlation matrix...\n")
    
    X <- as.matrix(numeric_df)
    
    # remove zero-variance columns before correlation
    col_vars      <- apply(X, 2, var, na.rm = TRUE)
    zero_var_cols <- sum(col_vars == 0 | is.na(col_vars))
    X <- X[, col_vars > 0 & !is.na(col_vars), drop = FALSE]
    
    if (zero_var_cols > 0) {
      cat(zero_var_cols, "column(s) with zero standard deviation removed",
          "before computing correlation matrix.\n")
    }
    
    n_feat     <- ncol(X)
    chunk_size <- 50
    n_chunks   <- ceiling(n_feat / chunk_size)
    
    cor_mat <- matrix(NA, n_feat, n_feat,
                      dimnames = list(colnames(X), colnames(X)))
    
    cor_progress <- txtProgressBar(min = 0, max = n_chunks, style = 3)
    
    for (c in seq_len(n_chunks)) {
      start_idx <- (c - 1) * chunk_size + 1
      end_idx   <- min(c * chunk_size, n_feat)
      col_idx   <- start_idx:end_idx
      
      cor_mat[, col_idx] <- cor(
        X, X[, col_idx, drop = FALSE],
        use = "pairwise.complete.obs", method = "spearman"
      )
      
      setTxtProgressBar(cor_progress, c)
    }
    
    close(cor_progress)
    
    # check for any remaining NAs in the corr matrix
    na_cols   <- apply(cor_mat, 1, function(x) any(is.na(x)))
    n_na_cols <- sum(na_cols)
    
    if (n_na_cols > 0) {
      cat(n_na_cols, "column(s) produced NA correlations",
          "and were removed before clustering.\n")
      cor_mat <- cor_mat[!na_cols, !na_cols]
    }
    
    # convert correlation to distance, then cluster
    d  <- as.dist(1 - cor_mat)
    hc <- hclust(d, method = "complete")
    
    blocks <- cutree(hc, h = 1 - rho_thresh)
    block_df <- data.frame(
      feature = names(blocks),
      block   = as.integer(blocks)
    )
    
    block_sizes <- aggregate(feature ~ block, data = block_df, FUN = length)
    names(block_sizes) <- c("block", "n_features")
    block_sizes <- block_sizes[order(-block_sizes$n_features), ]
    
    keep_blocks <- block_sizes$block[block_sizes$n_features >= min_block_size]
    block_df$block_kept <- block_df$block %in% keep_blocks
    
    kept_blocks <- block_df[block_df$block_kept, ]
    kept_block_features <- lapply(split(kept_blocks$feature,
                                        kept_blocks$block), identity)
    kept_block_summary <- data.frame(
      block      = names(kept_block_features),
      n_features = as.integer(sapply(kept_block_features, length)),
      row.names  = NULL
    )
    kept_block_summary <- kept_block_summary[order(-kept_block_summary$n_features), ]
    rownames(kept_block_summary) <- NULL
    
    if (nrow(kept_block_summary) == 0) {
      cat("\nNo correlation blocks detected meeting the specified criteria ",
          "(rho >=", rho_thresh, ", min size", min_block_size, ").\n")
    } else {
      cat("\nCorrelation Blocks (rho >=", rho_thresh, ", min size",
          min_block_size, "):\n")
      cat("Showing first 5 of", nrow(kept_block_summary),
          "blocks. Full table available in returned object.\n")
      print(head(kept_block_summary, 5))
    }
  } else {
    cat("Correlation block detection skipped (run_correlation = FALSE).\n\n")
    kept_block_features <- list()
    kept_block_summary  <- data.frame()
  }
  
  invisible(list(
    sample_severity     = sample_severity,
    pca_result          = pca_result,
    pca_variance        = pca_variance,
    pca_loadings        = loading_table,
    anova_pc1           = anova_pc1,
    anova_pc2           = anova_pc2,
    p_value_pc1         = p_pc1,
    p_value_pc2         = p_pc2,
    correlation_blocks  = kept_block_features,
    correlation_summary = kept_block_summary
  ))
  
}