# Tests the function run_mixed

test_that("run_mixed matches lmer for one feature", {
  skip_if_not_installed("lme4")
  
  fit <- quiet(run_mixed(
    omic_features ~ TCE_Exp_Conc + Age + BMI + (1 | Batch),
    feature_metadata, feature_data_imputed,
    id_col = "sample_id", progress_bar = FALSE, plot = FALSE
  ))
  
  feat <- setdiff(names(feature_data_imputed), "sample_id")[1]
  df   <- merge(feature_metadata, feature_data_imputed, by = "sample_id")
  ref_model <- lme4::lmer(
    as.formula(paste(feat, "~ TCE_Exp_Conc + Age + BMI + (1 | Batch)")),
    data = df
  )
  ref <- coef(summary(ref_model))["TCE_Exp_Conc", ]
  
  # p-value = Wald t with residual df (n - number of fixed effects)
  df_resid <- stats::nobs(ref_model) - length(lme4::fixef(ref_model))
  ref_p    <- 2 * stats::pt(-abs(ref[["t value"]]), df = df_resid)
  
  row <- fit$results[fit$results$variable == feat, ]
  expect_equal(row$estimate,  ref[["Estimate"]],   tolerance = 1e-6)
  expect_equal(row$std_error, ref[["Std. Error"]], tolerance = 1e-6)
  expect_equal(row$p_value,   ref_p,               tolerance = 1e-6)
})

test_that("run_mixed applies BH correction", {
  skip_if_not_installed("lme4")
  
  fit <- quiet(run_mixed(
    omic_features ~ TCE_Exp_Conc + Age + BMI + (1 | Batch),
    feature_metadata, feature_data_imputed,
    id_col = "sample_id", progress_bar = FALSE, plot = FALSE
  ))
  expect_equal(fit$results$fdr, p.adjust(fit$results$p_value, "BH"))
  expect_equal(fit$results$significant, fit$results$fdr < 0.05)
})