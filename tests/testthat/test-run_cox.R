# Tests the function run_cox

test_that("run_cox matches coxph for one feature and applies BH", {
  skip_if_not_installed("survival")
  
  fit <- quiet(run_cox(
    Surv(time_to_event, event) ~ omic_features + Age + BMI,
    cox_pheno_example, transform_example,
    id_col = "sample_id", progress_bar = FALSE, plot = FALSE
  ))
  
  feat <- setdiff(names(transform_example), "sample_id")[1]
  df   <- merge(cox_pheno_example, transform_example, by = "sample_id")
  ref_model <- survival::coxph(
    as.formula(paste("survival::Surv(time_to_event, event) ~", feat, "+ Age + BMI")),
    data = df, ties = "efron"
  )
  ref <- summary(ref_model)$coefficients[feat, ]
  
  row <- fit$results[fit$results$variable == feat, ]
  expect_equal(row$estimate,     ref[["coef"]],     tolerance = 1e-6)
  expect_equal(row$std_error,    ref[["se(coef)"]], tolerance = 1e-6)
  expect_equal(row$p_value,      ref[["Pr(>|z|)"]], tolerance = 1e-6)
  expect_equal(row$hazard_ratio, exp(row$estimate))
  
  expect_equal(fit$results$fdr, p.adjust(fit$results$p_value, "BH"))
})