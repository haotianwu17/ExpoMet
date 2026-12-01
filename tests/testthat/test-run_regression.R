# Tests the function run_regression

run_reg <- function(...) {
  args <- modifyList(list(
    formula = omic_features ~ TCE_Exp_Conc + Age + BMI,
    pheno = feature_metadata, omic_features = feature_data_imputed,
    id_col = "sample_id", family = "gaussian",
    progress_bar = FALSE, plot = FALSE
  ), list(...))
  quiet(do.call(run_regression, args))
}

test_that("run_regression returns expected structure", {
  fit <- run_reg()
  expect_type(fit, "list")
  expect_true("results" %in% names(fit))
  expect_true(all(c("variable", "term", "estimate", "std_error",
                    "lcl", "ucl", "p_value", "fdr") %in% names(fit$results)))
})

test_that("run_regression estimates match glm for one feature", {
  fit  <- run_reg()
  feat <- setdiff(names(feature_data_imputed), "sample_id")[1]
  df   <- merge(feature_metadata, feature_data_imputed, by = "sample_id")
  ref  <- coef(summary(glm(
    as.formula(paste(feat, "~ TCE_Exp_Conc + Age + BMI")), data = df
  )))["TCE_Exp_Conc", ]
  
  row <- fit$results[fit$results$variable == feat, ]
  expect_equal(row$estimate,  ref[["Estimate"]],   tolerance = 1e-8)
  expect_equal(row$std_error, ref[["Std. Error"]], tolerance = 1e-8)
  expect_equal(row$p_value,   ref[["Pr(>|t|)"]],   tolerance = 1e-8)
})

test_that("run_regression applies BH correction", {
  fit <- run_reg()
  expect_equal(fit$results$fdr, p.adjust(fit$results$p_value, "BH"))
})

test_that("run_regression supports feature-as-predictor orientation", {
  fit <- run_reg(formula = Age ~ omic_features + BMI)
  expect_equal(nrow(fit$results), ncol(feature_data_imputed) - 1)
})

test_that("run_regression errors with information on bad input", {
  expect_error(run_reg(formula = Age ~ BMI), "omic_features")
  expect_error(run_reg(id_col = "not_a_column"), "not found")
})