# Tests the function run_category

test_that("zscore method matches manual score + glm", {
  cats <- test_categories()
  fit <- quiet(run_category(
    omic_features ~ TCE_Exp_Conc + Age + BMI,
    feature_metadata, feature_data_imputed,
    id_col = "sample_id", categories = cats,
    summary_method = "zscore", progress_bar = FALSE
  ))
  
  score <- rowMeans(scale(feature_data_imputed[, cats$lipids]), na.rm = TRUE)
  df  <- merge(feature_metadata,
               data.frame(sample_id = feature_data_imputed$sample_id, score = score),
               by = "sample_id")
  ref <- coef(summary(glm(score ~ TCE_Exp_Conc + Age + BMI, data = df)))
  
  row <- fit$results[fit$results$category == "lipids", ]
  expect_equal(row$estimate,  ref["TCE_Exp_Conc", "Estimate"],   tolerance = 1e-8)
  expect_equal(row$std_error, ref["TCE_Exp_Conc", "Std. Error"], tolerance = 1e-8)
  expect_equal(row$p_value,   ref["TCE_Exp_Conc", "Pr(>|t|)"],   tolerance = 1e-8)
})

test_that("pc1 method matches manual PCA + glm, with sign oriented", {
  cats <- test_categories()
  fit <- quiet(run_category(
    omic_features ~ TCE_Exp_Conc + Age + BMI,
    feature_metadata, feature_data_imputed,
    id_col = "sample_id", categories = cats,
    summary_method = "pc1", progress_bar = FALSE
  ))
  
  x   <- feature_data_imputed[, cats$lipids]
  pc1 <- prcomp(x, center = TRUE, scale. = TRUE)$x[, 1]
  if (cor(pc1, rowMeans(scale(x))) < 0) pc1 <- -pc1
  
  df  <- merge(feature_metadata,
               data.frame(sample_id = feature_data_imputed$sample_id, score = pc1),
               by = "sample_id")
  ref <- coef(summary(glm(score ~ TCE_Exp_Conc + Age + BMI, data = df)))
  
  row <- fit$results[fit$results$category == "lipids", ]
  expect_equal(row$estimate,  ref["TCE_Exp_Conc", "Estimate"],   tolerance = 1e-6)
  expect_equal(row$std_error, ref["TCE_Exp_Conc", "Std. Error"], tolerance = 1e-6)
  expect_equal(row$p_value,   ref["TCE_Exp_Conc", "Pr(>|t|)"],   tolerance = 1e-6)
})

test_that("run_category applies BH correction", {
  fit <- quiet(run_category(
    omic_features ~ TCE_Exp_Conc + Age + BMI,
    feature_metadata, feature_data_imputed,
    id_col = "sample_id", categories = test_categories(), progress_bar = FALSE
  ))
  expect_equal(fit$results$fdr, p.adjust(fit$results$p_value, "BH"))
  expect_equal(fit$results$significant, fit$results$fdr < 0.05)
})