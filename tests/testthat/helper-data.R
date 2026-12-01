# Shared setup between test that files

# run_category prints with cat()
quiet <- function(expr) {
  out <- NULL
  utils::capture.output(out <- suppressMessages(expr))
  out
}

test_categories <- function() {
  feats <- setdiff(names(feature_data_imputed), "sample_id")
  list(
    lipids        = feats[1:10],
    amino_acids   = feats[11:20],
    nucleic_acids = feats[21:30]
  )
}