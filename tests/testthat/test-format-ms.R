# Run standalone: Rscript test_format_ms.R /path/to/format_ms_preserve_ids.R
# In an installed ExpoMet package's tests directory, the package function is used.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0L) {
  source(args[[1L]])
} else {
  library(ExpoMet)
}

checks <- 0L
check <- function(label, code) {
  force(code)
  checks <<- checks + 1L
  cat("PASS:", label, "\n")
}

run_format <- function(...) {
  messages <- character()
  printed <- capture.output(
    value <- withCallingHandlers(
      format_ms(...),
      message = function(m) {
        messages <<- c(messages, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
  )
  list(value = value, messages = messages, printed = printed)
}

expect_error_text <- function(expr, fragments) {
  result <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(result, "error"))
  for (fragment in fragments) {
    stopifnot(grepl(fragment, conditionMessage(result), fixed = TRUE))
  }
  invisible(result)
}

input <- data.frame(
  id_number = c("F15074", "F15076", "F000009"),
  mz = c(101.23, 342.18, 455.21),
  rt = c(2.31, 5.72, 8.44),
  Sample_1 = c(100, 50, 210),
  Sample_2 = c(120, 45, 195),
  stringsAsFactors = FALSE
)
no_ids <- input[, setdiff(names(input), "id_number")]

check("feature_id_col is required and second", {
  stopifnot(names(formals(format_ms))[2L] == "feature_id_col")
  expect_error_text(format_ms(input), c("required", "id_number", '"none"'))
})

check("original IDs, measurements, metadata, and input are preserved", {
  before <- input
  result <- run_format(input, "id_number")
  out <- result$value
  stopifnot(
    identical(names(out$data), c("sample_id", input$id_number)),
    identical(out$feature_ids, input$id_number),
    identical(out$feature_key$feature_id, input$id_number),
    identical(out$feature_key$id_number, input$id_number),
    identical(out$sample_ids, c("Sample_1", "Sample_2")),
    identical(out$data$F15074, c(100, 120)),
    identical(out$data$F15076, c(50, 45)),
    identical(out$data$F000009, c(210, 195)),
    identical(out$feature_key$mz, input$mz),
    identical(out$feature_key$time, input$rt),
    identical(input, before),
    any(grepl("Using existing feature IDs from column 'id_number'", result$messages, fixed = TRUE))
  )
})

check("row reordering does not change original IDs or their measurements", {
  changed <- input[c(3L, 1L, 2L), ]
  out <- run_format(changed, "id_number")$value
  stopifnot(identical(out$feature_ids, c("F000009", "F15074", "F15076")),
            identical(out$data$F15076, c(50, 45)))
})

check("none generates IDs from row order and reports that choice", {
  changed <- no_ids
  rownames(changed) <- c("raw_99", "raw_2", "raw_700")
  result <- run_format(changed, "none")
  out <- result$value
  stopifnot(
    identical(out$feature_ids, c("F000001", "F000002", "F000003")),
    identical(out$data$F000002, c(50, 45)),
    identical(out$feature_key$feature_id, out$feature_ids),
    any(grepl("Generating sequential feature IDs from input row order", result$messages, fixed = TRUE))
  )
})

check("custom prefix applies only to generated IDs", {
  generated <- run_format(no_ids, "none", feature_prefix = "peak_")$value
  preserved <- run_format(input, "id_number", feature_prefix = "peak_")$value
  stopifnot(identical(generated$feature_ids, c("peak_000001", "peak_000002", "peak_000003")),
            identical(preserved$feature_ids, input$id_number))
  stopifnot(identical(run_format(input, "id_number", feature_prefix = NULL)$value$feature_ids,
                      input$id_number))
})

check("NULL is rejected with actionable guidance", {
  expect_error_text(format_ms(input, NULL), c("cannot be NULL", "Check", '"none"'))
})

check("blank and missing column arguments identify the problem", {
  for (name in c("", " \t", NA_character_)) {
    expect_error_text(format_ms(input, name), c("missing or blank", "Check", "names(data)"))
  }
})

check("unknown names, case mismatches, and extra spaces never trigger generation", {
  for (name in c("id_numbr", "ID_NUMBER", "id_number ", "None")) {
    expect_error_text(format_ms(input, name), c("was not found", "spelling", "capitalization", "spaces"))
  }
})

check("invalid argument types and multiple names are rejected", {
  for (value in list(1, TRUE, character(), c("id_number", "mz"), list("id_number"))) {
    expect_error_text(format_ms(input, value), c("one quoted column name", "Check"))
  }
})

check("duplicated IDs are reported with example values", {
  changed <- input
  changed$id_number[2L] <- "F15074"
  expect_error_text(format_ms(changed, "id_number"),
                    c("duplicated feature IDs", "F15074", "resolve the duplicates", "unique ID"))
})

check("missing and blank IDs report offending rows", {
  changed <- input
  changed$id_number[2L] <- NA_character_
  changed$id_number[3L] <- " \t"
  expect_error_text(format_ms(changed, "id_number"),
                    c("2 missing or blank", "2, 3", "correct these values"))
})

check("factor labels and numeric IDs are supported and excluded from samples", {
  changed <- input
  changed$id_number <- factor(changed$id_number)
  stopifnot(identical(run_format(changed, "id_number")$value$feature_ids, input$id_number))
  changed$id_number <- c(15074, 15076, 15080)
  out <- run_format(changed, "id_number")$value
  stopifnot(identical(out$feature_ids, c("15074", "15076", "15080")),
            identical(out$sample_ids, c("Sample_1", "Sample_2")))
})

check("IDs with punctuation and spaces are not repaired", {
  changed <- input
  changed$id_number <- c("raw-1", "raw 3", "0010")
  out <- run_format(changed, "id_number")$value
  stopifnot(identical(names(out$data)[-1L], changed$id_number))
})

check("a source column named feature_id appears once in the key", {
  changed <- input
  names(changed)[1L] <- "feature_id"
  out <- run_format(changed, "feature_id")$value
  stopifnot(sum(names(out$feature_key) == "feature_id") == 1L,
            identical(out$feature_key$feature_id, input$id_number))
})

check("duplicate source column names are rejected clearly", {
  changed <- input
  names(changed)[2L] <- "id_number"
  expect_error_text(format_ms(changed, "id_number"),
                    c("More than one column", "unique names"))
})

check("unsupported ID columns explain the expected contents", {
  changed <- input
  changed$id_number <- I(list("a", "b", "c"))
  expect_error_text(format_ms(changed, "id_number"),
                    c("character, numeric, or factor", "one ID per feature row"))
})

check("sample-ID name conflicts can be resolved without changing feature IDs", {
  changed <- input
  changed$id_number[1L] <- "sample_id"
  expect_error_text(format_ms(changed, "id_number"),
                    c("conflicts", "Set ID_col"))
  out <- run_format(changed, "id_number", ID_col = "sample_name")$value
  stopifnot(names(out$data)[1L] == "sample_name",
            identical(out$feature_ids, changed$id_number))
})

check("m/z and time cannot be selected as the ID field", {
  expect_error_text(format_ms(no_ids, "mz"), c("different columns", "feature_id_col"))
})

check("extra annotations and selected samples remain aligned", {
  changed <- input
  changed$annotation <- c("A", "B", "C")
  out <- run_format(changed, "id_number", metadata_cols = "annotation",
                    sample_cols = "Sample_2")$value
  stopifnot(nrow(out$data) == 1L, out$data$F15076 == 45,
            identical(out$feature_key$annotation, c("A", "B", "C")))
})

check("single-feature inputs retain their dimensions and ID", {
  out <- run_format(input[2L, ], "id_number")$value
  stopifnot(identical(dim(out$data), c(2L, 2L)),
            identical(out$feature_ids, "F15076"),
            identical(out$data$F15076, c(50, 45)))
})

check("zero-row inputs and blank generation prefixes explain the problem", {
  expect_error_text(format_ms(input[FALSE, ], "id_number"), "no feature rows")
  expect_error_text(format_ms(no_ids, "none", feature_prefix = ""),
                    c("feature_prefix", "nonblank"))
})

cat("All", checks, "checks passed.\n")
