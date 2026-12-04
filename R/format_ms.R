#' Reformat Mass Spectrometry Feature Data
#'
#' Transpose a mass spectrometry feature table from features in rows and samples
#' in columns to samples in rows and features in columns. Feature IDs must be
#' chosen explicitly: preserve an existing ID column or request generated IDs
#' with \code{feature_id_col = "none"}.
#'
#' @param data A data frame with one feature per row, numeric sample-measurement
#'   columns, and columns containing m/z and retention time.
#' @param feature_id_col Required. A single quoted column name containing the
#'   original feature IDs, for example \code{"id_number"} or
#'   \code{"feature_ID"}, or the exact reserved string \code{"none"} to generate
#'   sequential IDs. There is no default. Column names are matched exactly,
#'   including capitalization and spaces. \code{NULL}, \code{NA}, blank strings,
#'   and unknown column names produce informative errors. The string
#'   \code{"none"} is reserved and cannot select an input column of that name.
#'   Supplied IDs must be nonmissing, nonblank, and unique. Their column is
#'   automatically retained as feature metadata and excluded from samples.
#' @param mz_col Optional single column name containing m/z. When \code{NULL},
#'   the function identifies a unique column using common names such as
#'   \code{"mz"}, \code{"m/z"}, \code{"m.z"}, \code{"m_z"},
#'   \code{"mass_to_charge"}, \code{"mass.to.charge"}, or
#'   \code{"mass-to-charge"}. Specify the name if automatic identification fails.
#' @param time_col Optional single column name containing retention time.
#'   When \code{NULL}, the function identifies a unique column using common
#'   names such as \code{"time"}, \code{"rt"}, \code{"retention_time"},
#'   \code{"retention.time"}, \code{"retention time"}, or
#'   \code{"retention-time"}. Specify other names, such as \code{"rtime"},
#'   explicitly.
#' @param metadata_cols Optional character vector of additional feature-level
#'   metadata columns, such as annotations, adducts, or molecular formulas.
#'   These are retained in the feature key and excluded from sample columns.
#'   The m/z, retention-time, and selected feature-ID columns are retained
#'   automatically. Default: \code{NULL}.
#' @param sample_cols Optional character vector naming the numeric measurement
#'   columns. With \code{NULL}, all columns other than the selected m/z,
#'   retention-time, feature-ID, and metadata columns are treated as samples.
#' @param feature_prefix Single nonblank string used only when
#'   \code{feature_id_col = "none"}. The default \code{"F"} generates
#'   \code{"F000001"}, \code{"F000002"}, and so on. This argument is ignored
#'   when existing feature IDs are used; it is not added to those IDs.
#' @param ID_col Single nonempty string naming the sample-ID column in the
#'   returned data. Sample IDs come from the input sample column names.
#'   Default: \code{"sample_id"}.
#'
#' @details
#' \strong{Preserving IDs:} Set \code{feature_id_col} to the original ID column
#' name. Character IDs are preserved exactly, including gaps, punctuation,
#' and existing zero padding. Numeric IDs and factor labels are converted to
#' character strings. No IDs are renumbered or repaired. Row names are not
#' used as feature IDs. Missing or blank IDs produce an error identifying row
#' positions; duplicate IDs produce an error with example duplicated values.
#' Correct the source IDs before rerunning the function.
#'
#' \strong{Generating IDs:} Explicitly set \code{feature_id_col = "none"}.
#' The function generates IDs from positions 1 through \code{nrow(data)} in
#' the input row order, not from row-name values. Generated IDs are not stable
#' across separately reordered or filtered input tables. If an unused original
#' ID column remains in the input, include it in \code{metadata_cols} or
#' explicitly select \code{sample_cols} so it is not treated as a sample.
#'
#' A console message reports whether existing IDs are used or sequential IDs
#' are generated. The same IDs are used for the output measurement columns,
#' the \code{feature_id} field of the feature key, and the returned
#' \code{feature_ids} vector. If the source ID column is already named
#' \code{"feature_id"}, that field appears only once in the feature key.
#'
#' m/z and retention time are returned in feature-key columns named
#' \code{mz} and \code{time}. The original ID column and additional metadata
#' are retained. Measurements are transposed without quality-control
#' filtering, imputation, normalization, or transformation.
#'
#' \strong{Compatibility:} Every call must now explicitly supply
#' \code{feature_id_col}, which is the second argument. Update older calls,
#' including positional calls; use named arguments for clarity. Supplying
#' an ID column only in \code{metadata_cols} does not select it as the feature ID.
#'
#' @return A named list containing:
#' \describe{
#'   \item{data}{A data frame with samples in rows, feature measurements in
#'     columns, and a first sample-ID column named by \code{ID_col}.}
#'   \item{feature_key}{A data frame with \code{feature_id}, \code{mz},
#'     \code{time}, and retained feature metadata.}
#'   \item{sample_ids}{A character vector of sample IDs.}
#'   \item{feature_ids}{A character vector of preserved or generated feature IDs.}
#' }
#'
#' @examples
#' # Existing IDs, including a gap, are preserved exactly.
#' example_data <- data.frame(
#'   id_number = c("F15074", "F15076", "F15080"),
#'   mz = c(101.23, 342.18, 455.21),
#'   rt = c(2.31, 5.72, 8.44),
#'   Sample_1 = c(100, 50, 210),
#'   Sample_2 = c(120, 45, 195)
#' )
#'
#' formatted <- format_ms(example_data, feature_id_col = "id_number")
#' formatted$data
#' formatted$feature_key
#'
#' # If the core supplies no feature IDs, request generation explicitly.
#' no_ids <- example_data[, setdiff(names(example_data), "id_number")]
#' generated <- format_ms(no_ids, feature_id_col = "none")
#' generated$feature_ids
#'
#' # Other annotations remain feature metadata, not sample measurements.
#' example_data$annotation <- c("Unknown", "Metabolite A", "Unknown")
#' annotated <- format_ms(
#'   example_data,
#'   feature_id_col = "id_number",
#'   mz_col = "mz",
#'   time_col = "rt",
#'   metadata_cols = "annotation"
#' )
#'
#' @export

format_ms <- function(data,
                      feature_id_col,
                      mz_col = NULL,
                      time_col = NULL,
                      metadata_cols = NULL,
                      sample_cols = NULL,
                      feature_prefix = "F",
                      ID_col = "sample_id") {

  # 1. Check input and require an explicit feature-ID choice.
  if (missing(feature_id_col)) {
    stop(
      "'feature_id_col' is required. Specify the feature ID column name, ",
      "e.g., feature_id_col = \"id_number\", or use feature_id_col = \"none\" ",
      "to generate sequential IDs from input row order.",
      call. = FALSE
    )
  }
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame.", call. = FALSE)
  }
  if (is.null(feature_id_col)) {
    stop(
      "'feature_id_col' cannot be NULL. Check the feature ID column name ",
      "and supply it as a quoted string, or explicitly use ",
      "feature_id_col = \"none\" if no feature IDs are available.",
      call. = FALSE
    )
  }
  if (!is.character(feature_id_col) || length(feature_id_col) != 1L ||
      !is.null(dim(feature_id_col))) {
    stop(
      "'feature_id_col' must be one quoted column name or the string \"none\". ",
      "Check the feature ID column name in names(data); do not pass ",
      "the column's values or multiple names.",
      call. = FALSE
    )
  }
  if (is.na(feature_id_col) || trimws(feature_id_col) == "") {
    stop(
      "'feature_id_col' is missing or blank. Check the feature ID column ",
      "name in names(data) and supply that name, or explicitly use ",
      "feature_id_col = \"none\" to generate IDs.",
      call. = FALSE
    )
  }
  generate_ids <- feature_id_col == "none"
  if (!generate_ids) {
    if (!feature_id_col %in% names(data)) {
      stop(
        "Feature ID column '", feature_id_col, "' was not found in 'data'. ",
        "Check the column name in names(data), including spelling, ",
        "capitalization, and spaces. Use feature_id_col = \"none\" only ",
        "if you want to generate new IDs.",
        call. = FALSE
      )
    }
    if (sum(names(data) == feature_id_col) > 1L) {
      stop(
        "More than one column is named '", feature_id_col, "'. ",
        "Give the input columns unique names and specify the intended ",
        "feature ID column.",
        call. = FALSE
      )
    }
  }

  if (!is.null(mz_col)) {
    if (length(mz_col) != 1 || !is.character(mz_col) ||
        is.na(mz_col) || mz_col == "") {
      stop("'mz_col' must be a single non-empty character string.")
    }
    if (!mz_col %in% names(data)) {
      stop("The column specified in 'mz_col' was not found in 'data'.")
    }
  }

  if (!is.null(time_col)) {
    if (length(time_col) != 1 || !is.character(time_col) ||
        is.na(time_col) || time_col == "") {
      stop("'time_col' must be a single non-empty character string.")
    }
    if (!time_col %in% names(data)) {
      stop("The column specified in 'time_col' was not found in 'data'.")
    }
  }

  if (!is.null(metadata_cols)) {
    if (!is.character(metadata_cols)) {
      stop("'metadata_cols' must be a character vector of column names.")
    }
    missing_metadata <- setdiff(metadata_cols, names(data))
    if (length(missing_metadata) > 0) {
      stop(
        "The following 'metadata_cols' were not found in 'data': ",
        paste(missing_metadata, collapse = ", ")
      )
    }
    metadata_cols <- unique(metadata_cols)
  }

  if (!is.null(sample_cols)) {
    if (!is.character(sample_cols)) {
      stop("'sample_cols' must be a character vector of column names.")
    }
    missing_samples <- setdiff(sample_cols, names(data))
    if (length(missing_samples) > 0) {
      stop(
        "The following 'sample_cols' were not found in 'data': ",
        paste(missing_samples, collapse = ", ")
      )
    }
    sample_cols <- unique(sample_cols)
  }

  if (generate_ids && (length(feature_prefix) != 1 ||
      !is.character(feature_prefix) || is.na(feature_prefix) ||
      trimws(feature_prefix) == "")) {
    stop(
      "'feature_prefix' must be one nonblank string when ",
      "feature_id_col = \"none\" (for example, feature_prefix = \"F\").",
      call. = FALSE
    )
  }

  if (length(ID_col) != 1 || !is.character(ID_col) ||
      is.na(ID_col) || ID_col == "") {
    stop("'ID_col' must be a single non-empty character string.")
  }



  # 2. Identify m/z column
  if (is.null(mz_col)) {
    mz_names <- c(
      "mz", "m/z", "m.z", "m_z",
      "mass_to_charge", "mass.to.charge",
      "mass-to-charge"
    )

    mz_match <- which(tolower(names(data)) %in% tolower(mz_names))

    if (length(mz_match) == 1) {
      mz_col <- names(data)[mz_match]
    } else if (length(mz_match) == 0) {
      stop(
        "Could not identify the m/z column automatically. ",
        "Specify it using 'mz_col'."
      )
    } else {
      stop(
        "Multiple possible m/z columns were identified: ",
        paste(names(data)[mz_match], collapse = ", "),
        ". Specify the correct column using 'mz_col'."
      )
    }
  }



  # 3. Identify retention-time column
  if (is.null(time_col)) {
    time_names <- c(
      "time", "rt",
      "retention_time", "retention.time",
      "retention time", "retention-time"
    )

    time_match <- which(tolower(names(data)) %in% tolower(time_names))

    if (length(time_match) == 1) {
      time_col <- names(data)[time_match]
    } else if (length(time_match) == 0) {
      stop(
        "Could not identify the retention-time column automatically. ",
        "Specify it using 'time_col'."
      )
    } else {
      stop(
        "Multiple possible retention-time columns were identified: ",
        paste(names(data)[time_match], collapse = ", "),
        ". Specify the correct column using 'time_col'."
      )
    }
  }



  # 4. Identify feature metadata and sample columns.
  if (!generate_ids) {
    if (feature_id_col %in% c(mz_col, time_col)) {
      stop(
        "The feature ID column '", feature_id_col, "' is also specified ",
        "as an m/z or retention-time column. Check feature_id_col, mz_col, ",
        "and time_col; these must identify different columns.",
        call. = FALSE
      )
    }
    metadata_cols <- unique(c(metadata_cols, feature_id_col))
  }

  metadata_cols <- setdiff(metadata_cols, c(mz_col, time_col))

  feature_key_cols <- c(
    mz_col,
    time_col,
    metadata_cols
  )

  if (is.null(sample_cols)) {
    sample_cols <- setdiff(
      names(data),
      feature_key_cols
    )
  } else {
    overlap <- intersect(
      sample_cols,
      feature_key_cols
    )

    if (length(overlap) > 0) {
      stop(
        "The following columns were specified as both sample and ",
        "feature metadata columns: ",
        paste(overlap, collapse = ", ")
      )
    }
  }

  if (length(sample_cols) == 0) {
    stop("No sample columns were identified.")
  }

  non_numeric_samples <- sample_cols[
    !vapply(data[sample_cols], is.numeric, logical(1))
  ]

  if (length(non_numeric_samples) > 0) {
    stop(
      "All sample measurement columns must be numeric. ",
      "The following columns are not numeric: ",
      paste(non_numeric_samples, collapse = ", ")
    )
  }

  if (anyDuplicated(sample_cols)) {
    stop("Sample column names must be unique.")
  }


  # 5. Preserve original IDs or generate them only for the explicit "none" choice.
  n_features <- nrow(data)
  if (n_features == 0L) {
    stop("'data' contains no feature rows to format.", call. = FALSE)
  }

  if (generate_ids) {
    feature_ids <- paste0(
      feature_prefix,
      sprintf("%06d", seq_len(n_features))
    )
    id_message <- paste0(
      "No existing feature IDs specified (feature_id_col = \"none\"). ",
      "Generating sequential feature IDs from input row order."
    )
  } else {
    original_ids <- data[[feature_id_col]]
    if (!(is.character(original_ids) || is.numeric(original_ids) ||
          is.factor(original_ids)) || !is.null(dim(original_ids))) {
      stop(
        "Feature ID column '", feature_id_col, "' must contain a character, ",
        "numeric, or factor vector. Check that you selected the ID column ",
        "and that it contains one ID per feature row.",
        call. = FALSE
      )
    }
    feature_ids <- as.character(original_ids)
    bad_rows <- which(is.na(original_ids) | is.na(feature_ids) |
                      trimws(feature_ids) == "")
    if (length(bad_rows) > 0L) {
      stop(
        "Feature ID column '", feature_id_col, "' contains ",
        length(bad_rows), " missing or blank feature ID(s). Row(s): ",
        paste(utils::head(bad_rows, 10L), collapse = ", "),
        if (length(bad_rows) > 10L) ", ..." else "", ". ",
        "Check the ID column and correct these values before formatting.",
        call. = FALSE
      )
    }
    if (anyDuplicated(feature_ids)) {
      duplicates <- unique(feature_ids[duplicated(feature_ids)])
      stop(
        "Feature ID column '", feature_id_col, "' contains duplicated ",
        "feature IDs (", length(duplicates), " distinct duplicated ID(s)). ",
        "Examples: ",
        paste(encodeString(utils::head(duplicates, 5L), quote = '\"'),
              collapse = ", "), ". ",
        "Check the ID column or resolve the duplicates before formatting; ",
        "each feature must have a unique ID.",
        call. = FALSE
      )
    }
    id_message <- paste0("Using existing feature IDs from column '",
                         feature_id_col, "'.")
  }
  if (ID_col %in% feature_ids) {
    stop(
      "Feature ID '", ID_col, "' conflicts with the output sample ID ",
      "column name. Set ID_col to a different sample-column name ",
      "(for example, ID_col = \"sample_name\") to preserve the feature ID.",
      call. = FALSE
    )
  }

  # 6. Create feature metadata
  # Avoid duplicating the output field if the source ID column is feature_id.
  retained_key_cols <- feature_key_cols
  if (identical(feature_id_col, "feature_id")) {
    retained_key_cols <- setdiff(retained_key_cols, "feature_id")
  }
  feature_key <- data.frame(
    feature_id = feature_ids,
    data[retained_key_cols],
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  names(feature_key)[
    names(feature_key) == mz_col
  ] <- "mz"

  names(feature_key)[
    names(feature_key) == time_col
  ] <- "time"


  # 7. Transpose feature matrix
  measurement_matrix <- as.matrix(
    data[sample_cols]
  )

  formatted_matrix <- t(
    measurement_matrix
  )

  colnames(formatted_matrix) <- feature_ids


  # 8. Create analysis-ready data
  formatted_data <- data.frame(
    sample_id = sample_cols,
    formatted_matrix,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  names(formatted_data)[1] <- ID_col
  rownames(formatted_data) <- NULL

  # 9. Report the ID choice and formatting summary.
  message(id_message)
  cat(
    "format_ms() completed\n",
    "  Samples: ", length(sample_cols), "\n",
    "  Features: ", n_features, "\n",
    "  Feature metadata columns: ", length(feature_key_cols), "\n",
    sep = ""
  )

  # 10. Return results
  output <- list(
    data = formatted_data,
    feature_key = feature_key,
    sample_ids = sample_cols,
    feature_ids = feature_ids
  )

  return(output)
}
