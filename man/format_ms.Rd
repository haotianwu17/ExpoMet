% Generated from the roxygen comments in R/format_ms.R.
\name{format_ms}
\alias{format_ms}
\title{Reformat Mass Spectrometry Feature Data}
\usage{
format_ms(
  data,
  feature_id_col,
  mz_col = NULL,
  time_col = NULL,
  metadata_cols = NULL,
  sample_cols = NULL,
  feature_prefix = "F",
  ID_col = "sample_id"
)
}
\arguments{
\item{data}{A data frame with one feature per row, numeric sample-measurement
  columns, and columns containing m/z and retention time.}

\item{feature_id_col}{Required. A single quoted column name containing the
  original feature IDs, for example \code{"id_number"} or
  \code{"feature_ID"}, or the exact reserved string \code{"none"} to generate
  sequential IDs. There is no default. Column names are matched exactly,
  including capitalization and spaces. \code{NULL}, \code{NA}, blank strings,
  and unknown column names produce informative errors. The string
  \code{"none"} is reserved and cannot select an input column of that name.
  Supplied IDs must be nonmissing, nonblank, and unique. Their column is
  automatically retained as feature metadata and excluded from samples.}

\item{mz_col}{Optional single column name containing m/z. When \code{NULL},
  the function identifies a unique column using common names such as
  \code{"mz"}, \code{"m/z"}, \code{"m.z"}, \code{"m_z"},
  \code{"mass_to_charge"}, \code{"mass.to.charge"}, or
  \code{"mass-to-charge"}. Specify the name if automatic identification fails.}

\item{time_col}{Optional single column name containing retention time.
  When \code{NULL}, the function identifies a unique column using common
  names such as \code{"time"}, \code{"rt"}, \code{"retention_time"},
  \code{"retention.time"}, \code{"retention time"}, or
  \code{"retention-time"}. Specify other names, such as \code{"rtime"},
  explicitly.}

\item{metadata_cols}{Optional character vector of additional feature-level
  metadata columns, such as annotations, adducts, or molecular formulas.
  These are retained in the feature key and excluded from sample columns.
  The m/z, retention-time, and selected feature-ID columns are retained
  automatically. Default: \code{NULL}.}

\item{sample_cols}{Optional character vector naming the numeric measurement
  columns. With \code{NULL}, all columns other than the selected m/z,
  retention-time, feature-ID, and metadata columns are treated as samples.}

\item{feature_prefix}{Single nonblank string used only when
  \code{feature_id_col = "none"}. The default \code{"F"} generates
  \code{"F000001"}, \code{"F000002"}, and so on. This argument is ignored
  when existing feature IDs are used; it is not added to those IDs.}

\item{ID_col}{Single nonempty string naming the sample-ID column in the
  returned data. Sample IDs come from the input sample column names.
  Default: \code{"sample_id"}.}
}
\value{
A named list containing:
\describe{
  \item{data}{A data frame with samples in rows, feature measurements in
    columns, and a first sample-ID column named by \code{ID_col}.}
  \item{feature_key}{A data frame with \code{feature_id}, \code{mz},
    \code{time}, and retained feature metadata.}
  \item{sample_ids}{A character vector of sample IDs.}
  \item{feature_ids}{A character vector of preserved or generated feature IDs.}
}
}
\description{
Transpose a mass spectrometry feature table from features in rows and samples
in columns to samples in rows and features in columns. Feature IDs must be
chosen explicitly: preserve an existing ID column or request generated IDs
with \code{feature_id_col = "none"}.
}
\details{
\strong{Preserving IDs:} Set \code{feature_id_col} to the original ID column
name. Character IDs are preserved exactly, including gaps, punctuation,
and existing zero padding. Numeric IDs and factor labels are converted to
character strings. No IDs are renumbered or repaired. Row names are not
used as feature IDs. Missing or blank IDs produce an error identifying row
positions; duplicate IDs produce an error with example duplicated values.
Correct the source IDs before rerunning the function.

\strong{Generating IDs:} Explicitly set \code{feature_id_col = "none"}.
The function generates IDs from positions 1 through \code{nrow(data)} in
the input row order, not from row-name values. Generated IDs are not stable
across separately reordered or filtered input tables. If an unused original
ID column remains in the input, include it in \code{metadata_cols} or
explicitly select \code{sample_cols} so it is not treated as a sample.

A console message reports whether existing IDs are used or sequential IDs
are generated. The same IDs are used for the output measurement columns,
the \code{feature_id} field of the feature key, and the returned
\code{feature_ids} vector. If the source ID column is already named
\code{"feature_id"}, that field appears only once in the feature key.

m/z and retention time are returned in feature-key columns named
\code{mz} and \code{time}. The original ID column and additional metadata
are retained. Measurements are transposed without quality-control
filtering, imputation, normalization, or transformation.

\strong{Compatibility:} Every call must now explicitly supply
\code{feature_id_col}, which is the second argument. Update older calls,
including positional calls; use named arguments for clarity. Supplying
an ID column only in \code{metadata_cols} does not select it as the feature ID.
}
\examples{
# Existing IDs, including a gap, are preserved exactly.
example_data <- data.frame(
  id_number = c("F15074", "F15076", "F15080"),
  mz = c(101.23, 342.18, 455.21),
  rt = c(2.31, 5.72, 8.44),
  Sample_1 = c(100, 50, 210),
  Sample_2 = c(120, 45, 195)
)

formatted <- format_ms(example_data, feature_id_col = "id_number")
formatted$data
formatted$feature_key

# If the core supplies no feature IDs, request generation explicitly.
no_ids <- example_data[, setdiff(names(example_data), "id_number")]
generated <- format_ms(no_ids, feature_id_col = "none")
generated$feature_ids

# Other annotations remain feature metadata, not sample measurements.
example_data$annotation <- c("Unknown", "Metabolite A", "Unknown")
annotated <- format_ms(
  example_data,
  feature_id_col = "id_number",
  mz_col = "mz",
  time_col = "rt",
  metadata_cols = "annotation"
)
}
