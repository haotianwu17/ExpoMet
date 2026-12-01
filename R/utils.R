# Internal helper: find the coefficient names belonging to a variable.
#
# Uses the model's term structure instead of regex on coefficient names, so
# "c1" never matches "c10", and names like "factor(Sex)" work. Returns the
# interaction coefficients if the variable appears in an interaction term,
# otherwise its main-effect coefficient(s) (one per level for factors).
# Works with glm, lme4 (lmer/glmer) and survival::coxph models.

get_coef_names <- function(model, var) {
  tt        <- terms(model)
  factors   <- attr(tt, "factors")
  term_ord  <- attr(tt, "order")
  term_labs <- attr(tt, "term.labels")

  var_rows <- gsub("`", "", rownames(factors))
  row_idx  <- match(var, var_rows)
  if (is.na(row_idx)) return(character(0))

  involves <- factors[row_idx, ] > 0

  # interaction terms are returned, otherwise use the main effect
  target_terms <- term_labs[involves & term_ord > 1]
  if (length(target_terms) == 0) {
    target_terms <- term_labs[involves & term_ord == 1]
  }

  # map terms to coefficient names
  mm       <- model.matrix(model)
  term_idx <- attr(mm, "assign")
  colnames(mm)[term_idx %in% match(target_terms, term_labs)]
}
