# =============================================================================
# annotate_pgs_with_gwas.R
#
# Attach GWAS summary statistics to a polygenic score (PGS) weight file,
# aligning GWAS effect sizes and frequencies to the PGS effect alleles. For most
# use cases, filter the output on
# `usable & !ambiguous & (!freq_mismatch | is.na(freq_mismatch))`.
#
# Requires variant_match.R to be sourced first. All variant matching lives in
# match_variants(); this wrapper only re-expresses the GWAS statistics for the
# PGS effect allele.
#
# -----------------------------------------------------------------------------
# Direction-dependent statistics
#
# `gwas` must contain at least one effect column, as GWAS-SSF requires (beta,
# odds_ratio, hazard_ratio, or its z-score fallback). Wherever allele_flipped,
# each of the following that is present is re-expressed for the PGS effect
# allele:
#
#   beta, z_score             sign reversed
#   odds_ratio, hazard_ratio  inverted (1 / x)
#   ci_lower, ci_upper        bounds swapped, then each one reversed on the
#                             scale of the estimate the interval belongs to
#   effect_allele_frequency   1 - frequency (taken from match_variants())
#
# Every other GWAS column (standard_error, p_value, n, rsid, ...) is passed
# through unchanged with a gwas_ prefix. That is only right for columns that do
# not depend on which allele is the effect allele, so a direction-dependent
# column under any other name (a frequency in cases, say) is NOT aligned.
#
# Both ways of reversing a confidence interval reverse the order of its bounds,
# which is why they swap: [0.1, 0.3] for beta becomes [-0.3, -0.1], and
# [1.25, 2] for an odds ratio becomes [0.5, 0.8]. Which of the two applies
# depends on the estimate the interval belongs to, and a bare pair of numbers
# does not say which that is. The rule followed here is the GWAS Catalog's: its
# format documentation defines ci_lower and ci_upper as the interval for the
# odds ratio, so an interval is taken to belong to odds_ratio (or hazard_ratio)
# whenever the file has one, and to beta otherwise. Columns holding only missing
# values do not count, so an all-NA odds_ratio column (as in files that carry a
# column for every effect measure) does not claim an interval meant for beta.
#
# Getting the scale wrong would produce aligned intervals that are wrong but
# plausible-looking, so the choice is checked against the data. Limits of an
# interval on the ratio scale must be non-negative (a negative limit means the
# interval is on the log scale, and is an error), and intervals that do not
# contain the estimate they are taken to belong to are counted in a warning.
#
# Odds and hazard ratios themselves must be non-negative too, the same
# constraint GWAS-SSF's validator applies. A negative "ratio" is either a
# missing-data code or a log ratio in the wrong column, and inverting either one
# would be silently wrong. Zero is allowed, and inverts to Inf.
#
# -----------------------------------------------------------------------------
# Output QC columns from match_variants():
#   match_status, match_method, usable, palindromic, strand_flipped,
#   allele_flipped, ambiguous, freq_mismatch, freq_residual, pos_shift,
#   n_gwas_matches
#
# pos_shift is NUMERIC (signed base pairs, 0 unless the window rung fired), so
# select shifted rows with `pos_shift != 0` rather than treating it as a flag.
#
# match_method records which rung of the matching ladder resolved the row:
#   "exact" (verbatim alleles match at the exact position),
#   "trimmed" (parsimonious indel representations agree at the exact position),
#   "trimmed_window" (parsimonious indel representations agree within a window)
#
# Raw GWAS values at matched rows, for auditing the decision:
#   gwas_position_matched, gwas_effect_allele, gwas_other_allele, then whichever
#   of gwas_beta, gwas_z_score, gwas_odds_ratio, gwas_hazard_ratio,
#   gwas_ci_lower and gwas_ci_upper are present, then
#   gwas_effect_allele_frequency
#
# GWAS values aligned to the PGS effect allele, NA wherever `usable` is FALSE:
#   the same statistics with an _aligned suffix, in the same order, then
#   gwas_effect_allele_frequency_aligned
# =============================================================================
annotate_pgs_with_gwas <- function(pgs, gwas,
                                   indel_pos_tol       = 1,
                                   maf_ambig_thresh    = 0.08,
                                   freq_resid_thresh   = 0.15,
                                   freq_tie_tol        = 1e-8,
                                   unmatched_warn_frac = 0.5) {
  # The direction-dependent statistics, in output order. Signed statistics
  # change sign when the effect allele is reversed, and ratios are inverted.
  signed  <- c("beta", "z_score")
  ratios  <- c("odds_ratio", "hazard_ratio")
  stats   <- intersect(c(signed, ratios), names(gwas))
  ci_cols <- intersect(c("ci_lower", "ci_upper"), names(gwas))

  if (length(stats) == 0L)
    stop("gwas must contain at least one of beta, z_score, odds_ratio, or hazard_ratio.",
         call. = FALSE)
  # One limit on its own cannot be aligned: reversing an interval moves each
  # limit to the other's place, so the aligned value of one comes from the other.
  if (length(ci_cols) == 1L)
    stop(sprintf(paste0("gwas has %s but not %s. Confidence limits can only be ",
                        "aligned as a pair, so supply both or neither."),
                 ci_cols, setdiff(c("ci_lower", "ci_upper"), ci_cols)), call. = FALSE)

  for (col in c(stats, ci_cols))
    gwas[[col]] <- .vm_as_num(gwas[[col]], sprintf("gwas$%s", col))

  # Ratios, and the limits of an interval on the ratio scale, cannot be
  # negative (see the header).
  chk_nonneg <- function(x, what, hint) {
    bad <- !is.na(x) & x < 0
    if (any(bad))
      stop(sprintf("%s must be non-negative; found %d negative value(s) (minimum %.4g). %s",
                   what, sum(bad), min(x[bad]), hint), call. = FALSE)
    invisible(x)
  }
  for (col in intersect(ratios, stats))
    chk_nonneg(gwas[[col]], sprintf("gwas$%s", col),
               paste0("Log-scale values belong in beta, and missing-data codes such ",
                      "as -9 must be recoded to NA first."))

  # The estimate the confidence interval belongs to: the first ratio with any
  # data, else beta (see the header). NA when none of them has data, which is
  # only acceptable if the interval has none either.
  ci_ratio <- FALSE
  if (length(ci_cols) == 2L) {
    has_data <- function(col) col %in% names(gwas) && any(!is.na(gwas[[col]]))
    ci_of <- c(Filter(has_data, ratios), if (has_data("beta")) "beta")[1L]
    if (is.na(ci_of)) {
      if (has_data("ci_lower") || has_data("ci_upper"))
        stop(paste0("gwas: ci_lower and ci_upper cannot be aligned without the estimate ",
                    "they belong to, and none of beta, odds_ratio, or hazard_ratio has ",
                    "any non-missing values."), call. = FALSE)
    } else {
      ci_ratio <- ci_of %in% ratios
      if (ci_ratio)
        for (col in ci_cols)
          chk_nonneg(gwas[[col]], sprintf("gwas$%s", col),
                     sprintf(paste0("The confidence interval is taken to belong to %s, ",
                                    "so it is on the ratio scale. An interval on the log ",
                                    "scale belongs to beta: supply it without odds_ratio ",
                                    "and hazard_ratio."), ci_of))
      est    <- gwas[[ci_of]]
      chk    <- !is.na(est) & !is.na(gwas$ci_lower) & !is.na(gwas$ci_upper)
      out_of <- chk & (est < gwas$ci_lower | est > gwas$ci_upper)
      if (any(out_of))
        warning(sprintf(paste0("gwas: in %d of %d row(s), ci_lower and ci_upper do not ",
                               "contain %s, the estimate they are taken to belong to. ",
                               "Check that they are an interval for %s, on its scale."),
                        sum(out_of), sum(chk), ci_of, ci_of), call. = FALSE)
    }
  }

  m <- match_variants(pgs, gwas,
                      indel_pos_tol       = indel_pos_tol,
                      maf_ambig_thresh    = maf_ambig_thresh,
                      freq_resid_thresh   = freq_resid_thresh,
                      freq_tie_tol        = freq_tie_tol,
                      unmatched_warn_frac = unmatched_warn_frac,
                      query_label = "pgs", target_label = "gwas")
  qc   <- m$qc
  pgs  <- m$query    # coerced: character chromosome, numeric position, uppercase alleles
  gwas <- m$target   # filtered + coerced; qc$target_idx indexes THIS table
  gi   <- qc$target_idx

  out <- pgs

  # Pass through every other GWAS column (standard_error, p_value, n, rsid, ...)
  # verbatim. No flip is applied to these, so they must be columns that do not
  # depend on which allele is the effect allele (see the header).
  extra_cols <- setdiff(names(gwas), c(.VM_REQ_COLS, stats, ci_cols))
  add <- list()
  for (col in extra_cols) add[[paste0("gwas_", col)]] <- gwas[[col]][gi]

  # Re-express each direction-dependent statistic for the PGS effect allele.
  # Values on rows with no resolved orientation get set to NA instead of being
  # passed through. Columns are built by subset assignment rather than ifelse()
  # so that they stay numeric even when nothing resolved.
  flip    <- !is.na(qc$allele_flipped) & qc$allele_flipped
  raw     <- list()
  aligned <- list()
  for (col in stats) {
    x <- gwas[[col]][gi]
    y <- x
    y[flip] <- if (col %in% ratios) 1 / x[flip] else -x[flip]
    y[!qc$usable] <- NA_real_
    raw[[paste0("gwas_", col)]]                <- x
    aligned[[paste0("gwas_", col, "_aligned")]] <- y
  }
  if (length(ci_cols) == 2L) {
    reverse <- if (ci_ratio) function(x) 1 / x else function(x) -x
    lo <- gwas$ci_lower[gi]; hi <- gwas$ci_upper[gi]
    lo_aligned <- lo; lo_aligned[flip] <- reverse(hi[flip]); lo_aligned[!qc$usable] <- NA_real_
    hi_aligned <- hi; hi_aligned[flip] <- reverse(lo[flip]); hi_aligned[!qc$usable] <- NA_real_
    raw$gwas_ci_lower             <- lo
    raw$gwas_ci_upper             <- hi
    aligned$gwas_ci_lower_aligned <- lo_aligned
    aligned$gwas_ci_upper_aligned <- hi_aligned
  }

  # This function's own output. Assembled as a list and merged below rather than
  # assigned one column at a time, so that the names it claims can be compared
  # against the names already present instead of having to be restated in a
  # hard-coded list that would drift as columns are added.
  own <- c(
    list(
      match_status   = qc$status,
      match_method   = qc$match_method,
      usable         = qc$usable,
      palindromic    = qc$palindromic,
      strand_flipped = qc$strand_flipped,
      allele_flipped = qc$allele_flipped,
      ambiguous      = qc$ambiguous,
      freq_mismatch  = qc$freq_mismatch,
      freq_residual  = qc$freq_residual,
      pos_shift      = qc$pos_shift,
      n_gwas_matches = qc$n_target_matches,
      # The raw, unaligned GWAS values for matched variants. These are not
      # covered by the pass-through above (the statistics and the matching
      # engine's required columns are excluded from it), but can be useful for
      # manual verification.
      gwas_position_matched = gwas$position[gi],
      gwas_effect_allele    = gwas$effect_allele[gi],
      gwas_other_allele     = gwas$other_allele[gi]
    ),
    raw,
    list(gwas_effect_allele_frequency = gwas$effect_allele_frequency[gi]),
    aligned,
    # The aligned frequency is exactly the flip match_variants() already applied
    # to compute freq_residual, so it is taken from there rather than recomputed.
    # That keeps one implementation of both the flip and the "NA where the
    # orientation is unresolved" rule, and guarantees this column and the
    # residual reported beside it can never disagree.
    list(gwas_effect_allele_frequency_aligned = qc$target_freq_aligned)
  )

  # Merge, with this function's own output taking precedence over a colliding
  # pass-through column and over a colliding PGS column, and report both cases.
  # own[] assigns in place where the name already exists and appends otherwise,
  # so the column order is the pass-through block followed by the QC block.
  .vm_warn_collisions(names(out), names(add), names(own), "pgs", "gwas")
  add[names(own)] <- own
  for (nm in names(add)) out[[nm]] <- add[[nm]]

  # Sort by chromosome and position, and then reset row names
  out <- out[.vm_order_rows(out$chromosome, out$position), , drop = FALSE]
  rownames(out) <- NULL
  out
}
