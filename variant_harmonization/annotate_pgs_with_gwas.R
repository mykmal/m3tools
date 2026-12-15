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
#   beta, z_score                  sign reversed
#   odds_ratio, hazard_ratio       inverted (1 / x)
#   beta_ci_lower, beta_ci_upper   limits swapped, then each one negated
#   or_ci_lower, or_ci_upper       limits swapped, then each one inverted
#   hr_ci_lower, hr_ci_upper       limits swapped, then each one inverted
#   effect_allele_frequency        1 - frequency (taken from match_variants())
#
# Every other GWAS column (standard_error, p_value, n, rsid, ...) is passed
# through unchanged with a gwas_ prefix. That is only right for columns that do
# not depend on which allele is the effect allele, so a direction-dependent
# column under any other name (a frequency in cases, say) is NOT aligned.
#
# Both ways of reversing a confidence interval reverse the order of its limits,
# which is why they swap: [0.1, 0.3] for beta becomes [-0.3, -0.1], and
# [1.25, 2] for an odds ratio becomes [0.5, 0.8]. Which of the two applies
# depends on the estimate the interval belongs to, so confidence limits must be
# named for it, as above. Unprefixed ci_lower and ci_upper (the GWAS-SSF names)
# do not say which estimate that is, and are rejected rather than guessed at,
# even when the file has only one estimate they could belong to. So is any
# other column whose name ends in ci_lower or ci_upper, so that a misnamed limit
# (odds_ratio_ci_lower, say) cannot slip through unaligned.
#
# Limits named for the wrong estimate would still be aligned into intervals that
# are wrong but plausible-looking, so the names are checked against the data:
#   - limits with values need values of the estimate they are named for;
#   - limits of an interval for a ratio must be non-negative (a negative limit
#     means the interval is on the log scale, so it is an interval for beta);
#   - intervals that do not contain their estimate are counted in a warning.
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
#   of the statistics above are present, each estimate followed by its limits
#   (gwas_beta, gwas_beta_ci_lower, gwas_beta_ci_upper, gwas_z_score,
#   gwas_odds_ratio, gwas_or_ci_lower, gwas_or_ci_upper, gwas_hazard_ratio,
#   gwas_hr_ci_lower, gwas_hr_ci_upper), then gwas_effect_allele_frequency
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
  # The estimates, in output order. Ratios are inverted when the effect allele
  # is reversed, and the others change sign. Confidence limits are named for
  # their estimate with the prefixes below (a z-score has no interval).
  ests      <- c("beta", "z_score", "odds_ratio", "hazard_ratio")
  ratios    <- c("odds_ratio", "hazard_ratio")
  ci_prefix <- c(beta = "beta", odds_ratio = "or", hazard_ratio = "hr")
  ci_lims   <- function(est) paste0(ci_prefix[[est]], c("_ci_lower", "_ci_upper"))
  all_lims  <- unlist(lapply(names(ci_prefix), ci_lims))
  stats     <- intersect(ests, names(gwas))
  ci_cols   <- intersect(all_lims, names(gwas))

  if (length(stats) == 0L)
    stop("gwas must contain at least one of beta, z_score, odds_ratio, or hazard_ratio.",
         call. = FALSE)
  # How an interval is aligned depends on the estimate it belongs to, so every
  # column that looks like a confidence limit must say which (see the header).
  unnamed <- setdiff(grep("ci_(lower|upper)$", names(gwas), ignore.case = TRUE, value = TRUE),
                     all_lims)
  if (length(unnamed) > 0L)
    stop(sprintf(paste0("gwas: confidence limits must be named for the estimate they ",
                        "belong to, which decides how they are aligned (beta_ci_lower ",
                        "and beta_ci_upper, or_ci_lower and or_ci_upper, or hr_ci_lower ",
                        "and hr_ci_upper). Rename or drop %s."),
                 paste(unnamed, collapse = ", ")), call. = FALSE)
  # One limit on its own cannot be aligned: reversing an interval moves each
  # limit to the other's place, so the aligned value of one comes from the other.
  for (est in names(ci_prefix)) {
    lims <- ci_lims(est)
    if (sum(lims %in% names(gwas)) == 1L)
      stop(sprintf(paste0("gwas has %s but not %s. Confidence limits can only be ",
                          "aligned as a pair, so supply both or neither."),
                   intersect(lims, names(gwas)), setdiff(lims, names(gwas))), call. = FALSE)
  }

  for (col in c(stats, ci_cols))
    gwas[[col]] <- .vm_as_num(gwas[[col]], sprintf("gwas$%s", col))

  # Ratios, and the limits of an interval for one, cannot be negative (see the
  # header).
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

  # Check each interval against the estimate it is named for, to catch limits
  # named for the wrong one (see the header). Limits holding only missing values
  # have nothing to check.
  has_data <- function(col) col %in% names(gwas) && any(!is.na(gwas[[col]]))
  for (est in names(ci_prefix)) {
    lims <- ci_lims(est)
    if (!all(lims %in% ci_cols) || !(has_data(lims[1]) || has_data(lims[2]))) next
    if (!has_data(est))
      stop(sprintf(paste0("gwas has values in %s and %s but none in %s, the estimate ",
                          "they are named for. Check that they are named for the right ",
                          "estimate, and supply that estimate with them."),
                   lims[1], lims[2], est), call. = FALSE)
    if (est %in% ratios)
      for (col in lims)
        chk_nonneg(gwas[[col]], sprintf("gwas$%s", col),
                   sprintf(paste0("Limits named for %s must be on the ratio scale. An ",
                                  "interval on the log scale is an interval for beta, and ",
                                  "belongs in beta_ci_lower and beta_ci_upper."), est))
    x      <- gwas[[est]]
    lo     <- gwas[[lims[1]]]
    hi     <- gwas[[lims[2]]]
    chk    <- !is.na(x) & !is.na(lo) & !is.na(hi)
    out_of <- chk & (x < lo | x > hi)
    if (any(out_of))
      warning(sprintf(paste0("gwas: in %d of %d row(s), %s and %s do not contain %s. ",
                             "Check that they are an interval for %s, on its scale."),
                      sum(out_of), sum(chk), lims[1], lims[2], est, est), call. = FALSE)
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

  # Re-express each direction-dependent statistic for the PGS effect allele,
  # each estimate followed by its interval. align() takes the reversed value of
  # `from` where the alleles are flipped, and sets rows with no resolved
  # orientation to NA instead of passing them through. Columns are built by
  # subset assignment rather than ifelse() so that they stay numeric even when
  # nothing resolved.
  flip  <- !is.na(qc$allele_flipped) & qc$allele_flipped
  align <- function(x, from, reverse) {
    x[flip] <- reverse(from[flip])
    x[!qc$usable] <- NA_real_
    x
  }
  raw     <- list()
  aligned <- list()
  for (est in ests) {
    reverse <- if (est %in% ratios) function(v) 1 / v else function(v) -v
    if (est %in% stats) {
      x <- gwas[[est]][gi]
      raw[[paste0("gwas_", est)]]                 <- x
      aligned[[paste0("gwas_", est, "_aligned")]] <- align(x, x, reverse)
    }
    # Reversing an interval reverses the order of its limits, so each aligned
    # limit comes from the other one.
    lims <- if (est %in% names(ci_prefix)) ci_lims(est)
    if (length(lims) > 0L && all(lims %in% ci_cols)) {
      lo <- gwas[[lims[1]]][gi]
      hi <- gwas[[lims[2]]][gi]
      raw[paste0("gwas_", lims)]                 <- list(lo, hi)
      aligned[paste0("gwas_", lims, "_aligned")] <- list(align(lo, hi, reverse),
                                                         align(hi, lo, reverse))
    }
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
