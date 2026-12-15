# m3tools

Helper functions and scripts that I developed to make my research in statistical genetics easier. I am collecting and documenting them here in the hope that others will find them useful too.

All code in this repository is designed to be maximally portable:

- **No dependencies.** The scripts use only the packages that come installed with R (`r-base`). Beyond R itself, there is nothing to install: clone the repository, or download the files you need, and `source()` them.
- **Explicit namespaces.** Every call to a function outside of `base` is written with `::` notation (for example, `utils::head()`), so the scripts never depend on which packages are attached. They run even in an R session with nothing but `base` attached (`Rscript --default-packages=base`).

## Contents

| Directory | Description |
|---|---|
| [`variant_harmonization/`](variant_harmonization) | Match variants between polygenic score weight files, genotype datasets, and GWAS summary statistics, resolving allele swaps, strand flips, palindromic SNPs, and differences in indel representation. |

## Getting started

```bash
git clone https://github.com/mykmal/m3tools.git
```

Then `source()` the scripts you need from R. The paths in the examples below are relative to the root of the repository.

---

## Variant harmonization

Before a polygenic score (PGS) can be applied to genotype data or compared with GWAS summary statistics, its variants have to be matched to the variants in the other file, and its effect alleles have to be reconciled with the other file's allele coding. Two files can describe the same variant differently in several ways:

- **Allele swap.** The effect and other alleles are listed in opposite order: A/G in one file, G/A in the other.
- **Strand flip.** The alleles are reported on opposite strands of the DNA: A/G in one file, T/C in the other.
- **Palindromic variants.** For A/T and C/G SNPs, a strand flip produces the same pair of letters, so the letters alone cannot tell whether the two files agree. These variants are oriented using allele frequencies instead.
- **Indel representation.** The same insertion or deletion can be padded with different flanking bases (CT/C versus CTT/CT), or placed at a slightly different position within a repeat.
- **Chromosome labels.** `chr1` versus `1`, `X` versus `23`, `MT` versus `M` versus `26`.

The functions in [`variant_harmonization/`](variant_harmonization) handle all of these. Rather than silently dropping the variants they cannot match, they return every input variant together with QC flags that describe how (and whether) it was matched, so that you can decide which variants to keep.

| File | Contents |
|---|---|
| [`variant_match.R`](variant_harmonization/variant_match.R) | `match_variants()`, the general-purpose matching engine. |
| [`harmonize_pgs.R`](variant_harmonization/harmonize_pgs.R) | `harmonize_pgs()`, which aligns a PGS weight file with a genotype dataset to produce a scoring file. |
| [`annotate_pgs_with_gwas.R`](variant_harmonization/annotate_pgs_with_gwas.R) | `annotate_pgs_with_gwas()`, which attaches GWAS summary statistics to a PGS weight file, with GWAS effect sizes and allele frequencies aligned to the PGS effect alleles. |
| [`tests/test_variant_match.R`](variant_harmonization/tests/test_variant_match.R) | Test suite. |

`variant_match.R` must be sourced before either of the other two scripts:

```r
source("variant_harmonization/variant_match.R")
source("variant_harmonization/harmonize_pgs.R")
source("variant_harmonization/annotate_pgs_with_gwas.R")
```

Besides `match_variants()`, `variant_match.R` defines a few internal objects whose names start with `.vm_` or `.VM_`, which the leading dot hides from `ls()`.

### Quick start

The example below harmonizes a small PGS with the variants of a genotype dataset that codes them differently.

```r
source("variant_harmonization/variant_match.R")
source("variant_harmonization/harmonize_pgs.R")

# A PGS weight file
pgs <- data.frame(
  chromosome              = c(1, 1, 1, 1, 2, 2, 2),
  position                = c(1000, 2000, 3000, 4000, 1000, 2000, 3000),
  effect_allele           = c("G", "C", "T", "A", "G", "CT", "A"),
  other_allele            = c("A", "A", "C", "T", "C", "C", "G"),
  effect_allele_frequency = c(0.15, 0.70, 0.40, 0.12, 0.47, 0.22, 0.33),
  effect_weight           = c(0.021, -0.034, 0.012, 0.050, 0.008, -0.015, 0.027)
)

# Variants in the genotype dataset to be scored
ref <- data.frame(
  chromosome              = c("chr1", "chr1", "chr1", "chr1", "chr2", "chr2", "chr2"),
  position                = c(1000, 2000, 3000, 4000, 1000, 2000, 4000),
  effect_allele           = c("G", "A", "A", "A", "G", "CTT", "T"),
  other_allele            = c("A", "C", "G", "T", "C", "CT", "G"),
  effect_allele_frequency = c(0.14, 0.31, 0.41, 0.87, 0.46, 0.21, 0.05),
  id                      = c("chr1:1000:A:G", "chr1:2000:C:A", "chr1:3000:G:A", "chr1:4000:T:A",
                              "chr2:1000:C:G", "chr2:2000:CT:CTT", "chr2:4000:G:T")
)

h <- harmonize_pgs(pgs, ref)

h[, c("chromosome", "position", "match_status", "match_method",
      "strand_flipped", "ambiguous")]
#>   chromosome position match_status match_method strand_flipped ambiguous
#> 1          1     1000        match        exact          FALSE     FALSE
#> 2          1     2000  allele_swap        exact          FALSE     FALSE
#> 3          1     3000        match        exact           TRUE     FALSE
#> 4          1     4000  allele_swap        exact           TRUE     FALSE
#> 5          2     1000        match        exact          FALSE      TRUE
#> 6          2     2000        match      trimmed          FALSE     FALSE
#> 7          2     3000    unmatched         <NA>             NA        NA

h[, c("ref_id", "harmonized_effect_allele", "harmonized_weight")]
#>             ref_id harmonized_effect_allele harmonized_weight
#> 1    chr1:1000:A:G                        G             0.021
#> 2    chr1:2000:C:A                        C            -0.034
#> 3    chr1:3000:G:A                        A             0.012
#> 4    chr1:4000:T:A                        T             0.050
#> 5    chr2:1000:C:G                        G             0.008
#> 6 chr2:2000:CT:CTT                      CTT            -0.015
#> 7             <NA>                     <NA>                NA
```

Matching ignores the `chr` prefixes in `ref`. Going through the variants one at a time:

- **1:1000** is coded identically in both files.
- **1:2000** lists its alleles in the opposite order, so the harmonized effect allele is the reference's other allele.
- **1:3000** is written on the opposite strand (T/C versus A/G), so the harmonized alleles use the reference's letters.
- **1:4000** is a palindromic A/T SNP. The PGS effect allele has frequency 0.12, while the reference's A has frequency 0.87 (so its T has frequency 0.13). This implies that the files are on opposite strands, and that the allele the PGS calls A is the reference's T.
- **2:1000** is a palindromic C/G SNP whose frequency is close to 0.5 in both files, so its orientation cannot be inferred reliably. It is flagged as `ambiguous`.
- **2:2000** is the same 1 bp deletion written with different padding (CT/C versus CTT/CT). It was matched on the `trimmed` rung of the [matching ladder](#the-matching-ladder), and its harmonized alleles use the reference's representation.
- **2:3000** does not appear in the reference.

Note that `harmonized_weight` is simply the original `effect_weight`, because weights are never re-signed. Instead, `harmonized_effect_allele` names the PGS effect allele as it is written in the genotype data, which is what tools such as `plink2 --score` need. To keep only the variants that can be scored with confidence:

```r
keep <- h$usable & !h$ambiguous & (!h$freq_mismatch | is.na(h$freq_mismatch))
h$ref_id[keep]
#> [1] "chr1:1000:A:G"    "chr1:2000:C:A"    "chr1:3000:G:A"    "chr1:4000:T:A"   
#> [5] "chr2:2000:CT:CTT"
```

`annotate_pgs_with_gwas()` works the same way, except that it also aligns GWAS effect sizes to the PGS effect alleles. Suppose that the reference variants came with GWAS effect sizes:

```r
source("variant_harmonization/annotate_pgs_with_gwas.R")

gwas <- ref
gwas$beta <- c(0.030, 0.052, 0.011, -0.047, 0.004, -0.020, 0.015)

a <- annotate_pgs_with_gwas(pgs, gwas)
a[, c("chromosome", "position", "match_status", "gwas_beta", "gwas_beta_aligned")]
#>   chromosome position match_status gwas_beta gwas_beta_aligned
#> 1          1     1000        match     0.030             0.030
#> 2          1     2000  allele_swap     0.052            -0.052
#> 3          1     3000        match     0.011             0.011
#> 4          1     4000  allele_swap    -0.047             0.047
#> 5          2     1000        match     0.004             0.004
#> 6          2     2000        match    -0.020            -0.020
#> 7          2     3000    unmatched        NA                NA
```

### Input data

All three functions take data frames with one row per variant. Every input needs these columns:

| Column | Contents |
|---|---|
| `chromosome` | Chromosome label. A `chr` prefix is ignored, and `23`, `24`, `26`, and `M` are read as `X`, `Y`, `MT`, and `MT`. `25` is left alone, because it means XY (the pseudoautosomal region) in PLINK but MT in some other conventions. |
| `position` | Base-pair position. Both inputs must use the same genome build. |
| `effect_allele` | The allele that the weight, effect size, or frequency refers to, written as a nucleotide sequence (`A`, `C`, `G`, `T`, or a string of them, in either case). |
| `other_allele` | The other allele, in the same format. |
| `effect_allele_frequency` | Frequency of the effect allele, as a proportion between 0 and 1. Missing values (`NA`) are allowed. |

In addition, `harmonize_pgs()` requires an `effect_weight` column in `pgs`, and `annotate_pgs_with_gwas()` requires at least one of `beta`, `z_score`, `odds_ratio`, or `hazard_ratio` in `gwas`. Any other columns are carried along: extra columns of `pgs` (or of `query`, for `match_variants()`) are kept as they are, and extra columns of `ref` or `gwas` are copied into the output with a `ref_` or `gwas_` prefix. For example, an `rsid` column in `ref` becomes `ref_rsid`.

A few things to keep in mind when preparing the inputs:

- **Alleles must be written out as sequence.** Codes such as `-`, `I`/`D`, `N`, and `<DEL>`, comma-separated lists of alleles, and strings containing whitespace are all rejected. Each row must describe a single biallelic variant, so split multi-allelic records into one row per alternate allele first.
- **Frequencies must be proportions.** Values outside [0, 1], such as percentages or missing-data codes like `-9`, raise an error instead of being silently misread. A missing frequency is harmless for most variants, but [palindromic variants](#palindromic-variants) cannot be oriented without a frequency from both inputs, and no frequency QC is possible.
- **Column types are coerced for you.** Chromosomes are converted to character, alleles are converted to uppercase, and positions, frequencies, weights, effect sizes, z-scores, and confidence limits are converted to numbers (factors are handled correctly). Values that cannot be parsed as numbers become `NA`, with a warning.
- **Read allele columns as text.** When reading files with `utils::read.delim()` or `utils::read.table()`, a column that holds only the letter `T` is read as logical `TRUE`. Pass `colClasses` for the allele columns to prevent this, as in the [examples](#examples) below.
- **Malformed rows are treated differently in the two inputs.** A PGS (or query) row with a missing chromosome or position, an allele that is not a nucleotide sequence, or identical effect and other alleles is kept in the output with status `invalid_input`. Rows of `ref`, `gwas`, or `target` with the same problems are dropped, with a warning.

### Functions

#### `harmonize_pgs()`

```r
harmonize_pgs(pgs, ref,
              indel_pos_tol       = 1,
              maf_ambig_thresh    = 0.08,
              freq_resid_thresh   = 0.15,
              freq_tie_tol        = 1e-8,
              unmatched_warn_frac = 0.5)
```

Aligns a PGS weight file (`pgs`) with the variants of a genotype dataset (`ref`), accounting for strand flips but keeping the score's original effect directions. `ref` should describe the genotype data that will be scored (for example, allele frequencies computed from it with `plink2 --freq`, as in [this example](#scoring-with-plink2)), so that the harmonized alleles are written exactly as they appear in that data.

Returns `pgs`, sorted by chromosome and position, with the following columns appended:

- `ref_*`: the extra columns of `ref` (variant IDs, imputation quality, and so on), taken from the matched row.
- The [QC columns](#qc-columns), with the candidate count named `n_ref_matches`.
- `ref_position_matched`, `ref_effect_allele`, `ref_other_allele`, `ref_effect_allele_frequency`: the matched row's raw values, for auditing the match.
- `harmonized_effect_allele`, `harmonized_other_allele`: the two alleles of the matched `ref` row, ordered so that `harmonized_effect_allele` is the PGS effect allele.
- `harmonized_weight`: the PGS `effect_weight`, unchanged.

The three harmonized columns are `NA` wherever `usable` is `FALSE`.

Because the harmonized alleles are taken from the matched `ref` row rather than from `pgs`, they use the strand and indel representation of the genotype data, and can be looked up in it directly. The weight never needs to be re-signed: tools such as `plink2 --score` identify the scored allele by its letters, so naming the correct allele is enough. For the same reason, no harmonized frequency column is produced. The PGS's own `effect_allele_frequency` already refers to the right allele, and the reference's frequency for that allele is returned by `match_variants()` as `target_freq_aligned`.

#### `annotate_pgs_with_gwas()`

```r
annotate_pgs_with_gwas(pgs, gwas,
                       indel_pos_tol       = 1,
                       maf_ambig_thresh    = 0.08,
                       freq_resid_thresh   = 0.15,
                       freq_tie_tol        = 1e-8,
                       unmatched_warn_frac = 0.5)
```

Attaches GWAS summary statistics (`gwas`) to a PGS weight file (`pgs`), aligning the GWAS statistics that depend on the choice of effect allele to the PGS effect alleles. Here `pgs` does not need an `effect_weight` column, so any table of variants with known effect alleles can be annotated.

`gwas` must contain at least one of `beta`, `z_score`, `odds_ratio`, or `hazard_ratio`, and may contain more than one. Wherever `allele_flipped` is `TRUE`, each of the following columns of `gwas` is re-expressed for the PGS effect allele:

| Column | Aligned value |
|---|---|
| `beta` | Sign reversed. |
| `beta_ci_lower`, `beta_ci_upper` | Swapped, and then each one's sign reversed. |
| `z_score` | Sign reversed. |
| `odds_ratio` | Inverted (1 / x). |
| `or_ci_lower`, `or_ci_upper` | Swapped, and then each one inverted. |
| `hazard_ratio` | Inverted (1 / x). |
| `hr_ci_lower`, `hr_ci_upper` | Swapped, and then each one inverted. |
| `effect_allele_frequency` | One minus the frequency. |

Returns `pgs`, sorted by chromosome and position, with the following columns appended:

- `gwas_*`: the extra columns of `gwas` (standard errors, p-values, sample sizes, and so on), taken from the matched row.
- The [QC columns](#qc-columns), with the candidate count named `n_gwas_matches`.
- `gwas_position_matched`, `gwas_effect_allele`, `gwas_other_allele`: the matched row's raw values, for auditing the match.
- The columns in the table above, in the same order, with a `gwas_` prefix (`gwas_beta`, `gwas_beta_ci_lower`, and so on, through `gwas_effect_allele_frequency`): the matched row's raw values of these statistics.
- The same columns with an `_aligned` suffix (`gwas_beta_aligned` through `gwas_effect_allele_frequency_aligned`): the statistics aligned to the PGS effect allele.

Columns for statistics that `gwas` does not contain are left out, and the aligned columns are `NA` wherever `usable` is `FALSE`.

The limits of a confidence interval are swapped because reversing the effect allele reverses their order: an interval of [0.1, 0.3] for a beta becomes [−0.3, −0.1], and [1.25, 2] for an odds ratio becomes [0.5, 0.8]. Whether the limits are negated or inverted depends on the estimate that the interval belongs to, so their names must say which estimate that is, with the prefixes `beta_`, `or_`, and `hr_` shown in the table. Plain `ci_lower` and `ci_upper`, the names used by GWAS-SSF, are rejected with an error rather than guessed at, even when `gwas` contains only one estimate they could belong to. So is any other column whose name ends in `ci_lower` or `ci_upper` (such as `odds_ratio_ci_lower`). Rename such columns for the estimate they belong to before calling `annotate_pgs_with_gwas()`.

Limits named for the wrong estimate would produce aligned intervals that are wrong but look plausible, so the names are checked against the data. Limits with values need values of the estimate they are named for. A negative limit of an interval for an odds ratio or hazard ratio means that the interval is really on the log scale (an interval for `beta`), and is an error. Intervals that do not contain the estimate they are named for are counted in a warning. Odds ratios and hazard ratios themselves must be non-negative, as GWAS-SSF also requires: a negative ratio is either a missing-data code, which should be recoded to `NA`, or a log ratio, which belongs in `beta`. A ratio of zero is inverted to `Inf`.

All other columns of `gwas` are copied as they are. This is correct for standard errors, p-values, and sample sizes, but not for any other quantity that depends on the effect allele, such as the effect allele frequency in cases. Such columns can be aligned with `allele_flipped` (for a frequency in cases, `ifelse(a$allele_flipped, 1 - a$gwas_freq_cases, a$gwas_freq_cases)`). The statistics in the table above are recognized only by their exact names, so rename columns such as `OR`, `Z`, or `L95` before calling `annotate_pgs_with_gwas()`.

#### `match_variants()`

```r
match_variants(query, target,
               indel_pos_tol       = 1,
               maf_ambig_thresh    = 0.08,
               freq_resid_thresh   = 0.15,
               freq_tie_tol        = 1e-8,
               unmatched_warn_frac = 0.5,
               query_label         = "query",
               target_label        = "target")
```

The engine behind both wrappers. For each row of `query`, it finds the corresponding row of `target` and reports how the two rows' alleles relate. It knows nothing about weights or effect sizes, so it can be used directly to match other kinds of files, such as two sets of GWAS summary statistics, or to inspect the matching in more detail.

Returns a list with three elements:

- `qc`: a data frame with one row per `query` row, in the original order (not sorted). Its columns are `status`, `match_method`, `palindromic`, `strand_flipped`, `allele_flipped`, `ambiguous`, `target_freq_aligned`, `freq_mismatch`, `freq_residual`, `pos_shift`, `usable`, `n_target_matches`, and `target_idx`. Most of them are described under [QC columns](#qc-columns). The other two are:
  - `target_freq_aligned`: the target's frequency for the query's effect allele, which is one minus the target's `effect_allele_frequency` wherever `allele_flipped` is `TRUE`.
  - `target_idx`: the row of the returned `target` (not of the original input) that the query row was matched to.
- `query`: the query, with its five shared columns coerced as described under [Input data](#input-data).
- `target`: the target, after dropping invalid rows and applying the same coercion.

#### Arguments

| Argument | Default | Meaning |
|---|---|---|
| `indel_pos_tol` | `1` | Maximum distance, in base pairs after trimming, between two indels that can be matched on the `trimmed_window` rung of the [matching ladder](#the-matching-ladder). `0` turns that rung off. |
| `maf_ambig_thresh` | `0.08` | A palindromic variant is flagged `ambiguous` when its minor allele frequency in either input exceeds 0.5 minus this value. The default flags minor allele frequencies above 0.42, the same cutoff that TwoSampleMR uses. Must be between 0 and 0.5. |
| `freq_resid_thresh` | `0.15` | A matched variant is flagged `freq_mismatch` when its aligned allele frequencies differ by more than this. Must be between 0 and 1. |
| `freq_tie_tol` | `1e-8` | Tolerance for treating the two possible orientations of a palindromic variant as equally consistent with the allele frequencies, as happens when either frequency is exactly 0.5. Ties are resolved as "no strand flip". |
| `unmatched_warn_frac` | `0.5` | Warn when more than this fraction of the valid query variants is unmatched, which usually means that the inputs use different genome builds or chromosome labels. `1` turns the warning off. |
| `query_label`, `target_label` | `"query"`, `"target"` | Names for the two inputs in warnings and errors. `match_variants()` only; the wrappers use `pgs`, `ref`, and `gwas`. |

### Output

#### Match status

Each variant's `match_status` (`status` in `match_variants()`) is one of:

| Status | Usable | Meaning |
|---|:---:|---|
| `match` | ✓ | The same variant, with the same effect allele (possibly written on the opposite strand). |
| `allele_swap` | ✓ | The same variant, but the target's effect allele is the query's other allele, so the target's effect size and frequency must be reversed. |
| `palindromic_unresolved` | | A matching palindromic variant was found, but its orientation cannot be determined because an allele frequency is missing. The matched target row is still reported. |
| `indel_window_ambiguous` | | More than one target indel within `indel_pos_tol` of the query indel matches it equally well, so none is chosen. |
| `indel_insdel_ambiguous` | | The target contains both an insertion and a deletion of the same bases at this position (such as G/GC and GC/G), and the query's alleles match both, so neither is chosen. See [The matching ladder](#the-matching-ladder). |
| `allele_mismatch` | | The target has one or more variants at this position, but none with a compatible pair of alleles. For an indel, this may be the same variant represented differently (see [Limitations](#limitations)). |
| `allele_mismatch_indel_revcomp` | | As `allele_mismatch`, except that a target indel matches the naive reverse complement of the query indel. Padded indels on the opposite strand are not simple reverse complements, so this is not accepted as a match. It usually means that an upstream tool flipped indels as if they were SNPs. |
| `unmatched` | | The target has nothing at this position (or, for an indel, nearby). |
| `invalid_input` | | The query row has a missing chromosome or position, an allele that is not a nucleotide sequence, or identical effect and other alleles. |

#### QC columns

| Column | Type | Meaning |
|---|---|---|
| `match_status` | character | See [Match status](#match-status). |
| `match_method` | character | The rung of the [matching ladder](#the-matching-ladder) that found the match: `exact`, `trimmed`, or `trimmed_window`. |
| `usable` | logical | `TRUE` when the variant was matched and its orientation was resolved (status `match` or `allele_swap`). Never `NA`. |
| `palindromic` | logical | The allele pair is strand-ambiguous: A/T, C/G, or a multi-base analogue such as AG/CT. |
| `strand_flipped` | logical | The two inputs report the variant on opposite strands. For palindromic variants, this is inferred from the allele frequencies. |
| `allele_flipped` | logical | The target's effect allele is the query's other allele (after accounting for any strand flip), so the target's effect size must be reversed (negated, or inverted for a ratio) and its frequency replaced by one minus the frequency. |
| `ambiguous` | logical | A palindromic variant whose minor allele frequency is too close to 0.5 to infer its orientation reliably. Always `FALSE` for matched variants that are not palindromic. |
| `freq_mismatch` | logical | The aligned allele frequencies differ by more than `freq_resid_thresh`. This can point to a wrong match, a mislabeled effect allele, or a difference in ancestry. `NA` when either frequency is missing. |
| `freq_residual` | numeric | Absolute difference between the query's effect allele frequency and the target's frequency for the same allele. |
| `pos_shift` | numeric | Signed distance in base pairs from the query position to the matched target position, after trimming. Nonzero only for `trimmed_window` matches. This is a number, not a flag, so select shifted variants with `pos_shift != 0`. |
| `n_ref_matches`, `n_gwas_matches` | integer | Number of compatible target rows found on the rung that produced the match. A value above 1 for a usable variant means that the target contains duplicate rows for it. In that case, a same-strand match is preferred over a reverse-complement one, and any remaining tie goes to the first such row. Named `n_target_matches` in `match_variants()`. |

Apart from `match_status` and `usable`, these columns are `NA` wherever they do not apply. For example, `strand_flipped` and `allele_flipped` are `NA` for variants that are not usable.

#### Choosing which variants to keep

`usable` means only that a variant's orientation is known. Palindromic variants flagged `ambiguous` and variants flagged `freq_mismatch` are still usable, because whether to keep them depends on the analysis. A conservative filter, which is safe to use with `NA` values, is:

```r
keep <- h$usable & !h$ambiguous & (!h$freq_mismatch | is.na(h$freq_mismatch))
```

This drops ambiguous palindromic variants and variants whose frequencies disagree, but keeps variants with missing frequencies. When the two inputs come from populations of different ancestries, genuinely matching variants can also have quite different allele frequencies. In that case, consider raising `freq_resid_thresh` or not filtering on `freq_mismatch`.

#### Warnings and errors

The functions stop with an error for problems that would make the results wrong: missing required columns, invalid arguments, and frequencies outside [0, 1]. `annotate_pgs_with_gwas()` also stops for negative odds ratios or hazard ratios, and for confidence limits that are not named for an estimate (such as plain `ci_lower` and `ci_upper`), that lack the other limit, that have values when their estimate has none, or that are negative in an interval for a ratio. The functions warn about problems that may be harmless but deserve a look:

- target rows that were dropped because of missing coordinates or invalid alleles;
- target rows that duplicate another row's variant, since ties between them are broken by row order;
- a high fraction of unmatched variants (above `unmatched_warn_frac`), which usually points to a mismatch in genome build or chromosome labels (the warning lists the labels found in each input);
- values that could not be converted to numbers;
- confidence intervals that do not contain the estimate they are named for, which suggests that they are named for the wrong estimate or are on a different scale (`annotate_pgs_with_gwas()` only);
- input columns whose names collide with output columns (for example, when a function is re-run on its own output). The function's own columns take precedence.

### Examples

#### Scoring with plink2

This example harmonizes a score from the [PGS Catalog](https://www.pgscatalog.org) with a genotype dataset in PLINK 2 format (`mydata.pgen`, `mydata.pvar`, `mydata.psam`), and then computes the score with `plink2 --score`. First, compute allele frequencies in the genotype data, including variant positions. These will serve as the reference:

```bash
plink2 --pfile mydata --max-alleles 2 --freq cols=+pos --out mydata
```

Here `--max-alleles 2` skips multi-allelic variants, which would otherwise be dropped with a warning (see [Input data](#input-data)). Next, in R:

```r
source("variant_harmonization/variant_match.R")
source("variant_harmonization/harmonize_pgs.R")

# A harmonized PGS Catalog scoring file, with positions on GRCh38. Metadata lines
# start with "#", and allele columns are read as text (see Input data).
sf <- utils::read.delim("PGS000001_hmPOS_GRCh38.txt.gz", comment.char = "#",
                        colClasses = c(effect_allele = "character",
                                       other_allele  = "character"))
pgs <- data.frame(
  chromosome              = sf$hm_chr,
  position                = sf$hm_pos,
  effect_allele           = sf$effect_allele,
  other_allele            = sf$other_allele,
  effect_allele_frequency = sf$allelefrequency_effect,
  effect_weight           = sf$effect_weight
)

# Allele frequencies from plink2. ALT_FREQS refers to the ALT allele, so ALT is
# the effect allele.
afreq <- utils::read.delim("mydata.afreq", check.names = FALSE,
                           colClasses = c(REF = "character", ALT = "character"))
ref <- data.frame(
  chromosome              = afreq[["#CHROM"]],
  position                = afreq$POS,
  effect_allele           = afreq$ALT,
  other_allele            = afreq$REF,
  effect_allele_frequency = afreq$ALT_FREQS,
  id                      = afreq$ID
)

h <- harmonize_pgs(pgs, ref)
table(h$match_status)

keep <- h$usable & !h$ambiguous & (!h$freq_mismatch | is.na(h$freq_mismatch))
utils::write.table(h[keep, c("ref_id", "harmonized_effect_allele", "harmonized_weight")],
                   "PGS000001_harmonized.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
```

Finally, compute the score:

```bash
plink2 --pfile mydata --score PGS000001_harmonized.tsv 1 2 3 header-read --out PGS000001
```

Columns 1, 2, and 3 of the scoring file hold the variant ID, the scored allele, and the weight, and `header-read` takes the score's name from the header line. Since the IDs and alleles were taken from `mydata` itself, every row refers to a variant in the genotype data (as long as its variant IDs are unique).

A few notes on PGS Catalog files:

- Use a harmonized scoring file (`*_hmPOS_GRCh37.txt.gz` or `*_hmPOS_GRCh38.txt.gz`) and its `hm_chr` and `hm_pos` columns, so that positions are on the same build as the genotype data. The `chr_name` and `chr_position` columns keep the positions as originally published, which may be on a different build.
- Not every score reports `other_allele` or `allelefrequency_effect`. The other allele is required, but frequencies are optional. For a score without frequencies, set `effect_allele_frequency = NA` in the code above. Its palindromic variants will then have status `palindromic_unresolved` and be excluded, while all other variants are unaffected.

#### Comparing a PGS with GWAS summary statistics

This example attaches GWAS summary statistics to the score from the previous example, for instance to check that the score's weights agree in direction with an independent GWAS. Summary statistics in the GWAS Catalog's standard format ([GWAS-SSF](https://github.com/EBISPOT/gwas-summary-statistics-standard)) already use the column names that `annotate_pgs_with_gwas()` expects, with three exceptions: the position is called `base_pair_location`, a z-score is called `z-score` (which `utils::read.delim()` turns into `z.score`), and the confidence limits are called `ci_lower` and `ci_upper`, which do not say which estimate they belong to:

```r
source("variant_harmonization/annotate_pgs_with_gwas.R")

# GWAS-SSF writes missing values as "#NA"
gwas <- utils::read.delim("gwas_sumstats.tsv.gz", na.strings = c("NA", "#NA"),
                          colClasses = c(effect_allele = "character",
                                         other_allele  = "character"))
names(gwas)[names(gwas) == "base_pair_location"] <- "position"
names(gwas)[names(gwas) == "z.score"]            <- "z_score"

# Name the confidence limits for the estimate they belong to: here beta, but
# or_ci_lower and or_ci_upper for an interval for odds_ratio, and so on.
names(gwas)[names(gwas) == "ci_lower"] <- "beta_ci_lower"
names(gwas)[names(gwas) == "ci_upper"] <- "beta_ci_upper"

a <- annotate_pgs_with_gwas(pgs, gwas)
keep <- a$usable & !a$ambiguous & (!a$freq_mismatch | is.na(a$freq_mismatch))

# Fraction of variants whose PGS weight and GWAS effect have the same sign
mean(sign(a$effect_weight[keep]) == sign(a$gwas_beta_aligned[keep]))
```

If the confidence limits are named for the wrong estimate, the checks described under [`annotate_pgs_with_gwas()`](#annotate_pgs_with_gwas) will usually catch it. Odds ratios and hazard ratios are aligned too, so for a case-control GWAS that reports odds ratios instead of betas, compare signs with `log(a$gwas_odds_ratio_aligned[keep])`. The other GWAS-SSF columns, such as `standard_error`, `p_value`, and `rsid`, are carried along as `gwas_standard_error`, `gwas_p_value`, and `gwas_rsid`.

#### Working with `match_variants()` directly

`match_variants()` is useful when neither wrapper fits. For example, to see how much of a score is covered by a genotype dataset, and how its variants were matched:

```r
m <- match_variants(pgs, ref, query_label = "pgs", target_label = "ref")
table(m$qc$status)
table(m$qc$match_method, useNA = "ifany")
```

Or, to align the effect sizes of a replication GWAS with those of a discovery GWAS (both data frames with the five required columns and a `beta` column):

```r
m  <- match_variants(discovery, replication,
                     query_label = "discovery", target_label = "replication")
qc <- m$qc

# target_idx indexes m$target, the filtered copy of the target, not the original
beta_rep <- m$target$beta[qc$target_idx]
flip <- which(qc$allele_flipped)
beta_rep[flip] <- -beta_rep[flip]
beta_rep[!qc$usable] <- NA

# qc has the same row order as the query
aligned <- cbind(m$query, replication_beta = beta_rep, qc)
```

### How matching works

#### The matching ladder

For each query variant, compatible target rows are sought on up to three rungs, in order of decreasing strength of evidence. A rung is tried only if the rungs above it found nothing compatible, and the rung that produced the match is reported in `match_method`.

1. **`exact`.** The allele strings agree at the exact query position, either verbatim or, for alleles of equal length, as reverse complements. This is the only rung available to SNPs and other variants whose alleles have equal length, such as multi-nucleotide variants (MNVs).
2. **`trimmed`** (indels only). The two variants have the same parsimonious representation at the same position. The parsimonious representation is found by trimming bases shared by both alleles, first from the right and then from the left (moving the position forward), as in the trimming step of `bcftools norm`. This reconciles differently padded versions of the same event. For example, CT/C and CTT/CT at position 3000 both trim to CT/C at position 3000.
3. **`trimmed_window`** (indels only). As `trimmed`, but the trimmed positions may differ by up to `indel_pos_tol` base pairs. This rescues off-by-one differences in coordinate conventions, and different placements of an indel within a short repeat. The match must be unique: if more than one target indel qualifies, the variant gets status `indel_window_ambiguous`.

On every rung, both alleles must correspond as a pair, so that a different variant at the same position (C/T versus G/T at a multi-allelic site) is never mistaken for a match.

An insertion and a deletion of the same bases at the same position, such as G/GC and GC/G, are written with the same two alleles. Only the reference allele tells them apart, and the query's effect and other alleles do not say which one that is. Both events often appear in genotype data, at multi-allelic sites that were split into biallelic rows. When the target contains both, the query variant gets status `indel_insdel_ambiguous` instead of being matched to whichever row comes first. The two target rows are not counted as duplicates of each other, as long as the target lists the alleles of every row in the same order (for example, with ALT as the effect allele, as in `plink2 --freq` output).

Indels are never matched by reverse complement. On the opposite strand, an indel's padding base comes from the other side of the event, so the opposite-strand representation is not simply the reverse complement. Indels are therefore never reported as strand flipped (nor can they be palindromic, since reverse complementing preserves length). Conversely, equal-length variants are never trimmed, because their flanking bases are what identify the strand: trimming could turn a strand flip into an apparent allele swap, silently reversing the variant's orientation.

#### Palindromic variants

A variant is palindromic when the reverse complement of its effect allele is its other allele, as for A/T, C/G, or multi-base equivalents such as AG/CT. For these variants, the letters show whether the two inputs list the alleles in the same order, but not whether they are on the same strand. The strand is therefore inferred from the allele frequencies. If the query's effect allele frequency is closer to one minus the target's frequency for the same letter than to that frequency itself, the inputs are taken to be on opposite strands; otherwise (including ties), they are taken to be on the same strand.

This inference becomes unreliable as the minor allele frequency approaches 0.5, so a palindromic variant whose minor allele frequency exceeds 0.5 − `maf_ambig_thresh` in either input is flagged as `ambiguous`. When a frequency is missing from either input, no inference is possible. The variant then gets status `palindromic_unresolved`, and its harmonized alleles, weight, and aligned values are set to `NA` rather than guessed.

#### Limitations

- **No liftover.** Positions are compared directly, so both inputs must use the same genome build. A warning is raised when most variants are unmatched.
- **No left-alignment.** Indels are trimmed using only their own allele strings, and are not left-aligned against a reference genome. Two placements of the same indel within a repeat that are more than `indel_pos_tol` base pairs apart are therefore reported as `allele_mismatch`. Resolving them would require the reference genome sequence (which is what `bcftools norm` uses), so treat `allele_mismatch` on an indel as "possibly represented differently" rather than "absent".
- **Exact positions for SNPs.** SNPs and MNVs are matched only at their exact position, with no positional tolerance.
- **One biallelic variant per row.** Multi-allelic records must be split into biallelic rows first.
- **GWAS columns are aligned by name.** Only the columns listed under [`annotate_pgs_with_gwas()`](#annotate_pgs_with_gwas) are aligned, and only under exactly those names. Columns whose names end in `ci_lower` or `ci_upper` are rejected unless they are among them, but any other column that depends on the effect allele is copied as it is.

### Performance

Matching scales to genome-wide scores. On a single core of an Apple M4 Pro, harmonizing a simulated score of 1 million variants against a reference of 10 million variants took about 20 seconds, with peak memory use under 5 GB.

### Tests

```bash
Rscript variant_harmonization/tests/test_variant_match.R
```

The test suite uses base R only, with no test framework, and can be run from any directory. It prints a summary and exits with a non-zero status if any check fails, so it can also be used in continuous integration.

## License

This repository is released under the MIT License. See [LICENSE](LICENSE) for details.
