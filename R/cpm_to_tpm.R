# =============================================================================
# cpm_to_tpm.R -- CPM to TPM, with the quiet failures made loud.
#
# TPM = (CPM / length_kb) rescaled so each sample sums to 1e6.
#
# THE QUIET FAILURE THIS EXISTS TO STOP
#   Join your expression matrix to a gene-length table with all.x = TRUE and
#   the unmatched genes get length NA. Their RPK is then NA, and the
#   rescaling step -- which has to use na.rm = TRUE to work at all -- simply
#   leaves them out of the denominator.
#
#   So the output is a TPM matrix normalised over ONLY the genes that
#   matched, with the rest sitting there as NA. Every column still sums to
#   exactly 1e6. Nothing looks wrong. If a version-suffix mismatch or the
#   wrong annotation build meant only 60% of your genes matched, you have a
#   TPM matrix that is quietly about 60% of your transcriptome, and the
#   per-gene values are inflated accordingly.
#
#   That is why min_match_rate is a refusal and not a message.
#
# ASSUMPTION
#   Your CPM must be length-UNAWARE: counts per million, derived from raw
#   counts. Converting something already length-normalised (FPKM, TPM) will
#   produce numbers, and they will be wrong.
# =============================================================================

#' Strip an Ensembl version suffix: ENSG00000141510.17 -> ENSG00000141510
strip_version <- function(x) sub("[.][0-9]+$", "", x)

#' Which columns hold the samples?
#'
#' Default: every column that is numeric and is not named in `meta`.
#' Guessing by exclusion alone is what breaks when the input grows an extra
#' annotation column -- it becomes a "sample" and either errors or, worse,
#' silently converts.
detect_sample_columns <- function(expr, meta = character(0),
                                  samples = NULL) {
  if (!is.null(samples)) {
    missing <- setdiff(samples, names(expr))
    if (length(missing)) {
      stop("[cpm_to_tpm] named sample column(s) not in the matrix: ",
           paste(missing, collapse = ", "), call. = FALSE)
    }
    return(samples)
  }
  cand <- setdiff(names(expr), meta)
  num <- cand[vapply(expr[cand], is.numeric, logical(1))]
  nonnum <- setdiff(cand, num)
  if (length(nonnum)) {
    warning(sprintf(
      paste0("[cpm_to_tpm] treating %s as metadata, not samples: not ",
             "numeric. Pass samples= explicitly if that is wrong."),
      paste(sQuote(nonnum), collapse = ", ")
    ), call. = FALSE)
  }
  if (!length(num)) {
    stop("[cpm_to_tpm] no numeric sample columns found. Columns are: ",
         paste(names(expr), collapse = ", "), call. = FALSE)
  }
  num
}

#' Convert a CPM matrix to TPM.
#'
#' @param expr data.frame with a gene id column and one numeric column per
#'   sample.
#' @param gene_lengths data.frame with gene_id and gene_length_bp.
#' @param gene_col name of the gene id column in `expr`.
#' @param meta_cols columns of `expr` that are annotation, not samples.
#' @param samples explicit sample column names; overrides detection.
#' @param strip_versions match ENSG...​.17 to ENSG... .
#' @param min_match_rate refuse if fewer than this fraction of genes get a
#'   length. The default of 0.8 is deliberately strict.
#' @param drop_unmatched drop genes with no length instead of keeping NA
#'   rows. The arithmetic is identical either way -- this only decides
#'   whether the holes are visible in the output.
cpm_to_tpm <- function(expr, gene_lengths,
                       gene_col = "gene_id",
                       meta_cols = c("gene_id", "gene_name", "gene_biotype"),
                       samples = NULL,
                       strip_versions = TRUE,
                       min_match_rate = 0.8,
                       drop_unmatched = FALSE,
                       verbose = TRUE) {
  if (!gene_col %in% names(expr)) {
    stop("[cpm_to_tpm] expression matrix has no column ", sQuote(gene_col),
         ". Columns are: ", paste(names(expr), collapse = ", "), call. = FALSE)
  }
  for (need in c("gene_id", "gene_length_bp")) {
    if (!need %in% names(gene_lengths)) {
      stop("[cpm_to_tpm] gene_lengths has no column ", sQuote(need),
           call. = FALSE)
    }
  }

  sample_cols <- detect_sample_columns(expr, meta_cols, samples)
  if (verbose) {
    message(length(sample_cols), " sample column(s): ",
            paste(utils::head(sample_cols, 6), collapse = ", "),
            if (length(sample_cols) > 6) " ..." else "")
  }

  key_e <- if (strip_versions) strip_version(expr[[gene_col]]) else expr[[gene_col]]
  key_l <- if (strip_versions) strip_version(gene_lengths$gene_id) else gene_lengths$gene_id

  dup <- sum(duplicated(key_l))
  if (dup) {
    warning(sprintf(
      paste0("[cpm_to_tpm] %d duplicate gene ids in gene_lengths after ",
             "version stripping; the first of each is used."), dup
    ), call. = FALSE)
    keep <- !duplicated(key_l)
    key_l <- key_l[keep]
    gene_lengths <- gene_lengths[keep, , drop = FALSE]
  }

  len <- gene_lengths$gene_length_bp[match(key_e, key_l)]
  matched <- !is.na(len) & len > 0
  rate <- mean(matched)
  if (verbose) {
    message(sprintf("matched %d of %d genes to a length (%.1f%%)",
                    sum(matched), length(matched), 100 * rate))
  }

  if (rate < min_match_rate) {
    stop(sprintf(
      paste0("[cpm_to_tpm] only %.1f%% of genes (%d of %d) matched a gene ",
             "length; the threshold is %.1f%%.\n",
             "  Unmatched genes get no RPK, so they are excluded from the ",
             "rescaling denominator. Every column would still sum to exactly ",
             "1e6 and nothing would look wrong -- but the result would be a ",
             "TPM matrix over %.0f%% of your transcriptome, with the matched ",
             "genes inflated to fill the gap.\n",
             "  Usual causes: version suffixes (strip_versions), a different ",
             "annotation build, or symbols on one side and Ensembl ids on ",
             "the other.\n  unmatched example ids: %s"),
      100 * rate, sum(matched), length(matched), 100 * min_match_rate,
      100 * rate,
      paste(utils::head(unique(expr[[gene_col]][!matched]), 5),
            collapse = ", ")
    ), call. = FALSE)
  }

  if (drop_unmatched) {
    expr <- expr[matched, , drop = FALSE]
    len <- len[matched]
  }

  mat <- as.matrix(expr[, sample_cols, drop = FALSE])
  storage.mode(mat) <- "double"
  if (anyNA(mat)) {
    warning(sprintf(
      paste0("[cpm_to_tpm] the CPM matrix already contains %d NA values; ",
             "those genes cannot contribute to any sample's total."),
      sum(is.na(mat))
    ), call. = FALSE)
  }

  rpk <- mat / (len / 1000)
  totals <- colSums(rpk, na.rm = TRUE)
  zero <- names(totals)[totals == 0 | !is.finite(totals)]
  if (length(zero)) {
    stop("[cpm_to_tpm] sample(s) with no usable signal, so TPM is undefined: ",
         paste(zero, collapse = ", "), call. = FALSE)
  }
  tpm <- sweep(rpk, 2, totals, "/") * 1e6

  # Self-check. The defining property of TPM is that each sample sums to a
  # million; if this does not hold the arithmetic above is wrong and every
  # number downstream is wrong with it.
  sums <- colSums(tpm, na.rm = TRUE)
  off <- abs(sums - 1e6) > 1e-3
  if (any(off)) {
    stop(sprintf(
      "[cpm_to_tpm] internal check failed: %d sample(s) do not sum to 1e6 (%s)",
      sum(off), paste(sprintf("%s=%.3f", names(sums)[off], sums[off]),
                      collapse = ", ")
    ), call. = FALSE)
  }

  keep_meta <- intersect(meta_cols, names(expr))
  out <- cbind(
    expr[, keep_meta, drop = FALSE],
    data.frame(gene_length_bp = len, stringsAsFactors = FALSE),
    as.data.frame(tpm, stringsAsFactors = FALSE)
  )
  rownames(out) <- NULL
  attr(out, "match_rate") <- rate
  attr(out, "n_matched") <- sum(matched)
  attr(out, "n_genes") <- length(matched)
  attr(out, "sample_columns") <- sample_cols
  out
}
