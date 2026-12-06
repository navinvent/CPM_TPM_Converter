# =============================================================================
# gene_lengths.R -- union exon length per gene, from a GTF, in base R.
#
# The "length" a TPM needs is the union of a gene's exons: every exonic base
# counted once, however many transcripts share it. Summing exon widths
# without merging overlaps inflates every multi-transcript gene, which is
# most of them, and inflating a length deflates that gene's TPM.
#
# The usual way to do this is GenomicFeatures/txdbmaker. That is a large
# Bioconductor dependency for an interval merge, so this does it directly:
# parse the exon lines, group by gene, sort, merge overlapping intervals,
# sum the widths. On a human GENCODE GTF it takes a minute or two.
#
# The cache it writes RECORDS WHICH GTF MADE IT. A gene-length table reused
# against a different annotation is wrong in a way nothing downstream can
# see -- the ids still match, the numbers are just from another build.
# =============================================================================

#' Merge overlapping or touching intervals and return the total width.
#'
#' Expects 1-based inclusive coordinates, as GTF uses.
union_width <- function(start, end) {
  if (!length(start)) return(0L)
  o <- order(start, end)
  s <- start[o]
  e <- end[o]
  total <- 0L
  cur_s <- s[1]
  cur_e <- e[1]
  if (length(s) > 1L) {
    for (i in 2:length(s)) {
      if (s[i] <= cur_e + 1L) {
        # Overlapping, or exactly adjacent. Adjacent exons are not merged in
        # a biological sense but for a total width it makes no difference,
        # and treating them separately would double-count nothing either.
        if (e[i] > cur_e) cur_e <- e[i]
      } else {
        total <- total + (cur_e - cur_s + 1L)
        cur_s <- s[i]
        cur_e <- e[i]
      }
    }
  }
  total + (cur_e - cur_s + 1L)
}

#' Pull one attribute value out of a GTF attribute column.
#'
#' Handles both quoted GTF style (gene_id "ENSG00000141510";) and unquoted.
gtf_attr <- function(attrs, key) {
  # The key must begin an attribute, i.e. sit at the start of the field or
  # just after a ";". Without that anchor a request for "gene_id" also
  # matches "ref_gene_id" -- and StringTie, GENCODE and RefSeq GTFs all
  # emit attributes of that shape, so the wrong value is returned silently.
  pat <- paste0("(^|;)\\s*", key, "\\s+\"?([^\";]+)\"?")
  m <- regmatches(attrs, regexec(pat, attrs))
  vapply(m, function(x) if (length(x) >= 3L) x[3] else NA_character_,
         character(1))
}

#' Compute union exon length per gene from a GTF.
#'
#' @param gtf_file path to a .gtf or .gtf.gz
#' @param feature which feature rows to use; "exon" is what you want
#' @param id_attr the attribute naming the gene, usually gene_id
#' @param verbose progress messages
#' @return data.frame(gene_id, gene_length_bp, n_exons)
gene_lengths_from_gtf <- function(gtf_file, feature = "exon",
                                  id_attr = "gene_id", verbose = TRUE) {
  if (!file.exists(gtf_file)) {
    stop("[gene_lengths] GTF not found: ", gtf_file, call. = FALSE)
  }
  if (verbose) message("reading ", basename(gtf_file))
  con <- if (grepl("[.]gz$", gtf_file)) gzfile(gtf_file, "rt") else file(gtf_file, "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- lines[!startsWith(lines, "#")]
  if (!length(lines)) {
    stop("[gene_lengths] ", basename(gtf_file), " has no data lines.",
         call. = FALSE)
  }

  parts <- strsplit(lines, "\t", fixed = TRUE)
  ok <- lengths(parts) >= 9L
  if (!any(ok)) {
    stop("[gene_lengths] ", basename(gtf_file),
         " has no line with 9 tab-separated columns; is this a GTF?",
         call. = FALSE)
  }
  parts <- parts[ok]

  feat <- vapply(parts, `[`, character(1), 3L)
  keep <- feat == feature
  if (!any(keep)) {
    stop(sprintf(
      paste0("[gene_lengths] %s has no '%s' rows (saw: %s). Union exon ",
             "length cannot be computed from anything else."),
      basename(gtf_file), feature,
      paste(utils::head(sort(unique(feat)), 8), collapse = ", ")
    ), call. = FALSE)
  }
  parts <- parts[keep]
  if (verbose) message(length(parts), " ", feature, " rows")

  start <- as.integer(vapply(parts, `[`, character(1), 4L))
  end <- as.integer(vapply(parts, `[`, character(1), 5L))
  attrs <- vapply(parts, `[`, character(1), 9L)
  gid <- gtf_attr(attrs, id_attr)

  bad <- is.na(gid) | !nzchar(gid)
  if (all(bad)) {
    stop(sprintf(
      "[gene_lengths] no '%s' attribute found on any %s row of %s.",
      id_attr, feature, basename(gtf_file)
    ), call. = FALSE)
  }
  if (any(bad)) {
    warning(sprintf("[gene_lengths] %d %s rows have no %s; dropped.",
                    sum(bad), feature, id_attr), call. = FALSE)
    start <- start[!bad]; end <- end[!bad]; gid <- gid[!bad]
  }
  if (anyNA(start) || anyNA(end)) {
    stop("[gene_lengths] non-numeric start/end coordinates in ",
         basename(gtf_file), call. = FALSE)
  }

  if (verbose) message("merging exons for ", length(unique(gid)), " genes")
  idx <- split(seq_along(gid), gid)
  lens <- vapply(idx, function(i) union_width(start[i], end[i]), integer(1))
  out <- data.frame(
    gene_id = names(idx),
    gene_length_bp = as.integer(lens),
    n_exons = as.integer(lengths(idx)),
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  attr(out, "source_gtf") <- normalizePath(gtf_file, winslash = "/",
                                           mustWork = FALSE)
  out
}

#' Read a cached gene-length table, or build it and cache it.
#'
#' Refuses a cache built from a different GTF. That mismatch is invisible
#' downstream: the gene ids still match and the lengths are simply from
#' another annotation build.
cached_gene_lengths <- function(gtf_file, cache_file, verbose = TRUE, ...) {
  want <- normalizePath(gtf_file, winslash = "/", mustWork = FALSE)
  if (file.exists(cache_file)) {
    hdr <- readLines(cache_file, n = 1L, warn = FALSE)
    if (startsWith(hdr, "#source_gtf=")) {
      had <- sub("^#source_gtf=", "", hdr)
      if (!identical(had, want)) {
        stop(sprintf(
          paste0("[gene_lengths] the cache at %s was built from a different ",
                 "GTF.\n  cache: %s\n  asked: %s\nDelete the cache or point ",
                 "at the GTF that made it. Reusing it would give you lengths ",
                 "from another annotation build, with matching gene ids and ",
                 "no visible symptom."),
          cache_file, had, want
        ), call. = FALSE)
      }
      if (verbose) message("using cached gene lengths: ", cache_file)
      return(utils::read.delim(cache_file, comment.char = "#",
                               stringsAsFactors = FALSE))
    }
    stop(sprintf(
      paste0("[gene_lengths] the cache at %s has no #source_gtf= header, so ",
             "there is no way to tell which annotation built it. Delete it ",
             "and let this rebuild."),
      cache_file
    ), call. = FALSE)
  }
  gl <- gene_lengths_from_gtf(gtf_file, verbose = verbose, ...)
  con <- file(cache_file, "wt")
  writeLines(paste0("#source_gtf=", want), con)
  utils::write.table(gl, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
  if (verbose) message("wrote gene lengths: ", cache_file)
  gl
}
