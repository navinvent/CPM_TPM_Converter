# run_tests.R -- self-contained test suite for CPM_TPM_Converter.
#
#   Rscript tests/run_tests.R
#
# Exits non-zero if any test fails, if the number of tests that ran does not
# match EXPECTED, or if the suite itself cannot set up. A suite that silently
# runs nothing is indistinguishable from a suite that passes, so the count is
# asserted.

EXPECTED <- 25L

.args_raw <- commandArgs(trailingOnly = FALSE)
.filearg <- grep("^--file=", .args_raw, value = TRUE)
HERE <- if (length(.filearg)) {
  dirname(normalizePath(sub("^--file=", "", .filearg[1])))
} else {
  getwd()
}
ROOT <- normalizePath(file.path(HERE, ".."))

source(file.path(ROOT, "R", "gene_lengths.R"))
source(file.path(ROOT, "R", "cpm_to_tpm.R"))

GTF <- file.path(ROOT, "example", "example.gtf")
CPM <- file.path(ROOT, "example", "example_cpm.tsv")
for (f in c(GTF, CPM)) {
  if (!file.exists(f)) {
    cat("BROKEN: example input missing:", f, "\n")
    quit(status = 1L)
  }
}

n_run <- 0L
n_fail <- 0L
check <- function(label, ok, detail = "") {
  n_run <<- n_run + 1L
  verdict <- if (isTRUE(ok)) "PASS" else if (isFALSE(ok)) "FAIL" else "BROKEN"
  if (!identical(verdict, "PASS")) n_fail <<- n_fail + 1L
  cat(sprintf("%-7s %s%s\n", verdict, label,
              if (nzchar(detail)) paste0("  [", detail, "]") else ""))
}
errs <- function(expr) {
  tryCatch({ force(expr); NULL }, error = function(e) conditionMessage(e))
}

cat("== gene_lengths ==\n")

gl <- gene_lengths_from_gtf(GTF, verbose = FALSE)

check("GTF yields one row per gene",
      nrow(gl) == 4L, paste("rows =", nrow(gl)))

check("gene_length_bp is the UNION of exons, not their sum",
      gl$gene_length_bp[gl$gene_id == "ENSG00000000001"] == 700L,
      paste("union =", gl$gene_length_bp[gl$gene_id == "ENSG00000000001"],
            "naive sum = 1000"))

check("single-exon gene length is the exon width",
      gl$gene_length_bp[gl$gene_id == "ENSG00000000002"] == 1000L)

check("n_exons counts merged intervals, not GTF lines",
      gl$n_exons[gl$gene_id == "ENSG00000000001"] == 4L)

check("no gene has zero or negative length",
      all(gl$gene_length_bp > 0L))

check("union_width merges touching intervals",
      union_width(c(1, 11), c(10, 20)) == 20L,
      paste("got", union_width(c(1, 11), c(10, 20))))

check("union_width merges a fully contained interval",
      union_width(c(1, 3), c(100, 5)) == 100L,
      paste("got", union_width(c(1, 3), c(100, 5))))

check("union_width is order-independent",
      union_width(c(50, 1), c(60, 10)) == union_width(c(1, 50), c(10, 60)))

check("gtf_attr pulls a quoted value",
      identical(gtf_attr('gene_id "X1"; gene_name "Y";', "gene_id"), "X1"))

check("gtf_attr returns NA for an absent key",
      is.na(gtf_attr('gene_id "X1";', "transcript_id")))

check("gtf_attr does not match a key that is a suffix of another",
      identical(gtf_attr('ref_gene_id "BAD"; gene_id "GOOD";', "gene_id"),
                "GOOD"))

check("a GTF with no exon rows is refused, not silently empty",
      {
        tmp <- tempfile(fileext = ".gtf")
        writeLines("chr1\tx\tgene\t1\t9\t.\t+\t.\tgene_id \"A\";", tmp)
        msg <- errs(gene_lengths_from_gtf(tmp, verbose = FALSE))
        on.exit(unlink(tmp), add = TRUE)
        !is.null(msg) && grepl("exon", msg, ignore.case = TRUE)
      })

cat("\n== cache ==\n")

cache <- tempfile(fileext = ".tsv")
gl1 <- cached_gene_lengths(GTF, cache, verbose = FALSE)
check("cache is written on first call", file.exists(cache))
gl2 <- cached_gene_lengths(GTF, cache, verbose = FALSE)
check("cache round-trips identical lengths",
      identical(gl1$gene_length_bp, gl2$gene_length_bp))

other_gtf <- tempfile(fileext = ".gtf")
invisible(file.copy(GTF, other_gtf))
msg <- errs(cached_gene_lengths(other_gtf, cache, verbose = FALSE))
check("a cache built from a DIFFERENT GTF is refused, not reused",
      !is.null(msg) && grepl("source_gtf|different", msg, ignore.case = TRUE),
      if (is.null(msg)) "no error raised -- the cache was silently reused"
      else substr(msg, 1, 60))
unlink(c(cache, other_gtf))

cat("\n== cpm_to_tpm ==\n")

expr <- read.delim(CPM, stringsAsFactors = FALSE, check.names = FALSE)
tpm <- cpm_to_tpm(expr, gl, verbose = FALSE)
samp <- attr(tpm, "sample_columns")

check("sample columns detected without being named",
      identical(samp, c("S1", "S2", "S3")), paste(samp, collapse = ","))

check("every sample column sums to 1e6",
      all(abs(colSums(tpm[, samp]) - 1e6) < 1e-3),
      paste(round(colSums(tpm[, samp]), 3), collapse = " "))

check("versioned gene ids still match the unversioned annotation",
      attr(tpm, "match_rate") == 1,
      paste("match rate =", attr(tpm, "match_rate")))

check("TPM reorders by length: the shortest gene gains",
      {
        # DDD is 200 bp with the LOWEST CPM (100000) and must end up with a
        # higher TPM than BBB, which is 1000 bp with 3x the CPM.
        d <- tpm$S1[tpm$gene_name == "DDD"]
        b <- tpm$S1[tpm$gene_name == "BBB"]
        d > b
      })

check("row order and gene ids are preserved",
      identical(tpm$gene_id, expr$gene_id))

cat("\n-- the denominator trap --\n")
# The source notebook merged lengths with all.x = TRUE and rescaled with
# sum(..., na.rm = TRUE). Unmatched genes became NA and dropped OUT of the
# denominator, so the columns still summed to exactly 1e6 and nothing looked
# wrong -- the matrix was just normalised over the matched subset.
gl_partial <- gl[gl$gene_id != "ENSG00000000004", ]
msg <- errs(cpm_to_tpm(expr, gl_partial, min_match_rate = 0.9, verbose = FALSE))
check("a low match rate is REFUSED rather than silently renormalised",
      !is.null(msg) && grepl("match", msg, ignore.case = TRUE),
      if (is.null(msg)) "no error -- 25% of genes vanished from the denominator"
      else substr(msg, 1, 60))

dropped <- suppressWarnings(
  cpm_to_tpm(expr, gl_partial, min_match_rate = 0.5,
             drop_unmatched = TRUE, verbose = FALSE)
)
check("--drop-unmatched drops the row rather than keeping an NA",
      nrow(dropped) == 3L && !any(is.na(dropped$S1)),
      paste("rows =", nrow(dropped)))

check("the dropped-gene matrix is explicitly renormalised to 1e6",
      all(abs(colSums(dropped[, attr(dropped, "sample_columns")]) - 1e6) < 1e-3))

check("a non-numeric extra column is not treated as a sample",
      {
        e2 <- expr
        e2$notes <- c("a", "b", "c", "d")
        t2 <- suppressWarnings(cpm_to_tpm(e2, gl, verbose = FALSE))
        !("notes" %in% attr(t2, "sample_columns"))
      })

check("a missing gene column is refused by name",
      {
        msg <- errs(cpm_to_tpm(expr, gl, gene_col = "ensembl", verbose = FALSE))
        !is.null(msg) && grepl("ensembl", msg, fixed = TRUE)
      })

cat("\n")
cat("tests run: ", n_run, " (expected ", EXPECTED, ")\n", sep = "")
cat("failures : ", n_fail, "\n", sep = "")
if (n_run != EXPECTED) {
  cat("BROKEN: the suite did not run the number of tests it declares.\n")
  quit(status = 1L)
}
if (n_fail > 0L) quit(status = 1L)
cat("ALL PASS\n")
