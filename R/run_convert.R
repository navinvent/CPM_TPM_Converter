# run_convert.R -- command-line entry point for CPM -> TPM conversion.
#
#   Rscript R/run_convert.R --cpm <file> --gtf <file> --out <file> [options]
#
# Options:
#   --cpm <file>        Input matrix: genes in rows, samples in columns,
#                       tab- or comma-separated, with a header.
#   --gtf <file>        GTF/GFF annotation used to compute union exon lengths.
#   --out <file>        Output TSV.
#   --lengths <file>    Gene-length cache. Written if absent, reused if it
#                       matches --gtf. Optional.
#   --gene-col <name>   Gene identifier column. Default "gene_id".
#   --meta-cols <a,b>   Columns that are annotation, not samples.
#                       Default "gene_id,gene_name,gene_biotype".
#   --min-match <0..1>  Refuse to convert below this gene match rate.
#                       Default 0.8.
#   --drop-unmatched    Drop unmatched genes instead of refusing. Changes the
#                       denominator: read the warning it prints.
#   --keep-versions     Do not strip ".N" Ensembl version suffixes.
#
# This script sources its own helpers relative to its own location, so it can
# be run from any working directory.

suppressWarnings({
  .args_raw <- commandArgs(trailingOnly = FALSE)
  .filearg <- grep("^--file=", .args_raw, value = TRUE)
  .here <- if (length(.filearg)) {
    dirname(normalizePath(sub("^--file=", "", .filearg[1])))
  } else {
    getwd()
  }
})

source(file.path(.here, "gene_lengths.R"))
source(file.path(.here, "cpm_to_tpm.R"))

arg_value <- function(args, flag, default = NULL) {
  i <- which(args == flag)
  if (!length(i)) {
    return(default)
  }
  if (length(i) > 1L) {
    stop("[run_convert] ", flag, " given more than once.", call. = FALSE)
  }
  if (i == length(args)) {
    stop("[run_convert] ", flag, " needs a value.", call. = FALSE)
  }
  args[i + 1L]
}

arg_flag <- function(args, flag) flag %in% args

read_matrix <- function(path) {
  if (!file.exists(path)) {
    stop("[run_convert] matrix not found: ", path, call. = FALSE)
  }
  sep <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"
  df <- utils::read.delim(path,
    sep = sep, header = TRUE, check.names = FALSE,
    stringsAsFactors = FALSE, comment.char = ""
  )
  if (!nrow(df)) {
    stop("[run_convert] matrix has no rows: ", path, call. = FALSE)
  }
  df
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  known <- c(
    "--cpm", "--gtf", "--out", "--lengths", "--gene-col", "--meta-cols",
    "--min-match", "--drop-unmatched", "--keep-versions", "--help", "-h"
  )
  unknown <- grep("^--", args, value = TRUE)
  unknown <- setdiff(unknown, known)
  if (length(unknown)) {
    stop("[run_convert] unknown option(s): ", paste(unknown, collapse = ", "),
      "\n  Known options: ", paste(known, collapse = " "),
      call. = FALSE
    )
  }

  if (!length(args) || arg_flag(args, "--help") || arg_flag(args, "-h")) {
    cat(
      "Usage: Rscript R/run_convert.R --cpm <file> --gtf <file> --out <file>\n",
      "       [--lengths <cache>] [--gene-col <name>] [--meta-cols <a,b,c>]\n",
      "       [--min-match <0..1>] [--drop-unmatched] [--keep-versions]\n",
      sep = ""
    )
    return(invisible(NULL))
  }

  cpm_path <- arg_value(args, "--cpm")
  gtf_path <- arg_value(args, "--gtf")
  out_path <- arg_value(args, "--out")
  for (nm in c("--cpm", "--gtf", "--out")) {
    if (is.null(arg_value(args, nm))) {
      stop("[run_convert] ", nm, " is required.", call. = FALSE)
    }
  }

  cache_path <- arg_value(args, "--lengths")
  gene_col <- arg_value(args, "--gene-col", "gene_id")
  meta_cols <- strsplit(
    arg_value(args, "--meta-cols", "gene_id,gene_name,gene_biotype"),
    ",", fixed = TRUE
  )[[1]]
  meta_cols <- trimws(meta_cols)
  meta_cols <- meta_cols[nzchar(meta_cols)]

  min_match <- suppressWarnings(as.numeric(arg_value(args, "--min-match", "0.8")))
  if (is.na(min_match) || min_match < 0 || min_match > 1) {
    stop("[run_convert] --min-match must be a number between 0 and 1.",
      call. = FALSE
    )
  }

  expr <- read_matrix(cpm_path)

  gl <- if (is.null(cache_path)) {
    gene_lengths_from_gtf(gtf_path)
  } else {
    cached_gene_lengths(gtf_path, cache_path)
  }

  tpm <- cpm_to_tpm(
    expr          = expr,
    gene_lengths  = gl,
    gene_col      = gene_col,
    meta_cols     = meta_cols,
    strip_versions = !arg_flag(args, "--keep-versions"),
    min_match_rate = min_match,
    drop_unmatched = arg_flag(args, "--drop-unmatched"),
    verbose       = TRUE
  )

  out_dir <- dirname(out_path)
  if (nzchar(out_dir) && !dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  utils::write.table(tpm, out_path,
    sep = "\t", quote = FALSE,
    row.names = FALSE
  )
  cat("[run_convert] wrote ", out_path, " (", nrow(tpm), " genes, ",
    length(attr(tpm, "sample_columns")), " samples)\n",
    sep = ""
  )
  invisible(tpm)
}

if (sys.nframe() == 0L || identical(environment(), globalenv())) {
  if (!interactive()) main()
}
