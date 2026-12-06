# CPM_TPM_Converter

Converts a CPM expression matrix to TPM using union-exon gene lengths, and
**refuses to convert** when too few genes match the annotation — because that
particular failure produces a matrix whose columns still sum to exactly
1,000,000 and therefore looks correct.

Base R only. No Bioconductor, no `GenomicFeatures`, no `txdbmaker`, no
`data.table`.

## The failure this exists to prevent

CPM is already library-size normalised; TPM additionally divides by gene
length. The usual conversion is:

```
RPK_g = CPM_g / (length_g / 1000)
TPM_g = RPK_g / sum(RPK) * 1e6
```

The ordinary way to write this is a left join of lengths onto the matrix,
followed by a rescale with `na.rm = TRUE`:

```r
m <- merge(expr, lengths, by = "gene_id", all.x = TRUE)   # unmatched -> NA
m$rpk <- m$CPM / (m$gene_length_bp / 1000)                # NA propagates
m$tpm <- m$rpk / sum(m$rpk, na.rm = TRUE) * 1e6           # NA leaves the sum
```

Every unmatched gene drops out of the **denominator**. The genes that did
match are inflated to fill the gap, each column still sums to 1e6, and no
warning is printed. If 30% of your genes failed to match — mismatched
annotation release, Ensembl version suffixes, gene symbols against Ensembl
IDs — you get a matrix that is normalised over 70% of the transcriptome and
nothing in it says so.

`cpm_to_tpm()` computes the match rate first and stops below
`min_match_rate` (default 0.8) with that explanation. There is no mode in
which it quietly renormalises over a subset: `drop_unmatched = TRUE` removes
the rows, says how many, and renormalises explicitly.

## Three more quiet failures it closes

| | What goes wrong | What this does |
|---|---|---|
| **Summed exons** | Adding exon widths double-counts bases shared by two transcripts, inflating length and deflating TPM | `union_width()` merges overlapping exons per gene before measuring |
| **Attribute prefixes** | A regex for `gene_id` also matches `ref_gene_id`, which StringTie, GENCODE and RefSeq all emit — the wrong value is returned with no error | the key must start the attribute (`(^\|;)` anchored) |
| **Stale length cache** | A cache built from one GTF is reused against another, so lengths belong to a different annotation release | the cache stores `#source_gtf=` and is **refused**, not reused, when it does not match |

## Use

```sh
Rscript R/run_convert.R \
  --cpm      matrix_cpm.tsv \
  --gtf      gencode.v44.annotation.gtf \
  --lengths  gene_lengths.tsv \
  --out      matrix_tpm.tsv
```

```
--cpm <file>        genes in rows, samples in columns, header, tab or comma
--gtf <file>        GTF/GFF used for union exon lengths
--out <file>        output TSV
--lengths <file>    length cache; written if absent, reused only if it matches --gtf
--gene-col <name>   gene identifier column (default gene_id)
--meta-cols <a,b>   annotation columns that are not samples
                    (default gene_id,gene_name,gene_biotype)
--min-match <0..1>  refuse below this gene match rate (default 0.8)
--drop-unmatched    drop unmatched genes and renormalise, instead of refusing
--keep-versions     do not strip ".N" Ensembl version suffixes
```

Or from R:

```r
source("R/gene_lengths.R")
source("R/cpm_to_tpm.R")

gl  <- cached_gene_lengths("gencode.v44.annotation.gtf", "gene_lengths.tsv")
tpm <- cpm_to_tpm(read.delim("matrix_cpm.tsv"), gl)

attr(tpm, "match_rate")       # read this
attr(tpm, "sample_columns")   # and this
```

Sample columns are **detected**, not assumed: every numeric column that is
not in `meta_cols`. A non-numeric extra column is excluded and warned about
rather than silently treated as a sample.

## Worked example

`example/` holds a four-gene synthetic GTF and a matching CPM matrix. No
real data. Gene `ENSG00000000001` has two transcripts whose exons overlap:

```
T1: 1000-1199 (200 bp), 2000-2299 (300 bp)
T2: 1000-1099 (100 bp), 2100-2499 (400 bp)

naive sum of widths : 1000 bp
union exon length   :  700 bp
```

The exon rows also carry a decoy `ref_gene_id "DECOY_SHOULD_NOT_WIN"`, so
the end-to-end run exercises the attribute anchor rather than only the unit
test.

```sh
Rscript tests/run_tests.R   # 25 tests
```

The suite asserts the number of tests that ran against a declared
`EXPECTED`, because a suite that silently runs nothing is indistinguishable
from one that passes.

## Getting a GTF

Union exon lengths require the same annotation your counts were quantified
against. Take the GTF from the source you used:

- **GENCODE** — https://www.gencodegenes.org/human/ (comprehensive, CHR)
- **Ensembl** — https://ftp.ensembl.org/pub/ (`gtf/homo_sapiens/`)
- **RefSeq** — https://ftp.ncbi.nlm.nih.gov/genomes/refseq/

Release matters. A v44 GTF against v38 counts will match most genes and
mis-measure the rest; the match-rate refusal catches the gross case, not a
one-release drift.

### Public CPM/count matrices to try this on

- **GEO** — https://www.ncbi.nlm.nih.gov/geo/ (many series ship a processed
  counts or CPM matrix as a supplementary file)
- **recount3** — https://rna.recount.bio/ (uniformly processed counts,
  with the annotation stated)
- **GTEx** — https://gtexportal.org/home/downloads/adult-gtex (bulk
  gene-level data; note GTEx publishes TPM directly)
- **TCGA via GDC** — https://portal.gdc.cancer.gov/

If you already have TPM, you do not need this. It is for the case where a
pipeline handed you CPM and a downstream method wants TPM.

## What this does not do

- It does not compute CPM from raw counts. Start from counts and use
  `edgeR::cpm()` or equivalent.
- It does not convert TPM back to CPM. That needs the library sizes, which
  CPM has already discarded.
- It does not handle transcript-level quantification. Gene level only.
- It does not reconcile gene symbols against Ensembl IDs. Match on stable
  IDs; symbols are not unique and not stable across releases.

## Files

```
R/gene_lengths.R   union_width, gtf_attr, gene_lengths_from_gtf,
                   cached_gene_lengths
R/cpm_to_tpm.R     strip_version, detect_sample_columns, cpm_to_tpm
R/run_convert.R    command-line entry point
example/           synthetic GTF + CPM matrix
tests/run_tests.R  25 tests
```

MIT licensed. No data of any kind is included or expected to be committed —
`.gitignore` refuses the usual expression-matrix formats.
