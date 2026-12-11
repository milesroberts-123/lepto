#!/usr/bin/env Rscript
## Clean-stretch finder for VIGS target design.
##
## Input is a mummer -maxmatch table (query = one target transcript, reference =
## the whole transcriptome). One row per maximal exact match of length >= k, so
## a match of length L covers L - k + 1 k-mer starts of the query.
##
## A k-mer start is usable only if no maximal match to a transcript outside the
## target's own gene covers it; the runs of usable starts are the candidate
## inserts. Coordinates are 1-based inclusive, matching `seqkit subseq -r`.
##
## Run through snakemake's `script:` directive:
##   input:  tsv  (mummer table)
##   output: tsv  (one row per clean stretch)
##   params: target, k, min_len, exclude (comma-separated gene IDs, may be "")

tsv     <- snakemake@input[["tsv"]]
out     <- snakemake@output[["tsv"]]
target  <- snakemake@wildcards[["target"]]
k       <- as.integer(snakemake@wildcards[["k"]])
min_len <- as.integer(snakemake@params[["min_len"]])
exclude <- snakemake@params[["exclude"]]
exclude <- if (is.null(exclude) || !nzchar(exclude)) character(0) else strsplit(exclude, ",")[[1]]

## ---- parse the mummer table -------------------------------------------------
lines <- readLines(tsv, warn = FALSE)
lines <- lines[nzchar(trimws(lines))]
if (length(lines) == 0L) stop("empty mummer table: ", tsv)

is_header <- startsWith(trimws(lines), ">")
qnames    <- sub("^>\\s*", "", trimws(lines[is_header]))
qnames    <- sub("\\s.*$", "", qnames)          # drop anything after the ID
rows      <- cumsum(is_header)[!is_header]
parts     <- strsplit(trimws(lines[!is_header]), "\\s+")

mm <- data.frame(
  query     = qnames[rows],
  ref       = vapply(parts, `[`, "", 1L),
  qry_start = as.integer(vapply(parts, `[`, "", 3L)),
  len       = as.integer(vapply(parts, `[`, "", 4L)),
  stringsAsFactors = FALSE
)
mm$qry_end <- mm$qry_start + mm$len - 1L

## this table holds one target; keep its own section only
mm <- mm[mm$query == target, , drop = FALSE]
if (nrow(mm) == 0L) stop("no matches for target ", target, " in ", tsv)

gene <- function(x) sub("\\..*$", "", x)
own  <- gene(target)

## ---- query length from the self match --------------------------------------
self <- mm[gene(mm$ref) == own, , drop = FALSE]
if (nrow(self) == 0L) stop("no self match for ", target, ": cannot infer query length")
qlen <- max(self$len)

## ---- positions blocked by any off-target match -----------------------------
## matches to the target's own gene (other isoforms) are allowed; so is any
## gene listed in vigs_exclude_off_targets
ok_ref <- gene(mm$ref) == own | gene(mm$ref) %in% gene(exclude)
blocks <- mm[!ok_ref, , drop = FALSE]
blocks <- blocks[order(blocks$qry_start), , drop = FALSE]

blocked <- logical(qlen - k + 1L)
for (i in seq_len(nrow(blocks))) {
  lo <- blocks$qry_start[i]
  hi <- blocks$qry_end[i] - k + 1L
  if (hi >= lo) blocked[lo:hi] <- TRUE
}

## ---- runs of unblocked k-mer starts ----------------------------------------
r     <- rle(blocked)
ends  <- cumsum(r$lengths)
starts <- c(1L, head(ends, -1L) + 1L)

res <- data.frame(
  target   = character(0),
  nt_start = integer(0),
  nt_end   = integer(0),
  nt_len   = integer(0),
  n_kmer   = integer(0)
)
if (any(!r$values)) {
  res <- data.frame(
    target   = target,
    nt_start = starts[!r$values],
    n_kmer   = r$lengths[!r$values],
    stringsAsFactors = FALSE
  )
  res$nt_end <- res$nt_start + res$n_kmer - 1L + k - 1L
  res$nt_len <- res$nt_end - res$nt_start + 1L
  res        <- res[res$nt_len >= min_len, c("target", "nt_start", "nt_end", "nt_len", "n_kmer")]
  res        <- res[order(-res$nt_len, res$nt_start), , drop = FALSE]
}

dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("%s: %d clean stretches >= %d nt (qlen %d)", target, nrow(res), min_len, qlen))
