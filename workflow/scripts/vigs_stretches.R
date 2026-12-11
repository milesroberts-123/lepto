#!/usr/bin/env Rscript
## Clean-stretch finder for VIGS target design.
##
## Input is a mummer -maxmatch table (query = one target transcript, reference =
## the whole transcriptome). Every match outside the target's own gene is
## converted to the interval of target bases it covers; a base is usable only
## if no such interval contains it. Runs of usable bases longer than min_len are
## the candidate inserts.
##
## This is the base-coverage criterion: it is stricter than testing whether a
## 19-mer starts at a position, because a base inside an off-target match is
## removed even when no queried k-mer begins there. Coordinates are 1-based
## inclusive, matching `seqkit subseq -r`.
##
## Run through snakemake's `script:` directive:
##   input:  tsv  (mummer table)
##   output: tsv  (one row per clean stretch)
##   params: min_len, exclude (comma-separated gene IDs, may be "")

tsv     <- snakemake@input[["tsv"]]
out     <- snakemake@output[["tsv"]]
target  <- snakemake@wildcards[["target"]]
k       <- as.integer(snakemake@params[["k"]])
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

## ---- bases covered by any off-target match --------------------------------
## matches to the target's own gene (other isoforms) are allowed, as is any
## gene listed in vigs_exclude_off_targets
ok_ref <- gene(mm$ref) == own | gene(mm$ref) %in% gene(exclude)
off    <- mm[!ok_ref, , drop = FALSE]

covered <- logical(qlen)
for (i in seq_len(nrow(off))) {
  lo <- max(1L, off$qry_start[i])
  hi <- min(qlen, off$qry_end[i])
  if (hi >= lo) covered[lo:hi] <- TRUE
}

## ---- runs of uncovered bases ----------------------------------------------
r      <- rle(!covered)
ends   <- cumsum(r$lengths)
starts <- c(1L, head(ends, -1L) + 1L)

res <- data.frame(
  target   = character(0),
  nt_start = integer(0),
  nt_end   = integer(0),
  nt_len   = integer(0),
  n_kmer   = integer(0)
)
if (any(r$values)) {
  res <- data.frame(
    target   = target,
    nt_start = starts[r$values],
    nt_end   = ends[r$values],
    stringsAsFactors = FALSE
  )
  ## length of the run of uncovered bases, before any widening
  res$nt_len <- res$nt_end - res$nt_start + 1L
  ## k-mer starts fully inside the run, for reference
  res$n_kmer <- pmax(0L, res$nt_len - (k - 1L))
  ## the min_len filter applies to clean base sequence, not to the flanks
  res        <- res[res$nt_len > min_len, , drop = FALSE]

  ## widen each run by k-1 on both sides: the window is then bounded by clean
  ## k-mer starts rather than by covered bases. No off-target k-mer lies fully
  ## inside the widened window (any k-mer contained in it starts inside the
  ## clean run), so this recovers the flanks without admitting a match.
  res$nt_start <- pmax(1L, res$nt_start - (k - 1L))
  res$nt_end   <- pmin(qlen, res$nt_end + (k - 1L))
  res$nt_len   <- res$nt_end - res$nt_start + 1L

  res <- res[, c("target", "nt_start", "nt_end", "nt_len", "n_kmer")]
  res <- res[order(-res$nt_len, res$nt_start), , drop = FALSE]
}

dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("%s: %d clean stretches > %d nt (qlen %d)", target, nrow(res), min_len, qlen))
