#!/usr/bin/env Rscript
# Run one labelled R chunk from an .Rmd in a fresh session, with the
# notebook's setup objects (today, pub_theme, libraries) available.
#
# Usage: Rscript workflow/scripts/knit_chunk.R <rmd> <chunk-label> [workdir]
#
# The notebook's working directory matters for relative paths, so pass the
# directory the chunk expects (workflow/notebooks for this project).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("usage: knit_chunk.R <rmd> <chunk-label> [workdir]", call. = FALSE)
}
rmd     <- normalizePath(args[1], mustWork = TRUE)
label   <- args[2]
workdir <- if (length(args) >= 3) args[3] else dirname(rmd)
setwd(workdir)

lines <- readLines(rmd, warn = FALSE)
start <- grep(sprintf("^```\\{r[ ,]%s[ ,}]", label), lines)
if (!length(start)) stop("chunk not found: ", label, call. = FALSE)
start <- start[1]
end <- start + grep("^```\\s*$", lines[(start + 1):length(lines)])[1]
code <- lines[(start + 1):(end - 1)]

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(tibble); library(stringr)
  library(data.table); library(ape); library(grid); library(rventures)
})
if (requireNamespace("scico", quietly = TRUE)) library(scico)

today <- Sys.Date()
pub_theme <- theme_classic(base_size = 9) +
  theme(text = element_text(family = "Helvetica", colour = "black"),
        axis.text = element_text(colour = "black", size = rel(0.9)),
        strip.text = element_text(colour = "black", size = rel(0.95)),
        legend.text = element_text(size = rel(0.9)),
        plot.title = element_text(hjust = 0.5, size = rel(1)),
        panel.grid.minor = element_blank(), strip.background = element_blank())

fig_w_single <- 90; fig_w_1p5 <- 144; fig_w_double <- 184; fig_h_max <- 199
col_pink  <- "#AF4D96"   # scico bam, begin = 0.15
col_green <- "#578A37"   # scico bam, begin = 0.85
col_grey  <- "grey45"

save_fig <- function(plot, name, width_mm = fig_w_double, height_mm = fig_w_1p5,
                     dir = NULL) {
  if (is.null(dir)) dir <- file.path("../../results/by-date", today)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  stem <- file.path(dir, name)
  ggsave(paste0(stem, ".pdf"), plot, width = width_mm, height = height_mm,
         units = "mm", device = cairo_pdf, bg = "white")
  ggsave(paste0(stem, ".png"), plot, width = width_mm, height = height_mm,
         units = "mm", dpi = 600, bg = "white")
  invisible(stem)
}

cat("chunk:", label, "start", format(Sys.time()), "\n", flush = TRUE)
eval(parse(text = code), envir = globalenv())
cat("chunk:", label, "done", format(Sys.time()), "\n", flush = TRUE)
