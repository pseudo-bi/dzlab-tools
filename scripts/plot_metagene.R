#!/usr/bin/env Rscript
# Plot metagene profiles written by `dzmeth` (the *.average.tsv files).
#
# Usage:
#   Rscript scripts/plot_metagene.R --out profile.png \
#       --tss "wild type=out/ends/CG_5.average.tsv" \
#       --tts "wild type=out/ends/CG_3.average.tsv"
#
# Options (all optional except --out and at least one --tss / --tts):
#   --out FILE        output file; .png or .pdf (decided by the extension)
#   --tss LABEL=FILE  average table of the 5' end (TSS) analysis; repeat for several samples
#   --tts LABEL=FILE  average table of the 3' end (TTS) analysis; repeat for several samples
#   --title TEXT      plot title
#   --ylab TEXT       y-axis label (default "Mean methylation")
#   --min-genes N     hide bins averaged over fewer than N genes (default 5)
#   --ci se|none      shaded band: mean +/- standard error ("se", default) or none
#   --ylim LO,HI      y-axis range (default: the range of the data, within 0 to 1)
#   --width W --height H   size in inches (default 8 x 4 for two panels, 5 x 4 for one)
#
# Input: tab-separated, header  bin mean std var ste numscores 25% 50% 75%.
# `bin` is the start of each bin in bp relative to the end of the gene (the TSS or
# TTS); `NA` marks bins without data.  Only base R is used; no packages are needed.

args <- commandArgs(trailingOnly = TRUE)

usage <- function(msg = NULL) {
  if (!is.null(msg)) cat("plot_metagene.R:", msg, "\n", file = stderr())
  cat("Usage: Rscript plot_metagene.R --out FILE (--tss LABEL=FILE)... (--tts LABEL=FILE)...\n",
      "       [--title T] [--ylab T] [--min-genes N] [--ci se|none] [--ylim LO,HI]\n",
      "       [--width W] [--height H]\n", file = stderr(), sep = "")
  quit(status = 2)
}

opt <- list(out = NULL, tss = character(), tts = character(), title = "", ylab = "Mean methylation",
            min_genes = 5, ci = "se", ylim = NULL, width = NULL, height = 4)
i <- 1
while (i <= length(args)) {
  a <- args[i]
  if (a %in% c("-h", "--help")) usage()
  if (i == length(args)) usage(paste("missing value after", a))
  v <- args[i + 1]
  switch(a,
    "--out" = { opt$out <- v },
    "--tss" = { opt$tss <- c(opt$tss, v) },
    "--tts" = { opt$tts <- c(opt$tts, v) },
    "--title" = { opt$title <- v },
    "--ylab" = { opt$ylab <- v },
    "--min-genes" = { opt$min_genes <- as.numeric(v) },
    "--ci" = { opt$ci <- v },
    "--ylim" = { opt$ylim <- as.numeric(strsplit(v, ",")[[1]]) },
    "--width" = { opt$width <- as.numeric(v) },
    "--height" = { opt$height <- as.numeric(v) },
    usage(paste("unknown option", a)))
  i <- i + 2
}
if (is.null(opt$out)) usage("--out is required")
if (!length(opt$tss) && !length(opt$tts)) usage("give at least one --tss or --tts table")
if (!opt$ci %in% c("se", "none")) usage("--ci must be se or none")
if (file.exists(opt$out)) {
  cat("plot_metagene.R: refusing to overwrite existing file", opt$out, "\n", file = stderr())
  quit(status = 1)
}

read_average <- function(spec) {
  eq <- regexpr("=", spec, fixed = TRUE)
  label <- if (eq > 0) substr(spec, 1, eq - 1) else basename(spec)
  path <- if (eq > 0) substr(spec, eq + 1, nchar(spec)) else spec
  if (!file.exists(path)) stop("no such file: ", path)
  header <- strsplit(readLines(path, n = 1), "\t")[[1]]
  # data lines end with a tab, i.e. have one more (empty) field than the header
  d <- read.table(path, sep = "\t", skip = 1, header = FALSE, na.strings = "NA",
                  fill = TRUE, comment.char = "", quote = "", stringsAsFactors = FALSE)
  d <- d[, seq_along(header), drop = FALSE]
  names(d) <- header
  if (!all(c("bin", "mean", "ste", "numscores") %in% names(d)))
    stop(path, ": not a dzmeth average table (columns: ", paste(header, collapse = ", "), ")")
  d$mean[d$numscores < opt$min_genes] <- NA
  d$ste[d$numscores < opt$min_genes] <- NA
  list(label = label, data = d)
}

panels <- list()
if (length(opt$tss)) panels[["TSS"]] <- lapply(opt$tss, read_average)
if (length(opt$tts)) panels[["TTS"]] <- lapply(opt$tts, read_average)

all_d <- do.call(rbind, lapply(unlist(panels, recursive = FALSE), function(s) s$data))
bw <- median(diff(sort(unique(all_d$bin))))
ylim <- opt$ylim
if (is.null(ylim)) {
  lo <- min(all_d$mean - (if (opt$ci == "se") all_d$ste else 0), na.rm = TRUE)
  hi <- max(all_d$mean + (if (opt$ci == "se") all_d$ste else 0), na.rm = TRUE)
  ylim <- c(max(0, lo - 0.02), min(1, hi + 0.02))
}
xlim <- range(all_d$bin) + c(0, bw)

nsamp <- max(sapply(panels, length))
cols <- if (nsamp <= 8) c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")[seq_len(nsamp)] else rainbow(nsamp)

w <- if (!is.null(opt$width)) opt$width else if (length(panels) == 2) 8 else 5
if (grepl("\\.pdf$", opt$out, ignore.case = TRUE)) {
  pdf(opt$out, width = w, height = opt$height)
} else if (grepl("\\.png$", opt$out, ignore.case = TRUE)) {
  png(opt$out, width = w, height = opt$height, units = "in", res = 200)
} else usage("--out must end in .png or .pdf")

op <- par(mfrow = c(1, length(panels)), mar = c(4.2, 4.2, 2.5, 0.8), oma = c(0, 0, if (nzchar(opt$title)) 2 else 0, 0))
first <- TRUE
for (pn in names(panels)) {
  plot(NA, xlim = xlim, ylim = ylim, xlab = paste0("Distance from ", pn, " (bp)"),
       ylab = if (first) opt$ylab else "", main = "", las = 1)
  mtext(if (pn == "TSS") "TSS = 5' end of the gene" else "TTS = 3' end of the gene", side = 3, line = 0.5, cex = 0.8)
  abline(v = 0, lty = 2, col = "grey50")
  for (k in seq_along(panels[[pn]])) {
    s <- panels[[pn]][[k]]
    d <- s$data
    x <- d$bin + bw / 2
    if (opt$ci == "se") {
      ok <- !is.na(d$mean) & !is.na(d$ste)
      runs <- rle(ok)
      ends_ <- cumsum(runs$lengths); starts_ <- ends_ - runs$lengths + 1
      for (r in which(runs$values)) {
        idx <- starts_[r]:ends_[r]
        polygon(c(x[idx], rev(x[idx])), c(d$mean[idx] - d$ste[idx], rev(d$mean[idx] + d$ste[idx])),
                col = adjustcolor(cols[k], alpha.f = 0.2), border = NA)
      }
    }
    lines(x, d$mean, col = cols[k], lwd = 2)
  }
  if (first)
    legend("topright", legend = sapply(panels[[pn]], function(s) s$label), col = cols[seq_along(panels[[pn]])],
           lwd = 2, bty = "n", cex = 0.85)
  first <- FALSE
}
if (nzchar(opt$title)) mtext(opt$title, outer = TRUE, line = 0, font = 2)
par(op)
invisible(dev.off())
cat("wrote", opt$out, "\n")
