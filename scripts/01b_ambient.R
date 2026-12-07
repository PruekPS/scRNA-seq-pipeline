#!/usr/bin/env Rscript
# Called by 01b_ambient_rna.py; not meant to be run by hand.
#
# For each batch folder listed in <work-dir>/batches.txt it reads the cells' counts
# (counts.mtx, genes x cells, with genes.txt, cells.txt) and clusters (clusters.txt), and runs:
#   SoupX   (Young & Behjati, GigaScience 2020, doi:10.1093/gigascience/giaa151), with the
#           ambient profile measured from empty barcodes (soup.csv). Writes soupx.mtx and
#           soupx_rho.txt (and rho_estimate.pdf in auto mode).
#   decontX (Yang et al., Genome Biology 2020, doi:10.1186/s13059-020-1950-6), which needs no
#           empty barcodes: it models each cell as a mix of its own cluster's profile and the
#           other clusters'. Writes decontx.mtx and decontx_contamination.txt (one per cell).
# Corrected counts are rounded to whole numbers.

suppressPackageStartupMessages(library(Matrix))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  sub(paste0("^--", name, "="), "", hit[1])
}
work_dir <- get_arg("work-dir")
methods <- strsplit(get_arg("methods", "soupx,decontx"), ",")[[1]]
soupx_mode <- get_arg("soupx-mode", "auto")
rho_fixed <- if (is.null(get_arg("rho"))) NA_real_ else as.numeric(get_arg("rho"))
tfidf_min <- as.numeric(get_arg("tfidf-min", "1"))         # SoupX defaults
soup_quantile <- as.numeric(get_arg("soup-quantile", "0.9"))
soup_genes <- strsplit(get_arg("genes", ""), ",")[[1]]
if (is.null(work_dir)) stop("--work-dir= is required")
for (pkg in c(soupx = "SoupX", decontx = "decontX")[methods]) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf("R package %s is not installed: run envs/install_ambient.sh as a job.", pkg), call. = FALSE)
}

run_soupx <- function(toc, clusters, soup, d, b) {
  sc <- SoupX::SoupChannel(toc, toc, calcSoupProfile = FALSE)  # the profile comes from soup.csv
  sc <- SoupX::setSoupProfile(sc, soup[rownames(toc), c("est", "counts")])
  sc <- SoupX::setClusters(sc, clusters)
  if (soupx_mode == "fixed") {
    sc <- SoupX::setContaminationFraction(sc, rho_fixed)
  } else {
    # Estimating can fail for one sample (in auto mode: too few clear marker genes; with
    # --soup-genes: no cluster free of those genes). Record it for this batch and go on, so the
    # other batches and decontX still get estimates.
    if (soupx_mode == "auto") pdf(file.path(d, "rho_estimate.pdf"), width = 5, height = 4)
    sc <- tryCatch({
      if (soupx_mode == "genes") {
        genes <- intersect(soup_genes, rownames(toc))
        if (length(genes) == 0) stop("none of the --soup-genes are in the data")
        use <- SoupX::estimateNonExpressingCells(sc, nonExpressedGeneList = list(soup = genes),
                                                 clusters = clusters)
        SoupX::calculateContaminationFraction(sc, list(soup = genes), useToEst = use, verbose = FALSE)
      } else {
        SoupX::autoEstCont(sc, tfidfMin = tfidf_min, soupQuantile = soup_quantile,
                           doPlot = TRUE, verbose = FALSE)
      }
    }, error = function(e) conditionMessage(e))
    if (soupx_mode == "auto") dev.off()
    if (is.character(sc)) {
      unlink(file.path(d, "rho_estimate.pdf"))
      writeLines(gsub("\\s+", " ", sc), file.path(d, "soupx_failed.txt"))
      message(sprintf("batch %s: SoupX could not estimate: %s", b, sc))
      return(invisible(NULL))
    }
  }
  out <- withCallingHandlers(SoupX::adjustCounts(sc, roundToInt = TRUE, verbose = 0),
                             warning = function(w) if (grepl("deprecated", conditionMessage(w)))
                               invokeRestart("muffleWarning"))  # Matrix API notice inside SoupX
  writeMM(as(out, "CsparseMatrix"), file.path(d, "soupx.mtx"))
  writeLines(format(mean(sc$metaData$rho), digits = 6), file.path(d, "soupx_rho.txt"))
  message(sprintf("batch %s: SoupX rho = %.3f", b, mean(sc$metaData$rho)))
}

run_decontx <- function(toc, clusters, d, b) {
  res <- decontX::decontX(toc, z = clusters, verbose = FALSE)
  counts <- as(Matrix(res$decontXcounts, sparse = TRUE), "CsparseMatrix")
  counts@x <- round(counts@x)
  writeMM(as(drop0(counts), "CsparseMatrix"), file.path(d, "decontx.mtx"))
  writeLines(format(res$contamination, digits = 6), file.path(d, "decontx_contamination.txt"))
  message(sprintf("batch %s: decontX median contamination = %.3f", b, median(res$contamination)))
}

for (b in readLines(file.path(work_dir, "batches.txt"))) {
  d <- file.path(work_dir, b)
  toc <- as(readMM(file.path(d, "counts.mtx")), "CsparseMatrix")
  rownames(toc) <- readLines(file.path(d, "genes.txt"))
  colnames(toc) <- readLines(file.path(d, "cells.txt"))
  clusters <- readLines(file.path(d, "clusters.txt"))
  names(clusters) <- colnames(toc)
  if ("soupx" %in% methods) run_soupx(toc, clusters, read.csv(file.path(d, "soup.csv"), row.names = 1), d, b)
  if ("decontx" %in% methods) run_decontx(toc, clusters, d, b)
}
