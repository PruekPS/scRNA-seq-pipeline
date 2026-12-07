#!/usr/bin/env Rscript
# Step 13c (optional): GLIPH2 groups (turboGliph) on the clones of step 13b, and whether expanded
# clones fall into significant groups more often than singletons.
#
# GLIPH2 groups beta CDR3s that share a short motif (local) or differ at one position (global), and
# scores each group against a reference repertoire. Input: gliph2_input.csv written by
# 13b_tcr_specificity.py (one row per clone, every count set to 1 so that clone size does not enter
# the score; the 'set' column says expanded (E), singleton (S) or pool).
#
# Significant group: Fisher p < 0.05 against the reference and at least --min-cdr3 unique beta CDR3s
# (3, the GLIPH2 convention). total.score is not used, because it includes clonal expansion. Counted
# per unique beta CDR3; a CDR3 seen in both an expanded and a singleton clone counts as expanded.
#
# The reference bundled with turboGliph, "gliph_reference", is HUMAN (naive CD4 and CD8 beta CDR3s from
# the GLIPH paper). For mouse, or for a matched reference, pass --refdb FILE.csv with columns CDR3b and
# TRBV. Runs in the scrna-gliph2 environment (envs/install_gliph2.sh).
#
# Usage: Rscript scripts/13c_gliph2.R --input DIR/gliph2_input.csv --output-dir DIR/gliph2 [--cores 4]
#          [--refdb gliph_reference|FILE.csv] [--min-cdr3 3] [--sim-depth 1000] [--seed 0]
suppressMessages({ library(turboGliph) })

opt <- list(input = NULL, "output-dir" = NULL, cores = "1", refdb = "gliph_reference", "min-cdr3" = "3",
            "sim-depth" = "1000", seed = "0")
a <- commandArgs(TRUE)
i <- 1
while (i <= length(a)) {
  key <- sub("^--", "", a[i])
  if (!key %in% names(opt)) stop("unknown option ", a[i], "; known: ", paste0("--", names(opt), collapse = " "))
  opt[[key]] <- a[i + 1]; i <- i + 2
}
if (is.null(opt$input) || is.null(opt[["output-dir"]])) stop("need --input gliph2_input.csv and --output-dir")
out <- opt[["output-dir"]]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
min_cdr3 <- as.integer(opt[["min-cdr3"]])

x <- read.csv(opt$input, stringsAsFactors = FALSE)
need <- c("CDR3b", "TRBV", "TRBJ", "CDR3a", "patient", "counts", "set")
if (length(setdiff(need, names(x)))) stop(opt$input, " lacks columns: ", paste(setdiff(need, names(x)), collapse = ", "),
                                          ". Write it with 13b_tcr_specificity.py.")
inp <- x[, c("CDR3b", "TRBV", "TRBJ", "CDR3a", "patient", "counts")]
inp$counts <- 1
ref <- opt$refdb
if (ref != "gliph_reference") {
  if (!file.exists(ref)) stop("--refdb: ", ref, " is neither 'gliph_reference' nor a file")
  ref <- read.csv(ref, stringsAsFactors = FALSE)
  if (!all(c("CDR3b", "TRBV") %in% names(ref))) stop("--refdb file needs columns CDR3b and TRBV")
}
set.seed(as.integer(opt$seed))
res <- gliph2(cdr3_sequences = inp, result_folder = out, refdb_beta = ref, n_cores = as.integer(opt$cores),
              sim_depth = as.integer(opt[["sim-depth"]]))

cg <- read.delim(file.path(out, "convergence_groups.txt"), stringsAsFactors = FALSE, check.names = FALSE)
sets <- tapply(x$set, x$CDR3b, function(s) if ("E" %in% s) "E" else if ("S" %in% s) "S" else "pool")
members <- do.call(rbind, lapply(seq_len(nrow(cg)), function(k) {
  m <- strsplit(cg$members[k], " ")[[1]]
  data.frame(tag = cg$tag[k], type = cg$type[k], unique_cdr3 = cg$unique_cdr3_sample[k],
             fisher_score = cg[["fisher.score"]][k], CDR3b = m, set = unname(sets[m]), stringsAsFactors = FALSE)
}))
if (is.null(members)) members <- data.frame(tag = character(), type = character(), unique_cdr3 = integer(),
                                            fisher_score = numeric(), CDR3b = character(), set = character())
write.csv(members, file.path(out, "gliph2_group_members.csv"), row.names = FALSE)

rows <- list()
for (def in c("significant", "any")) {
  sel <- if (def == "significant") members$fisher_score < 0.05 & members$unique_cdr3 >= min_cdr3 else members$fisher_score < 0.05
  inn <- unique(members$CDR3b[sel])
  nE <- sum(sets == "E"); nS <- sum(sets == "S")
  kE <- sum(names(sets)[sets == "E"] %in% inn); kS <- sum(names(sets)[sets == "S"] %in% inn)
  p <- if (nE > 0 && nS > 0) fisher.test(matrix(c(kE, nE - kE, kS, nS - kS), 2))$p.value else NA
  lab <- if (def == "significant") sprintf("group with >= %d CDR3b, Fisher p < 0.05", min_cdr3) else "any group, Fisher p < 0.05"
  rows[[def]] <- data.frame(definition = lab, unit = "unique beta CDR3", n_E = nE, E_in_group = kE, frac_E = kE / max(nE, 1),
                            n_S = nS, S_in_group = kS, frac_S = kS / max(nS, 1), P_fisher = p)
}
summ <- do.call(rbind, rows)
write.csv(summ, file.path(out, "gliph2_summary.csv"), row.names = FALSE)
writeLines(c(paste("turboGliph", as.character(packageVersion("turboGliph"))),
             paste("reference", if (is.character(opt$refdb)) opt$refdb else "custom")), file.path(out, "versions.txt"))
for (k in seq_len(nrow(summ))) {
  s <- summ[k, ]
  cat(sprintf("%s: expanded %d/%d (%.1f%%) vs singletons %d/%d (%.1f%%), P = %.3g\n", s$definition, s$E_in_group, s$n_E,
              100 * s$frac_E, s$S_in_group, s$n_S, 100 * s$frac_S, s$P_fisher))
}
cat("GLIPH2 done:", out, "\n")
