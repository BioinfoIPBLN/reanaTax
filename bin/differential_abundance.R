#!/usr/bin/env Rscript
# differential_abundance.R -- test which taxa differ between two groups.
#
# Modelled on FGCZ's EzAppDiffShot (ezRun/R/app-diffShot.R and its per-method
# child Rmds), reduced to what this pipeline already has. DiffShot stages
# per-sample Bracken reports, builds a BIOM with kraken-biom and embeds the
# metadata through the biom Python API; here the combined Bracken table is
# already a taxa-by-sample count matrix, so the BIOM round-trip buys nothing
# and is skipped. The filters, the grouping/sampleGroup/refGroup contrast
# convention and the covariate handling are DiffShot's.
#
# Both supported methods need INTEGER counts: ALDEx2 draws Monte-Carlo
# instances from a Dirichlet posterior, ANCOM-BC2 estimates a per-sample
# sampling fraction from library size. So the `_num` columns are used, never
# `_frac`, and MetaPhlAn relative-abundance profiles are rejected rather than
# silently rescaled.
#
# `lfc` is a log2 fold change whichever method ran. ALDEx2 works on log2 clr
# values; ANCOM-BC2 fits a natural-log model, so its estimate is divided by
# log(2) here. Until 2026-12-17 it was written as it came, and
# --da_lfc_threshold 1 meant 2.72-fold for one method and 2-fold for the other.
#
# Every taxon that passes the filters is in the results. ANCOM-BC2 does not
# test a taxon that is absent from one whole group (a "structural zero"): it
# moves it out of its results into a separate table, which this script did not
# read, so in an infected-against-control design the pathogen itself was in
# neither the results nor the MultiQC table. Those taxa are now listed with
# `status` saying which group lacks them, and `n_present_*` saying how many
# samples of each group hold them: 12 of 12 against 0 of 12 is a finding, 1 of
# 2 against 0 of 2 is not, and no p-value is made up for either.

# Arguments are parsed by hand rather than with optparse: the ALDEx2 and
# ANCOMBC biocontainers carry their Bioconductor stack and little else, and a
# missing CRAN package would fail the task for no good reason.
.defaults <- list(
  counts = NA, metadata = NA, method = "ancombc", grouping = NA,
  sample_group = NA, ref_group = NA, covariates = "",
  prevalence_min = 0.10, relabund_min = 0.10, lib_cut = 1000,
  samples_to_drop = "", p_threshold = 0.05, lfc_threshold = 1.0,
  prefix = "differential_abundance"
)
.numeric <- c("prevalence_min", "relabund_min", "lib_cut", "p_threshold", "lfc_threshold")

parseArgs <- function(argv, defaults) {
  opt <- defaults
  i <- 1
  while (i <= length(argv)) {
    key <- argv[i]
    if (!startsWith(key, "--")) stop("Unexpected argument '", key, "'.")
    name <- gsub("-", "_", sub("^--", "", key))
    if (!name %in% names(defaults)) stop("Unknown option '", key, "'.")
    if (i + 1 > length(argv)) stop("Option '", key, "' needs a value.")
    value <- argv[i + 1]
    opt[[name]] <- if (name %in% .numeric) as.numeric(value) else value
    i <- i + 2
  }
  opt
}

opt <- parseArgs(commandArgs(trailingOnly = TRUE), .defaults)
for (required in c("counts", "metadata", "grouping", "sample_group", "ref_group")) {
  if (is.na(opt[[required]])) stop("--", gsub("_", "-", required), " is required.")
}

splitList <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  trimws(strsplit(x, ",", fixed = TRUE)[[1]])
}

# What the data leave untestable is a result, not an error: an empty results
# table, a MultiQC row that says why, and exit 0, so a run does not stop on it.
notTested <- function(reason) {
  method <- tolower(gsub("[^A-Za-z0-9]", "", opt$method))
  message("[differential_abundance] not tested: ", reason)
  writeLines(paste(c("taxon", "lfc", "pvalue", "qvalue", "significant", "comparison",
                     "status", "n_present_sample", "n_present_ref"), collapse = "\t"),
             sprintf("%s.%s.results.tsv", opt$prefix, method))
  writeLines(c(
    sprintf("# id: 'reanatax_da_%s'", method),
    sprintf("# section_name: 'Differential abundance (%s)'", toupper(method)),
    sprintf("# description: '%s over %s was not tested: %s'", opt$sample_group, opt$ref_group, gsub("'", "", reason)),
    "# plot_type: 'table'",
    paste(c("Taxon", "log2FC", "p", "adj.p", "Status"), collapse = "\t"),
    paste(c("not tested", "", "", "", ""), collapse = "\t")
  ), sprintf("%s.%s_mqc.tsv", opt$prefix, method))
  quit(save = "no", status = 0)
}

## ---- counts -------------------------------------------------------------
tab <- read.delim(opt$counts, check.names = FALSE, stringsAsFactors = FALSE)
numCols <- grep("_num$", colnames(tab), value = TRUE)
if (length(numCols) == 0) {
  stop("No `<sample>_num` columns in '", opt$counts, "'. This needs the combined ",
       "Bracken table (bracken_combined_<level>.txt). MetaPhlAn profiles carry ",
       "relative abundances, which neither ALDEx2 nor ANCOM-BC2 can model.")
}
if (!"name" %in% colnames(tab)) stop("No `name` column in '", opt$counts, "'.")

counts <- as.matrix(tab[, numCols, drop = FALSE])
mode(counts) <- "numeric"
rownames(counts) <- make.unique(as.character(tab$name))
colnames(counts) <- sub("_num$", "", numCols)
counts <- round(counts)
storage.mode(counts) <- "integer"

## ---- metadata -----------------------------------------------------------
meta <- read.delim(opt$metadata, check.names = FALSE, stringsAsFactors = FALSE)
if (ncol(meta) < 2) stop("--metadata needs a sample-id column plus at least the grouping column.")
rownames(meta) <- as.character(meta[[1]])

drop <- splitList(opt$samples_to_drop)
keep <- setdiff(intersect(colnames(counts), rownames(meta)), drop)
missing <- setdiff(colnames(counts), c(rownames(meta), drop))
if (length(missing)) {
  message("[differential_abundance] no metadata row for: ", paste(missing, collapse = ", "),
          " -- excluded.")
}
if (length(keep) < 3) stop("Only ", length(keep), " sample(s) have both counts and metadata; need at least 3.")
counts <- counts[, keep, drop = FALSE]
meta <- meta[keep, , drop = FALSE]

if (!opt$grouping %in% colnames(meta)) {
  stop("--grouping '", opt$grouping, "' is not a column of --metadata. Available: ",
       paste(colnames(meta)[-1], collapse = ", "))
}
covariates <- splitList(opt$covariates)
badCov <- setdiff(covariates, colnames(meta))
if (length(badCov)) stop("--covariates not in --metadata: ", paste(badCov, collapse = ", "))

group <- as.character(meta[[opt$grouping]])
if (is.null(opt$sample_group) || is.null(opt$ref_group)) {
  stop("--sample-group and --ref-group are required.")
}
if (identical(opt$sample_group, opt$ref_group)) stop("--sample-group and --ref-group must differ.")
inContrast <- group %in% c(opt$sample_group, opt$ref_group)
if (sum(group == opt$sample_group) < 2 || sum(group == opt$ref_group) < 2) {
  stop("Each side of the contrast needs at least 2 samples; got ",
       sum(group == opt$sample_group), " vs ", sum(group == opt$ref_group), ".")
}
counts <- counts[, inContrast, drop = FALSE]
meta <- meta[inContrast, , drop = FALSE]
# refGroup first so every model reads sampleGroup-over-refGroup.
meta[[opt$grouping]] <- factor(as.character(meta[[opt$grouping]]),
                               levels = c(opt$ref_group, opt$sample_group))

## ---- filters (DiffShot's) ----------------------------------------------
libSize <- colSums(counts)
prevalence <- rowSums(counts > 1) / ncol(counts)
pooled <- rowSums(counts) / max(sum(counts), 1) * 100
keepTaxa <- prevalence >= opt$prevalence_min & pooled >= opt$relabund_min
message(sprintf("[differential_abundance] %d/%d taxa pass prevalence >= %.2f and pooled abundance >= %.2f%%.",
                sum(keepTaxa), length(keepTaxa), opt$prevalence_min, opt$relabund_min))
counts <- counts[keepTaxa, , drop = FALSE]
if (nrow(counts) < 2) notTested("fewer than 2 taxa survive the filters; loosen --da_prevalence_min / --da_relabund_min")

method <- tolower(gsub("[^A-Za-z0-9]", "", opt$method))

## ---- test ---------------------------------------------------------------
if (method %in% c("aldex2", "aldex")) {
  suppressPackageStartupMessages(library(ALDEx2))
  # aldex.clr draws its Monte-Carlo instances from R's generator, so without a
  # seed every rerun gave different numbers; 123 as DiffShot seeds ANCOM-BC2.
  set.seed(123)
  covFormula <- length(covariates) > 0
  if (covFormula) {
    mm <- model.matrix(as.formula(paste("~", paste(c(opt$grouping, covariates), collapse = " + "))), data = meta)
    clr <- aldex.clr(counts, mm, mc.samples = 128, denom = "all", verbose = FALSE)
    # aldex.glm adjusts with Holm unless told otherwise, and every other path
    # here reports Benjamini-Hochberg under the same column name.
    glmRes <- if ("fdr.method" %in% names(formals(aldex.glm))) {
      aldex.glm(clr, mm, fdr.method = "BH")
    } else {
      aldex.glm(clr, mm)
    }
    coefName <- grep(paste0("^", opt$grouping, opt$sample_group), colnames(glmRes), value = TRUE)
    # ALDEx2 names the glm columns "<term>:Est", "<term>:pval", "<term>:pval.padj"
    # (older releases used "<term>Estimate"/"pval"/"pval.holm") - accept both.
    est <- grep("(Estimate|:Est)$", coefName, value = TRUE)
    pv  <- grep("(^|:)pval$", coefName, value = TRUE)
    # A release that only offers Holm (".holm") gets BH from its p-values below.
    qv  <- grep("(pval\\.padj|pval\\.fdr|pval\\.BH)$", coefName, value = TRUE)
    if (length(est) == 0 || length(pv) == 0) {
      stop("ALDEx2 returned no coefficient for '", opt$grouping, "' (columns: ",
           paste(colnames(glmRes), collapse = ", "), ").")
    }
    res <- data.frame(taxon = rownames(glmRes),
                      lfc = glmRes[[est[1]]],
                      pvalue = glmRes[[pv[1]]],
                      qvalue = if (length(qv)) glmRes[[qv[1]]] else p.adjust(glmRes[[pv[1]]], "BH"),
                      stringsAsFactors = FALSE)
  } else {
    conds <- as.character(meta[[opt$grouping]])
    clr <- aldex.clr(counts, conds, mc.samples = 128, denom = "all", verbose = FALSE)
    tt <- aldex.ttest(clr)
    ef <- aldex.effect(clr)
    # aldex.effect reports diff.btw as the second level minus the first, in
    # as.factor() order - alphabetical for a character vector - not in the
    # refGroup-first order set above. Without this, any contrast whose sample
    # group sorts before its reference (KO vs WT) came out with the sign flipped.
    orient <- if (levels(as.factor(conds))[2] == opt$sample_group) 1 else -1
    res <- data.frame(taxon = rownames(tt),
                      lfc = orient * ef$diff.btw,
                      pvalue = tt$we.ep,
                      qvalue = tt$we.eBH,
                      stringsAsFactors = FALSE)
  }
} else if (method %in% c("ancombc", "ancombc2")) {
  suppressPackageStartupMessages(library(ANCOMBC))
  # The ancombc biocontainer ships ANCOMBC without TreeSummarizedExperiment
  # (a Suggests-only dependency, so the Galaxy build omits it). ancombc2()
  # accepts a plain count matrix with tax_level = "none" + a metadata data.frame
  # whose first column is the sample id and whose rownames are the sample ids -
  # exactly what `meta` already is, so no TSE object is needed.
  # ancombc2 drops the samples under lib_cut from this same table before it
  # builds the model; a side left with fewer than 2 cannot be tested, and one
  # left with none made the model matrix fail on a one-level factor.
  passLib <- colSums(counts) >= opt$lib_cut
  nSample <- sum(passLib & meta[[opt$grouping]] == opt$sample_group)
  nRef <- sum(passLib & meta[[opt$grouping]] == opt$ref_group)
  if (nSample < 2 || nRef < 2) {
    notTested(sprintf("%d %s and %d %s sample(s) have at least %g reads on the filtered taxa (--da_lib_cut); each side needs 2",
                      nSample, opt$sample_group, nRef, opt$ref_group, opt$lib_cut))
  }
  fix <- paste(c(opt$grouping, covariates), collapse = " + ")
  out <- ancombc2(data = counts, tax_level = "none", fix_formula = fix,
                  p_adj_method = "BH", prv_cut = 0, lib_cut = opt$lib_cut,
                  group = opt$grouping, struc_zero = TRUE, alpha = opt$p_threshold,
                  n_cl = 1, verbose = FALSE, meta_data = meta)
  primary <- out$res
  coef <- grep(paste0("^lfc_", opt$grouping), colnames(primary), value = TRUE)[1]
  if (is.na(coef)) stop("ANCOM-BC2 returned no coefficient for '", opt$grouping, "'.")
  suffix <- sub("^lfc_", "", coef)
  res <- data.frame(taxon = primary$taxon,
                    # natural log to log2, as ALDEx2 reports and the threshold is defined
                    lfc = primary[[coef]] / log(2),
                    pvalue = primary[[paste0("p_", suffix)]],
                    qvalue = primary[[paste0("q_", suffix)]],
                    stringsAsFactors = FALSE)
  # The samples ancombc2 kept; presence is counted on the same ones.
  counts <- counts[, passLib, drop = FALSE]
  meta <- meta[passLib, , drop = FALSE]
} else {
  stop("Unknown --method '", opt$method, "'; expected aldex2 or ancombc.")
}

res <- res[order(res$qvalue, res$pvalue), ]
res$significant <- !is.na(res$qvalue) & res$qvalue < opt$p_threshold &
                   !is.na(res$lfc) & abs(res$lfc) >= opt$lfc_threshold
comparison <- paste0(opt$sample_group, "_over_", opt$ref_group)
res$comparison <- comparison
res$status <- rep("tested", nrow(res))

# Taxa the method returned no row for. For ANCOM-BC2 these are the structural
# zeros; any other gap is named as such rather than left out.
inSample <- as.character(meta[[opt$grouping]]) == opt$sample_group
nPresentSample <- rowSums(counts[, inSample, drop = FALSE] > 0)
nPresentRef <- rowSums(counts[, !inSample, drop = FALSE] > 0)
untested <- setdiff(rownames(counts), res$taxon)
if (length(untested)) {
  status <- ifelse(nPresentRef[untested] == 0 & nPresentSample[untested] > 0, paste0("absent_in_", opt$ref_group),
            ifelse(nPresentSample[untested] == 0 & nPresentRef[untested] > 0, paste0("absent_in_", opt$sample_group),
                   "not_tested"))
  extra <- data.frame(taxon = untested, lfc = NA_real_, pvalue = NA_real_, qvalue = NA_real_,
                      significant = FALSE, comparison = comparison, status = unname(status),
                      stringsAsFactors = FALSE)
  # Most samples carrying it first: that is the order of how much each one says.
  extra <- extra[order(-(nPresentSample[untested] + nPresentRef[untested]), extra$taxon), , drop = FALSE]
  res <- rbind(res, extra)
  message(sprintf("[differential_abundance] %d taxa are absent from one whole group and were not tested by %s; they are in the results with their status: %s%s",
                  length(untested), toupper(method), paste(head(extra$taxon, 8), collapse = ", "),
                  if (length(untested) > 8) ", ..." else ""))
}
res$n_present_sample <- unname(nPresentSample[res$taxon])
res$n_present_ref <- unname(nPresentRef[res$taxon])
nTested <- sum(res$status == "tested")

write.table(res, sprintf("%s.%s.results.tsv", opt$prefix, method),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

## ---- volcano ------------------------------------------------------------
png(sprintf("%s.%s.volcano.png", opt$prefix, method), width = 1400, height = 1100, res = 150)
ok <- !is.na(res$lfc) & !is.na(res$pvalue) & res$pvalue > 0
plot(res$lfc[ok], -log10(res$pvalue[ok]),
     pch = 19, cex = 0.7,
     col = ifelse(res$significant[ok], "#c0392b", "#95a5a6"),
     xlab = sprintf("log2 fold change (%s over %s)", opt$sample_group, opt$ref_group),
     ylab = "-log10(p)",
     main = sprintf("%s - %s", toupper(method), comparison))
abline(h = -log10(opt$p_threshold), lty = 2, col = "grey40")
abline(v = c(-opt$lfc_threshold, opt$lfc_threshold), lty = 2, col = "grey40")
top <- head(res[ok & res$significant, , drop = FALSE], 15)
if (nrow(top)) text(top$lfc, -log10(top$pvalue), labels = top$taxon, pos = 3, cex = 0.55)
invisible(dev.off())

## ---- MultiQC section ----------------------------------------------------
mqc <- sprintf("%s.%s_mqc.tsv", opt$prefix, method)
writeLines(c(
  sprintf("# id: 'reanatax_da_%s'", method),
  sprintf("# section_name: 'Differential abundance (%s)'", toupper(method)),
  sprintf("# description: 'Taxa differing between %s and %s, %s on the combined Bracken counts. Ranked by adjusted p-value; the full table and a volcano plot are in the differential_abundance/ output directory.%s'",
          opt$sample_group, opt$ref_group, toupper(method),
          if (nTested < nrow(res)) sprintf(" %d taxa absent from one whole group were not tested; the ones most samples carry are listed last, with the group that lacks them.", nrow(res) - nTested) else ""),
  "# plot_type: 'table'",
  sprintf("# pconfig:\n#     id: 'reanatax_da_%s_table'\n#     title: 'reanaTax: differential abundance'", method),
  paste(c("Taxon", "log2FC", "p", "adj.p", "Status"), collapse = "\t")
), mqc)
topN <- rbind(head(res[res$status == "tested", , drop = FALSE], 25),
              head(res[res$status != "tested", , drop = FALSE], 10))
write.table(data.frame(topN$taxon, signif(topN$lfc, 4), signif(topN$pvalue, 4), signif(topN$qvalue, 4), topN$status),
            mqc, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE, append = TRUE, na = "")

message(sprintf("[differential_abundance] %s: %d taxa tested, %d significant (adj.p < %.3g, |log2FC| >= %.3g).",
                method, nTested, sum(res$significant, na.rm = TRUE), opt$p_threshold, opt$lfc_threshold))
