# --------------------------------------------------------------------------
# Paper 1, revision round 17: closing Major 7, and the ZHU20_CN check.
#
# PART A. The Supplementary Methods justify genus-level analysis by a
# comparison made ON THE EVALUATION COHORTS (median within-cohort
# correlation 0.319 against 0.165 for amplicon variants), which is the
# paper's one acknowledged leak. Round 16 found the per-study seqtabs, so
# the choice can be justified structurally instead, which removes the leak
# rather than bounding it.
#
# The structural argument: an amplicon sequence variant is an exact
# sequence. The corpus spans V1-V2, V1-V3, V3-V4 and V4, and sequences from
# different regions cannot be identical, so a variant observed in a V4
# study can never appear in a V1-V2 study. If variant-level features are
# therefore almost entirely study- or region-specific, then a variant-level
# model has nothing to transfer to a held-out study using another region,
# and genus is the coarsest resolution at which features are shared across
# all four regions. That is a property of the data, not of the evaluation
# cohorts.
#
# This measures it: how many variants are shared by two or more studies,
# how many cross a region boundary, and what fraction of each study's
# variants are unique to it. No modelling, no age, no test labels.
#
# PART B. Round 16 found 27 cross-study pairs above r = 0.90 between
# ZHU20_CN and ZHU20_CN_2, whose names suggest one study split across two
# deposits. The KUMPITSCH/WOLF pair was settled by identical ages and a
# one-to-one accession mapping; this applies the same test here, and to
# every study pair with more than five pairs above 0.95, so the overlap
# audit reported in the paper is complete rather than selective.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Part A:
#     - fewer than 5 per cent of variants shared across region boundaries
#       -> the structural argument holds. The Supplementary Methods replace
#       the evaluation-cohort comparison with this, and Major 7's leak is
#       removed rather than bounded.
#     - substantial cross-region sharing -> the structural argument fails,
#       the evaluation-cohort comparison is all we have, and the Methods
#       must say the resolution choice remains evaluation-informed.
#
#   Part B:
#     - identical ages with a one-to-one mapping -> duplicate participants,
#       reported by accession and the redundant deposit dropped.
#     - high correlation without matching ages -> similar populations, not
#       duplicates. Reported as similarity, with no exclusion.
#
# Writes: reanalysis/results/revision17_summary.txt
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision17_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }

# ------------------------------------------------------------- PART A
say("=========================================================\n")
say("PART A  are amplicon variants shared across studies and regions?\n\n")
fs <- list.files("final", pattern = "_seqtab\\.rds$", full.names = TRUE)
if (!length(fs)) fs <- list.files("processed", pattern = "_seqtab\\.rds$", full.names = TRUE)
say("  seqtab files in the canonical directory: %d\n\n", length(fs))
meta <- do.call(rbind, lapply(fs, function(f) {
  b <- sub("_seqtab\\.rds$", "", basename(f))
  p <- strsplit(b, "__", fixed = TRUE)[[1]]
  data.frame(file = f, study = p[1],
             layout = if (length(p) > 1) p[2] else NA,
             region = if (length(p) > 2) p[3] else NA, stringsAsFactors = FALSE)
}))
say("  regions represented: %s\n\n", paste(sort(unique(meta$region)), collapse = ", "))

seqs <- list()
for (q in seq_len(nrow(meta))) {
  obj <- try(readRDS(meta$file[q]), silent = TRUE)
  if (inherits(obj, "try-error") || !is.matrix(obj)) next
  seqs[[q]] <- colnames(obj)
  say("  %-46s %5d samples %7d variants  %s\n", basename(meta$file[q]),
      nrow(obj), ncol(obj), meta$region[q])
}
keep <- which(!vapply(seqs, is.null, logical(1)))
meta <- meta[keep, , drop = FALSE]; seqs <- seqs[keep]

all_seq <- unlist(seqs, use.names = FALSE)
tb <- table(all_seq)
say("\n  distinct variants across all studies : %d\n", length(tb))
say("  total variant observations           : %d\n", length(all_seq))
say("  variants in exactly one study        : %d (%.1f%%)\n",
    sum(tb == 1), 100 * mean(tb == 1))
say("  variants in two or more studies      : %d (%.1f%%)\n",
    sum(tb > 1), 100 * mean(tb > 1))

say("\n  cross-region sharing\n")
reg_of <- function(s) unique(meta$region[vapply(seqs, function(v) s %in% v, logical(1))])
shared <- names(tb)[tb > 1]
if (!length(shared)) say("    no variant appears in more than one study\n") else {
  samp <- shared[seq_len(min(3000, length(shared)))]
  nreg <- vapply(samp, function(s) {
    r <- unique(meta$region[vapply(seqs, function(v) s %in% v, logical(1))])
    length(r) }, integer(1))
  say("    of %d shared variants sampled, %d (%.1f%%) cross a region boundary\n",
      length(samp), sum(nreg > 1), 100 * mean(nreg > 1))
  frac_cross <- sum(nreg > 1) / length(tb)
  say("    as a fraction of ALL distinct variants: %.3f%%\n", 100 * frac_cross)
  say("\n  VERDICT: %s\n", if (100 * frac_cross < 5)
    "under 5 per cent; the structural argument holds and replaces the evaluation-cohort comparison" else
    "substantial cross-region sharing; the structural argument fails")
}

say("\n  variants unique to each study, as a share of that study's variants\n")
for (q in seq_along(seqs)) {
  others <- unlist(seqs[-q], use.names = FALSE)
  u <- mean(!seqs[[q]] %in% others)
  say("    %-24s %6d variants, %.1f%% unique to it\n",
      meta$study[q], length(seqs[[q]]), 100 * u)
}

# ------------------------------------------------------------- PART B
say("\n=========================================================\n")
say("PART B  completing the overlap audit: ages and accession mapping\n\n")
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
CU <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
D  <- data.frame(run = CU$run_accession, age = suppressWarnings(as.numeric(CU$age)),
                 cohort = CU$cohort_id, stringsAsFactors = FALSE)
D  <- D[!is.na(D$age) & D$age > 0 & D$run %in% rownames(G), , drop = FALSE]
D  <- D[!duplicated(D$run), , drop = FALSE]
sub <- G[D$run, , drop = FALSE]
K <- setdiff(colnames(sub)[colMeans(sub > 0) > 0.10], CT)
Z <- clr(sub[, K, drop = FALSE])
CO <- suppressWarnings(cor(t(Z))); diag(CO) <- NA

idx <- which(CO > 0.95, arr.ind = TRUE); idx <- idx[idx[,1] < idx[,2], , drop = FALSE]
prs <- character(0)
for (q in seq_len(nrow(idx))) {
  ca <- D$cohort[idx[q,1]]; cb <- D$cohort[idx[q,2]]
  if (ca != cb) prs <- c(prs, paste(sort(c(ca, cb)), collapse = "||"))
}
tb2 <- sort(table(prs), decreasing = TRUE)
say("  study pairs with any sample pair above r = 0.95:\n")
for (q in seq_along(tb2)) say("    %-44s %d pairs\n", gsub("\\|\\|", " ~ ", names(tb2)[q]), as.integer(tb2[q]))

# any pair above 0.90 with five or more sample pairs also gets the age test
idx9 <- which(CO > 0.90, arr.ind = TRUE); idx9 <- idx9[idx9[,1] < idx9[,2], , drop = FALSE]
p9 <- character(0)
for (q in seq_len(nrow(idx9))) {
  ca <- D$cohort[idx9[q,1]]; cb <- D$cohort[idx9[q,2]]
  if (ca != cb) p9 <- c(p9, paste(sort(c(ca, cb)), collapse = "||"))
}
t9 <- sort(table(p9), decreasing = TRUE); t9 <- t9[t9 >= 5]
say("\n  applying the age and mapping test to every pair with >= 5 sample pairs above 0.90\n")
for (nm in names(t9)) {
  ss <- strsplit(nm, "||", fixed = TRUE)[[1]]
  ia <- which(D$cohort == ss[1]); ib <- which(D$cohort == ss[2])
  M <- CO[ia, ib, drop = FALSE]
  say("\n  --- %s ~ %s (n=%d and %d) ---\n", ss[1], ss[2], length(ia), length(ib))
  nmatch <- 0; nsame <- 0
  for (w in seq_len(ncol(M))) {
    b <- which.max(M[, w])
    if (!is.finite(M[b, w]) || M[b, w] < 0.90) next
    nmatch <- nmatch + 1
    same <- isTRUE(all.equal(D$age[ib[w]], D$age[ia[b]]))
    if (same) nsame <- nsame + 1
    if (nmatch <= 12)
      say("    %-12s -> %-12s r=%.4f  ages %3.0f vs %3.0f %s\n",
          D$run[ib[w]], D$run[ia[b]], M[b, w], D$age[ib[w]], D$age[ia[b]],
          if (same) "  SAME AGE" else "")
  }
  say("    best matches above 0.90: %d, of which identical age: %d\n", nmatch, nsame)
  say("    VERDICT: %s\n", if (nmatch >= 3 && nsame == nmatch)
    "duplicate participants; drop the redundant deposit" else if (nsame >= 3)
    "partial duplication; inspect these accessions individually" else
    "similar populations, not duplicates; no exclusion")
}
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
