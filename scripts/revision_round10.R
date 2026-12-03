# --------------------------------------------------------------------------
# Paper 1, revision round 10: Major 5 and Question 7.
#
# The objection: the manuscript shows that curated and uncurated corpora
# differ in the strength of age-taxon associations, then attributes that to
# disease removal. But the two corpora also differ in study selection,
# metadata quality and population composition, so the comparison cannot
# separate those explanations. The Discussion has already been rewritten to
# state this as a hypothesis rather than a result; this script tests it.
#
# The test the reviewer asked for, and the only one that isolates disease:
# compare WITHIN THE SAME STUDY. A study that holds both analysed controls
# and excluded diseased samples supplies both arms under one protocol, one
# sequencing run, one population and one metadata vocabulary. Anything that
# differs between the arms is then disease, not study selection. Eighteen
# studies qualify with at least ten of each.
#
# Two comparisons, both with sample size held equal, because the mean
# absolute correlation is biased upward at small n and the arms differ in
# size. Matching size is the same device the published precision-matched
# control uses, so the logic is consistent with the rest of the paper.
#
#   A  controls against cases, each subsampled to the smaller arm.
#      Asks directly whether diseased participants carry a weaker
#      age-composition association than controls from the same study.
#
#   B  controls against a size-matched subsample of controls and cases
#      pooled. This simulates what an uncurated analysis of that same study
#      would have found, holding everything except disease status fixed.
#      This is the quantity the curation claim is about.
#
# PRE-STATED READING, fixed before the script runs. The outcome is the
# paired direction across qualifying studies, tested by Wilcoxon signed rank
# on the per-study differences:
#
#   - B shows controls stronger than the pooled arm in a clear majority of
#     studies, P < 0.05  -> disease inclusion attenuates the association
#     within study. The Discussion may then state attenuation by disease as
#     a supported finding rather than a hypothesis, giving these numbers.
#   - B shows no consistent direction (P >= 0.05, or the majority is near
#     half) -> the within-study test does not support the disease
#     explanation. The Discussion keeps its hypothesis wording and gains a
#     sentence saying the within-study test was run and was uninformative.
#     This is a real possible outcome and it is not a failure.
#   - B shows controls WEAKER than pooled, P < 0.05 -> the disease
#     explanation is contradicted. The 27% curation finding must then be
#     attributed to study selection or precision, and the Discussion must
#     say the direction we had hypothesised is the wrong one.
#
# A is secondary and interpretive: it says whether any attenuation in B is
# explained by cases carrying a weaker signal themselves.
#
# Writes: reanalysis/results/revision10_summary.txt
#         reanalysis/results/revision10.rds
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision10_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }

NDRAW   <- 200
MIN_ARM <- 10      # minimum samples per arm, as in the feasibility check
MIN_SPAN <- 15     # minimum age span within an arm, matching MIN_ASSOC_SPAN

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")

G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
A <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
say("audit rows %d\n", nrow(A))

# ---- find an age for every audited sample, controls and cases alike ----
# The audit table carries no age column, so age is joined from whichever
# available file has one. Candidates are tried in order and the choice is
# printed, because guessing a column name silently is how earlier errors in
# this project happened.
cands <- c("features/sample_metadata.tsv",
           "metadata/FINAL_sample_set_M1.tsv",
           "FINAL_sample_set_M1.tsv",
           "reanalysis/data/analysis_set_triad_excluded_AB.tsv")
age_map <- NULL; used <- NA_character_
for (f in cands) {
  if (!file.exists(f)) next
  z <- read.delim(f, stringsAsFactors = FALSE, nrows = 2)
  kcol <- intersect(c("run_accession","run","Run"), names(z))[1]
  acol <- intersect(c("age","age_years","analysis_age","host_age","AGE"), names(z))[1]
  if (is.na(kcol) || is.na(acol)) { say("  %-52s no age/key column\n", f); next }
  z <- read.delim(f, stringsAsFactors = FALSE)
  m <- data.frame(run = z[[kcol]], age = suppressWarnings(as.numeric(z[[acol]])),
                  stringsAsFactors = FALSE)
  m <- m[is.finite(m$age) & m$age > 0, , drop = FALSE]
  cov <- mean(A$run_accession %in% m$run)
  say("  %-52s age column '%s', covers %.1f%% of audit rows\n", f, acol, 100 * cov)
  if (is.null(age_map) || cov > mean(A$run_accession %in% age_map$run)) {
    age_map <- m; used <- f
  }
}
if (is.null(age_map)) {
  say("\nSTOP: no file supplied an age column. Send me the output above and the\n")
  say("header of the harvest table, and I will adapt the join.\n")
  sink(); quit(save = "no")
}
say("\nusing ages from: %s\n", used)

A$age <- age_map$age[match(A$run_accession, age_map$run)]
A <- A[A$run_accession %in% rownames(G) & is.finite(A$age) & A$age > 0, , drop = FALSE]
inc <- if (is.logical(A$included)) !is.na(A$included) & A$included else
       tolower(trimws(as.character(A$included))) %in% c("yes","true","1","y","t")
A$arm <- ifelse(inc, "control", ifelse(A$status == "disease", "case", NA))
A <- A[!is.na(A$arm), , drop = FALSE]
say("with age and arm: %d rows (%d control, %d case)\n\n",
    nrow(A), sum(A$arm == "control"), sum(A$arm == "case"))

# ---- feature matrix over all audited samples, one filter for both arms --
M <- G[A$run_accession, , drop = FALSE]
K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
X <- clr(M[, K, drop = FALSE])
say("genera retained: %d\n\n", ncol(X))

# mean absolute within-group correlation with age, across genera
sig <- function(rows) {
  if (length(rows) < 4) return(NA_real_)
  a <- A$age[rows]; if (sd(a) <= 0) return(NA_real_)
  r <- suppressWarnings(as.numeric(cor(X[rows, , drop = FALSE], a)))
  mean(abs(r[is.finite(r)]))
}
# mean of sig() over NDRAW subsamples of size k
sig_sub <- function(rows, k) {
  if (length(rows) < k || k < 4) return(NA_real_)
  v <- vapply(seq_len(NDRAW), function(i) sig(sample(rows, k)), numeric(1))
  mean(v, na.rm = TRUE)
}

studies <- sort(unique(A$cohort_id))
R <- data.frame()
for (c0 in studies) {
  ci <- which(A$cohort_id == c0 & A$arm == "control")
  ki <- which(A$cohort_id == c0 & A$arm == "case")
  if (length(ci) < MIN_ARM || length(ki) < MIN_ARM) next
  if (diff(range(A$age[ci])) < MIN_SPAN || diff(range(A$age[ki])) < MIN_SPAN) next
  k <- min(length(ci), length(ki))
  pooled <- c(ci, ki)
  R <- rbind(R, data.frame(
    study = c0, n_ctrl = length(ci), n_case = length(ki), k = k,
    span_ctrl = diff(range(A$age[ci])), span_case = diff(range(A$age[ki])),
    # A: equal-size controls vs cases
    A_ctrl = sig_sub(ci, k), A_case = sig_sub(ki, k),
    # B: controls at their own size vs pooled subsampled to that size
    B_ctrl = sig_sub(ci, length(ci)), B_pool = sig_sub(pooled, length(ci)),
    stringsAsFactors = FALSE))
  say("  %-18s ctrl %3d (span %2.0f)  case %3d (span %2.0f)\n",
      c0, length(ci), diff(range(A$age[ci])), length(ki), diff(range(A$age[ki])))
}
if (!nrow(R)) { say("\nno study met both the size and span minima.\n"); sink(); quit(save="no") }

R$A_diff <- R$A_ctrl - R$A_case
R$B_diff <- R$B_ctrl - R$B_pool

say("\n=========================================================\n")
say("B  controls against a size-matched pooled arm, same study\n")
say("   (the quantity the curation claim is about)\n\n")
P <- R[, c("study","n_ctrl","n_case","B_ctrl","B_pool","B_diff")]
P[, 4:6] <- round(P[, 4:6], 5)
print(P[order(-P$n_ctrl), ], row.names = FALSE)
ok <- is.finite(R$B_diff)
wB <- suppressWarnings(wilcox.test(R$B_diff[ok], mu = 0))
say("\n  studies where controls are stronger : %d of %d\n", sum(R$B_diff[ok] > 0), sum(ok))
say("  median difference                   : %+.5f\n", median(R$B_diff[ok]))
say("  mean ratio controls to pooled       : %.3f\n", mean(R$B_ctrl[ok] / R$B_pool[ok]))
say("  Wilcoxon signed-rank P              : %.4f\n", wB$p.value)

say("\n=========================================================\n")
say("A  controls against cases, equal size, same study\n\n")
Q <- R[, c("study","k","A_ctrl","A_case","A_diff")]
Q[, 3:5] <- round(Q[, 3:5], 5)
print(Q[order(-Q$k), ], row.names = FALSE)
ok2 <- is.finite(R$A_diff)
wA <- suppressWarnings(wilcox.test(R$A_diff[ok2], mu = 0))
say("\n  studies where controls are stronger : %d of %d\n", sum(R$A_diff[ok2] > 0), sum(ok2))
say("  median difference                   : %+.5f\n", median(R$A_diff[ok2]))
say("  Wilcoxon signed-rank P              : %.4f\n", wA$p.value)

say("\n=========================================================\n")
say("VERDICT on B, per the rule fixed in the header\n\n")
maj <- sum(R$B_diff[ok] > 0); tot <- sum(ok)
if (wB$p.value < 0.05 && maj > tot / 2) {
  say("  Controls stronger in %d of %d studies, P = %.4f.\n", maj, tot, wB$p.value)
  say("  Disease inclusion attenuates the association WITHIN study. The\n")
  say("  Discussion may state attenuation by disease as a supported finding.\n")
} else if (wB$p.value < 0.05 && maj < tot / 2) {
  say("  Controls WEAKER in %d of %d studies, P = %.4f.\n", tot - maj, tot, wB$p.value)
  say("  The disease explanation is contradicted. The 27%% curation finding\n")
  say("  must be attributed to study selection or precision, and the\n")
  say("  Discussion must say our hypothesised direction was wrong.\n")
} else {
  say("  No consistent direction: %d of %d, P = %.4f.\n", maj, tot, wB$p.value)
  say("  The within-study test does not support the disease explanation.\n")
  say("  The Discussion keeps its hypothesis wording and records that this\n")
  say("  test was run and was uninformative.\n")
}

saveRDS(list(table = R, wilcox_B = wB, wilcox_A = wA, age_source = used),
        "reanalysis/results/revision10.rds")
say("\nelapsed %.1f minutes\nwrote revision10_summary.txt and revision10.rds\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
