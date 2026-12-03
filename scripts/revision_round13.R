# --------------------------------------------------------------------------
# Paper 1, revision round 13: Major 6, done on step 9's own machinery.
#
# Round 12 failed to reproduce the published 0.0528 and 0.0417 because it
# reimplemented the statistic instead of reusing step 9's. Two differences
# mattered, and the second is not a difference of implementation but a
# problem with the published comparison.
#
#  (i)  step9's assoc_r() operates on Z, the centred log-ratio matrix
#       standardised WITHIN each cohort, not on raw CLR. Round 12 used raw
#       CLR, so its absolute values were never going to match.
#
#  (ii) The two sides of the published comparison are not the same estimator:
#
#         rc <- pooled_r_all(Ac0)            # curated: ONE pooled estimate
#         rs <- colMeans(SR, na.rm = TRUE)   # uncurated: MEAN of 200
#         dc <- abs(rc[gg]); ds <- abs(rs[gg])
#
#       dc is the absolute value of a single noisy estimate. ds is the
#       absolute value of an average of 200, whose sampling variance is
#       roughly 200 times smaller. Because E|X| >= |E X|, with the gap
#       growing in Var(X), dc exceeds ds even when the underlying
#       association strengths are identical. The published ratio of 1.27
#       therefore mixes a real curation effect, if any, with the noise in a
#       single curated estimate, and cannot separate them.
#
# This script does three things, in order, and the first is a gate.
#
#   PART 1  Reproduce the published Part 3 exactly, using step9's functions
#           verbatim. Expected: 110 genera, curated 0.0528, matched 0.0417,
#           ratio 1.27, sign test and paired Wilcoxon as published. If this
#           does not reproduce, nothing below is interpretable and the script
#           says so rather than continuing.
#
#   PART 2  Repeat with a SYMMETRIC estimator. Both corpora are subsampled
#           the same way, to the same sizes, and within each draw the
#           statistic is mean|pooled r| across the common genera. Averaging
#           those gives E[mean|r|] for each corpus, which is the same
#           functional on both sides, so any remaining difference is not a
#           Jensen artefact. The curated corpus is subsampled too, which
#           matches its precision to the uncurated draws.
#
#   PART 3  Study-level resampling, which is what the reviewer actually
#           asked for: an interval for the symmetric ratio obtained by
#           resampling STUDIES, not genera. Genera in a compositional
#           dataset are not independent, so the published per-genus sign
#           test and paired Wilcoxon are not valid inferential statements
#           regardless of how Part 2 turns out.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Part 2, symmetric ratio against the published 1.27:
#     - symmetric ratio still clearly above 1 (say >= 1.15) -> the curation
#       effect is real and the published figure was roughly right. Report
#       the symmetric ratio, with Part 3's interval, and note the estimator
#       correction.
#     - symmetric ratio near 1 (0.95 to 1.15) -> the published 1.27 was
#       largely or wholly a Jensen artefact of comparing one estimate with
#       an average of 200. The 27 per cent claim must be withdrawn from the
#       abstract, Results and Discussion, and replaced by a statement that
#       curation did not detectably change association strength once the
#       estimators were matched. The paper survives this: the curation
#       argument rests on the auditable exclusions and on the 500 samples
#       carrying a diagnosis in their own metadata, not on this ratio.
#     - symmetric ratio below 0.95 -> curation WEAKENS associations. Report
#       it in that direction and correct the Discussion, which currently
#       argues the opposite.
#
#   Part 3: if the study-level interval includes 1.0, no inferential claim
#   is made whatever Part 2's point estimate is, and the ratio is reported
#   as descriptive only.
#
# Writes: reanalysis/results/revision13_summary.txt
#         reanalysis/results/revision13.rds
# Runtime: several minutes; Part 3 is the slow part.
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision13_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }

# ---- constants, copied from step9_referee_pack.R -----------------------
MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15
N_MIN <- 20; SPAN_MIN <- 20
NSUB <- 200
NBOOT <- 400
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)

load_set <- function(f) {
  d <- read.delim(f, stringsAsFactors = FALSE)
  j <- match(d$run_accession, sm$run_accession)
  data.frame(run = d$run_accession, age = suppressWarnings(as.numeric(d$age)),
             cohort = d$cohort_id, region = sm$region[j], route = sm$route[j],
             stringsAsFactors = FALSE)
}
D_CUR  <- load_set("reanalysis/data/analysis_set_triad_excluded_AB.tsv")
D_PERM <- data.frame(run = sm$run_accession[sm$class == "train"],
                     age = suppressWarnings(as.numeric(sm$age[sm$class == "train"])),
                     cohort = sm$cohort_id[sm$class == "train"],
                     stringsAsFactors = FALSE)

# prep(), verbatim from step9: Z is CLR standardised within each cohort
prep <- function(d) {
  d <- d[!is.na(d$age) & d$age > 0 & d$run %in% rownames(G), , drop = FALSE]
  d <- d[!duplicated(d$run), , drop = FALSE]
  M <- G[d$run, , drop = FALSE]
  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  X <- clr(M[, K, drop = FALSE]); Z <- X
  for (c0 in unique(d$cohort)) {
    i <- d$cohort == c0
    if (sum(i) < 2) { Z[i, ] <- 0; next }
    s <- apply(X[i, , drop = FALSE], 2, sd); m <- colMeans(X[i, , drop = FALSE])
    Zi <- sweep(sweep(X[i, , drop = FALSE], 2, m, "-"), 2, ifelse(s > 0, s, 1), "/")
    Zi[, s == 0] <- 0; Z[i, ] <- Zi
  }
  Z[!is.finite(Z)] <- 0
  list(d = d, X = X, Z = Z, K = K)
}
eligible <- function(d, n_min = N_MIN, span_min = SPAN_MIN, age = NULL) {
  if (is.null(age)) age <- d$age
  ag <- tapply(age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  names(ag)[ag >= span_min & nn[names(ag)] >= n_min]
}
# assoc_r(), verbatim from step9
assoc_r <- function(P, rows = NULL, age = NULL) {
  d <- P$d; Z <- P$Z; if (is.null(age)) age <- d$age
  if (!is.null(rows)) { d <- d[rows, , drop = FALSE]; Z <- Z[rows, , drop = FALSE]
                        age <- age[rows] }
  ch <- unique(d$cohort)
  ch <- ch[sapply(ch, function(c0) { i <- d$cohort == c0
    sum(i) >= MIN_ASSOC_N && diff(range(age[i])) >= MIN_ASSOC_SPAN })]
  if (length(ch) < 3) return(NULL)
  Rm <- matrix(NA_real_, length(ch), ncol(Z), dimnames = list(ch, colnames(Z)))
  nn <- setNames(rep(NA_real_, length(ch)), ch)
  for (c0 in ch) { i <- d$cohort == c0
    Rm[c0, ] <- suppressWarnings(as.numeric(cor(Z[i, , drop = FALSE], age[i])))
    nn[c0] <- sum(i) }
  list(R = Rm, n = nn)
}
# pooled_r_all(), verbatim from step9
pooled_r_all <- function(A) {
  apply(A$R, 2, function(rr) {
    ok <- is.finite(rr) & A$n > 3; if (sum(ok) < 3) return(NA_real_)
    z <- atanh(pmin(pmax(rr[ok], -.999), .999)); v <- 1 / (A$n[ok] - 3)
    w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
    Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
    t2 <- if (cc > 0) max(0, (Q - (sum(ok) - 1)) / cc) else 0
    w2 <- 1 / (v + t2); tanh(sum(w2 * z) / sum(w2)) })
}

PC <- prep(D_CUR); PP <- prep(D_PERM)
say("curated   %d samples, %d cohorts, %d genera\n", nrow(PC$d), length(unique(PC$d$cohort)), ncol(PC$Z))
say("permissive %d samples, %d cohorts, %d genera\n\n", nrow(PP$d), length(unique(PP$d$cohort)), ncol(PP$Z))

cur_sizes <- as.integer(table(PC$d$cohort)[eligible(PC$d, MIN_ASSOC_N, MIN_ASSOC_SPAN)])
pbc <- split(seq_len(nrow(PP$d)), PP$d$cohort)
pok <- names(pbc)[vapply(pbc, length, integer(1)) >= MIN_ASSOC_N]
say("curated contributing cohort sizes: %s\n", paste(cur_sizes, collapse=" "))
say("permissive cohorts with >= %d samples: %d\n\n", MIN_ASSOC_N, length(pok))

# one precision-matched draw from the permissive corpus, as step9 draws it
draw_perm <- function() {
  pick <- pok[sample.int(length(pok), min(length(cur_sizes), length(pok)))]
  tgt  <- cur_sizes[sample.int(length(cur_sizes), length(pick), replace = TRUE)]
  unlist(lapply(seq_along(pick), function(j) {
    ix <- pbc[[pick[j]]]
    ix[sample.int(length(ix), min(length(ix), max(MIN_ASSOC_N, tgt[j])))] }))
}
# the same draw from the curated corpus, for the symmetric comparison
cbc <- split(seq_len(nrow(PC$d)), PC$d$cohort)
cok <- names(cbc)[vapply(cbc, length, integer(1)) >= MIN_ASSOC_N]
draw_cur <- function() {
  pick <- cok[sample.int(length(cok), min(length(cur_sizes), length(cok)))]
  tgt  <- cur_sizes[sample.int(length(cur_sizes), length(pick), replace = TRUE)]
  unlist(lapply(seq_along(pick), function(j) {
    ix <- cbc[[pick[j]]]
    ix[sample.int(length(ix), min(length(ix), max(MIN_ASSOC_N, tgt[j])))] }))
}

# ------------------------------------------------------------- PART 1
say("=========================================================\n")
say("PART 1  reproduce the published comparison (gate)\n\n")
Ac0 <- assoc_r(PC); rc <- pooled_r_all(Ac0)
SR <- matrix(NA_real_, NSUB, length(PP$K), dimnames = list(NULL, PP$K))
for (b in seq_len(NSUB)) {
  A <- assoc_r(PP, rows = draw_perm()); if (is.null(A)) next
  SR[b, ] <- pooled_r_all(A)
  if (b %% 50 == 0) say("    %d/%d\n", b, NSUB)
}
rs <- colMeans(SR, na.rm = TRUE)
gg <- intersect(names(rc)[is.finite(rc)], names(rs)[is.finite(rs)])
dc <- abs(rc[gg]); ds <- abs(rs[gg])
say("\n  genera estimable in both : %d        (published 110)\n", length(gg))
say("  curated   mean |pooled r|: %.4f    (published 0.0528)\n", mean(dc))
say("  matched   mean |pooled r|: %.4f    (published 0.0417)\n", mean(ds))
say("  ratio                    : %.3f     (published 1.27)\n", mean(dc)/mean(ds))
say("  curated larger in %d of %d genera\n", sum(dc > ds), length(gg))
say("  sign test p = %.4g | paired Wilcoxon p = %.4g\n",
    binom.test(sum(dc > ds), length(gg))$p.value,
    suppressWarnings(wilcox.test(dc, ds, paired = TRUE)$p.value))
okgate <- abs(mean(dc) - 0.0528) < 0.004 && abs(mean(ds) - 0.0417) < 0.004
say("\n  REPRODUCED: %s\n", if (okgate) "YES" else "NO")
if (!okgate) {
  say("\n  STOP. Part 1 does not reproduce the published figures, so Parts 2 and 3\n")
  say("  would be measuring something else. Send me this output.\n")
  sink(); quit(save = "no")
}

# ------------------------------------------------------------- PART 2
say("\n=========================================================\n")
say("PART 2  symmetric estimator: mean|pooled r| within each draw\n\n")
sym <- function(drawfn, P, keep) {
  vapply(seq_len(NSUB), function(b) {
    A <- assoc_r(P, rows = drawfn()); if (is.null(A)) return(NA_real_)
    v <- pooled_r_all(A); k <- intersect(keep, names(v)[is.finite(v)])
    if (length(k) < 30) return(NA_real_)
    mean(abs(v[k])) }, numeric(1))
}
sc <- sym(draw_cur,  PC, gg)
sp <- sym(draw_perm, PP, gg)
say("  curated,  subsampled to matched precision : %.4f  (sd %.4f, n draws %d)\n",
    mean(sc, na.rm=TRUE), sd(sc, na.rm=TRUE), sum(is.finite(sc)))
say("  permissive, subsampled the same way       : %.4f  (sd %.4f, n draws %d)\n",
    mean(sp, na.rm=TRUE), sd(sp, na.rm=TRUE), sum(is.finite(sp)))
sym_ratio <- mean(sc, na.rm=TRUE) / mean(sp, na.rm=TRUE)
say("\n  SYMMETRIC ratio : %.3f     (published asymmetric ratio 1.27)\n", sym_ratio)
say("  Jensen inflation in the published figure: %.3f\n", (mean(dc)/mean(ds)) / sym_ratio)
say("\n  VERDICT (per the rule fixed in the header):\n")
if (sym_ratio >= 1.15) {
  say("  Curation effect is real; the published figure was roughly right.\n")
  say("  Report the symmetric ratio with Part 3's interval.\n")
} else if (sym_ratio > 0.95) {
  say("  The published 1.27 was largely or wholly an artefact of comparing one\n")
  say("  estimate with an average of %d. The 27 per cent claim must come out of\n", NSUB)
  say("  the abstract, Results and Discussion.\n")
} else {
  say("  Curation WEAKENS associations. The Discussion argues the opposite and\n")
  say("  must be corrected.\n")
}

# ------------------------------------------------------------- PART 3
say("\n=========================================================\n")
say("PART 3  study-level resampling of the symmetric ratio\n\n")
cs <- unique(PC$d$cohort)
rat <- numeric(0)
for (b in seq_len(NBOOT)) {
  s <- cs[sample.int(length(cs), length(cs), replace = TRUE)]
  rows <- unlist(lapply(s, function(c0) which(PC$d$cohort == c0)))
  d2 <- PC$d[rows, , drop=FALSE]
  d2$cohort <- paste0(d2$cohort, "_", rep(seq_along(s), vapply(s, function(c0) sum(PC$d$cohort==c0), integer(1))))
  P2 <- list(d = d2, Z = PC$Z[rows, , drop=FALSE], K = PC$K)
  A <- assoc_r(P2); if (is.null(A)) next
  v <- pooled_r_all(A); k <- intersect(gg, names(v)[is.finite(v)])
  if (length(k) < 30) next
  A2 <- assoc_r(PP, rows = draw_perm()); if (is.null(A2)) next
  u <- pooled_r_all(A2); k2 <- intersect(k, names(u)[is.finite(u)])
  if (length(k2) < 30) next
  rat <- c(rat, mean(abs(v[k2])) / mean(abs(u[k2])))
  if (b %% 100 == 0) say("    %d/%d\n", b, NBOOT)
}
ci <- quantile(rat, c(.025, .975))
say("\n  symmetric ratio, studies as the unit\n")
say("    median %.3f   95%% interval %.3f to %.3f   (%d replicates)\n",
    median(rat), ci[1], ci[2], length(rat))
say("\n  %s\n", if (ci[1] > 1)
  "Interval excludes 1.0: the association survives a valid inferential unit." else
  "Interval includes 1.0: no inferential claim. Report the ratio as descriptive only.")

saveRDS(list(published = list(n_genera=length(gg), curated=mean(dc), matched=mean(ds),
                              ratio=mean(dc)/mean(ds)),
             symmetric = list(curated=mean(sc,na.rm=TRUE), permissive=mean(sp,na.rm=TRUE),
                              ratio=sym_ratio, draws_cur=sc, draws_perm=sp),
             study_level = list(ratios=rat, ci=ci)),
        "reanalysis/results/revision13.rds")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units="mins")))
sink()
