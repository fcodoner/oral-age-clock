# --------------------------------------------------------------------------
# Paper 1, revision round 20: are the flagged pairs repeated samples, or is
# it the age signal? This is descriptive only. No model is refitted and no
# headline number can move.
#
# WHY THIS EXISTS. Round 19 settled the quantitative question: holding each
# flagged group inside one fold changes the leave-one-cohort-out against
# random gap from +3.759 to +3.716, and the effect is confined to the 39
# affected runs, which lose 0.82 years of accuracy while everyone else moves
# by 0.005. So the published figures stand either way.
#
# What is NOT settled is what the pairs ARE, and the paper has to say.
# Round 19 Step 0 found that every curated run carries its own BioSample
# accession, so they are not one biological sample sequenced twice, and the
# documentary proof is absent. Two readings survive:
#
#   REPEATED SAMPLING. The same participants were sampled twice and
#   deposited as separate BioSamples. Then 1,095 runs are about 1,063
#   participants, the Results and Figure 1 must say so, and the pairs are
#   named by accession.
#
#   AGE SIGNAL. These are distinct participants whose profiles are closely
#   similar and who happen to share an age, which is what a real age
#   gradient produces among nearest neighbours. Then no participant count
#   is corrected, and the pairs are reported as a similarity structure with
#   their measured 0.04-year effect.
#
# The pattern across studies is genuinely ambiguous: CHINA_41273 has nine
# pairs above r = 0.95 with zero shared ages and ANTARCTIC_19274 three with
# zero, while SOUTHKORE_13236, which has the strongest within-cohort
# correlation in the corpus at 0.646, has 27 of 27 sharing an age. That is
# either pseudo-replication or exactly what the paper's own hypothesis
# predicts. Three tests separate them.
#
# TEST 1, accession proximity. Repeated samples from one participant are
# normally submitted together, so their run accessions sit close. An age
# gradient has no reason to put nearest neighbours in profile space next to
# each other in the archive. The median accession gap of the flagged pairs
# is compared against random pairs drawn from the same study.
#
# TEST 2, the shape of the age agreement against correlation. If the age
# signal drives the agreement, the identical-age rate should rise smoothly
# as correlation rises. If the flagged pairs are a different kind of object,
# the rate jumps at the threshold. A step means two populations; a ramp
# means one.
#
# TEST 3, the chance baseline. Within a study, the probability that two
# randomly chosen samples share an age is fixed by the study's own age
# table. That baseline is computed exactly and compared to the observed
# rate, alongside the model's error on that cohort, because exact age
# equality among nearest neighbours is implausible in a cohort the model
# fits to 22 years.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Repeated sampling is concluded for a study only if TEST 1 gives P < 0.01
#   (flagged pairs sit closer in the archive than chance) OR TEST 2 shows a
#   step rather than a ramp, defined as the identical-age rate above 0.95
#   being at least three times the rate in the 0.90 to 0.95 band. Then the
#   participant count is corrected for that study and the accessions are
#   named in the supplement.
#
#   If neither holds, the two readings cannot be separated from the
#   deposited data. The paper then reports 1,095 samples without a
#   participant correction, describes the pairs as closely similar profiles
#   of unresolved origin, and states the 0.04-year effect of holding them
#   within folds. That is the honest outcome and it is written here before
#   the numbers are visible so it cannot be argued away afterwards.
#
#   A study may come out differently from another. ZHU20_CN's six pairs at a
#   constant accession offset and SOUTHKORE_13236's 27 of 27 are separate
#   claims and are allowed to resolve separately.
#
# Writes: reanalysis/results/revision20_summary.txt
# Runtime: about a minute.
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision20_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }

CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
acc_num <- function(x) suppressWarnings(as.numeric(gsub("[^0-9]", "", x)))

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
say("curated corpus %d runs, %d cohorts\n\n", nrow(D), length(unique(D$cohort)))

# studies with at least three within-study pairs above 0.95, per round 19
TARGETS <- c("SOUTHKORE_13236","ZHU20_CN","ZHU20_CN_2","CHINA_41273","ANTARCTIC_19274")
TARGETS <- intersect(TARGETS, unique(D$cohort))

say("=========================================================\n")
say("TEST 1  do the flagged pairs sit closer together in the archive?\n\n")
T1 <- data.frame()
for (c0 in TARGETS) {
  ii <- which(D$cohort == c0)
  if (length(ii) < 5) next
  M <- CO[ii, ii, drop = FALSE]
  ap <- which(!is.na(M), arr.ind = TRUE)
  ap <- ap[ap[, 1] < ap[, 2], , drop = FALSE]
  if (nrow(ap) < 20) next
  gap_all <- abs(acc_num(D$run[ii[ap[, 1]]]) - acc_num(D$run[ii[ap[, 2]]]))
  rr <- M[cbind(ap[, 1], ap[, 2])]
  fl <- which(rr > 0.95)
  if (!length(fl)) next
  gap_fl <- gap_all[fl]
  k <- length(fl); obs <- median(gap_fl, na.rm = TRUE)
  gf <- gap_all[is.finite(gap_all)]
  hit <- 0L; B <- 4000
  for (b in seq_len(B)) if (median(gf[sample.int(length(gf), k)]) <= obs) hit <- hit + 1L
  pv <- (hit + 1) / (B + 1)
  # how many flagged pairs are immediately adjacent in the archive
  adj <- sum(gap_fl <= 2, na.rm = TRUE)
  adj_all <- mean(gf <= 2)
  say("  %-20s flagged pairs %3d | median accession gap: flagged %8.0f, all pairs %8.0f\n",
      c0, k, obs, median(gf, na.rm = TRUE))
  say("  %-20s permutation P %.4f | within 2 of each other: flagged %d of %d (%.0f%%), expected %.0f%%\n",
      "", pv, adj, k, 100 * adj / k, 100 * adj_all)
  mo <- acc_num(D$run[ii[ap[fl, 2]]]) - acc_num(D$run[ii[ap[fl, 1]]])
  um <- unique(mo[is.finite(mo)])
  if (length(um)) {
    cn <- vapply(um, function(v) sum(mo == v, na.rm = TRUE), integer(1))
    say("  %-20s modal signed offset %+.0f in %d of %d pairs\n", "",
        um[which.max(cn)], max(cn), k)
  }
  say("  %-20s VERDICT: %s\n\n", "",
      if (pv < 0.01) "closer than chance; consistent with samples submitted together" else
        "no closer than chance; archive position gives no support for repeated sampling")
  T1 <- rbind(T1, data.frame(cohort = c0, k = k, median_flagged = obs,
                             median_all = median(gf, na.rm = TRUE), p = pv,
                             adjacent = adj, stringsAsFactors = FALSE))
}

say("=========================================================\n")
say("TEST 2  does the identical-age rate ramp with correlation, or step?\n\n")
BINS <- c(0.70, 0.80, 0.85, 0.90, 0.95, 1.01)
T2 <- data.frame()
for (c0 in TARGETS) {
  ii <- which(D$cohort == c0)
  M <- CO[ii, ii, drop = FALSE]
  ap <- which(!is.na(M), arr.ind = TRUE)
  ap <- ap[ap[, 1] < ap[, 2], , drop = FALSE]
  if (nrow(ap) < 20) next
  rr <- M[cbind(ap[, 1], ap[, 2])]
  sa <- D$age[ii[ap[, 1]]] == D$age[ii[ap[, 2]]]
  say("  %s\n", c0)
  rate <- rep(NA_real_, length(BINS) - 1)
  for (b in seq_len(length(BINS) - 1)) {
    s <- which(rr >= BINS[b] & rr < BINS[b + 1])
    if (!length(s)) { say("    r %.2f-%.2f : no pairs\n", BINS[b], BINS[b + 1]); next }
    rate[b] <- mean(sa[s], na.rm = TRUE)
    say("    r %.2f-%.2f : %5d pairs, identical age %5.1f%%\n",
        BINS[b], BINS[b + 1], length(s), 100 * rate[b])
  }
  top <- rate[length(rate)]; prev <- rate[length(rate) - 1]
  step <- is.finite(top) && is.finite(prev) && prev > 0 && (top / prev) >= 3
  if (is.finite(top) && is.finite(prev))
    say("    ratio of the top band to the one below: %.2f -> %s\n",
        if (prev > 0) top / prev else Inf,
        if (step) "STEP; the flagged pairs are a different population" else
          "ramp; consistent with a continuous age signal")
  say("\n")
  T2 <- rbind(T2, data.frame(cohort = c0, top = top, prev = prev,
                             step = isTRUE(step), stringsAsFactors = FALSE))
}

say("=========================================================\n")
say("TEST 3  the exact chance baseline for sharing an age\n\n")
MAEC <- c(SOUTHKORE_13236 = 22.35, ZHU20_CN = NA, ZHU20_CN_2 = NA,
          CHINA_41273 = NA, ANTARCTIC_19274 = NA)
for (c0 in TARGETS) {
  ii <- which(D$cohort == c0)
  ta <- table(D$age[ii]); n <- length(ii)
  pch <- sum(ta * (ta - 1) / 2) / (n * (n - 1) / 2)
  M <- CO[ii, ii, drop = FALSE]
  ap <- which(!is.na(M), arr.ind = TRUE); ap <- ap[ap[, 1] < ap[, 2], , drop = FALSE]
  rr <- M[cbind(ap[, 1], ap[, 2])]
  fl <- which(rr > 0.95)
  obs <- if (length(fl)) mean(D$age[ii[ap[fl, 1]]] == D$age[ii[ap[fl, 2]]], na.rm = TRUE) else NA_real_
  say("  %-20s n=%4d  distinct ages %3d  age span %3.0f\n",
      c0, n, length(ta), diff(range(D$age[ii])))
  say("  %-20s chance that two random samples share an age : %5.1f%%\n", "", 100 * pch)
  say("  %-20s observed among pairs above r = 0.95         : %5.1f%% (%d pairs)\n", "",
      100 * obs, length(fl))
  if (is.finite(obs) && pch > 0)
    say("  %-20s observed is %.1f times the chance baseline\n", "", obs / pch)
  im <- match(c0, names(MAEC))
  if (!is.na(im) && is.finite(MAEC[im]))
    say("  %-20s the model's own error on this cohort is %.2f years, so profile\n  %-20s similarity does not map to exact age equality through the age signal\n",
        "", MAEC[im], "")
  say("\n")
}

say("=========================================================\n")
say("CONCLUSION\n\n")
if (nrow(T1) || nrow(T2)) {
  rep_studies <- character(0)
  for (c0 in TARGETS) {
    p1 <- if (nrow(T1)) T1$p[T1$cohort == c0] else numeric(0)
    s2 <- if (nrow(T2)) T2$step[T2$cohort == c0] else logical(0)
    ok <- (length(p1) == 1 && is.finite(p1) && p1 < 0.01) || (length(s2) == 1 && isTRUE(s2))
    if (ok) rep_studies <- c(rep_studies, c0)
  }
  say("  studies where repeated sampling is supported: %s\n",
      if (!length(rep_studies)) "NONE" else paste(rep_studies, collapse = ", "))
  if (length(rep_studies)) {
    nr <- sum(D$cohort %in% rep_studies)
    say("\n  For those studies the participant count is corrected and the\n")
    say("  accessions are named in the supplement. Runs involved: %d.\n", nr)
    say("  For every other study no correction is claimed.\n")
  } else {
    say("\n  The two readings cannot be separated from the deposited data. The\n")
    say("  manuscript reports 1,095 samples with no participant correction,\n")
    say("  describes the pairs as closely similar profiles of unresolved\n")
    say("  origin, and states that holding each group within a single fold\n")
    say("  changes the gap from +3.759 to +3.716 years.\n")
  }
}
say("\n  Either way the quantitative result is unchanged: the effect of this\n")
say("  structure on the headline is 0.042 years, measured in round 19.\n")
saveRDS(list(test1 = T1, test2 = T2), "reanalysis/results/revision20.rds")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
