# --------------------------------------------------------------------------
# Paper 1, revision round 23: calibrating the archive test.
#
# WHY THIS EXISTS. Round 21 grouped a study when the age test passed AND the
# archive corroborated, where "the archive corroborated" meant EITHER an
# accession-proximity permutation P below 0.01 OR a single signed separation
# covering at least half the flagged pairs. Drawing Supplementary Figure S1
# exposed two faults in that.
#
#   1. The proximity branch fired for SOUTHKORE_13236 alone (P = 0.0005).
#      ZHU20_CN and ZHU20_CN_2 gave 0.93 and 0.99, so both were grouped
#      purely on the modal-share branch.
#
#   2. The modal-share branch has NO NULL. A study with twenty samples in a
#      narrow accession range produces repeated separations by geometry
#      alone, and a bare share of 0.5 or 0.75 cannot be read without knowing
#      what that study's own accession layout gives by chance. Two of the
#      three grouped studies therefore rest on an uncalibrated statistic.
#
# A third fault was in the figure script rather than the rule: it applied a
# 0.90 threshold to any study outside its hardcoded list, so KUMPITSCH20_EU
# was summarised at 0.90 when its data-determined cut is 0.85, and the
# annotation described a different set of pairs from the one the rule used.
# Here every statistic is computed on ONE definition of the flagged set:
# pairs above that study's own cut that also share an age, which is exactly
# the set that grouping would merge.
#
# WHAT THIS DOES. Both archive statistics get the same treatment: the
# observed value against 4,000 draws of the same number of pairs from all
# pairs of that study. That null holds the study's accession geometry, its
# size and the number of flagged pairs fixed, and asks only whether these
# particular pairs are more tightly structured than pairs drawn at random.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   A study is GROUPED when the age test passes (as in round 21: identical-
#   age rate at least three times that study's own chance baseline, within-
#   study age permutation P < 0.001) AND at least one archive statistic is
#   significant at P < 0.01 against its own null: proximity, or modal
#   separation. Both now carry nulls, so the OR is between two calibrated
#   tests rather than between a test and a bare threshold.
#
#   SOUTHKORE_13236 must stay grouped; its proximity P is 0.0005 and nothing
#   here touches it. It is the positive control.
#
#   If KUMPITSCH20_EU now passes, it is grouped, the participant count falls
#   and the manuscript changes. It has been reported as unresolved and that
#   was on the strength of the uncalibrated branch, so it gets no protection
#   from having been called unresolved first.
#
#   If ZHU20_CN or ZHU20_CN_2 now fails, it is ungrouped and the participant
#   count rises. Equally binding in that direction.
#
#   If the grouped set changes at all, Part 3 recomputes the headline gap;
#   if it does not, the published +3.630 stands unchanged.
#
# Writes: reanalysis/results/revision23_summary.txt
#         reanalysis/results/archive_tests.csv   (read by the figure script)
# Runtime: 2 to 5 minutes.
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision23_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }
suppressMessages({library(glmnet)})

N_MIN <- 20; SPAN_MIN <- 20; NPERM <- 4000
BANDS <- c(0.85, 0.90, 0.95); RATIO_MIN <- 3; BAND_MIN_PAIRS <- 3
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
acc_num <- function(x) suppressWarnings(as.numeric(gsub("[^0-9]", "", x)))

pool_z <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(r = NA_real_, lo = NA_real_, hi = NA_real_))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zz <- sum(w2 * z) / sum(w2); se <- sqrt(1 / sum(w2))
  c(r = tanh(zz), lo = tanh(zz - 1.96 * se), hi = tanh(zz + 1.96 * se))
}
modal_share <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) return(c(NA_real_, NA_real_, NA_real_))
  u <- unique(v); cn <- vapply(u, function(z) sum(v == z), integer(1))
  c(u[which.max(cn)], max(cn), max(cn) / length(v))
}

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
say("corpus %d runs, %d cohorts, %d genera\n\n", nrow(D), length(unique(D$cohort)), length(K))

# ------------------------------------------------------------------ PART 1
say("=========================================================\n")
say("PART 1  both archive statistics, each against its own null\n\n")
say("  Flagged set is identical for every statistic: pairs above that\n")
say("  study's own cut that also share an age, which is the set grouping\n")
say("  would merge. The null draws the same number of pairs at random from\n")
say("  all pairs of that study, holding its accession geometry fixed.\n\n")

RES <- data.frame()
for (c0 in sort(unique(D$cohort))) {
  ii <- which(D$cohort == c0); n <- length(ii)
  if (n < 8) next
  M <- CO[ii, ii, drop = FALSE]
  ap <- which(!is.na(M), arr.ind = TRUE); ap <- ap[ap[, 1] < ap[, 2], , drop = FALSE]
  if (nrow(ap) < 20) next
  rr   <- M[cbind(ap[, 1], ap[, 2])]
  same <- D$age[ii[ap[, 1]]] == D$age[ii[ap[, 2]]]
  sepv <- abs(acc_num(D$run[ii[ap[, 1]]]) - acc_num(D$run[ii[ap[, 2]]]))
  ta <- table(D$age[ii]); pch0 <- sum(ta * (ta - 1) / 2) / (n * (n - 1) / 2)

  # per-study cut, exactly as round 21 derived it
  edges <- c(BANDS, 1.01); br <- rep(NA_real_, length(BANDS)); bn <- integer(length(BANDS))
  for (j in seq_along(BANDS)) {
    s <- which(rr >= edges[j] & rr < edges[j + 1]); bn[j] <- length(s)
    if (length(s) >= 1 && pch0 > 0) br[j] <- mean(same[s]) / pch0
  }
  cut <- NA_real_
  for (j in seq_along(BANDS)) {
    jj <- j:length(BANDS); jj <- jj[bn[jj] >= BAND_MIN_PAIRS]
    if (!length(jj)) next
    if (all(is.finite(br[jj]) & br[jj] >= RATIO_MIN)) { cut <- BANDS[j]; break }
  }
  if (is.na(cut)) next

  # age test, on pairs above the cut
  sel <- which(rr > cut)
  obs_same <- sum(same[sel])
  ratio <- if (pch0 > 0) (obs_same / length(sel)) / pch0 else NA_real_
  hit <- 0L
  for (q in seq_len(NPERM)) {
    a2 <- D$age[ii][sample.int(n)]
    if (sum(a2[ap[sel, 1]] == a2[ap[sel, 2]]) >= obs_same) hit <- hit + 1L
  }
  age_p <- (hit + 1) / (NPERM + 1)
  age_ok <- is.finite(ratio) && ratio >= RATIO_MIN && age_p < 0.001

  # THE flagged set: above the cut AND sharing an age
  fl <- which(rr > cut & same)
  k  <- length(fl)
  gf <- sepv[is.finite(sepv)]
  prox_p <- NA_real_; mod_p <- NA_real_
  ms <- c(NA_real_, NA_real_, NA_real_)
  if (k >= 3 && length(gf) >= 20) {
    v <- sepv[fl]; v <- v[is.finite(v)]
    if (length(v) >= 3) {
      ms <- modal_share(v)
      og <- median(v); nd <- min(length(v), length(gf))
      h1 <- 0L; h2 <- 0L
      for (q in seq_len(NPERM)) {
        dr <- gf[sample.int(length(gf), nd)]
        if (median(dr) <= og) h1 <- h1 + 1L
        if (modal_share(dr)[3] >= ms[3]) h2 <- h2 + 1L
      }
      prox_p <- (h1 + 1) / (NPERM + 1)
      mod_p  <- (h2 + 1) / (NPERM + 1)
    }
  }
  arch_ok <- (is.finite(prox_p) && prox_p < 0.01) || (is.finite(mod_p) && mod_p < 0.01)
  grouped <- age_ok && arch_ok
  say("  %-20s n=%3d cut %.2f | flagged %3d | age ratio %5.1f P %.4f\n",
      c0, n, cut, k, ratio, age_p)
  say("  %-20s modal separation %s in %s of %d (share %.2f)  P %s\n", "",
      if (is.finite(ms[1])) sprintf("%+.0f", ms[1]) else "-",
      if (is.finite(ms[2])) sprintf("%.0f", ms[2]) else "-", k,
      if (is.finite(ms[3])) ms[3] else NA_real_,
      if (is.finite(mod_p)) sprintf("%.4f", mod_p) else "   -")
  say("  %-20s median separation %s vs %s for all pairs       P %s   -> %s\n\n", "",
      if (k >= 3) sprintf("%.0f", median(sepv[fl], na.rm = TRUE)) else "-",
      sprintf("%.0f", median(gf, na.rm = TRUE)),
      if (is.finite(prox_p)) sprintf("%.4f", prox_p) else "   -",
      if (grouped) "GROUPED" else if (age_ok) "ages only, UNRESOLVED" else "no claim")
  RES <- rbind(RES, data.frame(cohort = c0, n = n, cut = cut, flagged = k,
    age_ratio = ratio, age_p = age_p, modal = ms[1], at_modal = ms[2],
    modal_pct = ms[3], modal_p = mod_p, prox_p = prox_p,
    median_flagged = if (k >= 3) median(sepv[fl], na.rm = TRUE) else NA_real_,
    median_all = median(gf, na.rm = TRUE),
    age_ok = age_ok, arch_ok = arch_ok, grouped = grouped, stringsAsFactors = FALSE))
}
write.csv(RES, "reanalysis/results/archive_tests.csv", row.names = FALSE)
NEW <- RES$cohort[RES$grouped]
UNR <- RES$cohort[RES$age_ok & !RES$grouped]
OLD <- c("SOUTHKORE_13236", "ZHU20_CN", "ZHU20_CN_2")
say("  GROUPED now      : %s\n", if (!length(NEW)) "none" else paste(NEW, collapse = ", "))
say("  UNRESOLVED now   : %s\n", if (!length(UNR)) "none" else paste(UNR, collapse = ", "))
say("  round 21 grouped : %s\n", paste(OLD, collapse = ", "))
say("  change           : %s\n", if (setequal(NEW, OLD)) "NONE, the grouped set is unchanged" else
    sprintf("added {%s}, removed {%s}",
            paste(setdiff(NEW, OLD), collapse = ", "), paste(setdiff(OLD, NEW), collapse = ", ")))
if (!("SOUTHKORE_13236" %in% NEW))
  say("  WARNING: the positive control is not grouped. Do not use this run.\n")

# ------------------------------------------------------------------ PART 2
say("\n=========================================================\n")
say("PART 2  participant counts under the calibrated grouping\n\n")
g <- seq_len(nrow(D))
for (c0 in NEW) {
  ii <- which(D$cohort == c0)
  thr <- RES$cut[RES$cohort == c0][1]
  M <- CO[ii, ii, drop = FALSE]
  ap <- which(!is.na(M), arr.ind = TRUE); ap <- ap[ap[, 1] < ap[, 2], , drop = FALSE]
  rr <- M[cbind(ap[, 1], ap[, 2])]
  same <- D$age[ii[ap[, 1]]] == D$age[ii[ap[, 2]]]
  for (q in which(rr > thr & same)) {
    x <- ii[ap[q, 1]]; y <- ii[ap[q, 2]]
    if (g[x] != g[y]) g[g == g[y]] <- g[x]
  }
}
D$grp <- match(g, unique(g))
for (c0 in NEW) {
  ii <- which(D$cohort == c0)
  say("  %-20s %d runs -> %d participants (largest group %d)\n",
      c0, length(ii), length(unique(D$grp[ii])), max(table(D$grp[ii])))
}
say("  corpus: %d runs -> %d participants\n", nrow(D), length(unique(D$grp)))

# ------------------------------------------------------------------ PART 3
say("\n=========================================================\n")
say("PART 3  effect on the headline\n\n")
if (setequal(NEW, OLD)) {
  say("  The grouped set is unchanged, so the published figures stand:\n")
  say("    LOCO 13.415, random five-fold with groups held together 9.785,\n")
  say("    gap +3.630 years. Nothing is refitted.\n")
} else {
  loco_run <- function(d) {
    a2 <- tapply(d$age, d$cohort, function(v) diff(range(v))); n2 <- table(d$cohort)
    EV <- names(a2)[a2 >= SPAN_MIN & n2[names(a2)] >= N_MIN]
    X <- clr(G[d$run, setdiff(colnames(G)[colMeans(G[d$run, ] > 0) > 0.10], CT), drop = FALSE])
    r <- mae <- nn <- setNames(rep(NA_real_, length(EV)), EV)
    for (f in EV) {
      te <- which(d$cohort == f); tr <- which(d$cohort != f)
      cv <- cv.glmnet(X[tr, , drop = FALSE], d$age[tr], alpha = 0.5,
                      foldid = FF(length(tr)), standardize = TRUE)
      p <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
      r[f] <- suppressWarnings(cor(p, d$age[te])); mae[f] <- mean(abs(p - d$age[te]))
      nn[f] <- length(te)
    }
    ok <- is.finite(r) & nn > 3
    list(r = r, n = nn, EV = EV, mae_sample = weighted.mean(mae[ok], nn[ok]))
  }
  L <- loco_run(D); P <- pool_z(L$r, L$n)
  gate1 <- abs(L$mae_sample - 13.415) < 0.02 && abs(P[["r"]] - 0.3256) < 0.01
  say("  LOCO %.3f, pooled r %.4f -> GATE 1 %s\n", L$mae_sample, P[["r"]],
      if (gate1) "PASS" else "FAIL")
  ag <- tapply(D$age, D$cohort, function(v) diff(range(v))); nnc <- table(D$cohort)
  EV0 <- names(ag)[ag >= SPAN_MIN & nnc[names(ag)] >= N_MIN]
  inf0 <- which(D$cohort %in% EV0)
  dd <- D[inf0, , drop = FALSE]; XX <- Z[inf0, , drop = FALSE]
  run_rand <- function(kv) {
    p <- numeric(nrow(dd))
    for (i in 1:5) {
      te <- kv == i
      if (!any(te) || all(te)) next
      cv <- cv.glmnet(XX[!te, , drop = FALSE], dd$age[!te], alpha = 0.5,
                      foldid = FF(sum(!te)), standardize = TRUE)
      p[te] <- as.numeric(predict(cv, XX[te, , drop = FALSE], s = "lambda.min"))
    }
    Rm <- vapply(EV0, function(c0) { i <- dd$cohort == c0; mean(abs(p[i] - dd$age[i])) }, numeric(1))
    Rn <- vapply(EV0, function(c0) sum(dd$cohort == c0), numeric(1))
    weighted.mean(Rm, Rn)
  }
  rp <- run_rand(FF(nrow(dd)))
  gate2 <- abs(rp - 9.656) < 0.02
  say("  random five-fold as published %.3f -> GATE 2 %s\n", rp, if (gate2) "PASS" else "FAIL")
  ids <- unique(dd$grp); gk <- FF(length(ids))
  rg <- run_rand(gk[match(dd$grp, ids)])
  say("\n  random five-fold, groups held together: %.3f\n", rg)
  say("  gap %+.3f years (round 21 reported %+.3f)\n", L$mae_sample - rg, 3.630)
  say("  change %+.3f -> %s\n", (L$mae_sample - rg) - 3.630,
      if (abs((L$mae_sample - rg) - 3.630) < 0.3)
        "within 0.3 y; the manuscript figure stands, counts updated" else
        "beyond 0.3 y; the gap in the manuscript must be replaced")
  if (!(gate1 && gate2)) say("\n  A GATE FAILED; treat the above as diagnosis only.\n")
}
say("\nelapsed %.1f minutes\nwrote revision23_summary.txt and archive_tests.csv\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
