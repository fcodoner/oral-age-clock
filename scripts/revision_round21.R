# --------------------------------------------------------------------------
# Paper 1, revision round 21: the repeated-sample audit at the threshold each
# study's own data sets, swept across all 33 studies, and what it costs.
#
# WHY THIS EXISTS. Round 20 confirmed repeated sampling in SOUTHKORE_13236
# (accession-proximity P = 0.0002, 18 of 27 pairs within two accessions
# against an expected 2 per cent, modal offset +1 in 12 of 27) and in
# ZHU20_CN (identical ages in 75 per cent of pairs above r = 0.95 against
# 11.3 per cent below, modal accession offset +11 in 6 of 8). CHINA_41273 and
# ANTARCTIC_19274 came back at zero per cent identical ages, which is what
# gives the positives their meaning.
#
# Round 20 also showed that r > 0.95 was the wrong cut, and that no single
# cut can be right for every study. Identical-age rates against each study's
# own chance baseline:
#
#                      0.85-0.90   0.90-0.95   0.95+    chance
#   SOUTHKORE_13236       2.5x        19.8x     22.7x     4.4%
#   ZHU20_CN              0.6x         1.0x      6.5x    11.6%
#   ZHU20_CN_2            0.4x         5.0x      5.0x    20.0%
#
# SOUTHKORE_13236's repeats reach down to 0.90; ZHU20_CN's do not, and its
# 0.90-0.95 band is indistinguishable from chance. A global threshold must
# therefore be wrong for one of them. This round determines the cut per
# study, by an objective criterion that refers to no outcome: the lowest band
# boundary from which every band upward exceeds that study's own chance
# baseline by a factor of three.
#
# That rule is calibrated on the five studies round 20 examined and then
# applied blind to the other 28. Said plainly so a referee can see which
# studies informed the rule and which did not.
#
# A NOTE ON CHANGING A THRESHOLD AFTER SEEING DATA. Round 20's pre-stated
# rule decided the VERDICT and that verdict stands unchanged. What changes
# here is the MEASUREMENT of how many samples are involved. The change also
# runs against the paper in every direction: more repeated samples mean more
# leakage in the random five-fold arm and a SMALLER gap, which is the paper's
# central claim. Two global thresholds are reported alongside as bounds, so
# nothing rests on the choice.
#
# AGE AGREEMENT ALONE IS NOT ENOUGH. It is confounded with the age signal:
# where the microbiome genuinely tracks age, nearest neighbours in profile
# space will share ages. Round 20 needed accession structure to settle
# SOUTHKORE_13236. So every study here must satisfy BOTH an age-agreement
# test AND an archive-structure test before anything is grouped. A study that
# passes only the age test is reported as unresolved and left alone.
#
# PART 1. All 33 studies: band ratios, the per-study cut, the age permutation
# on pairs above that cut, accession proximity, and the modal signed offset.
# PART 2. Participant groups under the per-study cut and the two bounds.
# PART 3. Leave-one-cohort-out is unaffected by within-study repetition and
# is refitted only to hold the gate. Random five-fold is run as published and
# then with every participant group held inside one fold, under each scheme.
# PART 4. The numbers the manuscript quotes.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   A study is GROUPED only if both hold:
#     age test     - identical-age rate among pairs above its cut is at least
#                    three times its own chance baseline, and the within-study
#                    age permutation gives P < 0.001 (0.001 because about 33
#                    studies are swept at once);
#     archive test - accession-proximity permutation P < 0.01, OR a single
#                    signed accession offset covers at least half the pairs.
#   Age test only -> reported as unresolved, not grouped, no count adjusted.
#   Neither -> no claim of any kind.
#
#   SOUTHKORE_13236 and ZHU20_CN must come out GROUPED, since round 20
#   established them on independent criteria. If either does not, the script
#   says so and the result is not usable until reconciled.
#
#   The gap against the published +3.759, on the same 0.3-year threshold as
#   rounds 16, 18 and 19:
#     - per-study-cut gap within 0.3 years -> the published gap stands, with
#       this measured effect reported as a limitation.
#     - it falls by more than 0.3 years -> the group-aware gap becomes
#       primary and the abstract changes.
#     - if the three schemes straddle the 0.3-year line, the most
#       conservative is reported as primary, because the paper must not
#       depend on a threshold choice.
#
# TWO GATES, unchanged: leave-one-cohort-out must return 13.415 and 0.3256,
# and random five-fold as published must return 9.656.
#
# Writes: reanalysis/results/revision21_summary.txt
#         reanalysis/results/revision21.rds
# Runtime: 2 to 5 minutes.
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision21_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }
suppressMessages({library(glmnet)})

N_MIN <- 20; SPAN_MIN <- 20
BANDS <- c(0.85, 0.90, 0.95)       # candidate cuts, low to high
RATIO_MIN <- 3; BAND_MIN_PAIRS <- 3
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
acc_num <- function(x) suppressWarnings(as.numeric(gsub("[^0-9]", "", x)))

pool_z <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(r = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zz <- sum(w2 * z) / sum(w2); se <- sqrt(1 / sum(w2))
  c(r = tanh(zz), se = se, lo = tanh(zz - 1.96 * se), hi = tanh(zz + 1.96 * se))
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
say("curated corpus %d runs, %d cohorts, %d genera\n\n", nrow(D), length(unique(D$cohort)), length(K))

# pair list and chance baseline per study, computed once
PAIRS <- list(); CHANCE <- numeric(0)
for (c0 in sort(unique(D$cohort))) {
  ii <- which(D$cohort == c0)
  if (length(ii) < 5) next
  M <- CO[ii, ii, drop = FALSE]
  ap <- which(!is.na(M), arr.ind = TRUE)
  ap <- ap[ap[, 1] < ap[, 2], , drop = FALSE]
  if (!nrow(ap)) next
  ta <- table(D$age[ii]); n <- length(ii)
  PAIRS[[c0]] <- list(ii = ii, a = ap[, 1], b = ap[, 2], r = M[cbind(ap[, 1], ap[, 2])],
                      gap = abs(acc_num(D$run[ii[ap[, 1]]]) - acc_num(D$run[ii[ap[, 2]]])),
                      off = acc_num(D$run[ii[ap[, 2]]]) - acc_num(D$run[ii[ap[, 1]]]),
                      same = D$age[ii[ap[, 1]]] == D$age[ii[ap[, 2]]])
  CHANCE[c0] <- sum(ta * (ta - 1) / 2) / (n * (n - 1) / 2)
}

# ------------------------------------------------------------------ PART 1
say("=========================================================\n")
say("PART 1  all studies: band ratios, per-study cut, and both tests\n\n")
say("  Grouping needs the ages AND the archive to agree. Age agreement alone\n")
say("  is confounded with the age signal and is reported as unresolved.\n\n")
B <- 4000
CUT <- rep(NA_real_, length(PAIRS)); names(CUT) <- names(PAIRS)
SW <- data.frame()
for (c0 in names(PAIRS)) {
  P <- PAIRS[[c0]]; ii <- P$ii; n <- length(ii); pch <- CHANCE[[c0]]
  # band ratios
  edges <- c(BANDS, 1.01); br <- rep(NA_real_, length(BANDS)); bn <- integer(length(BANDS))
  for (j in seq_along(BANDS)) {
    s <- which(P$r >= edges[j] & P$r < edges[j + 1])
    bn[j] <- length(s)
    if (length(s) >= 1 && pch > 0) br[j] <- mean(P$same[s]) / pch
  }
  # lowest cut from which every judgeable band upward clears RATIO_MIN
  cut <- NA_real_
  for (j in seq_along(BANDS)) {
    jj <- j:length(BANDS)
    jj <- jj[bn[jj] >= BAND_MIN_PAIRS]
    if (!length(jj)) next
    if (all(is.finite(br[jj]) & br[jj] >= RATIO_MIN)) { cut <- BANDS[j]; break }
  }
  bandtxt <- paste(vapply(seq_along(BANDS), function(j)
    if (bn[j] == 0) "    -" else sprintf("%5.1f", br[j]), character(1)), collapse = " ")
  if (is.na(cut)) {
    say("  %-20s n=%4d chance %5.1f%%  bands %s  -> no cut\n", c0, n, 100 * pch, bandtxt)
    SW <- rbind(SW, data.frame(cohort = c0, n = n, chance = pch, cut = NA_real_,
      pairs = 0L, same = 0L, ratio = NA_real_, p = NA_real_, prox_p = NA_real_,
      modal_share = NA_real_, age_ok = FALSE, arch_ok = FALSE, grouped = FALSE,
      stringsAsFactors = FALSE))
    next
  }
  sel <- which(P$r > cut)
  obs <- sum(P$same[sel]); ratio <- if (pch > 0) (obs / length(sel)) / pch else NA_real_
  hit <- 0L
  for (q in seq_len(B)) {
    a2 <- D$age[ii][sample.int(n)]
    if (sum(a2[P$a[sel]] == a2[P$b[sel]]) >= obs) hit <- hit + 1L
  }
  pv <- (hit + 1) / (B + 1)
  gf <- P$gap[is.finite(P$gap)]; og <- median(P$gap[sel], na.rm = TRUE)
  prox <- NA_real_
  if (length(gf) >= 20 && is.finite(og)) {
    nd <- min(length(sel), length(gf))      # never draw more than the pool holds
    h2 <- 0L
    for (q in seq_len(B)) if (median(gf[sample.int(length(gf), nd)]) <= og) h2 <- h2 + 1L
    prox <- (h2 + 1) / (B + 1)
  }
  mo <- P$off[sel]; msh <- NA_real_
  um <- unique(mo[is.finite(mo)])
  if (length(um)) {
    cn <- vapply(um, function(v) sum(mo == v, na.rm = TRUE), integer(1))
    msh <- max(cn) / length(sel)
  }
  age_ok  <- is.finite(ratio) && ratio >= RATIO_MIN && pv < 0.001
  arch_ok <- (is.finite(prox) && prox < 0.01) || (is.finite(msh) && msh >= 0.5)
  gp <- age_ok && arch_ok
  say("  %-20s n=%4d chance %5.1f%%  bands %s  -> cut %.2f\n", c0, n, 100 * pch, bandtxt, cut)
  say("  %-20s pairs %4d  same age %4d  ratio %5.1f  ageP %.4f  proxP %s  modal %.2f  %s\n",
      "", length(sel), obs, ratio, pv,
      if (is.finite(prox)) sprintf("%.4f", prox) else "    -",
      if (is.finite(msh)) msh else NA_real_,
      if (gp) "GROUPED" else if (age_ok) "ages only, UNRESOLVED" else "no claim")
  CUT[c0] <- if (gp) cut else NA_real_
  SW <- rbind(SW, data.frame(cohort = c0, n = n, chance = pch, cut = cut,
    pairs = length(sel), same = obs, ratio = ratio, p = pv, prox_p = prox,
    modal_share = msh, age_ok = age_ok, arch_ok = arch_ok, grouped = gp,
    stringsAsFactors = FALSE))
}
FLAGGED <- SW$cohort[SW$grouped]
AGEONLY <- SW$cohort[SW$age_ok & !SW$grouped]
say("\n  GROUPED: %s\n", if (!length(FLAGGED)) "none" else paste(FLAGGED, collapse = ", "))
say("  UNRESOLVED (ages only, nothing adjusted): %s\n",
    if (!length(AGEONLY)) "none" else paste(AGEONLY, collapse = ", "))
newly <- setdiff(FLAGGED, c("SOUTHKORE_13236", "ZHU20_CN"))
say("  found by the sweep that the 0.95 cut had missed: %s\n",
    if (!length(newly)) "none" else paste(newly, collapse = ", "))
if (!all(c("SOUTHKORE_13236", "ZHU20_CN") %in% FLAGGED))
  say("  WARNING: a study round 20 established is not grouped here. Reconcile before use.\n")

# ------------------------------------------------------------------ PART 2
say("\n=========================================================\n")
say("PART 2  participant groups under three schemes\n\n")
build_groups <- function(mode) {
  g <- seq_len(nrow(D))
  for (c0 in FLAGGED) {
    P <- PAIRS[[c0]]; ii <- P$ii
    thr <- if (mode == "per-study") CUT[[c0]] else as.numeric(mode)
    if (!is.finite(thr)) next
    sel <- which(P$r > thr & P$same)
    for (q in sel) {
      x <- ii[P$a[q]]; y <- ii[P$b[q]]
      if (g[x] != g[y]) g[g == g[y]] <- g[x]
    }
  }
  match(g, unique(g))
}
SCHEMES <- c("per-study", "0.95", "0.85")
GRPS <- list()
for (m in SCHEMES) {
  gg <- build_groups(m); GRPS[[m]] <- gg
  sz <- table(gg)
  say("  %-10s %d runs -> %d groups | runs in a group of >1: %d | largest group %d\n",
      m, nrow(D), length(unique(gg)), sum(as.integer(sz[as.character(gg)]) > 1), max(sz))
  for (c0 in FLAGGED) {
    ii <- which(D$cohort == c0); s2 <- table(gg[ii])
    say("      %-20s runs %4d -> groups %4d  (largest %d)\n",
        c0, length(ii), length(unique(gg[ii])), max(s2))
  }
}
say("\n  Single linkage can chain, so the largest group is printed. A group of\n")
say("  k means k runs all sharing one age and all above the cut pairwise-\n")
say("  connected, which is one participant sampled k times or k similar\n")
say("  people of the same age. The sizes say which is plausible.\n")

# ------------------------------------------------------------------ PART 3
say("\n=========================================================\n")
say("PART 3  what it costs\n\n")
loco_run <- function(d) {
  a2 <- tapply(d$age, d$cohort, function(v) diff(range(v))); n2 <- table(d$cohort)
  EV <- names(a2)[a2 >= SPAN_MIN & n2[names(a2)] >= N_MIN]
  X <- clr(G[d$run, setdiff(colnames(G)[colMeans(G[d$run, ] > 0) > 0.10], CT), drop = FALSE])
  r <- mae <- n <- setNames(rep(NA_real_, length(EV)), EV)
  for (f in EV) {
    te <- which(d$cohort == f); tr <- which(d$cohort != f)
    cv <- cv.glmnet(X[tr, , drop = FALSE], d$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
    r[f] <- suppressWarnings(cor(p, d$age[te])); mae[f] <- mean(abs(p - d$age[te])); n[f] <- length(te)
  }
  ok <- is.finite(r) & n > 3
  list(r = r, mae = mae, n = n, EV = EV, mae_sample = weighted.mean(mae[ok], n[ok]),
       mae_study = mean(mae[ok]), folds = sum(ok))
}
Lpub <- loco_run(D); Pr <- pool_z(Lpub$r, Lpub$n)
gate1 <- abs(Lpub$mae_sample - 13.415) < 0.02 && abs(Pr["r"] - 0.3256) < 0.01
say("  LOCO as published: MAE %.3f, pooled r %.4f -> GATE 1 %s\n",
    Lpub$mae_sample, Pr["r"], if (gate1) "PASS" else "FAIL")

ag <- tapply(D$age, D$cohort, function(v) diff(range(v))); nn <- table(D$cohort)
EV0 <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
inf0 <- which(D$cohort %in% EV0)
dd <- D[inf0, , drop = FALSE]
XX <- Z[inf0, , drop = FALSE]      # as round 11 built it: filtered over all 1,095
run_rand <- function(kv) {
  p <- numeric(nrow(dd))
  for (i in 1:5) {
    te <- kv == i
    if (!any(te) || all(te)) next
    cv <- cv.glmnet(XX[!te, , drop = FALSE], dd$age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    p[te] <- as.numeric(predict(cv, XX[te, , drop = FALSE], s = "lambda.min"))
  }
  Rm <- setNames(vapply(EV0, function(c0) { i <- dd$cohort == c0; mean(abs(p[i] - dd$age[i])) }, numeric(1)), EV0)
  Rr <- setNames(vapply(EV0, function(c0) { i <- dd$cohort == c0; suppressWarnings(cor(p[i], dd$age[i])) }, numeric(1)), EV0)
  Rn <- setNames(vapply(EV0, function(c0) sum(dd$cohort == c0), numeric(1)), EV0)
  list(pred = p, mae = Rm, r = Rr, n = Rn, mae_sample = weighted.mean(Rm, Rn),
       mae_study = mean(Rm), pooled = as.numeric(pool_z(Rr, Rn)["r"]))
}
k_pub <- FF(nrow(dd))
Rpub <- run_rand(k_pub)
gate2 <- abs(Rpub$mae_sample - 9.656) < 0.02
say("  random five-fold as published: MAE %.3f -> GATE 2 %s\n\n", Rpub$mae_sample,
    if (gate2) "PASS" else "FAIL")
if (!(gate1 && gate2)) say("  A GATE FAILED. Everything below is for diagnosis only.\n\n")

gap_pub <- Lpub$mae_sample - Rpub$mae_sample
say("  %-10s %7s %7s %9s %10s %9s %9s\n",
    "scheme", "groups", "split", "randMAE", "LOCO-rand", "change", "pooled r")
say("  %-10s %7s %7s %9.3f %+10.3f %9s %9.4f\n",
    "published", "-", "-", Rpub$mae_sample, gap_pub, "-", Rpub$pooled)
RES <- data.frame()
for (m in SCHEMES) {
  gg <- GRPS[[m]]; dg <- gg[inf0]
  ids <- unique(dg); gk <- FF(length(ids)); kv <- gk[match(dg, ids)]
  multi <- ids[as.integer(table(dg)[as.character(ids)]) > 1]
  split <- 0
  for (g in multi) if (length(unique(k_pub[dg == g])) > 1) split <- split + 1
  R <- run_rand(kv); gp <- Lpub$mae_sample - R$mae_sample
  say("  %-10s %7d %7d %9.3f %+10.3f %+9.3f %9.4f\n",
      m, length(ids), split, R$mae_sample, gp, gp - gap_pub, R$pooled)
  ngv <- setNames(vapply(EV0, function(c0) length(unique(dg[dd$cohort == c0])), numeric(1)), EV0)
  Pp <- pool_z(Lpub$r[EV0], ngv)
  aff <- which(dg %in% multi)
  e1 <- e2 <- o1 <- o2 <- NA_real_
  if (length(aff) >= 5) {
    oth <- setdiff(seq_len(nrow(dd)), aff)
    e1 <- mean(abs(Rpub$pred[aff] - dd$age[aff])); e2 <- mean(abs(R$pred[aff] - dd$age[aff]))
    o1 <- mean(abs(Rpub$pred[oth] - dd$age[oth])); o2 <- mean(abs(R$pred[oth] - dd$age[oth]))
    say("             affected runs %d: error %.3f published vs %.3f grouped | others %.3f vs %.3f\n",
        length(aff), e1, e2, o1, o2)
  }
  RES <- rbind(RES, data.frame(scheme = m, groups = length(ids), split = split,
    rand_mae = R$mae_sample, gap = gp, change = gp - gap_pub,
    pooled_participants = as.numeric(Pp["r"]), lo = as.numeric(Pp["lo"]),
    hi = as.numeric(Pp["hi"]), affected = length(aff), err_pub = e1, err_grp = e2,
    stringsAsFactors = FALSE))
}
say("\n  pooled within-cohort r weighted by participants\n")
print(RES[, c("scheme","groups","pooled_participants","lo","hi")], row.names = FALSE)
say("  published, weighted by runs: %.4f  CI %.4f to %.4f\n", Pr["r"], Pr["lo"], Pr["hi"])

# ------------------------------------------------------------------ PART 4
say("\n=========================================================\n")
say("PART 4  the numbers the manuscript quotes\n\n")
prim <- RES[RES$scheme == "per-study", , drop = FALSE]
worst <- RES[which.min(RES$gap), , drop = FALSE]
straddle <- any(abs(RES$change) < 0.3) && any(abs(RES$change) >= 0.3)
say("  primary scheme, per-study cut\n")
say("    gap %+.3f against the published %+.3f, change %+.3f -> %s\n",
    prim$gap, gap_pub, prim$change,
    if (abs(prim$change) < 0.3) "within 0.3 y; the published gap stands, effect reported" else
      "beyond 0.3 y; the group-aware gap becomes primary and the abstract changes")
say("  most conservative scheme, %s: gap %+.3f, change %+.3f\n",
    worst$scheme, worst$gap, worst$change)
say("  schemes straddle the 0.3-year line: %s\n", if (straddle) "YES" else "no")
if (straddle) say("    per the pre-stated rule the most conservative is primary.\n")
rep_gap <- if (straddle) worst$gap else prim$gap
say("\n  FOR THE MANUSCRIPT\n")
gg <- GRPS[["per-study"]]
say("    corpus      : %d runs, %d participant groups, %d cohorts\n",
    nrow(D), length(unique(gg)), length(unique(D$cohort)))
say("    evaluated   : %d runs, %d participant groups, %d cohorts\n",
    length(inf0), length(unique(gg[inf0])), length(EV0))
say("    LOCO        : MAE %.3f, pooled r %.4f (CI %.4f to %.4f)\n",
    Lpub$mae_sample, Pr["r"], Pr["lo"], Pr["hi"])
say("    random      : MAE %.3f with participant groups held within folds\n",
    if (straddle) worst$rand_mae else prim$rand_mae)
say("    gap         : %+.3f years (published %+.3f)\n", rep_gap, gap_pub)
say("\n    repeated sampling, reported per study:\n")
for (c0 in FLAGGED) {
  ii <- which(D$cohort == c0)
  say("      %-20s %d runs, %d participant groups, cut r > %.2f\n",
      c0, length(ii), length(unique(gg[ii])), CUT[[c0]])
}
if (length(AGEONLY))
  say("    unresolved, no count adjusted: %s\n", paste(AGEONLY, collapse = ", "))
say("    no other study's sample count is adjusted.\n")

saveRDS(list(sweep = SW, cut = CUT, flagged = FLAGGED, ageonly = AGEONLY,
             results = RES, groups = GRPS, gap_published = gap_pub,
             pooled_runs = Pr, loco = Lpub, gate1 = gate1, gate2 = gate2),
        "reanalysis/results/revision21.rds")
say("\nelapsed %.1f minutes\nwrote revision21_summary.txt and revision21.rds\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
