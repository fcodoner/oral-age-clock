# --------------------------------------------------------------------------
# Paper 1, revision round 9: Major 6, Question 6, and a stability check on
# the round 8 bootstrap.
#
# Three objections, all fair:
#
#  (a) TUNING FOLDS WERE NOT STUDY-GROUPED. The published code tunes the
#      penalty with foldid = rep(1:5, length.out = n) over row order. Rows
#      arrive cohort-ordered, so that assignment spreads every cohort evenly
#      across all five inner folds, which is the opposite of grouping: when
#      the penalty is chosen, each inner validation fold contains samples
#      from the same studies as its inner training folds. The answer to the
#      reviewer's question is therefore "no, they were not grouped", and the
#      honest response is to state that and measure what it cost.
#      Here the penalty is retuned with whole studies assigned to inner
#      folds, greedily balanced by sample count, for both designs.
#
#  (b) ONE LARGE STUDY MAY DRIVE THE GAP. SOUTHKORE_13236 contributes 141 of
#      859 evaluated samples and has the highest within-cohort correlation
#      in the corpus (0.646). Each evaluable study is dropped from the corpus
#      in turn and the entire comparison is recomputed, so the reported gap
#      can be checked against the worst case rather than the average.
#
#  (c) SAMPLE- AND STUDY-WEIGHTED SUMMARIES SHOULD BOTH BE GIVEN. Both are
#      reported for both designs, so the gap can be read either way.
#
#  (d) Additionally: the round 8 equivalence interval cleared its pre-stated
#      0.05 margin by 0.001 on the lower bound. The bootstrap is rerun under
#      six seeds to show whether that verdict is stable or an artefact of
#      one resample. This is reported whichever way it falls.
#
# Nothing here is expected to overturn the central result: the gap is a
# difference between two designs on identical samples, and dropping a study
# changes both sides. Pre-stated reading:
#   - grouped tuning changes the gap by less than 0.5 years -> the published
#     tuning is adequate and the paper says so with the number.
#   - grouped tuning shrinks the gap by more than 0.5 years -> part of the
#     gap was inner-fold leakage, which must be reported as such and the
#     grouped figure becomes the headline.
#   - any single study's removal takes the gap below 1 year -> the gap is
#     not robust and the paper must report the range, not the point.
#
# Writes: reanalysis/results/revision9_summary.txt
#         reanalysis/results/revision9.rds
# Runtime: roughly five to ten minutes, with progress printed.
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision9_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }
suppressMessages({library(glmnet)})

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
N_MIN <- 20; SPAN_MIN <- 20

# whole studies assigned to K inner folds, greedily balanced on sample count
group_folds <- function(coh, K = 5) {
  tab <- sort(table(coh), decreasing = TRUE)
  load <- setNames(rep(0, K), seq_len(K)); asg <- setNames(integer(0), character(0))
  for (c0 in names(tab)) {
    g <- as.integer(names(load)[which.min(load)])
    asg[c0] <- g; load[as.character(g)] <- load[as.character(g)] + tab[[c0]]
  }
  as.integer(asg[as.character(coh)])
}

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]
d0 <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
D  <- data.frame(run = d0$run_accession, age = suppressWarnings(as.numeric(d0$age)),
                 cohort = d0$cohort_id, stringsAsFactors = FALSE)
D  <- D[!is.na(D$age) & D$age > 0 & D$run %in% rownames(G), , drop = FALSE]
D  <- D[!duplicated(D$run), , drop = FALSE]
MM <- G[D$run, , drop = FALSE]
KK <- setdiff(colnames(MM)[colMeans(MM > 0) > 0.10], CT)
XA <- clr(MM[, KK, drop = FALSE])

pool_z <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; kk <- length(r)
  if (kk < 3) return(c(k = kk, r = NA_real_))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (kk - 1)) / cc) else 0
  w2 <- 1 / (v + t2)
  c(k = kk, r = tanh(sum(w2 * z) / sum(w2)))
}
evaluable <- function(d) {
  ag <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
}

# ---- the two designs, with either inner-fold scheme -------------------
run_loco <- function(d, X, grouped) {
  EV <- evaluable(d); if (length(EV) < 3) return(NULL)
  r <- mae <- nn <- setNames(rep(NA_real_, length(EV)), EV)
  for (f in EV) {
    te <- d$cohort == f; tr <- which(!te)
    fid <- if (grouped) group_folds(d$cohort[tr]) else FF(length(tr))
    if (length(unique(fid)) < 3) fid <- FF(length(tr))
    cv <- cv.glmnet(X[tr, , drop = FALSE], d$age[tr], alpha = 0.5,
                    foldid = fid, standardize = TRUE)
    p <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
    a <- d$age[te]
    r[f] <- suppressWarnings(cor(p, a)); mae[f] <- mean(abs(p - a)); nn[f] <- sum(te)
  }
  list(r = r, mae = mae, n = nn,
       mae_sample = weighted.mean(mae, nn), mae_study = mean(mae),
       pooled = pool_z(r, nn))
}
run_rand <- function(d, X, grouped) {
  EV <- evaluable(d); inf <- which(d$cohort %in% EV)
  dd <- d[inf, , drop = FALSE]; XX <- X[inf, , drop = FALSE]
  k <- FF(nrow(dd)); p <- numeric(nrow(dd))
  for (i in 1:5) {
    te <- k == i; tri <- which(!te)
    fid <- if (grouped) group_folds(dd$cohort[tri]) else FF(length(tri))
    if (length(unique(fid)) < 3) fid <- FF(length(tri))
    cv <- cv.glmnet(XX[tri, , drop = FALSE], dd$age[tri], alpha = 0.5,
                    foldid = fid, standardize = TRUE)
    p[te] <- as.numeric(predict(cv, XX[te, , drop = FALSE], s = "lambda.min"))
  }
  r <- setNames(vapply(EV, function(c0) {
    i <- dd$cohort == c0; suppressWarnings(cor(p[i], dd$age[i])) }, numeric(1)), EV)
  mae <- setNames(vapply(EV, function(c0) {
    i <- dd$cohort == c0; mean(abs(p[i] - dd$age[i])) }, numeric(1)), EV)
  nn <- setNames(vapply(EV, function(c0) sum(dd$cohort == c0), numeric(1)), EV)
  list(r = r, mae = mae, n = nn, mae_all = mean(abs(p - dd$age)),
       mae_sample = weighted.mean(mae, nn), mae_study = mean(mae),
       pooled = pool_z(r, nn))
}

# ---------------------------------------------------------------- (a)+(c)
say("=========================================================\n")
say("(a) inner tuning folds: as published, then study-grouped\n")
say("(c) both weightings reported\n\n")
res <- list()
for (gr in c(FALSE, TRUE)) {
  L <- run_loco(D, XA, gr); R <- run_rand(D, XA, gr)
  lab <- if (gr) "study-grouped" else "as published "
  res[[if (gr) "grouped" else "published"]] <- list(loco = L, rand = R)
  say("  %s | LOCO  MAE sample-wtd %.3f  study-wtd %.3f  pooled r %.3f\n",
      lab, L$mae_sample, L$mae_study, L$pooled["r"])
  say("  %s | RAND  MAE sample-wtd %.3f  study-wtd %.3f  pooled r %.3f\n",
      lab, R$mae_sample, R$mae_study, R$pooled["r"])
  say("  %s | GAP   sample-wtd %+.3f  study-wtd %+.3f\n\n",
      lab, L$mae_sample - R$mae_sample, L$mae_study - R$mae_study)
}
gp <- res$published$loco$mae_sample - res$published$rand$mae_sample
gg <- res$grouped$loco$mae_sample   - res$grouped$rand$mae_sample
say("  change in the sample-weighted gap from grouping the inner folds: %+.3f years\n", gg - gp)
say("  VERDICT: %s\n\n", if (abs(gg - gp) < 0.5)
    "under 0.5 y, the published tuning is adequate; report this number" else
    "0.5 y or more, part of the gap was inner-fold leakage; grouped becomes the headline")

# ---------------------------------------------------------------- (b)
say("=========================================================\n")
say("(b) leave-one-study-out influence on the gap\n\n")
EV0 <- evaluable(D)
INF <- data.frame(dropped = character(0), folds = integer(0), n = integer(0),
                  loco = numeric(0), rand = numeric(0), gap = numeric(0),
                  stringsAsFactors = FALSE)
for (s in EV0) {
  keep <- D$cohort != s
  d2 <- D[keep, , drop = FALSE]; X2 <- XA[keep, , drop = FALSE]
  L2 <- run_loco(d2, X2, FALSE); R2 <- run_rand(d2, X2, FALSE)
  if (is.null(L2) || is.null(R2)) next
  INF <- rbind(INF, data.frame(dropped = s, folds = length(L2$mae),
                               n = sum(L2$n),
                               loco = L2$mae_sample, rand = R2$mae_sample,
                               gap = L2$mae_sample - R2$mae_sample,
                               stringsAsFactors = FALSE))
  say("    dropped %-16s folds %2d  LOCO %6.3f  RAND %6.3f  gap %+.3f\n",
      s, length(L2$mae), L2$mae_sample, R2$mae_sample, L2$mae_sample - R2$mae_sample)
}
say("\n  gap with every study present : %+.3f\n", gp)
say("  gap range over the %d drops   : %+.3f to %+.3f\n", nrow(INF), min(INF$gap), max(INF$gap))
say("  most influential study        : %s (gap %+.3f)\n",
    INF$dropped[which.min(abs(INF$gap))], min(abs(INF$gap)) * sign(INF$gap[which.min(abs(INF$gap))]))
say("  VERDICT: %s\n\n", if (min(INF$gap) > 1)
    "every drop leaves the gap above 1 year; the gap is robust" else
    "at least one drop takes the gap below 1 year; report the range, not the point")

# ---------------------------------------------------------------- (d)
say("=========================================================\n")
say("(d) stability of the round 8 equivalence interval across seeds\n\n")
rl <- res$published$loco$r; rr <- res$published$rand$r; nc <- res$published$loco$n
cmn <- intersect(names(rl), names(rr))
pz <- function(r, n) { v <- pool_z(r, n); v["r"] }
say("  margin fixed in round 8 : 0.050\n")
for (sd0 in c(1, 2, 3, 7, 11, 23)) {
  set.seed(sd0); dif <- numeric(4000)
  for (b in 1:4000) {
    s <- sample(cmn, length(cmn), replace = TRUE)
    dif[b] <- pz(rr[s], nc[s]) - pz(rl[s], nc[s])
  }
  dif <- dif[is.finite(dif)]; ci <- quantile(dif, c(0.025, 0.975))
  say("  seed %2d : CI %+.4f to %+.4f | inside +/-0.05: %-3s | smallest supportable margin %.4f\n",
      sd0, ci[1], ci[2], if (ci[1] > -0.05 && ci[2] < 0.05) "YES" else "no", max(abs(ci)))
}
say("\n  If the verdict flips between seeds, the paper must report the interval\n")
say("  and not a formal equivalence claim, which is what it currently does.\n")

saveRDS(list(published = res$published, grouped = res$grouped,
             gap_published = gp, gap_grouped = gg, influence = INF),
        "reanalysis/results/revision9.rds")
say("\nelapsed %.1f minutes\nwrote revision9_summary.txt and revision9.rds\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
