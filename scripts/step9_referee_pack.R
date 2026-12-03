# --------------------------------------------------------------------------
# Step 9: the referee pack, on the corrected corpus
#
# Five things, none of which has been run on a correctly curated corpus:
#
#  1  Leave-one-cohort-out against random five-fold CV. This is the paper's
#     central methodological claim and it has only ever been run on the
#     contaminated 3,671-sample pool.
#  2  A permutation null for the ELASTIC NET. Step 8 Part A validated the
#     meta-analytic signature, but the headline number (pooled within-cohort
#     r = 0.326) belongs to the net, so the net needs its own null.
#  3  The attenuation test across ALL estimable genera rather than the nine
#     shared ones. Step 8 gave 7 of 9, p = 0.18, which is underpowered by
#     construction. With ~110 genera the question is answerable either way.
#  4  Cross-region transfer: hold out an entire amplicon region so no training
#     cohort shares the test cohorts' primer pair. This is what separates
#     cohort effects from sequencing batch.
#  5  Age restricted to 30-70, to test whether the signal needs the extremes.
#
# Primary metric throughout is the WITHIN-COHORT correlation, pooled by
# random-effects Fisher z. Step 8 Part D showed the MAE gain over the
# leave-one-cohort-out null partly rewards guessing a cohort's mean age
# (JAPAN_17623: +29% gain at r = 0.145), so MAE is reported but never led with.
#
# Writes: reanalysis/results/step9_referee.rds
#         reanalysis/results/step9_summary.txt
# Runtime: Part 2 is the slow part, roughly 850 model fits. Expect a few
# minutes, but I am not going to put a number on it again.
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/step9_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)

say <- function(...) { cat(sprintf(...)); flush.console() }
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15
N_MIN <- 20; SPAN_MIN <- 20        # the thresholds that give 17 usable folds
NPERM <- 50; NSUB <- 200

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]

load_set <- function(f) {
  d <- read.delim(f, stringsAsFactors = FALSE)
  j <- match(d$run_accession, sm$run_accession)
  data.frame(run = d$run_accession, age = suppressWarnings(as.numeric(d$age)),
             cohort = d$cohort_id, region = sm$region[j], route = sm$route[j],
             stringsAsFactors = FALSE)
}
D_CUR  <- load_set("reanalysis/data/analysis_set_triad_excluded_AB.tsv")
D_PERM <- data.frame(run = sm$run_accession[sm$class == "train"],
                     age = sm$age[sm$class == "train"],
                     cohort = sm$cohort_id[sm$class == "train"],
                     region = sm$region[sm$class == "train"],
                     route = sm$route[sm$class == "train"], stringsAsFactors = FALSE)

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

pool_r <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(k = k, r = NA, lo = NA, hi = NA, I2 = NA, p = NA))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zr <- sum(w2 * z) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(k = k, r = tanh(zr), lo = tanh(zr - 1.96 * sr), hi = tanh(zr + 1.96 * sr),
    I2 = max(0, 100 * (Q - (k - 1)) / Q), p = 2 * pnorm(-abs(zr / sr)))
}

eligible <- function(d, n_min = N_MIN, span_min = SPAN_MIN, age = NULL) {
  if (is.null(age)) age <- d$age
  ag <- tapply(age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  names(ag)[ag >= span_min & nn[names(ag)] >= n_min]
}

# LOCO, original design: train on EVERY sample outside the held-out cohort
loco <- function(P, n_min = N_MIN, span_min = SPAN_MIN, age = NULL) {
  d <- P$d; X <- P$X; if (is.null(age)) age <- d$age
  ff <- eligible(d, n_min, span_min, age); if (length(ff) < 3) return(NULL)
  out <- list()
  for (f in ff) {
    te <- d$cohort == f
    cv <- cv.glmnet(X[!te, , drop = FALSE], age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    p <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min")); a <- age[te]
    out[[f]] <- c(n = sum(te), r = suppressWarnings(cor(p, a)),
                  age_sd = sd(a), span = diff(range(a)), MAE = mean(abs(p - a)),
                  MAE_null = mean(abs(a - mean(age[!te]))))
  }
  E <- as.data.frame(do.call(rbind, out)); E$cohort <- rownames(E)
  list(per_cohort = E, pooled = pool_r(E$r, E$n),
       med_r = median(E$r, na.rm = TRUE),
       MAE = weighted.mean(E$MAE, E$n), MAE_null = weighted.mean(E$MAE_null, E$n),
       folds = ff, n_eval = sum(E$n))
}

# random five-fold on the same samples, with the same per-cohort reporting so
# the two designs are compared on identical statistics
randcv <- function(P, rows = NULL) {
  d <- P$d; X <- P$X
  if (!is.null(rows)) { d <- d[rows, , drop = FALSE]; X <- X[rows, , drop = FALSE] }
  k <- FF(nrow(d)); p <- numeric(nrow(d))
  for (i in 1:5) {
    te <- k == i
    cv <- cv.glmnet(X[!te, , drop = FALSE], d$age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    p[te] <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
  }
  wr <- sapply(unique(d$cohort), function(c0) {
    i <- d$cohort == c0
    if (sum(i) >= N_MIN && diff(range(d$age[i])) >= SPAN_MIN)
      suppressWarnings(cor(p[i], d$age[i])) else NA })
  nn <- sapply(unique(d$cohort), function(c0) sum(d$cohort == c0))
  list(MAE = mean(abs(p - d$age)), r = cor(p, d$age),
       med_r = median(wr, na.rm = TRUE), pooled = pool_r(wr, nn), n = nrow(d))
}

PC <- prep(D_CUR); PP <- prep(D_PERM)
say("curated corpus: %d samples, %d cohorts, %d genera\n",
    nrow(PC$d), length(unique(PC$d$cohort)), length(PC$K))

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 1  leave-one-cohort-out against random five-fold CV\n")
say("        the paper's central contrast, on the curated corpus\n\n")
R <- list()
for (thr in list(c(20, 20), c(40, 40))) {
  L <- loco(PC, thr[1], thr[2])
  if (is.null(L)) { say("  n>=%d span>=%d : fewer than 3 folds\n", thr[1], thr[2]); next }
  inf <- which(PC$d$cohort %in% L$folds)
  Cm  <- randcv(PC, rows = inf)     # random CV on exactly the evaluated samples
  Ca  <- randcv(PC)                 # random CV on the whole corpus
  R[[sprintf("loco_n%d", thr[1])]] <- L
  R[[sprintf("rand_n%d", thr[1])]] <- Cm
  say("  n>=%d span>=%d | %d folds, %d evaluated\n", thr[1], thr[2],
      length(L$folds), L$n_eval)
  say("    LOCO            MAE %6.3f (null %6.3f) | within-cohort r: median %.3f, pooled %.3f [%.3f, %.3f]\n",
      L$MAE, L$MAE_null, L$med_r, L$pooled["r"], L$pooled["lo"], L$pooled["hi"])
  say("    random 5-fold   MAE %6.3f                 | within-cohort r: median %.3f, pooled %.3f [%.3f, %.3f]\n",
      Cm$MAE, Cm$med_r, Cm$pooled["r"], Cm$pooled["lo"], Cm$pooled["hi"])
  say("    random 5-fold, whole corpus: MAE %6.3f, pooled within r %.3f\n",
      Ca$MAE, Ca$pooled["r"])
  say("    optimism from random CV: %.3f years of MAE, %+.3f of pooled within-cohort r\n\n",
      L$MAE - Cm$MAE, Cm$pooled["r"] - L$pooled["r"])
}
Lmain <- R[["loco_n20"]]
if (is.null(Lmain)) {
  say("\n!! no LOCO run completed at n>=%d span>=%d. Everything below depends on it.\n",
      N_MIN, SPAN_MIN)
  say("   Check that reanalysis/data/analysis_set_triad_excluded_AB.tsv is present\n")
  say("   and that its run accessions are in features/genus_counts.rds.\n")
  sink(); quit(status = 1)
}
say("  per-cohort detail at the primary thresholds:\n")
print(data.frame(cohort = Lmain$per_cohort$cohort, n = Lmain$per_cohort$n,
                 age_sd = round(Lmain$per_cohort$age_sd, 1),
                 span = round(Lmain$per_cohort$span),
                 r = round(Lmain$per_cohort$r, 3),
                 MAE = round(Lmain$per_cohort$MAE, 2),
                 MAE_null = round(Lmain$per_cohort$MAE_null, 2)), row.names = FALSE)

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 2  permutation null for the elastic net, %d draws\n", NPERM)
say("        age shuffled within cohort: destroys age, preserves everything else\n\n")
np <- nm <- rep(NA_real_, NPERM)
for (b in seq_len(NPERM)) {
  ap <- PC$d$age
  for (c0 in unique(PC$d$cohort)) { i <- which(PC$d$cohort == c0); ap[i] <- sample(ap[i]) }
  Lp <- loco(PC, age = ap)
  if (!is.null(Lp)) { np[b] <- Lp$pooled["r"]; nm[b] <- Lp$med_r }
  if (b %% 10 == 0) say("    %d/%d\n", b, NPERM)
}
ok <- is.finite(np)
say("\n  observed: pooled r %.3f, median r %.3f\n", Lmain$pooled["r"], Lmain$med_r)
if (sum(ok) >= 10) {
  say("  null pooled r : mean %+.3f  sd %.3f  range [%+.3f, %+.3f]  q95 %+.3f\n",
      mean(np[ok]), sd(np[ok]), min(np[ok]), max(np[ok]), quantile(np[ok], .95))
  say("  null median r : mean %+.3f  sd %.3f  q95 %+.3f\n",
      mean(nm[ok], na.rm = TRUE), sd(nm[ok], na.rm = TRUE),
      quantile(nm[ok], .95, na.rm = TRUE))
  say("  empirical p, pooled r %.4f | median r %.4f\n",
      (1 + sum(np[ok] >= Lmain$pooled["r"])) / (1 + sum(ok)),
      (1 + sum(nm[ok] >= Lmain$med_r, na.rm = TRUE)) / (1 + sum(ok)))
} else say("  only %d valid draws: investigate before interpreting\n", sum(ok))
R$perm_enet <- list(pooled = np, median = nm, observed = Lmain$pooled, obs_med = Lmain$med_r)

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 3  attenuation across ALL estimable genera, precision matched\n")
say("        Step 8 tested 9 genera and got p = 0.18. This tests ~110.\n\n")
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
pooled_r_all <- function(A) {
  apply(A$R, 2, function(rr) {
    ok <- is.finite(rr) & A$n > 3; if (sum(ok) < 3) return(NA_real_)
    z <- atanh(pmin(pmax(rr[ok], -.999), .999)); v <- 1 / (A$n[ok] - 3)
    w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
    Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
    t2 <- if (cc > 0) max(0, (Q - (sum(ok) - 1)) / cc) else 0
    w2 <- 1 / (v + t2); tanh(sum(w2 * z) / sum(w2)) })
}
Ac0 <- assoc_r(PC)
if (is.null(Ac0)) { say("  too few contributing cohorts for Part 3\n"); rc <- numeric(0) } else
rc <- pooled_r_all(Ac0)
cur_sizes <- as.integer(table(PC$d$cohort)[eligible(PC$d, MIN_ASSOC_N, MIN_ASSOC_SPAN)])
pbc <- split(seq_len(nrow(PP$d)), PP$d$cohort)
pok <- names(pbc)[sapply(pbc, length) >= MIN_ASSOC_N]
SR  <- matrix(NA_real_, NSUB, length(PP$K), dimnames = list(NULL, PP$K))
for (b in seq_len(NSUB)) {
  pick <- sample(pok, min(length(cur_sizes), length(pok)))
  tgt  <- sample(cur_sizes, length(pick), replace = TRUE)
  rows <- unlist(lapply(seq_along(pick), function(j) {
    ix <- pbc[[pick[j]]]; sample(ix, min(length(ix), max(MIN_ASSOC_N, tgt[j]))) }))
  A <- assoc_r(PP, rows = rows); if (is.null(A)) next
  SR[b, ] <- pooled_r_all(A)
  if (b %% 50 == 0) say("    %d/%d\n", b, NSUB)
}
rs <- colMeans(SR, na.rm = TRUE)
gg <- if (!length(rc)) character(0) else
      intersect(names(rc)[is.finite(rc)], names(rs)[is.finite(rs)])
if (length(gg) < 10) say("  only %d genera comparable: Part 3 inconclusive\n", length(gg)) else {
dc <- abs(rc[gg]); ds <- abs(rs[gg])
say("\n  genera estimable in both: %d\n", length(gg))
say("  mean |pooled r|: curated %.4f, precision-matched uncurated %.4f, ratio %.3f\n",
    mean(dc), mean(ds), mean(dc) / mean(ds))
say("  curated larger in %d of %d genera\n", sum(dc > ds), length(gg))
say("  sign test          p = %.4g\n", binom.test(sum(dc > ds), length(gg))$p.value)
say("  paired Wilcoxon    p = %.4g\n",
    suppressWarnings(wilcox.test(dc, ds, paired = TRUE)$p.value))
say("  restricted to the %d genera with |curated r| > 0.05:\n", sum(dc > 0.05))
s2 <- dc > 0.05
if (sum(s2) >= 6) {
  say("    curated larger in %d of %d, sign test p = %.4g\n",
      sum(dc[s2] > ds[s2]), sum(s2), binom.test(sum(dc[s2] > ds[s2]), sum(s2))$p.value)
  say("    mean ratio %.3f\n", mean(dc[s2]) / mean(ds[s2]))
}
R$attenuation <- data.frame(genus = gg, r_curated = rc[gg], r_matched = rs[gg],
                            row.names = NULL)
}

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 4  cross-region transfer on the curated corpus\n")
say("        hold out a whole amplicon region: no shared primer pair\n\n")
dr <- PC$d; keepr <- !is.na(dr$region) & dr$region != ""
say("  samples with a region label: %d of %d\n", sum(keepr), nrow(dr))
print(table(dr$region[keepr]))
for (rg in names(table(dr$region[keepr]))) {
  te <- keepr & dr$region == rg
  if (sum(te) < 30 || sum(keepr & !te) < 150) {
    say("  %-10s skipped (test %d, train %d)\n", rg, sum(te), sum(keepr & !te)); next }
  if (diff(range(dr$age[te])) < SPAN_MIN) { say("  %-10s skipped, age span too narrow\n", rg); next }
  X <- PC$X
  cv <- cv.glmnet(X[keepr & !te, , drop = FALSE], dr$age[keepr & !te], alpha = 0.5,
                  foldid = FF(sum(keepr & !te)), standardize = TRUE)
  p <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min")); a <- dr$age[te]
  cc <- dr$cohort[te]
  wr <- sapply(unique(cc), function(f) { i <- cc == f
    if (sum(i) >= 10 && diff(range(a[i])) >= 10) suppressWarnings(cor(p[i], a[i])) else NA })
  nnw <- sapply(unique(cc), function(f) sum(cc == f))
  pr <- pool_r(wr, nnw)
  say("  hold out %-8s n_te %4d  n_tr %4d  cohorts %2d | MAE %6.3f (null %6.3f)  pooled within r %.3f  median %.3f\n",
      rg, sum(te), sum(keepr & !te), length(unique(cc)),
      mean(abs(p - a)), mean(abs(a - mean(dr$age[keepr & !te]))),
      pr["r"], median(wr, na.rm = TRUE))
  R[[paste0("region_", rg)]] <- list(pooled = pr, within = wr, n = sum(te))
}
say("\n  region against sequencing route, to show they are not aliased:\n")
print(table(dr$region[keepr], dr$route[keepr]))

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 5  age restricted to 30-70\n\n")
d30 <- D_CUR[!is.na(D_CUR$age) & D_CUR$age >= 30 & D_CUR$age <= 70, , drop = FALSE]
P30 <- prep(d30)
say("  %d of %d curated samples fall in 30-70, %d cohorts, %d genera\n",
    nrow(P30$d), nrow(PC$d), length(unique(P30$d$cohort)), length(P30$K))
L30 <- loco(P30, N_MIN, 15)   # span rule relaxed: the restriction caps span at 40
if (is.null(L30)) say("  fewer than 3 eligible folds after restriction\n") else {
  say("  %d folds, %d evaluated | MAE %6.3f (null %6.3f) | within-cohort r: median %.3f, pooled %.3f [%.3f, %.3f]\n",
      length(L30$folds), L30$n_eval, L30$MAE, L30$MAE_null, L30$med_r,
      L30$pooled["r"], L30$pooled["lo"], L30$pooled["hi"])
  say("  against the unrestricted corpus (pooled within r %.3f): %+.3f\n",
      Lmain$pooled["r"], L30$pooled["r"] - Lmain$pooled["r"])
  say("  span rule relaxed to 15 years here because the restriction caps every\n")
  say("  cohort's range at 40; n_min unchanged at %d.\n", N_MIN)
  R$age30_70 <- L30
}

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("SUMMARY, the numbers for the manuscript\n\n")
rows <- list(
  c("LOCO, curated, n>=20",            Lmain$pooled["k"], Lmain$n_eval, Lmain$MAE, Lmain$MAE_null, Lmain$med_r, Lmain$pooled["r"]),
  if (!is.null(R$loco_n40)) c("LOCO, curated, n>=40", R$loco_n40$pooled["k"], R$loco_n40$n_eval, R$loco_n40$MAE, R$loco_n40$MAE_null, R$loco_n40$med_r, R$loco_n40$pooled["r"]),
  c("random 5-fold, same samples",     R$rand_n20$pooled["k"], R$rand_n20$n, R$rand_n20$MAE, NA, R$rand_n20$med_r, R$rand_n20$pooled["r"]),
  if (!is.null(R$age30_70)) c("LOCO, ages 30-70", R$age30_70$pooled["k"], R$age30_70$n_eval, R$age30_70$MAE, R$age30_70$MAE_null, R$age30_70$med_r, R$age30_70$pooled["r"]))
rows <- rows[!sapply(rows, is.null)]
S <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
names(S) <- c("analysis","cohorts","n_eval","MAE","null","median_r","pooled_r")
for (j in 2:7) S[[j]] <- round(as.numeric(S[[j]]), 3)
print(S, row.names = FALSE)

saveRDS(R, "reanalysis/results/step9_referee.rds")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote reanalysis/results/step9_referee.rds and step9_summary.txt\n")
sink()
