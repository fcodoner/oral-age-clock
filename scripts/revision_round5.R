# --------------------------------------------------------------------------
# Paper 1, revision round 5: the referee's major issues 1, 4, 5 and 6
#
# Loading, preparation, pooling and the LOCO/random-CV engines are copied
# VERBATIM from step9_referee_pack.R so that every number here is directly
# comparable with what the manuscript already reports. One correction: the
# within-cohort shuffle at step9 line 191 used sample(ap[i]), which for a
# single-sample cohort permutes 1:n instead of returning the value. It never
# fired at n >= 15 but it is fixed here with sample.int.
#
# PART 1  Major 1, the mechanism.
#   The manuscript attributes the random-CV advantage to the model learning
#   study-specific age distributions. That is asserted, not tested. Under
#   random CV a test sample's own cohort is in the training set; under LOCO it
#   is not. So score a predictor that uses ONLY study identity: return the mean
#   age of that cohort's training samples. If it approaches the model's
#   random-CV error, the mechanism is demonstrated.
#   Also: both designs with matched training-set sizes, which the manuscript
#   does not do, and a paired per-cohort MAE difference with a bootstrap
#   interval, which the manuscript reports without any uncertainty at all.
#
# PART 2  Major 5, characterising the prediction.
#   Sample-weighted against study-level MAE, per-cohort calibration intercept
#   and slope, and the error distribution by cohort and by age decade.
#
# PART 3  Major 6, who is left out.
#   The 17 evaluable studies against the 16 that are not, so the reader can
#   judge what the held-out estimates generalise to.
#
# PART 4  Major 4, is the binomial null correct?
#   Leave-one-cohort-out expected directions come from overlapping study sets,
#   so concordance outcomes are not independent Bernoulli trials. This
#   calibrates the WHOLE procedure, selection included, under within-cohort age
#   permutation, and reports a calibrated P against that null.
#
# Writes: reanalysis/results/revision5_summary.txt
#         reanalysis/results/revision5.rds
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision5_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15
N_MIN <- 20; SPAN_MIN <- 20
NBOOT <- 2000; NPERM4 <- 200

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
D_CUR <- load_set("reanalysis/data/analysis_set_triad_excluded_AB.tsv")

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
# LOCO as published: trains on every row outside the held-out cohort.
# train_rows restricts the pool, for the matched-training comparison.
loco <- function(P, n_min = N_MIN, span_min = SPAN_MIN, age = NULL,
                 pool = NULL, cap = NA) {
  d <- P$d; X <- P$X; if (is.null(age)) age <- d$age
  ff <- eligible(d, n_min, span_min, age); if (length(ff) < 3) return(NULL)
  if (is.null(pool)) pool <- rep(TRUE, nrow(d))
  out <- list(); PR <- list()
  for (f in ff) {
    te <- d$cohort == f
    tr <- which(pool & !te)
    if (is.finite(cap) && length(tr) > cap) tr <- tr[sample.int(length(tr), cap)]
    if (length(tr) < 50) next
    cv <- cv.glmnet(X[tr, , drop = FALSE], age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min")); a <- age[te]
    out[[f]] <- c(n = sum(te), n_train = length(tr),
                  r = suppressWarnings(cor(p, a)),
                  age_sd = sd(a), span = diff(range(a)), MAE = mean(abs(p - a)),
                  MAE_null = mean(abs(a - mean(age[tr]))))
    PR[[f]] <- data.frame(cohort = f, pred = p, actual = a, stringsAsFactors = FALSE)
  }
  if (length(out) < 3) return(NULL)
  E <- as.data.frame(do.call(rbind, out)); E$cohort <- rownames(E)
  list(per_cohort = E, pooled = pool_r(E$r, E$n), med_r = median(E$r, na.rm = TRUE),
       MAE = weighted.mean(E$MAE, E$n), MAE_null = weighted.mean(E$MAE_null, E$n),
       folds = E$cohort, n_eval = sum(E$n), pred = do.call(rbind, PR))
}
randcv <- function(P, rows = NULL) {
  d <- P$d; X <- P$X
  if (!is.null(rows)) { d <- d[rows, , drop = FALSE]; X <- X[rows, , drop = FALSE] }
  k <- FF(nrow(d)); p <- numeric(nrow(d)); ntr <- integer(5)
  for (i in 1:5) {
    te <- k == i; ntr[i] <- sum(!te)
    cv <- cv.glmnet(X[!te, , drop = FALSE], d$age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    p[te] <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
  }
  # study-identity predictor on the SAME folds: return the mean age of this
  # sample's own cohort, computed from that cohort's training samples only.
  ps <- rep(NA_real_, nrow(d))
  for (i in 1:5) {
    te <- k == i
    mu <- tapply(d$age[!te], d$cohort[!te], mean)
    ps[te] <- mu[as.character(d$cohort[te])]
  }
  gm <- rep(NA_real_, nrow(d))
  for (i in 1:5) { te <- k == i; gm[te] <- mean(d$age[!te]) }
  wr <- sapply(unique(d$cohort), function(c0) {
    i <- d$cohort == c0
    if (sum(i) >= N_MIN && diff(range(d$age[i])) >= SPAN_MIN)
      suppressWarnings(cor(p[i], d$age[i])) else NA })
  nn <- sapply(unique(d$cohort), function(c0) sum(d$cohort == c0))
  list(MAE = mean(abs(p - d$age)), r = cor(p, d$age),
       med_r = median(wr, na.rm = TRUE), pooled = pool_r(wr, nn), n = nrow(d),
       n_train = mean(ntr),
       MAE_studymean = mean(abs(ps - d$age), na.rm = TRUE),
       MAE_globalmean = mean(abs(gm - d$age), na.rm = TRUE),
       pred = data.frame(cohort = d$cohort, pred = p, studymean = ps,
                         actual = d$age, stringsAsFactors = FALSE))
}

PC <- prep(D_CUR)
say("curated corpus: %d samples, %d cohorts, %d genera\n\n",
    nrow(PC$d), length(unique(PC$d$cohort)), length(PC$K))

# ====================================================== PART 1: the mechanism
say("=========================================================\n")
say("PART 1  Major 1: is the gap study recognition?\n\n")

L   <- loco(PC)
inf <- which(PC$d$cohort %in% L$folds)
Cm  <- randcv(PC, rows = inf)

say("  [1a] the two designs as published\n")
say("    LOCO            train %4.0f  MAE %6.3f (global-mean null %6.3f)  pooled within r %.3f\n",
    mean(L$per_cohort$n_train), L$MAE, L$MAE_null, L$pooled["r"])
say("    random 5-fold   train %4.0f  MAE %6.3f                            pooled within r %.3f\n",
    Cm$n_train, Cm$MAE, Cm$pooled["r"])
say("    gap: %+.3f years of MAE, %+.3f of pooled within-cohort r\n\n",
    L$MAE - Cm$MAE, Cm$pooled["r"] - L$pooled["r"])
say("    NOTE the training sizes differ: LOCO trains on every curated sample\n")
say("    outside the held-out cohort, random CV only on the evaluated samples.\n")
say("    Random CV therefore reaches the lower error with LESS data.\n\n")

say("  [1b] the study-identity predictor, the direct test of the mechanism\n")
say("    Under random CV a sample's own cohort is in training. A predictor that\n")
say("    uses nothing but study identity returns that cohort's training mean.\n\n")
say("    global-mean predictor, random folds   MAE %6.3f\n", Cm$MAE_globalmean)
say("    STUDY-MEAN predictor, random folds    MAE %6.3f\n", Cm$MAE_studymean)
say("    elastic net, random folds             MAE %6.3f\n", Cm$MAE)
say("    elastic net, leave-one-cohort-out     MAE %6.3f\n\n", L$MAE)
gain_study <- Cm$MAE_globalmean - Cm$MAE_studymean
gain_model <- Cm$MAE_studymean - Cm$MAE
say("    knowing the study alone buys            %6.3f years\n", gain_study)
say("    the microbiome adds, beyond the study   %6.3f years\n", gain_model)
say("    share of the random-CV advantage attributable to study identity: %.1f%%\n\n",
    100 * gain_study / max(1e-9, gain_study + gain_model))

say("  [1c] matched training size\n")
cap <- round(Cm$n_train)
Lc  <- loco(PC, pool = seq_len(nrow(PC$d)) %in% inf, cap = cap)
if (!is.null(Lc)) {
  say("    LOCO restricted to the evaluated pool and capped at %d training samples\n", cap)
  say("    MAE %6.3f (null %6.3f)  pooled within r %.3f  [%d folds]\n",
      Lc$MAE, Lc$MAE_null, Lc$pooled["r"], length(Lc$folds))
  say("    gap against random CV at matched training size: %+.3f years of MAE, %+.3f of r\n\n",
      Lc$MAE - Cm$MAE, Cm$pooled["r"] - Lc$pooled["r"])
} else say("    matched-size LOCO not evaluable\n\n")

say("  [1d] paired per-cohort MAE difference, with uncertainty\n")
cm_by <- tapply(abs(Cm$pred$pred - Cm$pred$actual), Cm$pred$cohort, mean)
lo_by <- tapply(abs(L$pred$pred - L$pred$actual), L$pred$cohort, mean)
sh    <- intersect(names(cm_by), names(lo_by))
dif   <- lo_by[sh] - cm_by[sh]
bs <- replicate(NBOOT, mean(dif[sample.int(length(dif), replace = TRUE)]))
say("    cohorts compared: %d\n", length(sh))
say("    mean paired difference %+.3f years  95%% CI [%+.3f, %+.3f]\n",
    mean(dif), quantile(bs, .025), quantile(bs, .975))
say("    LOCO worse in %d of %d cohorts; Wilcoxon signed-rank P = %.4g\n\n",
    sum(dif > 0), length(dif),
    suppressWarnings(wilcox.test(dif, mu = 0)$p.value))
print(data.frame(cohort = sh, LOCO = round(lo_by[sh], 2),
                 random = round(cm_by[sh], 2), difference = round(dif, 2),
                 row.names = NULL))

# ============================================= PART 2: characterising the fit
say("\n=========================================================\n")
say("PART 2  Major 5: MAE weighting, calibration, error structure\n\n")
pc <- L$per_cohort
say("  sample-weighted MAE   %6.3f\n", weighted.mean(pc$MAE, pc$n))
say("  study-level mean MAE  %6.3f\n", mean(pc$MAE))
say("  study-level median    %6.3f  (range %.2f to %.2f)\n\n",
    median(pc$MAE), min(pc$MAE), max(pc$MAE))
say("  per-cohort calibration of actual age on predicted age\n")
say("  (slope 1 and intercept 0 would be perfect calibration)\n\n")
cal <- do.call(rbind, lapply(split(L$pred, L$pred$cohort), function(z) {
  if (nrow(z) < 10 || sd(z$pred) == 0) return(NULL)
  fit <- lm(actual ~ pred, data = z)
  data.frame(cohort = z$cohort[1], n = nrow(z),
             intercept = round(coef(fit)[1], 2), slope = round(coef(fit)[2], 3),
             pred_mean = round(mean(z$pred), 1), actual_mean = round(mean(z$actual), 1),
             bias = round(mean(z$pred - z$actual), 2), row.names = NULL) }))
print(cal, row.names = FALSE)
say("\n  median calibration slope %.3f; the model compresses predictions toward\n",
    median(cal$slope, na.rm = TRUE))
say("  the training mean, which is what a regularised fit does under weak signal.\n")
L$pred$dec <- cut(L$pred$actual, breaks = c(17, 30, 40, 50, 60, 70, 95),
                  labels = c("18-30","31-40","41-50","51-60","61-70","71+"))
say("\n  signed error by age band (predicted minus actual):\n")
print(round(tapply(L$pred$pred - L$pred$actual, L$pred$dec, mean), 2))
say("  absolute error by age band:\n")
print(round(tapply(abs(L$pred$pred - L$pred$actual), L$pred$dec, mean), 2))

# ============================================ PART 3: who is left out (Maj 6)
say("\n=========================================================\n")
say("PART 3  Major 6: evaluable studies against the rest\n\n")
ev <- PC$d$cohort %in% L$folds
cmp <- function(z, lab) data.frame(
  set = lab, studies = length(unique(z$cohort)), samples = nrow(z),
  median_n = median(as.integer(table(z$cohort))),
  age_median = round(median(z$age), 1),
  age_span = round(median(tapply(z$age, z$cohort, function(v) diff(range(v)))), 1),
  row.names = NULL)
print(rbind(cmp(PC$d[ev, ], "evaluable (held-out test)"),
            cmp(PC$d[!ev, ], "not evaluable")), row.names = FALSE)
say("\n  region composition:\n")
print(table(ifelse(ev, "evaluable", "not evaluable"), PC$d$region))

# ====================================== PART 4: is the binomial null right?
say("\n=========================================================\n")
say("PART 4  Major 4: calibrating the selection-and-concordance procedure\n")
say("        %d within-cohort age permutations, selection included\n\n", NPERM4)
assoc <- function(P, age) {
  d <- P$d; Z <- P$Z
  ch <- unique(d$cohort)
  ch <- ch[vapply(ch, function(c0) { i <- d$cohort == c0
    sum(i) >= MIN_ASSOC_N && diff(range(age[i])) >= MIN_ASSOC_SPAN }, logical(1))]
  if (length(ch) < 4) return(NULL)
  Rm <- matrix(NA_real_, length(ch), ncol(Z), dimnames = list(ch, colnames(Z)))
  nn <- setNames(rep(NA_real_, length(ch)), ch)
  for (c0 in ch) { i <- d$cohort == c0
    Rm[c0, ] <- suppressWarnings(as.numeric(cor(Z[i, , drop = FALSE], age[i])))
    nn[c0] <- sum(i) }
  list(R = Rm, n = nn)
}
# one pass of the published procedure: select by FDR, then count leave-one-out
# sign concordance, then count how many genera clear the concordance threshold
procedure <- function(A) {
  if (is.null(A)) return(NA_integer_)
  pv <- apply(A$R, 2, function(rr) {
    ok <- is.finite(rr) & A$n > 3; if (sum(ok) < 4) return(NA_real_)
    z <- atanh(pmin(pmax(rr[ok], -.999), .999)); w <- A$n[ok] - 3
    zr <- sum(w * z) / sum(w); se <- sqrt(1 / sum(w)); 2 * pnorm(-abs(zr / se)) })
  sel <- names(which(p.adjust(pv, "BH") < 0.05))
  if (!length(sel)) return(0L)
  k <- nrow(A$R)
  hits <- 0L
  for (g in sel) {
    rr <- A$R[, g]; ok <- is.finite(rr)
    if (sum(ok) < 4) next
    conc <- 0L
    for (j in which(ok)) {
      rest <- rr[ok][names(rr[ok]) != names(rr)[j]]
      if (!length(rest)) next
      if (sign(rr[j]) == sign(mean(rest, na.rm = TRUE))) conc <- conc + 1L
    }
    if (binom.test(conc, sum(ok), 0.5)$p.value < 0.05) hits <- hits + 1L
  }
  hits
}
obs <- procedure(assoc(PC, PC$d$age))
say("  observed: %d genera pass selection AND the concordance test\n", obs)
nullh <- integer(NPERM4)
for (b in seq_len(NPERM4)) {
  ap <- PC$d$age
  for (c0 in unique(PC$d$cohort)) {
    i <- which(PC$d$cohort == c0)
    if (length(i) > 1) ap[i] <- ap[i][sample.int(length(i))]   # never sample(x)
  }
  nullh[b] <- procedure(assoc(PC, ap))
  if (b %% 50 == 0) say("    %d/%d\n", b, NPERM4)
}
nullh <- nullh[is.finite(nullh)]
say("\n  null: mean %.2f  sd %.2f  max %d  q95 %.1f  (%d draws)\n",
    mean(nullh), sd(nullh), max(nullh), quantile(nullh, .95), length(nullh))
say("  calibrated P (whole procedure) = %.4f\n",
    (1 + sum(nullh >= obs)) / (1 + length(nullh)))
say("\n  This is the number to quote instead of the per-genus binomial, because\n")
say("  it accounts for genus selection and for the dependence between\n")
say("  leave-one-cohort-out directions estimated from overlapping study sets.\n")

saveRDS(list(loco = L, rand = Cm, matched = if (exists("Lc")) Lc else NULL,
             paired = dif, calibration = cal, null_hits = nullh, obs_hits = obs),
        "reanalysis/results/revision5.rds")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote revision5_summary.txt and revision5.rds\n")
sink()
