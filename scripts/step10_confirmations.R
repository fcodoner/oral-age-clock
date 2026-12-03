# --------------------------------------------------------------------------
# Step 10: the last two confirmations. After this the analysis is finished.
#
#  1  The elastic-net permutation null at 200 draws instead of 50, so the paper
#     can quote p < 0.005 rather than p = 0.0196, which was only the floor
#     imposed by 50 draws.
#
#  2  The 30-70 result settled two ways.
#     (a) Its own permutation null. Pooled within-cohort r of 0.120 with a CI
#         of [-0.005, 0.241] is not distinguishable from zero by the CI, but a
#         permutation null is the direct test of whether any signal remains.
#     (b) A range-restriction correction. Narrowing the age range attenuates
#         any correlation mechanically. For each cohort present in both runs,
#         the expected restricted correlation under attenuation ALONE is
#             r_e = r_f * k / sqrt(1 - r_f^2 + r_f^2 * k^2),  k = sd_r / sd_f
#         so pooling r_e gives what we would see if nothing but the range had
#         changed. If the observed pooled r sits clearly below that, the signal
#         really is carried by the edges of the adult range. If it matches,
#         the 30-70 result is attenuation and should be described as such.
#
# Writes: reanalysis/results/step10_confirmations.rds
#         reanalysis/results/step10_summary.txt
# This is the slowest script of the series: roughly 5,800 model fits.
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/step10_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)

say <- function(...) { cat(sprintf(...)); flush.console() }
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
N_MIN <- 20; SPAN_MIN <- 20; SPAN_MIN_30 <- 15; NPERM <- 200

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]
d0 <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv",
                 stringsAsFactors = FALSE)
D <- data.frame(run = d0$run_accession, age = suppressWarnings(as.numeric(d0$age)),
                cohort = d0$cohort_id, stringsAsFactors = FALSE)

prep <- function(d) {
  d <- d[!is.na(d$age) & d$age > 0 & d$run %in% rownames(G), , drop = FALSE]
  d <- d[!duplicated(d$run), , drop = FALSE]
  M <- G[d$run, , drop = FALSE]
  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  list(d = d, X = clr(M[, K, drop = FALSE]), K = K)
}
pool_r <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(k = k, r = NA, lo = NA, hi = NA, p = NA))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zr <- sum(w2 * z) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(k = k, r = tanh(zr), lo = tanh(zr - 1.96 * sr), hi = tanh(zr + 1.96 * sr),
    p = 2 * pnorm(-abs(zr / sr)))
}
loco <- function(P, span_min, age = NULL) {
  d <- P$d; X <- P$X; if (is.null(age)) age <- d$age
  ag <- tapply(age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  ff <- names(ag)[ag >= span_min & nn[names(ag)] >= N_MIN]
  if (length(ff) < 3) return(NULL)
  out <- list()
  for (f in ff) {
    te <- d$cohort == f
    cv <- cv.glmnet(X[!te, , drop = FALSE], age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    p <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min")); a <- age[te]
    out[[f]] <- c(n = sum(te), r = suppressWarnings(cor(p, a)), age_sd = sd(a),
                  MAE = mean(abs(p - a)), MAE_null = mean(abs(a - mean(age[!te]))))
  }
  E <- as.data.frame(do.call(rbind, out)); E$cohort <- rownames(E)
  list(per_cohort = E, pooled = pool_r(E$r, E$n), med_r = median(E$r, na.rm = TRUE),
       MAE = weighted.mean(E$MAE, E$n), MAE_null = weighted.mean(E$MAE_null, E$n),
       folds = ff, n_eval = sum(E$n))
}
permute_within <- function(d) {
  a <- d$age
  for (c0 in unique(d$cohort)) { i <- which(d$cohort == c0); a[i] <- sample(a[i]) }
  a
}
null_run <- function(P, span_min, label, nperm = NPERM) {
  np <- nm <- rep(NA_real_, nperm)
  for (b in seq_len(nperm)) {
    L <- loco(P, span_min, age = permute_within(P$d))
    if (!is.null(L)) { np[b] <- L$pooled["r"]; nm[b] <- L$med_r }
    if (b %% 25 == 0) say("    %s %d/%d\n", label, b, nperm)
  }
  list(pooled = np, median = nm)
}
report_null <- function(nullv, obs, obs_med, label) {
  ok <- is.finite(nullv$pooled)
  say("\n  %s\n", label)
  say("    observed  pooled r %.3f | median r %.3f\n", obs, obs_med)
  if (sum(ok) < 10) { say("    only %d valid draws, cannot interpret\n", sum(ok)); return(NULL) }
  say("    null      mean %+.3f  sd %.3f  range [%+.3f, %+.3f]  q95 %+.3f  q99 %+.3f\n",
      mean(nullv$pooled[ok]), sd(nullv$pooled[ok]), min(nullv$pooled[ok]),
      max(nullv$pooled[ok]), quantile(nullv$pooled[ok], .95),
      quantile(nullv$pooled[ok], .99))
  pp <- (1 + sum(nullv$pooled[ok] >= obs)) / (1 + sum(ok))
  pm <- (1 + sum(nullv$median[ok] >= obs_med, na.rm = TRUE)) / (1 + sum(ok))
  say("    draws reaching the observed value: %d of %d\n",
      sum(nullv$pooled[ok] >= obs), sum(ok))
  say("    empirical p, pooled r %.4f | median r %.4f\n", pp, pm)
  c(p_pooled = pp, p_median = pm, n_draws = sum(ok))
}

PF <- prep(D)
say("full curated corpus: %d samples, %d cohorts, %d genera\n",
    nrow(PF$d), length(unique(PF$d$cohort)), length(PF$K))
LF <- loco(PF, SPAN_MIN)
stopifnot(!is.null(LF))
say("  %d folds, %d evaluated | pooled within r %.3f [%.3f, %.3f] | median %.3f\n",
    length(LF$folds), LF$n_eval, LF$pooled["r"], LF$pooled["lo"], LF$pooled["hi"],
    LF$med_r)

D30 <- D[!is.na(D$age) & D$age >= 30 & D$age <= 70, , drop = FALSE]
P30 <- prep(D30)
L30 <- loco(P30, SPAN_MIN_30)
if (is.null(L30)) { say("\n30-70 restriction leaves fewer than 3 folds\n"); L30 <- NULL } else
say("\n30-70 corpus: %d samples, %d folds, %d evaluated | pooled within r %.3f [%.3f, %.3f] | median %.3f\n",
    nrow(P30$d), length(L30$folds), L30$n_eval, L30$pooled["r"], L30$pooled["lo"],
    L30$pooled["hi"], L30$med_r)

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 1  elastic-net permutation null, %d draws, full curated corpus\n\n", NPERM)
NF <- null_run(PF, SPAN_MIN, "full")
pF <- report_null(NF, LF$pooled["r"], LF$med_r, "full curated corpus, ages 18-90")

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 2a  permutation null for the 30-70 restriction, %d draws\n", NPERM)
p30 <- NULL; N30 <- NULL
if (!is.null(L30)) {
  N30 <- null_run(P30, SPAN_MIN_30, "30-70")
  p30 <- report_null(N30, L30$pooled["r"], L30$med_r, "restricted to ages 30-70")
  say("\n    This is the direct test. If p is not small, there is no demonstrable\n")
  say("    age signal between 30 and 70, whatever the cause.\n")
}

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 2b  range-restriction correction, cohort by cohort\n")
say("         r_expected = r_full * k / sqrt(1 - r_full^2 + r_full^2 * k^2)\n")
say("         k = age SD restricted / age SD full\n\n")
CMP <- NULL
if (!is.null(L30)) {
  a <- LF$per_cohort; b <- L30$per_cohort
  both <- intersect(a$cohort, b$cohort)
  if (length(both) < 3) say("  only %d cohorts in both runs\n", length(both)) else {
    af <- a[match(both, a$cohort), ]; br <- b[match(both, b$cohort), ]
    k  <- br$age_sd / af$age_sd
    rf <- af$r
    re <- rf * k / sqrt(1 - rf^2 + rf^2 * k^2)
    CMP <- data.frame(cohort = both, n_full = af$n, n_30 = br$n,
                      sd_full = round(af$age_sd, 1), sd_30 = round(br$age_sd, 1),
                      k = round(k, 2), r_full = round(rf, 3),
                      r_expected = round(re, 3), r_observed = round(br$r, 3),
                      shortfall = round(br$r - re, 3), stringsAsFactors = FALSE)
    print(CMP, row.names = FALSE)
    pe <- pool_r(re, br$n); po <- pool_r(br$r, br$n)
    say("\n  pooled, %d shared cohorts:\n", length(both))
    say("    expected under attenuation alone  %.3f [%.3f, %.3f]\n",
        pe["r"], pe["lo"], pe["hi"])
    say("    observed                          %.3f [%.3f, %.3f]\n",
        po["r"], po["lo"], po["hi"])
    say("    shortfall                         %+.3f\n", po["r"] - pe["r"])
    say("    observed below expected in %d of %d cohorts, sign test p = %.4f\n",
        sum(br$r < re, na.rm = TRUE), length(both),
        binom.test(sum(br$r < re, na.rm = TRUE), length(both))$p.value)
    say("    paired Wilcoxon on the shortfall, p = %.4f\n",
        suppressWarnings(wilcox.test(br$r, re, paired = TRUE)$p.value))
    say("\n    A clear negative shortfall means the signal is carried by the edges\n")
    say("    of the adult range and not merely attenuated by a narrower one.\n")
    say("    A shortfall near zero means the 30-70 result is range restriction\n")
    say("    and must be described that way.\n")
  }
}

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("SUMMARY\n\n")
S <- data.frame(
  analysis = c("LOCO, curated, ages 18-90", "LOCO, curated, ages 30-70"),
  cohorts = c(length(LF$folds), if (is.null(L30)) NA else length(L30$folds)),
  n_eval  = c(LF$n_eval, if (is.null(L30)) NA else L30$n_eval),
  MAE     = round(c(LF$MAE, if (is.null(L30)) NA else L30$MAE), 3),
  null    = round(c(LF$MAE_null, if (is.null(L30)) NA else L30$MAE_null), 3),
  median_r = round(c(LF$med_r, if (is.null(L30)) NA else L30$med_r), 3),
  pooled_r = round(c(LF$pooled["r"], if (is.null(L30)) NA else L30$pooled["r"]), 3),
  perm_p   = c(if (is.null(pF)) NA else pF["p_pooled"],
               if (is.null(p30)) NA else p30["p_pooled"]),
  stringsAsFactors = FALSE)
print(S, row.names = FALSE)

saveRDS(list(full = LF, restricted = L30, null_full = NF, null_30 = N30,
             p_full = pF, p_30 = p30, attenuation = CMP, summary = S),
        "reanalysis/results/step10_confirmations.rds")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote reanalysis/results/step10_confirmations.rds and step10_summary.txt\n")
sink()
