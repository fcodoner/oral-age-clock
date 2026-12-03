# --------------------------------------------------------------------------
# Step 7: age-associated taxa by random-effects meta-analysis, and a
#         leave-one-cohort-out signature score
#
# Why this replaces the Step 6 PRIMARY runs.
#
# Step 6 removed only status == "disease" from the audit, which left every
# sample marked "exclude" (a cohort excluded whole) and "unresolved" in the
# corpus. Of the 13 folds it called PRIMARY, seven were excluded cohorts in
# their entirety, 1,453 samples. Those rows are void. The corpora here are
# read from the analysis_set files instead, so the composition is whatever
# build_analysis_set.py decided and nothing is inferred from a status string.
#
# Why the analysis changes shape.
#
# After curation there are 1,095 verified-healthy samples (grade A+B) across
# 33 cohorts, a median of about 33 each. The n>=40 fold rule, not health
# status, is what limits a cross-cohort prediction: grade A alone yields four
# test folds. A per-genus random-effects meta-analysis needs ~15 per cohort,
# not 40, so it uses every cohort and every sample, and it returns a
# heterogeneity statistic per genus, which is the cross-cohort
# reproducibility the field has not reported.
#
# Prediction is then done with a signature score built from meta-analytic
# coefficients fitted on all cohorts except the held-out one. That trains on
# all cohorts regardless of size, and because it is scored inside the held-out
# cohort it yields the within-cohort correlation directly.
#
# Part 5 is the control that decides whether any of it is real: age is
# permuted within cohort and the whole pipeline rerun, giving a null
# distribution for the pooled within-cohort correlation.
#
# Writes: reanalysis/results/step7_meta.rds
#         reanalysis/results/step7_summary.txt
#         reanalysis/results/step7_genus_<corpus>.csv   (full per-genus table)
# Runtime: a few minutes. The meta-analysis uses the closed-form simple
# regression identities rather than lm(), so it is fast; the elastic net in
# Part 4 is the slow part.
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/step7_summary.txt", split = TRUE)
t0 <- Sys.time()
set.seed(1)

say <- function(...) { cat(sprintf(...)); flush.console() }
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")

MIN_ASSOC_N    <- 15   # a cohort must have this many samples to contribute an estimate
MIN_ASSOC_SPAN <- 15   # and this many years of age range
MIN_EVAL_N     <- 20   # a cohort must have this many to be scored as a held-out set
MIN_EVAL_SPAN  <- 20
NPERM          <- 20

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]
say("genus matrix: %d x %d\n", nrow(G), ncol(G))
say("note: the feature set is rederived on each corpus, so the permissive row in\n")
say("      Part 4 will not match the published 12.003 exactly; Step 6 Part 1 is\n")
say("      the reproduction of record.\n")

# --------------------------------------------------------------------------
# corpora. The permissive one is the published pool, kept as a contrast so we
# can ask whether uncurated associations replicate on curated data.
# --------------------------------------------------------------------------
load_set <- function(f) {
  if (!file.exists(f)) return(NULL)
  d <- read.delim(f, stringsAsFactors = FALSE)
  data.frame(run = d$run_accession, age = suppressWarnings(as.numeric(d$age)),
             cohort = d$cohort_id, stringsAsFactors = FALSE)
}
CORP <- list(
  permissive   = data.frame(run = sm$run_accession[sm$class == "train"],
                            age = sm$age[sm$class == "train"],
                            cohort = sm$cohort_id[sm$class == "train"],
                            stringsAsFactors = FALSE),
  A_noTRIAD    = load_set("reanalysis/data/analysis_set_triad_excluded_A.tsv"),
  AB_noTRIAD   = load_set("reanalysis/data/analysis_set_triad_excluded_AB.tsv"),
  A_withTRIAD  = load_set("reanalysis/data/analysis_set_triad_all_A.tsv"),
  AB_withTRIAD = load_set("reanalysis/data/analysis_set_triad_all_AB.tsv"))
CORP <- CORP[!sapply(CORP, is.null)]

# --------------------------------------------------------------------------
# prep: restrict to samples present in G with a usable age, rederive the
# feature set on THIS corpus, CLR, then standardise within cohort so that a
# regression slope is in abundance-SD per year and is comparable across
# cohorts of different depth and composition.
# --------------------------------------------------------------------------
prep <- function(d) {
  d <- d[!is.na(d$age) & d$age > 0 & d$run %in% rownames(G), , drop = FALSE]
  d <- d[!duplicated(d$run), , drop = FALSE]
  M <- G[d$run, , drop = FALSE]
  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  X <- clr(M[, K, drop = FALSE])
  Z <- X
  for (c0 in unique(d$cohort)) {
    i <- d$cohort == c0
    if (sum(i) < 2) { Z[i, ] <- 0; next }
    s <- apply(X[i, , drop = FALSE], 2, sd)
    m <- colMeans(X[i, , drop = FALSE])
    Zi <- sweep(sweep(X[i, , drop = FALSE], 2, m, "-"), 2, ifelse(s > 0, s, 1), "/")
    Zi[, s == 0] <- 0
    Z[i, ] <- Zi
  }
  Z[!is.finite(Z)] <- 0
  list(d = d, X = X, Z = Z, K = K)
}

# --------------------------------------------------------------------------
# per-cohort association. For a standardised response, simple regression gives
#   beta = r / sd(age)        se(beta) = sqrt((1 - r^2)/(n - 2)) / sd(age)
# exactly, so a single cor() per cohort replaces K separate lm() calls.
# --------------------------------------------------------------------------
assoc <- function(P, age = NULL) {
  d <- P$d; Z <- P$Z; if (is.null(age)) age <- d$age
  ch <- unique(d$cohort)
  ch <- ch[sapply(ch, function(c0) {
    i <- d$cohort == c0
    sum(i) >= MIN_ASSOC_N && diff(range(age[i])) >= MIN_ASSOC_SPAN })]
  B <- V <- matrix(NA_real_, length(ch), ncol(Z), dimnames = list(ch, colnames(Z)))
  for (c0 in ch) {
    i  <- d$cohort == c0; n <- sum(i); sa <- sd(age[i])
    rr <- suppressWarnings(as.numeric(cor(Z[i, , drop = FALSE], age[i])))
    rr[!is.finite(rr)] <- NA
    B[c0, ] <- rr / sa
    V[c0, ] <- ((1 - rr^2) / (n - 2)) / sa^2
  }
  list(B = B, V = V, cohorts = ch)
}

# --------------------------------------------------------------------------
# DerSimonian-Laird random-effects pooling, per genus
# --------------------------------------------------------------------------
pool_dl <- function(B, V, drop_cohort = NULL) {
  if (!is.null(drop_cohort)) {
    k <- !(rownames(B) %in% drop_cohort)
    B <- B[k, , drop = FALSE]; V <- V[k, , drop = FALSE]
  }
  gg <- colnames(B)
  out <- data.frame(genus = gg, k = NA_integer_, beta = NA_real_, se = NA_real_,
                    z = NA_real_, p = NA_real_, I2 = NA_real_, tau2 = NA_real_,
                    stringsAsFactors = FALSE)
  for (j in seq_along(gg)) {
    b <- B[, j]; v <- V[, j]
    ok <- is.finite(b) & is.finite(v) & v > 0
    b <- b[ok]; v <- v[ok]; k <- length(b)
    if (k < 3) next
    w  <- 1 / v; sw <- sum(w); bf <- sum(w * b) / sw
    Q  <- sum(w * (b - bf)^2)
    cc <- sw - sum(w^2) / sw
    t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
    w2 <- 1 / (v + t2); br <- sum(w2 * b) / sum(w2); sr <- sqrt(1 / sum(w2))
    out$k[j] <- k; out$beta[j] <- br; out$se[j] <- sr
    out$z[j] <- br / sr; out$p[j] <- 2 * pnorm(-abs(br / sr))
    out$I2[j] <- max(0, 100 * (Q - (k - 1)) / Q); out$tau2[j] <- t2
  }
  out$fdr <- p.adjust(out$p, "BH")
  out[order(out$p), ]
}

# --------------------------------------------------------------------------
# leave-one-cohort-out signature score
# --------------------------------------------------------------------------
signature <- function(P, A, fdr_cut = 0.10, age = NULL) {
  d <- P$d; Z <- P$Z; if (is.null(age)) age <- d$age
  ev <- unique(d$cohort)
  ev <- ev[sapply(ev, function(c0) {
    i <- d$cohort == c0
    sum(i) >= MIN_EVAL_N && diff(range(age[i])) >= MIN_EVAL_SPAN })]
  res <- list()
  for (c0 in ev) {
    pl <- pool_dl(A$B, A$V, drop_cohort = c0)
    sel <- pl$genus[is.finite(pl$fdr) & pl$fdr < fdr_cut]
    if (length(sel) < 3) next
    bw <- setNames(pl$beta[match(sel, pl$genus)], sel)
    i  <- which(d$cohort == c0)
    sc <- as.numeric(Z[i, sel, drop = FALSE] %*% bw)
    aa <- age[i]
    if (sd(sc) == 0) next
    # leave-one-out linear calibration inside the held-out cohort, so the MAE
    # is what a clinic calibrating on its own population would see. Labelled
    # as calibrated: it is not a transferable absolute error.
    pr <- rep(NA_real_, length(aa))
    for (q in seq_along(aa)) {
      fitq <- lm(aa[-q] ~ sc[-q])
      pr[q] <- coef(fitq)[1] + coef(fitq)[2] * sc[q]
    }
    res[[c0]] <- c(n = length(aa), nfeat = length(sel),
                   r = cor(sc, aa), rho = suppressWarnings(cor(sc, aa, method = "spearman")),
                   MAE_cal = mean(abs(pr - aa)), MAE_null = mean(abs(aa - mean(aa))))
  }
  if (!length(res)) return(NULL)
  TT <- as.data.frame(do.call(rbind, res)); TT$cohort <- rownames(TT)
  TT[, c("cohort", "n", "nfeat", "r", "rho", "MAE_cal", "MAE_null")]
}

# Fisher-z random-effects pooling of the per-cohort correlations
pool_r <- function(TT) {
  k <- nrow(TT); z <- atanh(TT$r); v <- 1 / (TT$n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zr <- sum(w2 * z) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(k = k, r = tanh(zr), lo = tanh(zr - 1.96 * sr), hi = tanh(zr + 1.96 * sr),
    I2 = max(0, 100 * (Q - (k - 1)) / Q), p = 2 * pnorm(-abs(zr / sr)))
}

# --------------------------------------------------------------------------
# PART 1  what prediction is actually possible on each corpus
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 1  fold structure of every corpus, by the two thresholds\n\n")
PR <- lapply(CORP, prep)
grid <- expand.grid(n_min = c(20, 30, 40), span_min = c(20, 30, 40))
for (nm in names(PR)) {
  d <- PR[[nm]]$d
  say("  %-14s %5d samples, %3d cohorts, %3d genera, ages %.0f-%.0f\n",
      nm, nrow(d), length(unique(d$cohort)), length(PR[[nm]]$K),
      min(d$age), max(d$age))
  ag <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  z <- t(apply(grid, 1, function(g) {
    f <- names(ag)[ag >= g["span_min"] & nn[names(ag)] >= g["n_min"]]
    c(g, folds = length(f), n_eval = sum(d$cohort %in% f)) }))
  print(as.data.frame(z), row.names = FALSE)
  cat("\n")
}

# --------------------------------------------------------------------------
# PART 2  per-genus random-effects meta-analysis
# --------------------------------------------------------------------------
say("=========================================================\n")
say("PART 2  age-associated genera, random-effects meta-analysis\n")
say("        beta is in abundance SD per year of age\n\n")
AS <- list(); PL <- list()
for (nm in names(PR)) {
  A <- assoc(PR[[nm]]); AS[[nm]] <- A
  if (length(A$cohorts) < 3) { say("  %-14s only %d contributing cohorts: skipped\n",
                                   nm, length(A$cohorts)); next }
  pl <- pool_dl(A$B, A$V); PL[[nm]] <- pl
  sig <- pl[is.finite(pl$fdr) & pl$fdr < 0.05, ]
  say("  %-14s %3d contributing cohorts | %3d genera tested | %3d at FDR<0.05 | median I2 among those %.0f%%\n",
      nm, length(A$cohorts), sum(is.finite(pl$p)), nrow(sig),
      if (nrow(sig)) median(sig$I2, na.rm = TRUE) else NA)
  write.csv(pl, sprintf("reanalysis/results/step7_genus_%s.csv", nm), row.names = FALSE)
}

key <- if ("AB_noTRIAD" %in% names(PL)) "AB_noTRIAD" else names(PL)[1]
say("\n  top 25 genera on the curated corpus (%s):\n", key)
tp <- head(PL[[key]], 25)
print(data.frame(genus = tp$genus, k = tp$k,
                 beta_per_yr = signif(tp$beta, 3), I2 = round(tp$I2),
                 p = signif(tp$p, 3), fdr = signif(tp$fdr, 3)), row.names = FALSE)

if (all(c("permissive", key) %in% names(PL))) {
  a <- PL[["permissive"]]; b <- PL[[key]]
  m <- merge(a[, c("genus","beta","fdr")], b[, c("genus","beta","fdr")],
             by = "genus", suffixes = c("_perm","_cur"))
  m <- m[is.finite(m$beta_perm) & is.finite(m$beta_cur) &
         is.finite(m$fdr_perm) & is.finite(m$fdr_cur), ]
  both <- m[m$fdr_perm < 0.05 & m$fdr_cur < 0.05, ]
  say("\n  do uncurated associations replicate on the curated corpus?\n")
  say("    genera estimable in both           %d\n", nrow(m))
  say("    correlation of pooled effect sizes %.3f\n", cor(m$beta_perm, m$beta_cur))
  say("    significant in both                %d, sign agreement %.0f%%\n",
      nrow(both), 100 * mean(sign(both$beta_perm) == sign(both$beta_cur)))
  say("    significant in permissive only     %d\n",
      sum(m$fdr_perm < 0.05 & m$fdr_cur >= 0.05))
}

# --------------------------------------------------------------------------
# PART 3  leave-one-cohort-out signature score
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 3  leave-one-cohort-out meta-analytic signature score\n")
say("        r is within-cohort and needs no calibration\n")
say("        MAE_cal uses within-cohort calibration and is NOT transferable\n\n")
SIG <- list()
for (nm in names(PL)) {
  TT <- signature(PR[[nm]], AS[[nm]])
  if (is.null(TT) || nrow(TT) < 3) { say("  %-14s too few evaluable cohorts\n", nm); next }
  SIG[[nm]] <- TT
  p <- pool_r(TT)
  say("  %-14s %2d cohorts | pooled within-cohort r %.3f [%.3f, %.3f]  I2 %.0f%%  p %.2g\n",
      nm, p["k"], p["r"], p["lo"], p["hi"], p["I2"], p["p"])
}
if (key %in% names(SIG)) {
  say("\n  per-cohort detail on the curated corpus (%s):\n", key)
  TT <- SIG[[key]]
  print(data.frame(cohort = TT$cohort, n = TT$n, nfeat = TT$nfeat,
                   r = round(TT$r, 3), rho = round(TT$rho, 3),
                   MAE_cal = round(TT$MAE_cal, 2), MAE_null = round(TT$MAE_null, 2),
                   gain_pct = round(100 * (TT$MAE_null - TT$MAE_cal) / TT$MAE_null, 1)),
        row.names = FALSE)
}

# --------------------------------------------------------------------------
# PART 4  elastic net, original design, for comparison on the same cohorts
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 4  elastic net LOCO on the same corpora, for comparison\n\n")
enet <- function(P, n_min = 40, span_min = 40) {
  d <- P$d; X <- P$X
  ag <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  ff <- names(ag)[ag >= span_min & nn[names(ag)] >= n_min]
  if (length(ff) < 3) return(NULL)
  Pr <- c(); A <- c(); C <- c()
  for (f in ff) {
    te <- d$cohort == f
    cv <- cv.glmnet(X[!te, , drop = FALSE], d$age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    Pr <- c(Pr, as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min")))
    A <- c(A, d$age[te]); C <- c(C, rep(f, sum(te)))
  }
  nullv <- sapply(ff, function(f) mean(abs(d$age[d$cohort == f] - mean(d$age[d$cohort != f]))))
  wr <- sapply(ff, function(f) { k <- C == f; suppressWarnings(cor(Pr[k], A[k])) })
  c(folds = length(ff), n_eval = length(A), MAE = mean(abs(Pr - A)),
    nullMAE = weighted.mean(nullv, as.integer(table(C)[ff])),
    r = cor(Pr, A), medWithinR = median(wr, na.rm = TRUE))
}
EN <- list()
for (nm in names(PR)) for (nmin in c(40, 20)) {
  z <- enet(PR[[nm]], n_min = nmin, span_min = if (nmin == 40) 40 else 25)
  if (is.null(z)) { say("  %-14s n>=%2d  fewer than 3 folds\n", nm, nmin); next }
  EN[[paste0(nm, "_n", nmin)]] <- z
  say("  %-14s n>=%2d  folds %2d  n_eval %4d | MAE %6.3f (null %6.3f, gain %4.1f%%)  r %5.3f  withinR %5.3f\n",
      nm, nmin, z["folds"], z["n_eval"], z["MAE"], z["nullMAE"],
      100 * (z["nullMAE"] - z["MAE"]) / z["nullMAE"], z["r"], z["medWithinR"])
}

# --------------------------------------------------------------------------
# PART 5  the control that decides whether any of this is signal
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 5  permutation null, age shuffled WITHIN cohort, %d draws\n\n", NPERM)
null_r <- rep(NA_real_, NPERM)
P <- PR[[key]]
for (b in seq_len(NPERM)) {
  ap <- P$d$age
  for (c0 in unique(P$d$cohort)) { i <- which(P$d$cohort == c0); ap[i] <- sample(ap[i]) }
  Ap <- assoc(P, age = ap)
  if (length(Ap$cohorts) < 3) next
  Tp <- signature(P, Ap, age = ap)
  if (!is.null(Tp) && nrow(Tp) >= 3) null_r[b] <- pool_r(Tp)["r"]
  if (b %% 5 == 0) say("    %d/%d done\n", b, NPERM)
}
obs <- if (key %in% names(SIG)) pool_r(SIG[[key]])["r"] else NA
say("\n  observed pooled within-cohort r   %.3f\n", obs)
say("  permutation null  mean %.3f  sd %.3f  max %.3f  (n=%d valid draws)\n",
    mean(null_r, na.rm = TRUE), sd(null_r, na.rm = TRUE),
    max(null_r, na.rm = TRUE), sum(is.finite(null_r)))
say("  empirical p                       %.3f\n",
    (1 + sum(null_r >= obs, na.rm = TRUE)) / (1 + sum(is.finite(null_r))))

saveRDS(list(corpora = lapply(PR, function(z) z$d), assoc = AS, pooled = PL,
             signature = SIG, enet = EN, null_r = null_r, observed_r = obs,
             settings = c(MIN_ASSOC_N = MIN_ASSOC_N, MIN_ASSOC_SPAN = MIN_ASSOC_SPAN,
                          MIN_EVAL_N = MIN_EVAL_N, MIN_EVAL_SPAN = MIN_EVAL_SPAN)),
        "reanalysis/results/step7_meta.rds")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote reanalysis/results/step7_meta.rds, step7_summary.txt, step7_genus_*.csv\n")
sink()
