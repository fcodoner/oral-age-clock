# --------------------------------------------------------------------------
# Step 8: the five tests that have to pass before the paper is written
#
# A  Permutation null with FIXED-k selection. Step 7's null selected genera at
#    FDR<0.10, which under permuted age selects almost nothing, so 18 of 20
#    draws were discarded and the empirical p of 0.333 was meaningless. Here
#    the observed and permuted runs both take the top k genera by |z|, so they
#    are comparable and every draw completes.
#
# B  Precision-matched subsampling. The curated corpus has fewer and smaller
#    cohorts than the permissive one, which inflates within-cohort standard
#    errors. That alone lowers I2 and can change pooled effect sizes. So the
#    permissive corpus is subsampled down to the curated corpus's cohort count
#    and size distribution, keeping its contamination, and the pooled effects
#    are recomputed. If the curated effects are still larger, the 1.43x
#    effect-size ratio is curation. If not, it was precision.
#
# C  Sign concordance, leave-one-cohort-out. In how many cohorts does a genus
#    slope in the direction the OTHER cohorts pool to? Precision-independent,
#    non-circular, and testable against a binomial. This replaces I2 as the
#    reproducibility statistic.
#
# D  Fair head-to-head. Step 7 compared the elastic net's MEDIAN within-cohort
#    r against the signature's inverse-variance POOLED r, on different cohort
#    sets. Here both estimators are scored on the identical cohort set and
#    both statistics are reported, with each cohort's age SD and span, because
#    a correlation is attenuated by a narrow age range.
#
# E  Leave-one-cohort-out stability of the genus set: how often each genus
#    survives when any one cohort is withheld.
#
# Writes: reanalysis/results/step8_final.rds
#         reanalysis/results/step8_summary.txt
#         reanalysis/results/step8_concordance.csv
# Runtime: a few minutes.
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/step8_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)

say <- function(...) { cat(sprintf(...)); flush.console() }
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")

MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15
MIN_EVAL_N  <- 20; MIN_EVAL_SPAN  <- 20
TOPK        <- 15      # fixed signature size, close to the median Step 7 selected
NPERM       <- 200
NSUB        <- 200

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]

mk <- function(run, age, cohort)
  data.frame(run = run, age = suppressWarnings(as.numeric(age)),
             cohort = cohort, stringsAsFactors = FALSE)
load_set <- function(f) { if (!file.exists(f)) return(NULL)
  d <- read.delim(f, stringsAsFactors = FALSE); mk(d$run_accession, d$age, d$cohort_id) }

D_PERM <- mk(sm$run_accession[sm$class == "train"], sm$age[sm$class == "train"],
             sm$cohort_id[sm$class == "train"])
D_CUR  <- load_set("reanalysis/data/analysis_set_triad_excluded_AB.tsv")
D_CURT <- load_set("reanalysis/data/analysis_set_triad_all_AB.tsv")
stopifnot(!is.null(D_CUR))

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

assoc <- function(P, age = NULL, rows = NULL) {
  d <- P$d; Z <- P$Z; if (is.null(age)) age <- d$age
  if (!is.null(rows)) { d <- d[rows, , drop = FALSE]; Z <- Z[rows, , drop = FALSE]
                        age <- age[rows] }
  ch <- unique(d$cohort)
  ch <- ch[sapply(ch, function(c0) { i <- d$cohort == c0
    sum(i) >= MIN_ASSOC_N && diff(range(age[i])) >= MIN_ASSOC_SPAN })]
  if (!length(ch)) return(NULL)
  B <- V <- R <- matrix(NA_real_, length(ch), ncol(Z), dimnames = list(ch, colnames(Z)))
  NN <- SA <- setNames(rep(NA_real_, length(ch)), ch)
  for (c0 in ch) {
    i <- d$cohort == c0; n <- sum(i); sa <- sd(age[i])
    rr <- suppressWarnings(as.numeric(cor(Z[i, , drop = FALSE], age[i])))
    rr[!is.finite(rr)] <- NA
    R[c0, ] <- rr
    B[c0, ] <- rr / sa; V[c0, ] <- ((1 - rr^2) / (n - 2)) / sa^2
    NN[c0] <- n; SA[c0] <- sa
  }
  list(B = B, V = V, R = R, n = NN, age_sd = SA, cohorts = ch)
}

# pooled per-cohort correlation for one genus, Fisher z, random effects.
# beta = r / sd(age) mixes the association with the cohort's age spread; this
# does not, so it is the cleaner cross-corpus effect measure.
pool_r_genus <- function(A, g) {
  j <- match(g, colnames(A$R)); if (is.na(j)) return(NA_real_)
  rr <- A$R[, j]; nn <- A$n
  ok <- is.finite(rr) & nn > 3; if (sum(ok) < 3) return(NA_real_)
  z <- atanh(pmin(pmax(rr[ok], -0.999), 0.999)); v <- 1 / (nn[ok] - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (length(z) - 1)) / cc) else 0
  w2 <- 1 / (v + t2); tanh(sum(w2 * z) / sum(w2))
}

pool_dl <- function(B, V, drop_cohort = NULL) {
  if (!is.null(drop_cohort)) { k <- !(rownames(B) %in% drop_cohort)
    B <- B[k, , drop = FALSE]; V <- V[k, , drop = FALSE] }
  gg <- colnames(B)
  out <- data.frame(genus = gg, k = NA_integer_, beta = NA_real_, se = NA_real_,
                    z = NA_real_, p = NA_real_, I2 = NA_real_, tau2 = NA_real_,
                    stringsAsFactors = FALSE)
  for (j in seq_along(gg)) {
    b <- B[, j]; v <- V[, j]
    ok <- is.finite(b) & is.finite(v) & v > 0; b <- b[ok]; v <- v[ok]; k <- length(b)
    if (k < 3) next
    w <- 1 / v; sw <- sum(w); bf <- sum(w * b) / sw
    Q <- sum(w * (b - bf)^2); cc <- sw - sum(w^2) / sw
    t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
    w2 <- 1 / (v + t2); br <- sum(w2 * b) / sum(w2); sr <- sqrt(1 / sum(w2))
    out$k[j] <- k; out$beta[j] <- br; out$se[j] <- sr; out$z[j] <- br / sr
    out$p[j] <- 2 * pnorm(-abs(br / sr))
    out$I2[j] <- max(0, 100 * (Q - (k - 1)) / Q); out$tau2[j] <- t2
  }
  out$fdr <- p.adjust(out$p, "BH"); out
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

# fixed-k signature, leave-one-cohort-out. calibrate=FALSE for the permutations.
signature_k <- function(P, A, k = TOPK, age = NULL, calibrate = TRUE) {
  d <- P$d; Z <- P$Z; if (is.null(age)) age <- d$age
  ev <- unique(d$cohort)
  ev <- ev[sapply(ev, function(c0) { i <- d$cohort == c0
    sum(i) >= MIN_EVAL_N && diff(range(age[i])) >= MIN_EVAL_SPAN })]
  ev <- intersect(ev, rownames(A$B))
  if (!length(ev)) return(NULL)
  res <- list()
  for (c0 in ev) {
    pl  <- pool_dl(A$B, A$V, drop_cohort = c0)
    pl  <- pl[is.finite(pl$z), , drop = FALSE]
    if (nrow(pl) < k) next
    sel <- pl$genus[order(-abs(pl$z))][seq_len(k)]
    bw  <- setNames(pl$beta[match(sel, pl$genus)], sel)
    i   <- which(d$cohort == c0)
    sc  <- as.numeric(Z[i, sel, drop = FALSE] %*% bw); aa <- age[i]
    if (!is.finite(sd(sc)) || sd(sc) == 0) next
    row <- c(n = length(aa), r = cor(sc, aa),
             rho = suppressWarnings(cor(sc, aa, method = "spearman")),
             age_sd = sd(aa), age_span = diff(range(aa)),
             MAE_cal = NA_real_, MAE_null = mean(abs(aa - mean(aa))))
    if (calibrate) {
      pr <- rep(NA_real_, length(aa))
      for (q in seq_along(aa)) { cf <- coef(lm(aa[-q] ~ sc[-q]))
                                 pr[q] <- cf[1] + cf[2] * sc[q] }
      row["MAE_cal"] <- mean(abs(pr - aa))
    }
    res[[c0]] <- row
  }
  if (!length(res)) return(NULL)
  TT <- as.data.frame(do.call(rbind, res)); TT$cohort <- rownames(TT); TT
}

PC <- prep(D_CUR); PP <- prep(D_PERM)
PT <- if (!is.null(D_CURT)) prep(D_CURT) else NULL
AC <- assoc(PC); AP <- assoc(PP)
PLC <- pool_dl(AC$B, AC$V); PLP <- pool_dl(AP$B, AP$V)
say("curated   : %d samples, %d contributing cohorts, %d genera\n",
    nrow(PC$d), length(AC$cohorts), length(PC$K))
say("permissive: %d samples, %d contributing cohorts, %d genera\n",
    nrow(PP$d), length(AP$cohorts), length(PP$K))

sigC <- PLC$genus[is.finite(PLC$fdr) & PLC$fdr < 0.05]
sigP <- PLP$genus[is.finite(PLP$fdr) & PLP$fdr < 0.05]
shared <- intersect(sigC, sigP)
say("significant at FDR<0.05: curated %d, permissive %d, shared %d\n",
    length(sigC), length(sigP), length(shared))

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART A  permutation null, fixed top-%d signature, %d draws\n\n", TOPK, NPERM)
obsT <- signature_k(PC, AC, calibrate = TRUE)
obs  <- pool_r(obsT$r, obsT$n); obs_med <- median(obsT$r, na.rm = TRUE)
say("  observed: %d cohorts | pooled r %.3f [%.3f, %.3f] | median r %.3f\n",
    obs["k"], obs["r"], obs["lo"], obs["hi"], obs_med)

nullp <- nullm <- rep(NA_real_, NPERM)
for (b in seq_len(NPERM)) {
  ap <- PC$d$age
  for (c0 in unique(PC$d$cohort)) { i <- which(PC$d$cohort == c0); ap[i] <- sample(ap[i]) }
  Ap <- assoc(PC, age = ap); if (is.null(Ap)) next
  Tp <- signature_k(PC, Ap, age = ap, calibrate = FALSE)
  if (is.null(Tp) || nrow(Tp) < 3) next
  nullp[b] <- pool_r(Tp$r, Tp$n)["r"]; nullm[b] <- median(Tp$r, na.rm = TRUE)
  if (b %% 50 == 0) say("    %d/%d\n", b, NPERM)
}
ok <- is.finite(nullp)
say("\n  valid draws %d of %d\n", sum(ok), NPERM)
if (!sum(ok)) say("  no draw completed: the fixed-k selection still failed, investigate\n") else {
say("  null pooled r : mean %+.3f  sd %.3f  range [%+.3f, %+.3f]  q95 %+.3f\n",
    mean(nullp[ok]), sd(nullp[ok]), min(nullp[ok]), max(nullp[ok]),
    quantile(nullp[ok], 0.95))
say("  null median r : mean %+.3f  sd %.3f  q95 %+.3f\n",
    mean(nullm[ok], na.rm = TRUE), sd(nullm[ok], na.rm = TRUE),
    quantile(nullm[ok], 0.95, na.rm = TRUE))
say("  empirical p, pooled r  %.4f\n", (1 + sum(nullp[ok] >= obs["r"])) / (1 + sum(ok)))
say("  empirical p, median r  %.4f\n", (1 + sum(nullm[ok] >= obs_med, na.rm = TRUE)) / (1 + sum(ok)))
}

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART B  precision-matched subsampling of the permissive corpus, %d draws\n", NSUB)
say("        permissive cohorts cut to the curated corpus's count and sizes\n\n")
cur_sizes <- as.integer(table(PC$d$cohort)[AC$cohorts])
nC <- length(AC$cohorts)
say("  target: %d cohorts, sizes median %d, range %d-%d\n",
    nC, median(cur_sizes), min(cur_sizes), max(cur_sizes))

perm_by_cohort <- split(seq_len(nrow(PP$d)), PP$d$cohort)
perm_ok <- names(perm_by_cohort)[sapply(perm_by_cohort, length) >= MIN_ASSOC_N]
subB <- matrix(NA_real_, NSUB, length(PP$K), dimnames = list(NULL, PP$K))
subI <- subR <- subB
for (b in seq_len(NSUB)) {
  pick <- sample(perm_ok, min(nC, length(perm_ok)))
  tgt  <- sample(cur_sizes, length(pick), replace = TRUE)
  rows <- unlist(lapply(seq_along(pick), function(j) {
    ix <- perm_by_cohort[[pick[j]]]
    s  <- min(length(ix), max(MIN_ASSOC_N, tgt[j]))
    sample(ix, s) }))
  Ab <- assoc(PP, rows = rows); if (is.null(Ab) || length(Ab$cohorts) < 3) next
  pb <- pool_dl(Ab$B, Ab$V)
  subB[b, pb$genus] <- pb$beta; subI[b, pb$genus] <- pb$I2
  if (length(shared)) subR[b, shared] <- sapply(shared, function(g) pool_r_genus(Ab, g))
  if (b %% 50 == 0) say("    %d/%d\n", b, NSUB)
}

if (length(shared) < 2) {
  say("  fewer than two shared genera: Part B cannot run\n")
  cmp <- NULL
} else {
cmp <- data.frame(genus = shared, stringsAsFactors = FALSE)
cmp$beta_cur  <- PLC$beta[match(shared, PLC$genus)]
cmp$beta_perm <- PLP$beta[match(shared, PLP$genus)]
cmp$beta_sub  <- sapply(shared, function(g) mean(subB[, g], na.rm = TRUE))
cmp$ratio_cur_vs_full <- abs(cmp$beta_cur) / abs(cmp$beta_perm)
cmp$ratio_cur_vs_sub  <- abs(cmp$beta_cur) / abs(cmp$beta_sub)
cmp$p_emp <- sapply(shared, function(g) {
  v <- abs(subB[, g]); v <- v[is.finite(v)]
  (1 + sum(v >= abs(PLC$beta[match(g, PLC$genus)]))) / (1 + length(v)) })
cmp$I2_cur  <- PLC$I2[match(shared, PLC$genus)]
cmp$I2_perm <- PLP$I2[match(shared, PLP$genus)]
cmp$I2_sub  <- sapply(shared, function(g) mean(subI[, g], na.rm = TRUE))
cmp$r_cur   <- sapply(shared, function(g) pool_r_genus(AC, g))
cmp$r_perm  <- sapply(shared, function(g) pool_r_genus(AP, g))
cmp$r_sub   <- sapply(shared, function(g) mean(subR[, g], na.rm = TRUE))
print(data.frame(genus = cmp$genus,
                 b_cur = signif(cmp$beta_cur, 3), b_full = signif(cmp$beta_perm, 3),
                 b_sub = signif(cmp$beta_sub, 3),
                 r_full = round(cmp$ratio_cur_vs_full, 2),
                 r_sub = round(cmp$ratio_cur_vs_sub, 2), p = round(cmp$p_emp, 3),
                 I2_cur = round(cmp$I2_cur), I2_full = round(cmp$I2_perm),
                 I2_sub = round(cmp$I2_sub)), row.names = FALSE)
say("\n  curated effect larger than the FULL permissive corpus in %d of %d genera\n",
    sum(cmp$ratio_cur_vs_full > 1), nrow(cmp))
say("  curated effect larger than the PRECISION-MATCHED subsample in %d of %d\n",
    sum(cmp$ratio_cur_vs_sub > 1), nrow(cmp))
say("  mean ratio: against full %.2f, against subsample %.2f\n",
    mean(cmp$ratio_cur_vs_full), mean(cmp$ratio_cur_vs_sub))
say("  sign test against the subsample, p = %.4f\n",
    binom.test(sum(cmp$ratio_cur_vs_sub > 1), nrow(cmp))$p.value)
say("\n  I2: curated mean %.0f%%, full permissive %.0f%%, matched subsample %.0f%%\n",
    mean(cmp$I2_cur), mean(cmp$I2_perm), mean(cmp$I2_sub, na.rm = TRUE))
say("  if the subsample I2 is close to the curated I2, the I2 drop was precision.\n")

say("\n  the same comparison on the CORRELATION scale, which does not depend on\n")
say("  each cohort's age spread:\n")
print(data.frame(genus = cmp$genus,
                 r_cur = round(cmp$r_cur, 3), r_full = round(cmp$r_perm, 3),
                 r_sub = round(cmp$r_sub, 3),
                 bigger_than_sub = abs(cmp$r_cur) > abs(cmp$r_sub)), row.names = FALSE)
say("  curated |r| larger than the matched subsample in %d of %d genera, sign test p = %.4f\n",
    sum(abs(cmp$r_cur) > abs(cmp$r_sub), na.rm = TRUE), nrow(cmp),
    binom.test(sum(abs(cmp$r_cur) > abs(cmp$r_sub), na.rm = TRUE), nrow(cmp))$p.value)
}

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART C  leave-one-cohort-out sign concordance\n")
say("        direction is set by the OTHER cohorts, so this is not circular\n\n")
conc <- function(A, PL, genera) {
  do.call(rbind, lapply(genera, function(g) {
    j <- match(g, colnames(A$B)); hit <- 0; tot <- 0
    for (c0 in rownames(A$B)) {
      bi <- A$B[c0, j]; if (!is.finite(bi)) next
      pl <- pool_dl(A$B[, j, drop = FALSE], A$V[, j, drop = FALSE], drop_cohort = c0)
      if (!is.finite(pl$beta[1])) next
      tot <- tot + 1; hit <- hit + (sign(bi) == sign(pl$beta[1]))
    }
    data.frame(genus = g, concordant = hit, cohorts = tot,
               pct = round(100 * hit / tot, 1),
               p = if (tot > 0) binom.test(hit, tot, 0.5)$p.value else NA,
               stringsAsFactors = FALSE) }))
}
CC <- conc(AC, PLC, sigC)
CC$beta <- signif(PLC$beta[match(CC$genus, PLC$genus)], 3)
CC$I2   <- round(PLC$I2[match(CC$genus, PLC$genus)])
say("  curated corpus, the %d genera at FDR<0.05:\n", length(sigC))
print(CC[order(-CC$pct), c("genus","beta","concordant","cohorts","pct","p","I2")],
      row.names = FALSE)
CP <- conc(AP, PLP, shared)
m <- merge(CC[, c("genus","pct")], CP[, c("genus","pct")], by = "genus",
           suffixes = c("_cur","_perm"))
say("\n  shared genera, concordance curated against permissive:\n")
print(m, row.names = FALSE)
say("  higher in the curated corpus for %d of %d\n",
    sum(m$pct_cur > m$pct_perm), nrow(m))
write.csv(rbind(cbind(corpus = "curated", CC[, c("genus","concordant","cohorts","pct","p")]),
                cbind(corpus = "permissive", CP[, c("genus","concordant","cohorts","pct","p")])),
          "reanalysis/results/step8_concordance.csv", row.names = FALSE)

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART D  elastic net against the signature, identical cohorts\n\n")
enet_folds <- function(P, n_min = 20, span_min = 20) {
  d <- P$d; X <- P$X
  ag <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  ff <- names(ag)[ag >= span_min & nn[names(ag)] >= n_min]
  if (length(ff) < 3) return(NULL)
  out <- list()
  for (f in ff) {
    te <- d$cohort == f
    cv <- cv.glmnet(X[!te, , drop = FALSE], d$age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    p  <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
    a  <- d$age[te]
    out[[f]] <- c(n = sum(te), r = suppressWarnings(cor(p, a)),
                  MAE = mean(abs(p - a)),
                  MAE_null = mean(abs(a - mean(d$age[!te]))))
  }
  E <- as.data.frame(do.call(rbind, out)); E$cohort <- rownames(E); E
}
HH <- list()
for (nm in c("curated", "curated_withTRIAD")) {
  P <- if (nm == "curated") PC else PT
  if (is.null(P)) next
  A <- if (nm == "curated") AC else assoc(P)
  E <- enet_folds(P); S <- signature_k(P, A, calibrate = TRUE)
  if (is.null(E) || is.null(S)) { say("  %s: not enough folds\n", nm); next }
  both <- intersect(E$cohort, S$cohort)
  if (length(both) < 3) { say("  %s: only %d shared cohorts\n", nm, length(both)); next }
  e <- E[match(both, E$cohort), ]; s <- S[match(both, S$cohort), ]
  pe <- pool_r(e$r, e$n); ps <- pool_r(s$r, s$n)
  say("  %-18s %d shared cohorts\n", nm, length(both))
  say("    elastic net  median r %.3f | pooled r %.3f [%.3f, %.3f]\n",
      median(e$r, na.rm = TRUE), pe["r"], pe["lo"], pe["hi"])
  say("    signature    median r %.3f | pooled r %.3f [%.3f, %.3f]\n",
      median(s$r, na.rm = TRUE), ps["r"], ps["lo"], ps["hi"])
  tb <- data.frame(cohort = both, n = e$n, age_sd = round(s$age_sd, 1),
                   span = round(s$age_span), enet_r = round(e$r, 3),
                   sig_r = round(s$r, 3),
                   enet_gain = round(100 * (e$MAE_null - e$MAE) / e$MAE_null, 1),
                   sig_gain = round(100 * (s$MAE_null - s$MAE_cal) / s$MAE_null, 1))
  print(tb, row.names = FALSE)
  say("    correlation between a cohort's age SD and its enet r: %.3f\n",
      suppressWarnings(cor(s$age_sd, e$r, use = "complete.obs")))
  say("    correlation between a cohort's age SD and its signature r: %.3f\n",
      suppressWarnings(cor(s$age_sd, s$r, use = "complete.obs")))
  say("    a positive value means the spread in per-cohort r is partly range attenuation\n\n")
  HH[[nm]] <- list(enet = e, sig = s, pooled = rbind(enet = pe, sig = ps))
}

# --------------------------------------------------------------------------
say("=========================================================\n")
say("PART E  leave-one-cohort-out stability of the genus set\n\n")
freq <- setNames(integer(length(PC$K)), PC$K); ntop <- freq
for (c0 in rownames(AC$B)) {
  pl <- pool_dl(AC$B, AC$V, drop_cohort = c0)
  s  <- pl$genus[is.finite(pl$fdr) & pl$fdr < 0.05]
  freq[s] <- freq[s] + 1L
  pl2 <- pl[is.finite(pl$z), ]
  t15 <- pl2$genus[order(-abs(pl2$z))][seq_len(min(TOPK, nrow(pl2)))]
  ntop[t15] <- ntop[t15] + 1L
}
nco <- nrow(AC$B)
st <- data.frame(genus = names(freq), sig_in = as.integer(freq),
                 top15_in = as.integer(ntop), of = nco, stringsAsFactors = FALSE)
st <- st[st$top15_in > 0, ]; st <- st[order(-st$sig_in, -st$top15_in), ]
print(head(st, 30), row.names = FALSE)
say("\n  genera significant in ALL %d leave-one-out fits: %s\n", nco,
    paste(st$genus[st$sig_in == nco], collapse = ", "))

saveRDS(list(pooled_curated = PLC, pooled_permissive = PLP, shared = shared,
             perm_null = list(pooled = nullp, median = nullm,
                              observed = obs, observed_median = obs_med),
             subsample = list(beta = subB, I2 = subI, comparison = cmp),
             concordance = list(curated = CC, permissive = CP), head_to_head = HH,
             stability = st, obs_signature = obsT),
        "reanalysis/results/step8_final.rds")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote step8_final.rds, step8_summary.txt, step8_concordance.csv\n")
sink()
