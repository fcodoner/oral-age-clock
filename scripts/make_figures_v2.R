# --------------------------------------------------------------------------
# Manuscript figures 1 to 5 and Table 1
#
# npj Biofilms and Microbiomes: maximum 6 figures and tables combined, so this
# produces exactly five figures and one table. Everything else is supplementary.
#
# Widths follow Nature-family guidance: 183 mm double column, 89 mm single.
# Base R graphics throughout, so there is no package dependency beyond glmnet
# and the figures render identically wherever this is run.
#
# Cheap quantities are recomputed here (leave-one-cohort-out predictions, the
# per-cohort association matrix, random five-fold predictions) so the figures do
# not depend on which fields earlier scripts happened to save. The expensive
# ones are loaded: the 200-draw permutation nulls from Step 10 and the 200-draw
# precision-matched subsampling from Step 9.
#
# Writes: reanalysis/figures/Fig1_curation_cascade.pdf
#         reanalysis/figures/Fig2_dissociation.pdf
#         reanalysis/figures/Fig3_signature.pdf
#         reanalysis/figures/Fig4_validation.pdf
#         reanalysis/figures/Fig5_limits.pdf
#         reanalysis/figures/Table1_corpus.csv
#         reanalysis/figures/figure_values.txt   (every number drawn, for checking)
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis/figures", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/figures/figure_values.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
MM <- 1 / 25.4                       # millimetres to inches
W2 <- 183 * MM; W1 <- 89 * MM
PAL <- c(loco = "#1f4e79", rand = "#c0504d", neutral = "#7f7f7f",
         up = "#c0504d", down = "#1f4e79", acc = "#e8a33d", grey = "#d9d9d9")

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
N_MIN <- 20; SPAN_MIN <- 20; MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]
aud <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
a0  <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv",
                  stringsAsFactors = FALSE)
D <- data.frame(run = a0$run_accession, age = suppressWarnings(as.numeric(a0$age)),
                cohort = a0$cohort_id, stringsAsFactors = FALSE)

S9  <- if (file.exists("reanalysis/results/step9_referee.rds")) readRDS("reanalysis/results/step9_referee.rds") else NULL
S10 <- if (file.exists("reanalysis/results/step10_confirmations.rds")) readRDS("reanalysis/results/step10_confirmations.rds") else NULL
S8  <- if (file.exists("reanalysis/results/step8_final.rds")) readRDS("reanalysis/results/step8_final.rds") else NULL
say("loaded: step9 %s | step10 %s | step8 %s\n",
    !is.null(S9), !is.null(S10), !is.null(S8))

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
  if (k < 3) return(c(k = k, r = NA, lo = NA, hi = NA))
  z <- atanh(pmin(pmax(r, -.999), .999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zr <- sum(w2 * z) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(k = k, r = tanh(zr), lo = tanh(zr - 1.96 * sr), hi = tanh(zr + 1.96 * sr))
}
P <- prep(D)
say("curated corpus: %d samples, %d cohorts, %d genera\n",
    nrow(P$d), length(unique(P$d$cohort)), length(P$K))

# --- leave-one-cohort-out, keeping per-sample predictions for Fig 2
ag <- tapply(P$d$age, P$d$cohort, function(v) diff(range(v))); nn <- table(P$d$cohort)
FOLDS <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
PR <- rep(NA_real_, nrow(P$d))
for (f in FOLDS) {
  te <- P$d$cohort == f
  cv <- cv.glmnet(P$X[!te, , drop = FALSE], P$d$age[!te], alpha = .5,
                  foldid = FF(sum(!te)), standardize = TRUE)
  PR[te] <- as.numeric(predict(cv, P$X[te, , drop = FALSE], s = "lambda.min"))
}
inf <- which(P$d$cohort %in% FOLDS)
LC  <- data.frame(cohort = FOLDS,
  n   = sapply(FOLDS, function(f) sum(P$d$cohort == f)),
  r   = sapply(FOLDS, function(f) { i <- P$d$cohort == f; cor(PR[i], P$d$age[i]) }),
  MAE = sapply(FOLDS, function(f) { i <- P$d$cohort == f; mean(abs(PR[i] - P$d$age[i])) }),
  age_sd = sapply(FOLDS, function(f) sd(P$d$age[P$d$cohort == f])),
  stringsAsFactors = FALSE)
# null exactly as the analysis defines it: mean of every other training sample
LC$nullMAE <- sapply(FOLDS, function(f) { i <- P$d$cohort == f
                     mean(abs(P$d$age[i] - mean(P$d$age[!i]))) })
LOCO_MAE  <- weighted.mean(LC$MAE, LC$n)
LOCO_NULL <- weighted.mean(LC$nullMAE, LC$n)
LOCO_P    <- pool_r(LC$r, LC$n)

# --- random five-fold on exactly the evaluated samples
k5 <- FF(length(inf)); QR <- rep(NA_real_, length(inf))
for (i in 1:5) {
  te <- k5 == i
  cv <- cv.glmnet(P$X[inf[!te], , drop = FALSE], P$d$age[inf[!te]], alpha = .5,
                  foldid = FF(sum(!te)), standardize = TRUE)
  QR[te] <- as.numeric(predict(cv, P$X[inf[te], , drop = FALSE], s = "lambda.min"))
}
RAND_MAE <- mean(abs(QR - P$d$age[inf]))
rc <- sapply(FOLDS, function(f) { i <- P$d$cohort[inf] == f
             if (sum(i) >= 3) cor(QR[i], P$d$age[inf][i]) else NA })
RAND_P <- pool_r(rc, LC$n)
say("\nLOCO  MAE %.3f (null %.3f) pooled r %.3f [%.3f, %.3f]\n",
    LOCO_MAE, LOCO_NULL, LOCO_P["r"], LOCO_P["lo"], LOCO_P["hi"])
say("RAND  MAE %.3f              pooled r %.3f [%.3f, %.3f]\n",
    RAND_MAE, RAND_P["r"], RAND_P["lo"], RAND_P["hi"])
say("gap   MAE %+.3f years, pooled r %+.3f\n", LOCO_MAE - RAND_MAE,
    RAND_P["r"] - LOCO_P["r"])

# --------------------------------------------------------------------------
# FIGURE 1  curation cascade
# --------------------------------------------------------------------------
tr_runs <- sm$run_accession[sm$class == "train"]
at <- aud[aud$run_accession %in% tr_runs, ]
st <- table(at$status)
gv <- function(x) if (x %in% names(st)) as.integer(st[[x]]) else 0L
n_harv <- nrow(aud); n_mat <- nrow(G); n_tr <- length(tr_runs)
n_dis <- gv("disease"); n_exc <- gv("exclude"); n_unr <- gv("unresolved")
n_tri <- gv("triad"); n_hA <- gv("healthy"); n_hB <- gv("healthy_B")
n_fin <- nrow(P$d); k_fin <- length(unique(P$d$cohort))
say("\ncascade: harvest %d | matrix %d | labelled healthy %d\n", n_harv, n_mat, n_tr)
say("  disease %d | excluded cohorts %d | unresolved %d | TRIAD %d | A %d | B %d\n",
    n_dis, n_exc, n_unr, n_tri, n_hA, n_hB)
say("  analysed %d in %d studies\n", n_fin, k_fin)

pdf("reanalysis/figures/Fig1_curation_cascade.pdf", width = W2, height = 105 * MM)
par(mar = c(3.2, 0.4, 1.6, 0.4), xpd = NA)
steps <- list(
  c(lab = "Harvested from public archives",      n = n_harv, type = "keep"),
  c(lab = "Passed 16S processing",               n = n_mat,  type = "keep"),
  c(lab = "Labelled healthy in the original partition", n = n_tr, type = "keep"),
  c(lab = "Verified diagnosis in deposited metadata",   n = -n_dis, type = "cut"),
  c(lab = "Study provides no per-sample health field",  n = -n_exc, type = "cut"),
  c(lab = "Health status unresolved",            n = -n_unr, type = "cut"),
  c(lab = "Health status not verifiable (TRIAD)",n = -n_tri, type = "cut"),
  c(lab = "Verified healthy adults analysed",    n = n_fin,  type = "final"))
nn2 <- sapply(steps, function(s) as.numeric(s["n"]))
lab <- sapply(steps, function(s) s["lab"]); ty <- sapply(steps, function(s) s["type"])
run <- c(n_harv, n_mat, n_tr, n_tr - n_dis, n_tr - n_dis - n_exc,
         n_tr - n_dis - n_exc - n_unr, n_tr - n_dis - n_exc - n_unr - n_tri, n_fin)
ny <- length(steps); yy <- rev(seq_len(ny))
plot(NA, xlim = c(0, n_harv * 1.02), ylim = c(0.4, ny + 0.9), axes = FALSE,
     xlab = "", ylab = "")
for (i in seq_len(ny)) {
  col <- switch(ty[i], keep = PAL["grey"], cut = PAL["rand"], final = PAL["loco"])
  x0 <- if (ty[i] == "cut") run[i] else 0
  x1 <- if (ty[i] == "cut") run[i - 1] else run[i]
  rect(min(x0, x1), yy[i] - 0.32, max(x0, x1), yy[i] + 0.32, col = col, border = NA)
  txt <- if (ty[i] == "cut") sprintf("-%s", format(-nn2[i], big.mark = ","))
         else format(nn2[i], big.mark = ",")
  text(max(x0, x1) + n_harv * 0.012, yy[i], txt, adj = 0, cex = 0.72,
       font = if (ty[i] == "final") 2 else 1)
  text(0, yy[i] + 0.52, lab[i], adj = 0, cex = 0.72,
       font = if (ty[i] == "final") 2 else 1)
}
axis(1, at = pretty(c(0, n_harv)), labels = format(pretty(c(0, n_harv)), big.mark = ","),
     cex.axis = 0.7, tcl = -0.25, mgp = c(2, 0.4, 0))
mtext("Salivary 16S rRNA samples", side = 1, line = 1.7, cex = 0.78)
text(n_harv, ny + 0.8, sprintf("44 studies at harvest, %d studies analysed", k_fin),
     adj = 1, cex = 0.72, font = 3)
dev.off()

# --------------------------------------------------------------------------
# FIGURE 2  the dissociation
# --------------------------------------------------------------------------
ILL <- intersect(c("SOUTHKORE_13236", "JAPAN_17623"), FOLDS)
if (length(ILL) < 2) {
  # pick the fold with the best r and worst MAE gain, and the fold with the
  # opposite profile, so the panel still makes the point
  gain <- (LC$nullMAE - LC$MAE) / LC$nullMAE
  ILL <- c(LC$cohort[which.max(rank(LC$r) - rank(gain))],
           LC$cohort[which.max(rank(gain) - rank(LC$r))])
  say("named illustrative cohorts unavailable; using %s and %s\n", ILL[1], ILL[2])
}
pdf("reanalysis/figures/Fig2_dissociation.pdf", width = W2, height = 78 * MM)
layout(matrix(1:4, nrow = 1), widths = c(1, 1, 1, 1))
par(mar = c(3.4, 3.6, 2.2, 0.8), mgp = c(2.1, 0.5, 0), tcl = -0.25, cex.axis = 0.72,
    cex.lab = 0.78)
# a  MAE
bp <- barplot(c(LOCO_MAE, RAND_MAE), names.arg = c("LOCO", "random\n5-fold"),
              col = c(PAL["loco"], PAL["rand"]), border = NA, ylim = c(0, 16),
              ylab = "Mean absolute error (years)")
abline(h = LOCO_NULL, lty = 2, col = PAL["neutral"])
text(bp[1], LOCO_NULL + 0.45, "null", cex = 0.66, col = PAL["neutral"], adj = 0.5)
text(bp, c(LOCO_MAE, RAND_MAE) - 1.1, sprintf("%.1f", c(LOCO_MAE, RAND_MAE)),
     col = "white", cex = 0.76, font = 2)
arrows(mean(bp), RAND_MAE, mean(bp), LOCO_MAE, code = 3, length = 0.03, lwd = 1.1)
text(mean(bp), mean(c(LOCO_MAE, RAND_MAE)), sprintf(" %.1f y", LOCO_MAE - RAND_MAE),
     adj = 0, cex = 0.72, font = 2)
mtext("a", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
# b  within-cohort r
plot(NA, xlim = c(0.6, 2.4), ylim = c(0, 0.55), axes = FALSE, xlab = "",
     ylab = "Within-cohort correlation")
axis(2); axis(1, at = 1:2, labels = c("LOCO", "random 5-fold"), lwd = 0)
for (j in 1:2) {
  v <- if (j == 1) LOCO_P else RAND_P
  cl <- if (j == 1) PAL["loco"] else PAL["rand"]
  segments(j, v["lo"], j, v["hi"], lwd = 1.6, col = cl)
  points(j, v["r"], pch = 19, cex = 1.5, col = cl)
  text(j + 0.16, v["r"], sprintf("%.3f", v["r"]), adj = 0, cex = 0.74)
}
text(1.5, 0.52, sprintf("difference %+.3f", RAND_P["r"] - LOCO_P["r"]),
     cex = 0.74, font = 2)
mtext("b", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
# c, d  the two illustrative cohorts
for (f in ILL) {
  i <- P$d$cohort == f; a <- P$d$age[i]; p <- PR[i]
  rr <- cor(p, a); mm <- mean(abs(p - a)); nu <- LC$nullMAE[LC$cohort == f]
  lim <- range(c(a, p)) + c(-3, 3)
  plot(a, p, pch = 21, bg = rgb(31/255, 78/255, 121/255, 0.45),
       col = NA, cex = 0.8, xlim = lim, ylim = lim,
       xlab = "Chronological age (years)", ylab = "Predicted age (years)")
  abline(0, 1, lty = 3, col = PAL["neutral"])
  abline(lm(p ~ a), col = PAL["acc"], lwd = 1.6)
  # The cohort name is wider than this panel, so it goes in the top margin and
  # the statistics are split into short lines that fit.
  mtext(sprintf("%s, n = %d", f, sum(i)), side = 3, line = 0.1, cex = 0.58,
        adj = 0, at = par("usr")[1], col = PAL["neutral"])
  legend("topleft", bty = "n", cex = 0.64, y.intersp = 1.05,
         legend = c(sprintf("r = %.3f", rr), sprintf("MAE %.1f y", mm),
                    sprintf("null %.1f y", nu)))
  mtext(if (f == ILL[1]) "c" else "d", side = 3, line = 0.8, at = par("usr")[1],
        cex = 0.95, font = 2, adj = 0)
  say("\nFig2 %s: n %d, r %.3f, MAE %.2f, null %.2f\n", f, sum(i), rr, mm, nu)
}
dev.off()

# --------------------------------------------------------------------------
# FIGURE 3  the signature
# --------------------------------------------------------------------------
assoc <- function(P) {
  d <- P$d; Z <- P$Z; ch <- unique(d$cohort)
  ch <- ch[sapply(ch, function(c0) { i <- d$cohort == c0
    sum(i) >= MIN_ASSOC_N && diff(range(d$age[i])) >= MIN_ASSOC_SPAN })]
  B <- V <- matrix(NA_real_, length(ch), ncol(Z), dimnames = list(ch, colnames(Z)))
  for (c0 in ch) { i <- d$cohort == c0; n <- sum(i); sa <- sd(d$age[i])
    rr <- suppressWarnings(as.numeric(cor(Z[i, , drop = FALSE], d$age[i])))
    rr[!is.finite(rr)] <- NA
    B[c0, ] <- rr / sa; V[c0, ] <- ((1 - rr^2) / (n - 2)) / sa^2 }
  list(B = B, V = V, cohorts = ch)
}
pool1 <- function(b, v) {
  ok <- is.finite(b) & is.finite(v) & v > 0; b <- b[ok]; v <- v[ok]; k <- length(b)
  if (k < 3) return(c(beta = NA, lo = NA, hi = NA, p = NA, k = k))
  w <- 1 / v; sw <- sum(w); bf <- sum(w * b) / sw
  Q <- sum(w * (b - bf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); br <- sum(w2 * b) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(beta = br, lo = br - 1.96 * sr, hi = br + 1.96 * sr,
    p = 2 * pnorm(-abs(br / sr)), k = k)
}
A <- assoc(P)
PLL <- t(sapply(colnames(A$B), function(g) pool1(A$B[, g], A$V[, g])))
PLL <- as.data.frame(PLL); PLL$genus <- rownames(PLL)
PLL$fdr <- p.adjust(PLL$p, "BH")
SIG <- PLL[is.finite(PLL$fdr) & PLL$fdr < 0.05, ]
# leave-one-cohort-out sign concordance
SIG$conc <- sapply(SIG$genus, function(g) {
  hit <- 0; tot <- 0
  for (c0 in rownames(A$B)) {
    bi <- A$B[c0, g]; if (!is.finite(bi)) next
    pl <- pool1(A$B[rownames(A$B) != c0, g], A$V[rownames(A$B) != c0, g])
    if (!is.finite(pl["beta"])) next
    tot <- tot + 1; hit <- hit + (sign(bi) == sign(pl["beta"])) }
  hit })
SIG$ncoh <- length(rownames(A$B))
SIG$conc_p <- mapply(function(h, n) binom.test(h, n, 0.5)$p.value, SIG$conc, SIG$ncoh)
SIG <- SIG[order(SIG$beta), ]
say("\nFig3, %d genera at FDR<0.05 on %d cohorts\n", nrow(SIG), nrow(A$B))
print(data.frame(genus = SIG$genus, beta = signif(SIG$beta, 3), k = SIG$k,
                 fdr = signif(SIG$fdr, 3),
                 conc = sprintf("%d/%d", SIG$conc, SIG$ncoh),
                 conc_p = signif(SIG$conc_p, 3)), row.names = FALSE)

pdf("reanalysis/figures/Fig3_signature.pdf", width = W2, height = 118 * MM)
# Bottom margin deepened from 3.4 to 6.2 lines so the legend clears both the
# tick labels and the axis title; at 3.4 it printed on top of them.
par(mar = c(6.2, 11.5, 1.8, 7.2), mgp = c(2.1, 0.5, 0), tcl = -0.25,
    cex.axis = 0.72, xpd = NA)
yv <- seq_len(nrow(SIG))
xr <- range(c(SIG$lo, SIG$hi, as.numeric(A$B[, SIG$genus])), na.rm = TRUE)
xr <- c(max(xr[1], -0.06), min(xr[2], 0.06))
# Headroom for the two-line column header. At +0.6 it was centred barely above
# the first row and "agreeing" printed over that row's count.
plot(NA, xlim = xr, ylim = c(0.4, nrow(SIG) + 1.9), axes = FALSE, xlab = "", ylab = "")
abline(v = 0, col = PAL["neutral"], lty = 2)
for (j in yv) {
  g <- SIG$genus[j]
  pts <- as.numeric(A$B[, g]); pts <- pts[is.finite(pts)]
  points(pmin(pmax(pts, xr[1]), xr[2]), rep(j, length(pts)) + runif(length(pts), -.17, .17),
         pch = 16, cex = 0.42, col = rgb(0, 0, 0, 0.22))
  cl <- if (SIG$beta[j] < 0) PAL["down"] else PAL["up"]
  segments(SIG$lo[j], j, SIG$hi[j], j, lwd = 1.8, col = cl)
  points(SIG$beta[j], j, pch = 23, bg = cl, col = "white", cex = 1.15, lwd = 0.7)
}
axis(1, cex.axis = 0.72); axis(2, at = yv, labels = SIG$genus, las = 1, lwd = 0,
                               cex.axis = 0.72, font = 3)
mtext("Change in abundance (SD) per year of age", side = 1, line = 1.8, cex = 0.78)
st2 <- function(p) if (p < 1e-4) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
text(xr[2] + diff(xr) * 0.06, nrow(SIG) + 1.45, "cohorts\nagreeing", adj = 0, cex = 0.68, font = 2)
for (j in yv)
  text(xr[2] + diff(xr) * 0.06, j, sprintf("%d/%d %s", SIG$conc[j], SIG$ncoh[j],
       st2(SIG$conc_p[j])), adj = 0, cex = 0.7)
legend("bottomleft", bty = "n", cex = 0.66, inset = c(0, -0.24), horiz = TRUE,
       legend = c("decreases with age", "increases with age", "individual cohort"),
       pch = c(23, 23, 16), pt.bg = c(PAL["down"], PAL["up"], NA),
       col = c(PAL["down"], PAL["up"], rgb(0, 0, 0, 0.3)))
dev.off()

# --------------------------------------------------------------------------
# FIGURE 4  validation
# --------------------------------------------------------------------------
pdf("reanalysis/figures/Fig4_validation.pdf", width = W2, height = 72 * MM)
layout(matrix(1:3, nrow = 1))
par(mar = c(3.4, 3.6, 2.2, 0.8), mgp = c(2.1, 0.5, 0), tcl = -0.25, cex.axis = 0.72,
    cex.lab = 0.78)
# a  permutation null
nullv <- if (!is.null(S10) && !is.null(S10$null_full)) S10$null_full$pooled else NULL
if (!is.null(nullv) && sum(is.finite(nullv)) > 20) {
  nv <- nullv[is.finite(nullv)]
  # Headroom above the tallest bar holds the annotation. Printed beside the
  # observed line it ran off the right edge, because only 0.074 of the x range
  # lies to the right of 0.326.
  hh <- hist(nv, breaks = 22, plot = FALSE)
  hist(nv, breaks = 22, col = PAL["grey"], border = "white", xlim = c(-0.15, 0.40),
       ylim = c(0, max(hh$counts) * 1.52),
       main = "", xlab = "Pooled within-cohort correlation", ylab = "Permutations")
  abline(v = LOCO_P["r"], col = PAL["rand"], lwd = 2)
  nhit <- sum(nv >= LOCO_P["r"])
  legend("topleft", bty = "n", cex = 0.64, text.col = PAL["rand"], text.font = c(2, 1, 1),
         legend = c(sprintf("observed %.3f", LOCO_P["r"]),
                    sprintf("%d of %d draws", nhit, length(nv)),
                    sprintf("P = %.4f", (1 + nhit) / (1 + length(nv)))))
  say("\nFig4a null: n %d, mean %+.3f, sd %.3f, max %+.3f\n",
      length(nv), mean(nv), sd(nv), max(nv))
} else { plot.new(); text(.5, .5, "step10 null not found", cex = .8) }
mtext("a", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
# b  cross-region transfer
rg <- if (!is.null(S9)) grep("^region_", names(S9), value = TRUE) else character(0)
if (length(rg)) {
  rv <- sapply(rg, function(z) S9[[z]]$pooled["r"])
  rn <- sapply(rg, function(z) S9[[z]]$n)
  nm <- sub("^region_", "", rg)
  keep <- is.finite(rv); rv <- rv[keep]; rn <- rn[keep]; nm <- nm[keep]
  bp <- barplot(rv, names.arg = nm, col = PAL["loco"], border = NA,
                ylim = c(0, max(0.45, max(rv) * 1.3)),
                ylab = "Within-cohort correlation", xlab = "Amplicon region held out")
  abline(h = LOCO_P["r"], lty = 2, col = PAL["rand"])
  # The full-corpus reference line passes through any label that happens to sit
  # at its height, as it did for V4. A white panel behind each label masks the
  # line locally so both stay readable.
  for (k in seq_along(bp)) {
    yk <- rv[k] + 0.030
    wk <- max(strwidth(sprintf("%.2f", rv[k]), cex = 0.64),
              strwidth(sprintf("n=%d", rn[k]), cex = 0.64)) / 2 * 1.30
    hk <- strheight("Ag", cex = 0.64) * 1.45
    rect(bp[k] - wk, yk - hk, bp[k] + wk, yk + hk, col = "white", border = NA)
    text(bp[k], yk, sprintf("%.2f\nn=%d", rv[k], rn[k]), cex = 0.64)
  }
  # At the right edge this label landed on the V4 bar's own annotation, which
  # sits at the same height. Moved to the left edge, clear of every bar label.
  text(par("usr")[1] + diff(par("usr")[1:2]) * 0.02, LOCO_P["r"] + 0.016,
       "full corpus", adj = 0, cex = 0.64, col = PAL["rand"])
  say("Fig4b regions: %s\n", paste(sprintf("%s %.3f (n=%d)", nm, rv, rn), collapse = " | "))
} else { plot.new(); text(.5, .5, "step9 region results not found", cex = .8) }
mtext("b", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
# c  curation attenuation
AT <- if (!is.null(S9)) S9$attenuation else NULL
if (!is.null(AT) && nrow(AT) > 20) {
  x <- abs(AT$r_matched); y <- abs(AT$r_curated); hi <- y > 0.05
  lim <- c(0, max(c(x, y), na.rm = TRUE) * 1.05)
  plot(x, y, pch = 21, bg = ifelse(hi, PAL["loco"], rgb(0, 0, 0, 0.14)), col = NA,
       cex = ifelse(hi, 0.85, 0.6), xlim = lim, ylim = lim,
       xlab = "Uncurated, precision matched  | r |", ylab = "Curated  | r |")
  abline(0, 1, lty = 2, col = PAL["neutral"])
  legend("topleft", bty = "n", cex = 0.68,
         legend = c(sprintf("%d genera", nrow(AT)),
                    sprintf("%d of %d above the line", sum(y > x, na.rm = TRUE), nrow(AT)),
                    sprintf("mean ratio %.2f", mean(y, na.rm = TRUE) / mean(x, na.rm = TRUE))))
  say("Fig4c: %d genera, %d above the line, ratio %.3f\n", nrow(AT),
      sum(y > x, na.rm = TRUE), mean(y, na.rm = TRUE) / mean(x, na.rm = TRUE))
} else { plot.new(); text(.5, .5, "step9 attenuation table not found", cex = .8) }
mtext("c", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
dev.off()

# --------------------------------------------------------------------------
# FIGURE 5  the limits
# --------------------------------------------------------------------------
pdf("reanalysis/figures/Fig5_limits.pdf", width = W2, height = 80 * MM)
layout(matrix(1:2, nrow = 1))
par(mar = c(3.6, 3.8, 2.2, 1.0), mgp = c(2.2, 0.5, 0), tcl = -0.25, cex.axis = 0.72,
    cex.lab = 0.78)
# a  accuracy against the cohort's age spread
cr <- cor(LC$age_sd, LC$r, use = "complete.obs")
plot(LC$age_sd, LC$r, pch = 21, bg = PAL["loco"], col = "white",
     cex = 0.7 + 1.5 * sqrt(LC$n / max(LC$n)), xlab = "Age SD within cohort (years)",
     ylab = "Within-cohort correlation")
abline(h = 0, lty = 3, col = PAL["neutral"]); abline(lm(r ~ age_sd, LC),
       col = PAL["acc"], lwd = 1.6)
legend("topleft", bty = "n", cex = 0.72, legend = sprintf("r = %.3f", cr))
mtext("a", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
say("\nFig5a: cor(age_sd, r) = %.3f over %d cohorts\n", cr, nrow(LC))
# b  the 30-70 restriction against attenuation expectation
CM <- if (!is.null(S10)) S10$attenuation else NULL
if (!is.null(CM) && nrow(CM) > 2) {
  lim <- range(c(CM$r_expected, CM$r_observed), na.rm = TRUE) + c(-0.06, 0.06)
  plot(CM$r_expected, CM$r_observed, pch = 21, bg = PAL["loco"], col = "white",
       cex = 1.1, xlim = lim, ylim = lim,
       xlab = "Expected under range restriction alone",
       ylab = "Observed, ages 30 to 70")
  abline(0, 1, lty = 2, col = PAL["neutral"])
  abline(h = 0, v = 0, lty = 3, col = PAL["grey"])
  o <- pool_r(CM$r_observed, CM$n_30); e <- pool_r(CM$r_expected, CM$n_30)
  legend("topleft", bty = "n", cex = 0.68,
         legend = c(sprintf("pooled observed %.3f", o["r"]),
                    sprintf("pooled expected %.3f", e["r"]),
                    sprintf("%d of %d below the line", sum(CM$r_observed < CM$r_expected,
                            na.rm = TRUE), nrow(CM))))
  say("Fig5b: pooled observed %.3f, expected %.3f, below line %d of %d\n",
      o["r"], e["r"], sum(CM$r_observed < CM$r_expected, na.rm = TRUE), nrow(CM))
} else { plot.new(); text(.5, .5, "step10 attenuation table not found", cex = .8) }
mtext("b", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
dev.off()

# --------------------------------------------------------------------------
# TABLE 1  the corpus
# --------------------------------------------------------------------------
j <- match(P$d$run, sm$run_accession); k <- match(P$d$run, aud$run_accession)
T1 <- do.call(rbind, lapply(split(seq_len(nrow(P$d)), P$d$cohort), function(ix) {
  ev <- aud$health_evidence[k[ix]]; ev <- ev[!is.na(ev) & ev != ""]
  gr <- aud$grade[k[ix]];           gr <- gr[!is.na(gr) & gr != ""]
  rgn <- sm$region[j[ix]];          rgn <- rgn[!is.na(rgn) & rgn != ""]
  rt  <- sm$route[j[ix]];           rt  <- rt[!is.na(rt) & rt != ""]
  md <- function(v) if (!length(v)) "" else names(sort(table(v), decreasing = TRUE))[1]
  data.frame(cohort_id = P$d$cohort[ix[1]], n = length(ix),
             age_median = round(median(P$d$age[ix]), 1),
             age_min = round(min(P$d$age[ix]), 1), age_max = round(max(P$d$age[ix]), 1),
             age_sd = round(sd(P$d$age[ix]), 1),
             amplicon_region = md(rgn), read_layout = md(rt),
             evidence_grade = md(gr),
             health_evidence_field = md(ev),
             test_fold = if (P$d$cohort[ix[1]] %in% FOLDS) "yes" else "no",
             stringsAsFactors = FALSE) }))
T1 <- T1[order(-T1$n), ]
write.csv(T1, "reanalysis/figures/Table1_corpus.csv", row.names = FALSE)
say("\nTable 1: %d studies, %d samples, %d serving as test folds\n",
    nrow(T1), sum(T1$n), sum(T1$test_fold == "yes"))
print(T1[, c("cohort_id","n","age_median","age_min","age_max","amplicon_region",
             "evidence_grade","test_fold")], row.names = FALSE)

say("\nwrote five PDFs and Table1_corpus.csv to reanalysis/figures/\n")
sink()
