# --------------------------------------------------------------------------
# Paper 1, revision round 8: Major 2 second half, and Question 3.
#
# The manuscript reports pooled within-cohort correlations of 0.326 under
# leave-one-cohort-out and 0.324 under random folds, a difference of -0.001,
# and says random allocation "buys no additional ability to distinguish
# individuals". The reviewer's objection is correct and narrow: two numbers
# being close is not evidence that they are equivalent. Absence of a detected
# difference is not evidence of absence without a stated margin and an
# interval for the difference.
#
# This script supplies both. The two designs are refitted on the same 17
# evaluable studies so the comparison is paired, and the difference is
# bootstrapped over STUDIES, not samples, because studies are the unit that
# varies and the two correlations within a study come from the same samples
# and are therefore positively dependent. Resampling studies handles that
# dependence without having to model it.
#
# EQUIVALENCE MARGIN, FIXED HERE BEFORE THE SCRIPT IS RUN: delta r = 0.05.
#
#   Justification, so it is not chosen to suit the answer. The reported 95%
#   confidence interval on the correlation itself spans 0.183 to 0.454, a
#   half-width of about 0.135. A margin of 0.05 is roughly a third of that,
#   so it is well inside the precision of either estimate, and a difference
#   in within-study discrimination of less than 0.05 in correlation could not
#   change any use of such a model. Choosing a margin larger than the
#   half-width of the estimate would make equivalence trivial, and choosing
#   one much smaller would make it unachievable at any realistic study count.
#
# The conclusion is read as follows, also fixed in advance:
#   - 95% CI for the difference entirely inside +/- 0.05
#       -> equivalence demonstrated at that margin. The manuscript may say
#          the two are equivalent, stating the margin.
#   - CI contains 0 but extends beyond +/- 0.05
#       -> no difference detected, equivalence NOT demonstrated. The
#          manuscript must say only that no difference was detected and give
#          the interval, dropping the word unchanged.
#   - CI excludes 0
#       -> a real difference exists and its direction must be reported, even
#          if it is small, and the central claim reworded accordingly.
#
# Also reported, for completeness: the smallest symmetric margin the data
# would support, which is just the larger absolute CI bound. That is
# descriptive and does not replace the pre-stated margin above.
#
# Writes: reanalysis/results/revision8_summary.txt
#         reanalysis/results/revision8.rds
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision8_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }
suppressMessages({library(glmnet)})

MARGIN <- 0.05          # pre-stated equivalence margin, see header
NBOOT  <- 4000

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
N_MIN <- 20; SPAN_MIN <- 20

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]
d0 <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
d  <- data.frame(run = d0$run_accession, age = suppressWarnings(as.numeric(d0$age)),
                 cohort = d0$cohort_id, stringsAsFactors = FALSE)
d  <- d[!is.na(d$age) & d$age > 0 & d$run %in% rownames(G), , drop = FALSE]
d  <- d[!duplicated(d$run), , drop = FALSE]
M  <- G[d$run, , drop = FALSE]
K  <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
X  <- clr(M[, K, drop = FALSE])

ag <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
EV <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
say("corpus %d samples, %d cohorts | evaluable %d cohorts\n\n", nrow(d), length(unique(d$cohort)), length(EV))

# ---- leave-one-cohort-out, per evaluable study ------------------------
r_loco <- n_c <- setNames(rep(NA_real_, length(EV)), EV)
for (f in EV) {
  te <- d$cohort == f; tr <- which(!te)
  cv <- cv.glmnet(X[tr, , drop = FALSE], d$age[tr], alpha = 0.5,
                  foldid = FF(length(tr)), standardize = TRUE)
  p  <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
  r_loco[f] <- suppressWarnings(cor(p, d$age[te])); n_c[f] <- sum(te)
}

# ---- random five-fold on the evaluable rows, same samples -------------
inf <- which(d$cohort %in% EV)
dd  <- d[inf, , drop = FALSE]; XX <- X[inf, , drop = FALSE]
k   <- FF(nrow(dd)); pr <- numeric(nrow(dd))
for (i in 1:5) {
  te <- k == i
  cv <- cv.glmnet(XX[!te, , drop = FALSE], dd$age[!te], alpha = 0.5,
                  foldid = FF(sum(!te)), standardize = TRUE)
  pr[te] <- as.numeric(predict(cv, XX[te, , drop = FALSE], s = "lambda.min"))
}
r_rand <- setNames(vapply(EV, function(c0) {
  i <- dd$cohort == c0; suppressWarnings(cor(pr[i], dd$age[i])) }, numeric(1)), EV)

# ---- random-effects pooling on Fisher z -------------------------------
pool_z <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; kk <- length(r)
  if (kk < 3) return(c(z = NA, se = NA, r = NA))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (kk - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zr <- sum(w2 * z) / sum(w2)
  c(z = zr, se = sqrt(1 / sum(w2)), r = tanh(zr))
}
PL <- pool_z(r_loco, n_c); PR <- pool_z(r_rand, n_c)
say("pooled within-cohort correlation\n")
say("  leave-one-cohort-out : %.4f   (manuscript 0.326)\n", PL["r"])
say("  random five-fold     : %.4f   (manuscript 0.324)\n", PR["r"])
say("  difference, r scale  : %+.4f\n\n", PR["r"] - PL["r"])

# ---- bootstrap over studies -------------------------------------------
dif <- numeric(NBOOT)
for (b in seq_len(NBOOT)) {
  s <- sample(EV, length(EV), replace = TRUE)
  a <- pool_z(r_rand[s], n_c[s]); c2 <- pool_z(r_loco[s], n_c[s])
  dif[b] <- if (is.finite(a["r"]) && is.finite(c2["r"])) a["r"] - c2["r"] else NA
}
dif <- dif[is.finite(dif)]
ci  <- quantile(dif, c(0.025, 0.975))
say("bootstrap over the %d studies, %d resamples\n", length(EV), length(dif))
say("  difference random minus leave-one-cohort-out : %+.4f\n", mean(dif))
say("  95%% CI                                       : %+.4f to %+.4f\n", ci[1], ci[2])
say("  CI half-width                                : %.4f\n\n", (ci[2] - ci[1]) / 2)

# ---- equivalence at the pre-stated margin -----------------------------
inside <- (ci[1] > -MARGIN) && (ci[2] < MARGIN)
excl0  <- (ci[1] > 0) || (ci[2] < 0)
say("EQUIVALENCE TEST at the pre-stated margin of %.2f\n", MARGIN)
say("  CI excludes zero                 : %s\n", if (excl0) "YES" else "no")
say("  CI lies entirely within +/- %.2f  : %s\n", MARGIN, if (inside) "YES" else "no")
say("  smallest symmetric margin the data support : %.4f\n", max(abs(ci)))
say("\n  VERDICT (per the rule fixed in the header):\n")
if (excl0) {
  say("  A real difference exists. Report its direction and size and reword\n")
  say("  the central claim; 'unchanged' is not available.\n")
} else if (inside) {
  say("  Equivalence demonstrated at delta r = %.2f. The manuscript may call\n", MARGIN)
  say("  the two designs equivalent in within-study discrimination, stating\n")
  say("  this margin and this interval.\n")
} else {
  say("  No difference detected, but equivalence NOT demonstrated at %.2f.\n", MARGIN)
  say("  The manuscript must say only that no difference was detected, give\n")
  say("  the interval, and drop the word 'unchanged'. The honest ceiling is\n")
  say("  the smallest margin printed above.\n")
}

# ---- distribution-free paired check ----------------------------------
dz <- atanh(pmin(pmax(r_rand, -0.999), 0.999)) - atanh(pmin(pmax(r_loco, -0.999), 0.999))
w  <- suppressWarnings(wilcox.test(dz, mu = 0))
say("\npaired per-study check, Fisher z differences across %d studies\n", length(dz))
say("  median difference : %+.4f\n", median(dz, na.rm = TRUE))
say("  studies favouring random folds : %d of %d\n", sum(dz > 0, na.rm = TRUE), sum(is.finite(dz)))
say("  Wilcoxon signed-rank P : %.3f\n", w$p.value)

say("\nper-study correlations\n")
P <- data.frame(study = EV, n = as.integer(n_c), r_loco = round(r_loco, 3),
                r_rand = round(r_rand, 3), diff = round(r_rand - r_loco, 3))
print(P[order(-P$n), ], row.names = FALSE)

saveRDS(list(margin = MARGIN, r_loco = r_loco, r_rand = r_rand, n = n_c,
             pooled_loco = PL, pooled_rand = PR, boot_ci = ci, boot = dif,
             equivalent = inside, excludes_zero = excl0, wilcox_p = w$p.value),
        "reanalysis/results/revision8.rds")
say("\nelapsed %.1f minutes\nwrote revision8_summary.txt and revision8.rds\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
