# --------------------------------------------------------------------------
# Paper 1, revision round 26: calibrated per-genus significance for the
# directional reproducibility, replacing the descriptive binomial.
#
# WHY THIS EXISTS. Figure 3's right-hand column currently carries asterisks
# from binom.test on the leave-one-cohort-out sign concordance. Those are not
# significance: the binomial assumes the 21 study directions are independent
# draws, and they are not, because every one of them is compared against a
# pooled estimate built from the other twenty. The manuscript says so and the
# reviewer asked for the marks to be labelled descriptive. The better answer
# is to compute a value that is not descriptive.
#
# WHAT THIS COMPUTES. For each genus the whole quantity is recomputed under
# 500 permutations of age within study. Permuting inside a study destroys any
# age signal while preserving sample size, age distribution, study membership
# and every compositional constraint, so the concordance counts produced that
# way are the null distribution of this exact statistic under this exact
# dependence structure. The per-genus P is the share of permutations reaching
# the observed count, and those P values are then corrected across genera.
#
# WHAT IT DOES NOT DO. The null is unconditional: it does not condition on
# the genus having first cleared the false discovery rate on the association.
# Selection and concordance both respond to real signal, so a value computed
# this way is anti-conservative for a genus chosen after looking. The
# calibrated procedure-level permutation reported in the text is the one that
# puts selection inside the null, and it stays the primary claim. This is an
# improvement on the binomial, not a replacement for that.
#
# Expect 3 to 6 minutes. Writes:
#   reanalysis/results/revision26_summary.txt
#   reanalysis/results/r26_genus_significance.csv   (read by the figure script)
# --------------------------------------------------------------------------

t0 <- Sys.time()
sink("reanalysis/results/revision26_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))
NPERM <- 500L
MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15
CT <- c("Variovorax", "Acinetobacter", "Stenotrophomonas", "Pseudomonas", "Ralstonia",
        "Sphingomonas", "Bradyrhizobium", "Methylobacterium", "Delftia", "Comamonas",
        "Burkholderia", "Cutibacterium", "Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }

R24 <- readRDS("reanalysis/results/r24_corpus.rds")
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
d <- R24$CORP[[R24$PRIMARY]]
say("round 26  calibrated per-genus concordance\nstarted %s\ncorpus %s, %d runs\n",
    format(t0), R24$PRIMARY, nrow(d))

# Features exactly as the figure builds them: centred log-ratio, then
# standardised within each study so a slope is in abundance SD per year.
M <- G[d$run, , drop = FALSE]
K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
X <- clr(M[, K, drop = FALSE]); Z <- X
for (c0 in unique(d$cohort)) {
  i <- d$cohort == c0
  if (sum(i) < 2) { Z[i, ] <- 0; next }
  s <- apply(X[i, , drop = FALSE], 2, stats::sd); m <- colMeans(X[i, , drop = FALSE])
  Zi <- sweep(sweep(X[i, , drop = FALSE], 2, m, "-"), 2, ifelse(s > 0, s, 1), "/")
  Zi[, s == 0] <- 0; Z[i, ] <- Zi
}
Z[!is.finite(Z)] <- 0
CH <- unique(d$cohort)
CH <- CH[vapply(CH, function(c0) { i <- d$cohort == c0
  sum(i) >= MIN_ASSOC_N && diff(range(d$age[i])) >= MIN_ASSOC_SPAN }, logical(1))]
IDX <- lapply(CH, function(c0) which(d$cohort == c0)); names(IDX) <- CH
say("studies contributing an estimate: %d; genera: %d\n\n", length(CH), length(K))

pool1 <- function(b, v) {
  ok <- is.finite(b) & is.finite(v) & v > 0; b <- b[ok]; v <- v[ok]; k <- length(b)
  if (k < 3) return(c(beta = NA_real_, p = NA_real_, k = k))
  w <- 1 / v; sw <- sum(w); bf <- sum(w * b) / sw
  Q <- sum(w * (b - bf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); br <- sum(w2 * b) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(beta = br, p = 2 * stats::pnorm(-abs(br / sr)), k = k)
}
# Per-study slope and its variance for every genus at once.
slopes <- function(ages) {
  B <- V <- matrix(NA_real_, length(CH), length(K), dimnames = list(CH, K))
  for (z in seq_along(CH)) {
    i <- IDX[[z]]; a <- ages[i]; n <- length(i); sa <- stats::sd(a)
    if (!is.finite(sa) || sa == 0) next
    rr <- suppressWarnings(as.numeric(stats::cor(Z[i, , drop = FALSE], a)))
    rr[!is.finite(rr)] <- NA
    B[z, ] <- rr / sa
    V[z, ] <- ((1 - rr^2) / (n - 2)) / sa^2
  }
  list(B = B, V = V)
}
concordance <- function(B, V, gi) {
  ok <- which(is.finite(B[, gi]) & is.finite(V[, gi]))
  if (length(ok) < 3) return(c(conc = NA_real_, k = length(ok)))
  hit <- 0L
  for (z in ok) {
    o <- setdiff(ok, z)
    pb <- pool1(B[o, gi], V[o, gi])[["beta"]]
    if (!is.finite(pb)) next
    hit <- hit + (sign(B[z, gi]) == sign(pb))
  }
  c(conc = hit, k = length(ok))
}

say("observed pass\n")
S0 <- slopes(d$age)
PO <- t(vapply(seq_along(K), function(j) pool1(S0$B[, j], S0$V[, j]), numeric(3)))
rownames(PO) <- K
q_assoc <- stats::p.adjust(PO[, "p"], method = "BH")
SEL <- K[is.finite(q_assoc) & q_assoc < 0.05]
say("  genera at a false discovery rate below 5%%: %d\n", length(SEL))
OBS <- t(vapply(SEL, function(g) concordance(S0$B, S0$V, match(g, K)), numeric(2)))
say("  concordance computed for all of them\n\n")

say("null, %d permutations of age within study\n", NPERM)
set.seed(21)
NUL <- matrix(NA_real_, NPERM, length(SEL), dimnames = list(NULL, SEL))
for (b in seq_len(NPERM)) {
  a2 <- d$age
  for (c0 in unique(d$cohort)) { i <- which(d$cohort == c0); a2[i] <- a2[i][sample.int(length(i))] }
  Sb <- slopes(a2)
  for (g in SEL) NUL[b, g] <- concordance(Sb$B, Sb$V, match(g, K))[["conc"]]
  if (b %% 100 == 0) say("    %d of %d, elapsed %.1f min\n", b, NPERM,
                         as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

p_perm <- vapply(SEL, function(g) {
  nn <- NUL[, g]; nn <- nn[is.finite(nn)]
  (1 + sum(nn >= OBS[g, "conc"])) / (1 + length(nn)) }, numeric(1))
q_perm <- stats::p.adjust(p_perm, method = "BH")
p_binom <- vapply(SEL, function(g)
  stats::binom.test(as.integer(OBS[g, "conc"]), as.integer(OBS[g, "k"]), 0.5)$p.value, numeric(1))

RES <- data.frame(genus = SEL,
                  beta = PO[SEL, "beta"],
                  q_association = q_assoc[SEL],
                  concordant = as.integer(OBS[, "conc"]),
                  of = as.integer(OBS[, "k"]),
                  null_median = apply(NUL, 2, stats::median, na.rm = TRUE),
                  null_max = apply(NUL, 2, max, na.rm = TRUE),
                  p_binomial_descriptive = p_binom,
                  p_permutation = p_perm,
                  q_permutation = q_perm,
                  stringsAsFactors = FALSE)
RES <- RES[order(RES$q_permutation, -RES$concordant), ]
say("\n")
print(RES, row.names = FALSE, digits = 3)
write.csv(RES, "reanalysis/results/r26_genus_significance.csv", row.names = FALSE)

# Aggregate statement. Per-genus correction leaves almost nothing, but the
# question of whether the set as a whole agrees more than chance is separate
# and worth answering on the same basis as the figure, rather than carrying
# round 24c's two-step binomial criterion, which used a different prevalence
# filter and is superseded by the calibrated per-genus values above.
obs_mean <- mean(as.numeric(OBS[, "conc"]), na.rm = TRUE)
null_mean <- rowMeans(NUL, na.rm = TRUE)
p_agg <- (1 + sum(null_mean >= obs_mean)) / (1 + length(null_mean))
say("\n  AGGREGATE, mean concordance across the %d selected genera\n", length(SEL))
say("    observed %.2f of %d studies\n", obs_mean, as.integer(OBS[1, "k"]))
say("    null mean %.2f, 95th percentile %.2f, maximum %.2f\n",
    mean(null_mean), stats::quantile(null_mean, 0.95), max(null_mean))
say("    permutation P = %.4f\n", p_agg)
say("    reading: %s\n", if (p_agg < 0.05)
  "the set agrees more than chance even though few members survive individually" else
  "the set as a whole is not distinguishable from chance")

say("\n  genera with a calibrated q below 0.05: %d (%s)\n",
    sum(RES$q_permutation < 0.05),
    paste(RES$genus[RES$q_permutation < 0.05], collapse = ", "))
say("  the naive binomial would have given %d at P < 0.05\n",
    sum(RES$p_binomial_descriptive < 0.05))
say("  genera where the two disagree: %s\n",
    paste(RES$genus[(RES$q_permutation < 0.05) != (RES$p_binomial_descriptive < 0.05)],
          collapse = ", "))
say("\nelapsed %.1f minutes\nwrote revision26_summary.txt and r26_genus_significance.csv\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
