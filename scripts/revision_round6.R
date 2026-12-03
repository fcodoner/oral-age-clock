# --------------------------------------------------------------------------
# Paper 1, revision round 6: Major 4 on the PUBLISHED parameterisation
#
# revision_round5.R calibrated a concordance procedure that found 11 genera,
# where the manuscript reports 6. The difference was mine: round 5 judged
# leave-one-cohort-out direction by the unweighted mean of the remaining
# cohorts' correlations, whereas step7_meta_signature.R pools with
# DerSimonian-Laird precision weights. This script uses step7's assoc() and
# pool_dl() verbatim, so the observed count should match the manuscript, and
# calibrates THAT procedure.
#
# The reviewer's objection, restated: for a given genus the leave-one-cohort-out
# expected directions are each estimated from an overlapping set of studies, so
# the per-cohort concordance outcomes are not independent Bernoulli trials and
# binom.test is not a valid null. The fix is to permute age within cohort and
# rerun the entire procedure, FDR selection included, so the null absorbs both
# the dependence and the selection.
#
# Two nulls are reported, because they answer different questions:
#   count null  how many genera clear selection and concordance under the null.
#               This is the family-level statement and it is the one to quote.
#   per-genus   the null distribution of the concordance count itself, so each
#               published genus gets a P value that does not assume independence.
#
# Writes: reanalysis/results/revision6_summary.txt
#         reanalysis/results/revision6.rds
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision6_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15     # step7 settings, unchanged
FDR_CUT     <- 0.05                          # selection threshold for the signature taxa
NPERM       <- 500

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]
d0 <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv",
                 stringsAsFactors = FALSE)
D <- data.frame(run = d0$run_accession, age = suppressWarnings(as.numeric(d0$age)),
                cohort = d0$cohort_id, stringsAsFactors = FALSE)

# ---- step7 prep(), verbatim -------------------------------------------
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
# ---- step7 assoc(), with vapply instead of sapply ---------------------
assoc <- function(P, age = NULL) {
  d <- P$d; Z <- P$Z; if (is.null(age)) age <- d$age
  ch <- unique(d$cohort)
  ch <- ch[vapply(ch, function(c0) {
    i <- d$cohort == c0
    sum(i) >= MIN_ASSOC_N && diff(range(age[i])) >= MIN_ASSOC_SPAN }, logical(1))]
  if (!length(ch)) return(NULL)
  B <- V <- matrix(NA_real_, length(ch), ncol(Z), dimnames = list(ch, colnames(Z)))
  for (c0 in ch) {
    i <- d$cohort == c0; n <- sum(i); sa <- sd(age[i])
    rr <- suppressWarnings(as.numeric(cor(Z[i, , drop = FALSE], age[i])))
    rr[!is.finite(rr)] <- NA
    B[c0, ] <- rr / sa
    V[c0, ] <- ((1 - rr^2) / (n - 2)) / sa^2
  }
  list(B = B, V = V, cohorts = ch)
}
# ---- step7 pool_dl(), verbatim ----------------------------------------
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
    w <- 1 / v; sw <- sum(w); bf <- sum(w * b) / sw
    Q <- sum(w * (b - bf)^2); cc <- sw - sum(w^2) / sw
    t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
    w2 <- 1 / (v + t2); br <- sum(w2 * b) / sum(w2); sr <- sqrt(1 / sum(w2))
    out$k[j] <- k; out$beta[j] <- br; out$se[j] <- sr
    out$z[j] <- br / sr; out$p[j] <- 2 * pnorm(-abs(br / sr))
    out$I2[j] <- max(0, 100 * (Q - (k - 1)) / Q); out$tau2[j] <- t2
  }
  out$fdr <- p.adjust(out$p, "BH")
  out
}

# ---- the published procedure, as one function -------------------------
# Select genera at FDR < cut on the full pooling, then for each selected genus
# compare every cohort's own sign against the DL-pooled sign of the OTHER
# cohorts. Returns the concordance count per selected genus.
concordance <- function(A, cut = FDR_CUT) {
  pl  <- pool_dl(A$B, A$V)
  sel <- pl$genus[is.finite(pl$fdr) & pl$fdr < cut]
  if (!length(sel)) return(data.frame(genus = character(0), k = integer(0),
                                      conc = integer(0)))
  LO <- vapply(A$cohorts, function(c0)
    pool_dl(A$B, A$V, drop_cohort = c0)$beta[match(sel, pl$genus)],
    numeric(length(sel)))
  if (length(sel) == 1) LO <- matrix(LO, nrow = 1,
                                     dimnames = list(sel, A$cohorts))
  own <- t(A$B[, sel, drop = FALSE])          # genera x cohorts
  ok  <- is.finite(own) & is.finite(LO)
  conc <- rowSums(sign(own) == sign(LO) & ok, na.rm = TRUE)
  data.frame(genus = sel, k = rowSums(ok), conc = as.integer(conc),
             beta = pl$beta[match(sel, pl$genus)],
             I2 = pl$I2[match(sel, pl$genus)],
             fdr = pl$fdr[match(sel, pl$genus)],
             row.names = NULL, stringsAsFactors = FALSE)
}

P <- prep(D)
say("curated corpus: %d samples, %d cohorts, %d genera\n", nrow(P$d),
    length(unique(P$d$cohort)), length(P$K))
A <- assoc(P)
say("contributing cohorts at n>=%d, span>=%d: %d\n\n",
    MIN_ASSOC_N, MIN_ASSOC_SPAN, length(A$cohorts))

OB <- concordance(A)
OB <- OB[order(-OB$conc, OB$fdr), ]
say("=========================================================\n")
say("OBSERVED  %d genera selected at FDR < %.2f\n\n", nrow(OB), FDR_CUT)
print(data.frame(genus = OB$genus, cohorts = OB$k, concordant = OB$conc,
                 beta = signif(OB$beta, 3), I2 = round(OB$I2),
                 fdr = signif(OB$fdr, 3),
                 binom_p = signif(mapply(function(a, b)
                   binom.test(a, b, 0.5)$p.value, OB$conc, OB$k), 3)),
      row.names = FALSE)
PASS <- sum(mapply(function(a, b) binom.test(a, b, 0.5)$p.value, OB$conc, OB$k) < 0.05)
say("\n  genera whose concordance clears the uncorrected binomial at P < 0.05: %d\n", PASS)
say("  (the manuscript reports 6; if this differs, the selection threshold or\n")
say("   the corpus file differs from what step8 used, and that must be settled\n")
say("   before any calibrated P is quoted for those six.)\n")

# ---- the null: permute age within cohort, rerun the whole procedure ----
say("\n=========================================================\n")
say("NULL  %d within-cohort age permutations, selection included\n\n", NPERM)
n_sel <- integer(NPERM); n_pass <- integer(NPERM)
CONC_NULL <- vector("list", NPERM)
for (b in seq_len(NPERM)) {
  ap <- P$d$age
  for (c0 in unique(P$d$cohort)) {
    i <- which(P$d$cohort == c0)
    if (length(i) > 1) ap[i] <- ap[i][sample.int(length(i))]
  }
  Ap <- assoc(P, age = ap)
  if (is.null(Ap) || length(Ap$cohorts) < 3) next
  Cp <- concordance(Ap)
  n_sel[b] <- nrow(Cp)
  if (nrow(Cp)) {
    pv <- mapply(function(a, k) binom.test(a, k, 0.5)$p.value, Cp$conc, Cp$k)
    n_pass[b] <- sum(pv < 0.05)
    CONC_NULL[[b]] <- Cp$conc / Cp$k
  }
  if (b %% 100 == 0) say("    %d/%d\n", b, NPERM)
}
say("\n  genera SELECTED under the null : mean %.2f  sd %.2f  max %d  q95 %.1f\n",
    mean(n_sel), sd(n_sel), max(n_sel), quantile(n_sel, .95))
say("  genera PASSING both steps      : mean %.2f  sd %.2f  max %d  q95 %.1f\n",
    mean(n_pass), sd(n_pass), max(n_pass), quantile(n_pass, .95))
say("\n  FAMILY-LEVEL calibrated P for '%d genera pass' = %.4f\n",
    PASS, (1 + sum(n_pass >= PASS)) / (1 + NPERM))
say("  This is the number to quote. It replaces the per-genus binomial, which\n")
say("  assumes the leave-one-cohort-out directions are independent.\n")

# ---- per-genus calibrated P, from the null concordance fractions -------
nullfrac <- unlist(CONC_NULL)
if (length(nullfrac) > 50) {
  say("\n  null concordance fraction across all selected genera in all draws:\n")
  say("    n = %d, mean %.3f, q95 %.3f, q99 %.3f, max %.3f\n",
      length(nullfrac), mean(nullfrac), quantile(nullfrac, .95),
      quantile(nullfrac, .99), max(nullfrac))
  say("\n  per-genus calibrated P (fraction of null genera at least as concordant):\n\n")
  OB$frac <- OB$conc / OB$k
  OB$p_cal <- vapply(OB$frac, function(f)
    (1 + sum(nullfrac >= f)) / (1 + length(nullfrac)), numeric(1))
  OB$p_binom <- mapply(function(a, b) binom.test(a, b, 0.5)$p.value, OB$conc, OB$k)
  print(data.frame(genus = OB$genus, concordance = sprintf("%d/%d", OB$conc, OB$k),
                   binomial_P = signif(OB$p_binom, 3),
                   calibrated_P = signif(OB$p_cal, 3)), row.names = FALSE)
  say("\n  Where calibrated_P exceeds binomial_P the binomial was anticonservative,\n")
  say("  which is what the reviewer predicted. Quote the calibrated column.\n")
}
saveRDS(list(observed = OB, n_sel_null = n_sel, n_pass_null = n_pass,
             null_frac = nullfrac, pass = PASS, cohorts = A$cohorts),
        "reanalysis/results/revision6.rds")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote revision6_summary.txt and revision6.rds\n")
sink()
