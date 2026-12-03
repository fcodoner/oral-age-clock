# --------------------------------------------------------------------------
# Paper 1, revision round 29a: selection-aware calibration of the directional
# reproducibility.
#
# WHY THIS EXISTS. Round 26 replaced the invalid binomial with a permutation
# null that has the right dependence structure, and that was a real
# improvement. It did not, however, put the selection inside the null: the
# null concordance counts were computed for the twenty genera selected on the
# OBSERVED data, so every permutation was asked about a set that had already
# been chosen by looking at the signal. The comment at the top of round 26
# claims the primary aggregate test conditions on selection. It does not.
# That is my error, and the manuscript is currently honest about it only in
# the Figure 3 legend. The external review is right that fixing beats
# disclosing.
#
# WHAT THIS COMPUTES. Each permutation of age within study now re-runs the
# whole pipeline: per-study slopes, random-effects pooling, Benjamini-Hochberg
# selection, and directional concordance among the genera that permutation
# selected. Three statistics come out of it.
#
#   1. TOP-SET MEAN. Mean concordance across the twenty genera with the
#      smallest meta-analytic P under that permutation. Fixed at twenty to
#      match the size of the observed selected set, so the statistic is
#      always defined and the comparison is like for like.
#
#   2. TOP-SET MAXIMUM. The largest concordance among those twenty. This is
#      the family-wise question: does ANY genus reach 19 of 21 once the
#      search over genera is inside the null? Alloprevotella's claim to
#      individual support stands or falls here, not on a corrected per-genus
#      P computed against an unconditional null.
#
#   3. SELECTED-SET SIZE. How many genera clear a 5% false discovery rate
#      under the null. This is a check on the selection step itself: if the
#      procedure routinely selects twenty genera from permuted data, the
#      compositional dependence between genera is defeating the correction
#      and the association count in the paper is itself suspect.
#
# PRE-STATED READINGS. Written before the script was run, including the ones
# that cost the paper something.
#
#   On statistic 1. If the observed mean concordance of 15.15 of 21 sits
#   above essentially the whole selection-aware null, the aggregate
#   directional claim survives with a selection-aware P and the Results say
#   so. If the null median rises to near 15, the aggregate claim does not
#   survive selection, the P value is deleted rather than softened, and the
#   sentence becomes a description of the observed concordance with no
#   inferential claim attached.
#
#   On statistic 2. If the null maximum reaches 19 in more than 5% of
#   permutations, Alloprevotella has no individual support once the search is
#   accounted for. The sentence naming it is then withdrawn, Figure 3 loses
#   its single mark, and the taxonomic section reports association without
#   any claim of reproducible direction. That is the outcome this script is
#   most likely to produce and the paper must be prepared to publish it.
#
#   On statistic 3. If the null selects twenty or more genera in a material
#   share of permutations, the finding is reported as a limitation of the
#   whole genus analysis and the association count is reported with that
#   calibration beside it.
#
#   Whatever comes out, the aggregate and the individual statements stay
#   separate, as they are now, because they answer different questions.
#
# GATE H. The observed pass must reproduce round 26: twenty genera selected,
# mean concordance 15.15 of 21, and Alloprevotella at 19. If it does not, the
# feature construction has drifted and nothing here is carried into the text.
#
# Expect 20 to 45 minutes for 2,000 permutations. Writes:
#   reanalysis/results/revision29a_summary.txt
#   reanalysis/results/r29a_selection_aware.csv
# --------------------------------------------------------------------------

t0 <- Sys.time()
sink("reanalysis/results/revision29a_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

NPERM   <- 2000L
TOPN    <- 20L
MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15
CT <- c("Variovorax", "Acinetobacter", "Stenotrophomonas", "Pseudomonas", "Ralstonia",
        "Sphingomonas", "Bradyrhizobium", "Methylobacterium", "Delftia", "Comamonas",
        "Burkholderia", "Cutibacterium", "Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }

R24 <- readRDS("reanalysis/results/r24_corpus.rds")
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
d <- R24$CORP[[R24$PRIMARY]]
say("round 29a  selection-aware directional reproducibility\nstarted %s\n", format(t0))
say("corpus %s, %d runs, %d cohorts\n", R24$PRIMARY, nrow(d), length(unique(d$cohort)))

# ---- features and per-study index, identical to round 26 -----------------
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
say("studies contributing an estimate: %d; genera on the fixed filter: %d\n\n",
    length(CH), length(K))

pool1 <- function(b, v) {
  ok <- is.finite(b) & is.finite(v) & v > 0; b <- b[ok]; v <- v[ok]; k <- length(b)
  if (k < 3) return(c(beta = NA_real_, p = NA_real_, k = k))
  w <- 1 / v; sw <- sum(w); bf <- sum(w * b) / sw
  Q <- sum(w * (b - bf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); br <- sum(w2 * b) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(beta = br, p = 2 * stats::pnorm(-abs(br / sr)), k = k)
}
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
# One pass of the complete pipeline: slopes, pooling, BH, concordance for the
# top set by meta P. Returns everything the three statistics need.
one_pass <- function(ages) {
  S <- slopes(ages)
  PO <- t(vapply(seq_along(K), function(j) pool1(S$B[, j], S$V[, j]), numeric(3)))
  rownames(PO) <- K
  p <- PO[, "p"]
  q <- stats::p.adjust(p, method = "BH")
  sel <- K[is.finite(q) & q < 0.05]
  ord <- order(p, na.last = NA)
  top <- K[ord[seq_len(min(TOPN, length(ord)))]]
  cc <- vapply(top, function(g) concordance(S$B, S$V, match(g, K))[["conc"]], numeric(1))
  list(n_sel = length(sel), sel = sel, top = top, conc = cc,
       mean_conc = mean(cc, na.rm = TRUE), max_conc = suppressWarnings(max(cc, na.rm = TRUE)),
       q = q, beta = PO[, "beta"], S = S)
}

# ---- observed pass and Gate H -------------------------------------------
say("observed pass\n")
O <- one_pass(d$age)
kst <- as.integer(concordance(O$S$B, O$S$V,
                              match(names(O$conc)[which.max(O$conc)], K))[["k"]])
say("  genera at a false discovery rate below 5%%: %d\n", O$n_sel)
say("  top %d by meta P, mean concordance %.2f, maximum %.0f\n",
    TOPN, O$mean_conc, O$max_conc)
say("  most concordant genus: %s at %.0f\n",
    names(O$conc)[which.max(O$conc)], max(O$conc, na.rm = TRUE))

R26F <- "reanalysis/results/r26_genus_significance.csv"
gateH <- TRUE
if (file.exists(R26F)) {
  R26 <- read.csv(R26F, stringsAsFactors = FALSE)
  say("\n  GATE H, against round 26\n")
  say("    selected genera   round 26 %d   here %d\n", nrow(R26), O$n_sel)
  top26 <- R26$genus[which.max(R26$concordant)]
  say("    most concordant   round 26 %s at %d   here %s at %.0f\n",
      top26, as.integer(max(R26$concordant)),
      names(O$conc)[which.max(O$conc)], max(O$conc, na.rm = TRUE))
  say("    mean concordance  round 26 %.2f   here %.2f\n",
      mean(R26$concordant), O$mean_conc)
  gateH <- (O$n_sel == nrow(R26)) &&
           identical(top26, names(O$conc)[which.max(O$conc)]) &&
           abs(mean(R26$concordant) - O$mean_conc) < 0.5
  say("    GATE H: %s\n", if (gateH) "PASS" else
      "FAIL, the construction has drifted from round 26; nothing here is usable")
} else {
  say("\n  GATE H skipped: %s not found\n", R26F)
  gateH <- NA
}
if (identical(gateH, FALSE)) { sink(); stop("Gate H failed; see revision29a_summary.txt") }

# ---- selection-aware null ------------------------------------------------
say("\nselection-aware null, %d permutations of age within study\n", NPERM)
say("  each permutation re-runs slopes, pooling, BH selection and concordance\n")
set.seed(29)
NSEL <- integer(NPERM); NMEAN <- numeric(NPERM); NMAX <- numeric(NPERM)
NSELMEAN <- rep(NA_real_, NPERM)
for (b in seq_len(NPERM)) {
  a2 <- d$age
  for (c0 in unique(d$cohort)) { i <- which(d$cohort == c0); a2[i] <- a2[i][sample.int(length(i))] }
  P <- one_pass(a2)
  NSEL[b]  <- P$n_sel
  NMEAN[b] <- P$mean_conc
  NMAX[b]  <- if (is.finite(P$max_conc)) P$max_conc else NA_real_
  if (P$n_sel >= 1) {
    inboth <- intersect(P$sel, P$top)
    cs <- P$conc[inboth]
    extra <- setdiff(P$sel, P$top)
    if (length(extra)) cs <- c(cs, vapply(extra, function(g)
      concordance(P$S$B, P$S$V, match(g, K))[["conc"]], numeric(1)))
    NSELMEAN[b] <- mean(cs, na.rm = TRUE)
  }
  rm(P)
  if (b %% 100 == 0) say("    %d of %d, elapsed %.1f min\n", b, NPERM,
                         as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

pval <- function(obs, nul) { nn <- nul[is.finite(nul)]
  (1 + sum(nn >= obs)) / (1 + length(nn)) }

say("\n=========================================================\n")
say("STATISTIC 1, mean concordance across the top %d genera\n\n", TOPN)
say("  observed              %.2f of %d studies\n", O$mean_conc, kst)
say("  null mean             %.2f\n", mean(NMEAN, na.rm = TRUE))
say("  null median           %.2f\n", stats::median(NMEAN, na.rm = TRUE))
say("  null 95th percentile  %.2f\n", stats::quantile(NMEAN, 0.95, na.rm = TRUE))
say("  null maximum          %.2f\n", max(NMEAN, na.rm = TRUE))
p1 <- pval(O$mean_conc, NMEAN)
say("  selection-aware P     %.4f\n", p1)
say("  reading: %s\n", if (p1 < 0.05)
  "the aggregate directional claim survives selection and keeps its P value" else
  "the aggregate claim does NOT survive selection; delete the P value, report the count only")

say("\n=========================================================\n")
say("STATISTIC 2, largest concordance among the top %d, family-wise\n\n", TOPN)
say("  observed              %.0f of %d (%s)\n", O$max_conc, kst,
    names(O$conc)[which.max(O$conc)])
say("  null mean             %.2f\n", mean(NMAX, na.rm = TRUE))
say("  null median           %.2f\n", stats::median(NMAX, na.rm = TRUE))
say("  null 95th percentile  %.2f\n", stats::quantile(NMAX, 0.95, na.rm = TRUE))
say("  null maximum          %.0f\n", max(NMAX, na.rm = TRUE))
p2 <- pval(O$max_conc, NMAX)
say("  selection-aware P     %.4f\n", p2)
say("  reading: %s\n", if (p2 < 0.05)
  "the leading genus keeps individual support once the search is in the null" else
  "the leading genus has NO individual support; withdraw the sentence naming it")

say("\n=========================================================\n")
say("STATISTIC 3, calibration of the selection step itself\n\n")
say("  observed genera at q < 0.05        %d of %d\n", O$n_sel, length(K))
say("  null mean number selected          %.2f\n", mean(NSEL))
say("  null median                        %.0f\n", stats::median(NSEL))
say("  null 95th percentile               %.0f\n", stats::quantile(NSEL, 0.95))
say("  null maximum                       %d\n", max(NSEL))
say("  permutations selecting none        %d of %d\n", sum(NSEL == 0), NPERM)
say("  permutations selecting %d or more  %d of %d\n", O$n_sel, sum(NSEL >= O$n_sel), NPERM)
p3 <- pval(O$n_sel, as.numeric(NSEL))
say("  selection-aware P for the count    %.4f\n", p3)
say("  reading: %s\n", if (p3 < 0.05)
  "the association count is not an artifact of between-genus dependence" else
  "the association count is within what dependence alone produces; report as a limitation")

say("\n  secondary, conditional on at least one selection under the null:\n")
say("    permutations with a selected set   %d of %d\n", sum(is.finite(NSELMEAN)), NPERM)
if (any(is.finite(NSELMEAN))) {
  say("    their mean concordance, mean      %.2f\n", mean(NSELMEAN, na.rm = TRUE))
  say("    their mean concordance, 95th      %.2f\n",
      stats::quantile(NSELMEAN, 0.95, na.rm = TRUE))
  say("    conditional P                     %.4f\n", pval(O$mean_conc, NSELMEAN))
}

OUT <- data.frame(genus = names(O$conc),
                  beta = O$beta[names(O$conc)],
                  q_association = O$q[names(O$conc)],
                  concordant = as.integer(O$conc),
                  of = kst,
                  stringsAsFactors = FALSE)
OUT <- OUT[order(-OUT$concordant, OUT$q_association), ]
OUT$selection_aware_P_familywise <- NA_real_
OUT$selection_aware_P_familywise[1] <- p2
write.csv(OUT, "reanalysis/results/r29a_selection_aware.csv", row.names = FALSE)
say("\n")
print(OUT, row.names = FALSE, digits = 3)

say("\n=========================================================\n")
say("WHAT THE TEXT MUST SAY\n\n")
say("  aggregate directional claim   %s\n",
    if (p1 < 0.05) sprintf("keep, selection-aware P = %.4f", p1) else "withdraw the P value")
say("  leading genus named           %s\n",
    if (p2 < 0.05) sprintf("keep %s, family-wise P = %.4f",
                           names(O$conc)[which.max(O$conc)], p2) else "withdraw")
say("  association count             %s\n",
    if (p3 < 0.05) "keep as reported" else "report with the null calibration beside it")
say("\nelapsed %.1f minutes\nwrote revision29a_summary.txt and r29a_selection_aware.csv\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
