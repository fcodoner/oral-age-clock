# --------------------------------------------------------------------------
# Paper 1, revision round 28: the two exports the package still needs.
#
# WHY THIS EXISTS.
#
#   A. Supplementary Table S2 lists every estimable genus with its pooled
#      estimate, interval and heterogeneity. The version in the package was
#      built on the full corpus, and the replacements sent so far are on the
#      121-genus basis that round 24b used, where the prevalence filter was
#      derived on the meta-eligible subset. Figure 3, round 26 and round 27
#      all use the 120-genus whole-corpus basis. This writes the full table
#      on that basis so the supplementary tables and the figure agree.
#
#   B. Supplementary Data S1 is the list of analysed run accessions. It holds
#      the 1,095 curated runs, which is no longer the analysed set. A reader
#      who reconstructs the corpus from that file cannot reproduce anything in
#      the paper. This writes the 993 accessions actually analysed, and keeps
#      the full list beside it so the sensitivity bound is reconstructable too.
#
# Nothing here is a new analysis. Both outputs are the primary corpus
# described in exactly the form the manuscript now reports it.
#
# Expect under a minute. Writes:
#   reanalysis/results/r28_genus_all.csv
#   reanalysis/results/Supplementary_Data_S1_analysed_accessions.txt
#   reanalysis/results/Supplementary_Data_S1b_full_corpus_accessions.txt
#   reanalysis/results/revision28_summary.txt
# --------------------------------------------------------------------------

t0 <- Sys.time()
sink("reanalysis/results/revision28_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))
MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15
CT <- c("Variovorax", "Acinetobacter", "Stenotrophomonas", "Pseudomonas", "Ralstonia",
        "Sphingomonas", "Bradyrhizobium", "Methylobacterium", "Delftia", "Comamonas",
        "Burkholderia", "Cutibacterium", "Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }

R24 <- readRDS("reanalysis/results/r24_corpus.rds")
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
d <- R24$CORP[[R24$PRIMARY]]
dF <- R24$CORP$FULL
say("round 28  supplementary exports\nstarted %s\n", format(t0))
say("primary corpus %s: %d runs, %d cohorts\n", R24$PRIMARY, nrow(d), length(unique(d$cohort)))

# ---- B first, because it is the one that is currently wrong in the package
writeLines(d$run, "reanalysis/results/Supplementary_Data_S1_analysed_accessions.txt")
writeLines(dF$run, "reanalysis/results/Supplementary_Data_S1b_full_corpus_accessions.txt")
say("\nData S1: %d analysed accessions written, %d unique\n", nrow(d), length(unique(d$run)))
say("Data S1b: %d full-corpus accessions written, %d unique\n", nrow(dF), length(unique(dF$run)))
pre <- table(sub("[0-9].*$", "", d$run))
say("prefixes in the analysed set: %s\n",
    paste(sprintf("%s %d", names(pre), as.integer(pre)), collapse = ", "))

# ---- A, the per-genus table on the basis the figures use
M <- G[d$run, , drop = FALSE]
K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
say("\ngenera passing the prevalence filter on the whole primary corpus: %d\n", length(K))
X <- clr(M[, K, drop = FALSE])
Z <- X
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
say("studies contributing an estimate: %d\n", length(CH))

B <- V <- matrix(NA_real_, length(CH), length(K), dimnames = list(CH, K))
for (zi in seq_along(CH)) {
  i <- which(d$cohort == CH[zi]); a <- d$age[i]; n <- length(i); sa <- stats::sd(a)
  if (!is.finite(sa) || sa == 0) next
  rr <- suppressWarnings(as.numeric(stats::cor(Z[i, , drop = FALSE], a)))
  rr[!is.finite(rr)] <- NA
  B[zi, ] <- rr / sa
  V[zi, ] <- ((1 - rr^2) / (n - 2)) / sa^2
}
pool1 <- function(b, v) {
  ok <- is.finite(b) & is.finite(v) & v > 0; b <- b[ok]; v <- v[ok]; k <- length(b)
  if (k < 3) return(c(beta = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
                      i2 = NA_real_, k = k))
  w <- 1 / v; sw <- sum(w); bf <- sum(w * b) / sw
  Q <- sum(w * (b - bf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); br <- sum(w2 * b) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(beta = br, lo = br - 1.96 * sr, hi = br + 1.96 * sr,
    p = 2 * stats::pnorm(-abs(br / sr)),
    i2 = if (Q > k - 1) 100 * (Q - (k - 1)) / Q else 0, k = k)
}
PO <- t(vapply(seq_along(K), function(j) pool1(B[, j], V[, j]), numeric(6)))
rownames(PO) <- K
q <- stats::p.adjust(PO[, "p"], method = "BH")

OUT <- data.frame(genus = K, estimate = PO[, "beta"], lo = PO[, "lo"], hi = PO[, "hi"],
                  i2 = PO[, "i2"], studies = PO[, "k"], p = PO[, "p"], q = q,
                  stringsAsFactors = FALSE)
R26F <- "reanalysis/results/r26_genus_significance.csv"
if (file.exists(R26F)) {
  R26 <- read.csv(R26F, stringsAsFactors = FALSE)
  j <- match(OUT$genus, R26$genus)
  OUT$concordant <- R26$concordant[j]
  OUT$of <- R26$of[j]
  OUT$p_concordance_calibrated <- R26$p_permutation[j]
  OUT$q_concordance_calibrated <- R26$q_permutation[j]
  say("calibrated concordance merged for %d genera\n", sum(!is.na(j)))
} else {
  say("WARNING: %s not found; the table will have no calibrated column\n", R26F)
}
OUT <- OUT[order(OUT$q, OUT$p), ]
write.csv(OUT, "reanalysis/results/r28_genus_all.csv", row.names = FALSE)
say("\ngenera below a 5%% false discovery rate: %d of %d\n",
    sum(is.finite(OUT$q) & OUT$q < 0.05), nrow(OUT))
say("of those, decreasing with age: %d, increasing: %d\n",
    sum(is.finite(OUT$q) & OUT$q < 0.05 & OUT$estimate < 0),
    sum(is.finite(OUT$q) & OUT$q < 0.05 & OUT$estimate > 0))
print(head(OUT[, c("genus", "estimate", "lo", "hi", "i2", "q", "concordant",
                   "q_concordance_calibrated")], 22), row.names = FALSE, digits = 3)

say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote r28_genus_all.csv, Supplementary_Data_S1_analysed_accessions.txt,\n")
say("      Supplementary_Data_S1b_full_corpus_accessions.txt\n")
sink()
