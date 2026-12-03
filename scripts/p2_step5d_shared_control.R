# --------------------------------------------------------------------------
# PAPER 2, STEP 5d: is the JAPAN_10651 signal the cases, or the control group?
#
# Step 5c ruled out sequencing depth: both comparisons survive rarefaction to
# 3,000 reads with the same small loss HNSCC shows on the identical ladder,
# survive 1:1 depth matching, and beat a within-cohort permutation null at
# P = 0.005. What it could not rule out is the control group itself.
#
# IgA nephropathy (42 cases) and chronic tonsillitis (19 cases) are scored
# against the SAME 31 controls. Any batch, collection or processing difference
# that sets those 31 samples apart would inflate both comparisons at once, and
# would look exactly like the mechanistic coherence that makes the pair
# interesting. Shared biology and a shared control artifact make the same
# prediction for the two case-versus-control tests.
#
# They make opposite predictions for a case-versus-case test.
#   Shared control artifact -> the two case groups are both merely "not the
#     control batch", so they resemble each other and separate at about 0.5.
#   Distinct conditions      -> the two case groups carry different signatures
#     and separate well above 0.5.
#
# Part A  IgA nephropathy cases against chronic tonsillitis cases, same
#         five-fold design, rarefied to 4,000 reads where every sample is kept,
#         with age-only and depth-only benchmarks on identical folds and a
#         permutation null.
# Part B  marker overlap. The genera each model selects, whether they move in
#         the same direction, and whether they coincide with the OSCC and
#         periodontitis marker sets from Figure 4. A systemic condition
#         reproducing the oral cancer signature would suggest a generic
#         disease axis rather than a specific one.
#
# The reading rule is printed before the numbers.
#
# Writes: reanalysis_paper2/results/p2_step5d_shared_control.txt
#         reanalysis_paper2/results/p2_step5d_markers.tsv
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
sink("reanalysis_paper2/results/p2_step5d_shared_control.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
t0 <- Sys.time(); set.seed(1)

CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
# Marker sets as reported in Figure 4, reproduced here only for the overlap
# comparison in Part B. Source: p2_step4_panels.R output.
OSCC_M <- c("Ruminococcaceae_[G-1]","Peptostreptococcaceae_[XI][G-1]","Haemophilus",
  "Neisseria","Saccharibacteria_(TM7)_[G-2]","Leptotrichia","Butyrivibrio",
  "Saccharibacteria_(TM7)_[G-6]","Alloscardovia","Abiotrophia","Mycoplasma",
  "Bifidobacterium","Lachnospiraceae_[G-7]","Peptostreptococcaceae_[XI][G-2]",
  "Eikenella","Capnocytophaga","Bacteroidetes_[G-5]","Erysipelotrichaceae (unclassified)")
PERIO_M <- c("Rothia","Haemophilus","Bacteroidetes_[G-5]","Fretibacterium",
             "Peptoniphilaceae_[G-1]","Dialister")

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
AUC <- function(s, y) {
  ok <- is.finite(s) & !is.na(y); s <- s[ok]; y <- y[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 2 || n0 < 2) return(NA_real_)
  (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
sfold <- function(y, k = 5) {
  f <- integer(length(y))
  for (lv in unique(y)) { i <- which(y == lv); f[i] <- rep(1:k, length.out = length(i)) }
  f
}
rar1 <- function(x, d) {
  if (sum(x) < d) return(NULL)
  idx <- rep.int(seq_along(x), as.integer(x))
  tabulate(sample(idx, d), nbins = length(x))
}
rarefy <- function(M, d) {
  keep <- which(rowSums(M) >= d)
  if (!length(keep)) return(NULL)
  R <- t(vapply(keep, function(i) rar1(M[i, ], d), numeric(ncol(M))))
  rownames(R) <- rownames(M)[keep]; colnames(R) <- colnames(M); R
}
fit5 <- function(M, y) {
  if (sum(y == 1) < 6 || sum(y == 0) < 6) return(NA_real_)
  k <- sfold(y); a <- rep(NA_real_, 5)
  for (q in 1:5) {
    tr <- k != q; te <- k == q
    if (sum(y[tr] == 1) < 5 || sum(y[tr] == 0) < 5 ||
        sum(y[te] == 1) < 2 || sum(y[te] == 0) < 2) next
    Kq <- setdiff(colnames(M)[colMeans(M[tr, , drop = FALSE] > 0) > 0.10], CT)
    if (length(Kq) < 10) next
    X <- clr(M[, Kq, drop = FALSE])
    cv <- cv.glmnet(X[tr, , drop = FALSE], y[tr], family = "binomial", alpha = 0.5,
                    foldid = sfold(y[tr]), standardize = TRUE)
    a[q] <- AUC(as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min")), y[te])
  }
  if (sum(is.finite(a)) < 3) return(NA_real_)
  mean(a, na.rm = TRUE)
}
# Coefficients from one model fitted on all supplied samples.
coefs <- function(M, y) {
  Kq <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  X <- clr(M[, Kq, drop = FALSE])
  cv <- cv.glmnet(X, y, family = "binomial", alpha = 0.5, foldid = sfold(y),
                  standardize = TRUE)
  b <- as.matrix(coef(cv, s = "lambda.min")); b <- b[rownames(b) != "(Intercept)", , drop = FALSE]
  b <- b[b[, 1] != 0, , drop = FALSE]
  setNames(as.numeric(b[, 1]), rownames(b))
}

G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
rd <- function(tag) {
  f <- sprintf("reanalysis_paper2/data/cc_%s.tsv", tag)
  if (!file.exists(f)) stop("missing ", f)
  d <- read.delim(f, stringsAsFactors = FALSE)
  d <- d[d$run_accession %in% rownames(G), , drop = FALSE]
  d$y <- as.integer(d$arm == "case")
  d$age <- suppressWarnings(as.numeric(d$age))
  d$depth <- rowSums(G[d$run_accession, , drop = FALSE]); d
}
IG <- rd("iga_nephropathy"); TO <- rd("chronic_tonsillitis")
ig_c <- IG$run_accession[IG$y == 1]; to_c <- TO$run_accession[TO$y == 1]
ig_k <- IG$run_accession[IG$y == 0]; to_k <- TO$run_accession[TO$y == 0]

say("IgA nephropathy  %d cases, %d controls\n", length(ig_c), length(ig_k))
say("chronic tonsillitis  %d cases, %d controls\n", length(to_c), length(to_k))
say("controls shared between the two comparisons: %d of %d and %d\n",
    length(intersect(ig_k, to_k)), length(ig_k), length(to_k))
say("cases shared between the two comparisons:    %d  (must be zero)\n\n",
    length(intersect(ig_c, to_c)))

say("[reading rule, stated before the numbers]\n")
say("  Case-versus-case near 0.5  -> the two case groups are alike, consistent with\n")
say("     the shared control group being what both models actually detect. The two\n")
say("     comparisons would then be one finding about 31 controls, not two findings.\n")
say("  Case-versus-case well above 0.5 -> the case groups carry distinct signatures,\n")
say("     which a shared control artifact cannot produce. The specificity panel then\n")
say("     has to be reorganised around mucosal involvement rather than anatomy.\n")
say("  Marker sets overlapping the OSCC signature -> a generic disease axis, and the\n")
say("     specificity claim weakens whatever the AUC says.\n\n")

# --------------------------------------------------- Part A: case versus case
say("[A] IgA nephropathy cases against chronic tonsillitis cases\n\n")
cc <- data.frame(run = c(ig_c, to_c),
                 y = c(rep(1L, length(ig_c)), rep(0L, length(to_c))),
                 stringsAsFactors = FALSE)
cc$depth <- rowSums(G[cc$run, , drop = FALSE])
cc$age <- c(IG$age[match(ig_c, IG$run_accession)], TO$age[match(to_c, TO$run_accession)])
say("  depth: IgAN cases median %s, tonsillitis cases median %s, Wilcoxon P %.4g\n",
    format(median(cc$depth[cc$y == 1]), big.mark = ","),
    format(median(cc$depth[cc$y == 0]), big.mark = ","),
    suppressWarnings(wilcox.test(depth ~ y, cc)$p.value))
say("  age:   IgAN cases mean %.1f, tonsillitis cases mean %.1f, Wilcoxon P %.4g\n\n",
    mean(cc$age[cc$y == 1], na.rm = TRUE), mean(cc$age[cc$y == 0], na.rm = TRUE),
    suppressWarnings(wilcox.test(age ~ y, cc)$p.value))

set.seed(42)
Mr <- rarefy(G[cc$run, , drop = FALSE], 4000)
yv <- cc$y[match(rownames(Mr), cc$run)]
obs <- fit5(Mr, yv)
say("  rarefied to 4,000 reads: %d of %d samples retained (%d vs %d)\n",
    nrow(Mr), nrow(cc), sum(yv == 1), sum(yv == 0))
say("  microbiome AUC          %.3f\n", obs)

ka <- sfold(yv); aa <- ad <- rep(NA_real_, 5)
cr <- cc[match(rownames(Mr), cc$run), ]
for (q in 1:5) {
  tr <- ka != q; te <- ka == q
  if (sum(yv[te] == 1) < 2 || sum(yv[te] == 0) < 2) next
  if (sum(tr & is.finite(cr$age)) > 10) {
    g <- suppressWarnings(glm(y ~ age, binomial, data = cr[tr & is.finite(cr$age), ]))
    aa[q] <- AUC(predict(g, cr[te, ]), yv[te])
  }
  gd <- suppressWarnings(glm(y ~ log(depth), binomial, data = cr[tr, ]))
  ad[q] <- AUC(predict(gd, cr[te, ]), yv[te])
}
say("  age-only benchmark      %.3f\n", mean(aa, na.rm = TRUE))
say("  depth-only benchmark    %.3f\n", mean(ad, na.rm = TRUE))

nul <- rep(NA_real_, 200)
for (p in 1:200) {
  set.seed(8000 + p)
  nul[p] <- fit5(Mr, yv[sample.int(length(yv))])
  if (p %% 100 == 0) say("    permutation %d/200\n", p)
}
nul <- nul[is.finite(nul)]
say("  permutation null        mean %.3f sd %.3f max %.3f | P = %.4f\n\n",
    mean(nul), sd(nul), max(nul), (1 + sum(nul >= obs)) / (1 + length(nul)))

# ------------------------------------------------------ Part B: marker overlap
say("[B] marker overlap\n\n")
set.seed(7)
mk <- list()
for (nm in c("iga_nephropathy", "chronic_tonsillitis")) {
  d <- if (nm == "iga_nephropathy") IG else TO
  Mx <- rarefy(G[d$run_accession, , drop = FALSE], 4000)
  yx <- d$y[match(rownames(Mx), d$run_accession)]
  mk[[nm]] <- coefs(Mx, yx)
  say("  %-22s %d genera selected\n", nm, length(mk[[nm]]))
}
a <- mk[["iga_nephropathy"]]; b <- mk[["chronic_tonsillitis"]]
sh <- intersect(names(a), names(b))
say("\n  shared between the two JAPAN_10651 conditions: %d genera\n", length(sh))
if (length(sh)) {
  cons <- sum(sign(a[sh]) == sign(b[sh]))
  say("  of those, same direction in both: %d of %d\n", cons, length(sh))
  print(data.frame(genus = sh, iga = round(a[sh], 4), tonsillitis = round(b[sh], 4),
                   same_sign = sign(a[sh]) == sign(b[sh])), row.names = FALSE)
}
say("\n  overlap with the Figure 4 marker sets:\n")
for (nm in names(mk)) {
  say("    %-22s OSCC %2d of %2d | periodontitis %2d of %2d\n", nm,
      length(intersect(names(mk[[nm]]), OSCC_M)), length(OSCC_M),
      length(intersect(names(mk[[nm]]), PERIO_M)), length(PERIO_M))
  ov <- intersect(names(mk[[nm]]), OSCC_M)
  if (length(ov)) say("      shared with OSCC: %s\n", paste(ov, collapse = ", "))
}
OUT <- do.call(rbind, lapply(names(mk), function(nm) data.frame(
  condition = nm, genus = names(mk[[nm]]), coef = as.numeric(mk[[nm]]),
  in_oscc_panel = names(mk[[nm]]) %in% OSCC_M,
  in_perio_panel = names(mk[[nm]]) %in% PERIO_M, stringsAsFactors = FALSE)))
write.table(OUT, "reanalysis_paper2/results/p2_step5d_markers.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)

say("\nelapsed: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote p2_step5d_shared_control.txt and p2_step5d_markers.tsv\n")
sink()
