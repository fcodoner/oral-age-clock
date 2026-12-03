# --------------------------------------------------------------------------
# PAPER 2, STEP 5c: is the JAPAN_10651 signal depth, or is it biology?
#
# Step 5b recovered two comparisons that rarefaction had removed, and both
# scored very high: IgA nephropathy 0.922 and chronic tonsillitis 0.967. Both
# sit in the one cohort too shallow to rarefy to 10,000 reads, and in both,
# cases were sequenced significantly deeper than controls (P = 0.0004 and
# P = 0.033). Depth alone classifies them at 0.749 and 0.653.
#
# Rarefaction sets every sample to the same depth, so it removes the depth
# difference by construction. If the signal is an artifact of the depth
# imbalance it must collapse as the rarefaction target falls to a level this
# cohort can actually support. If it is biological it should survive.
#
# Part A  depth ladder. Rarefy to 6,000 / 5,000 / 4,000 / 3,000 reads, five
#         independent draws at each level, and refit. HNSCC, a deep single
#         cohort with a real and well established signal, runs the same ladder
#         as a positive control: it shows whether shallow rarefaction destroys
#         signal in general, or only here.
# Part B  depth-matched subsampling. Independently of rarefaction, match cases
#         to controls on log depth within the cohort and refit, 200 times.
# Part C  permutation null at the deepest level each comparison supports, with
#         labels shuffled inside the cohort.
#
# Nothing here is decided in advance. The verdict block at the end prints the
# numbers and the rule being applied to them, in that order.
#
# Writes: reanalysis_paper2/results/p2_step5c_depth_test.txt
#         reanalysis_paper2/results/p2_step5c_depth_ladder.tsv
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
sink("reanalysis_paper2/results/p2_step5c_depth_test.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
t0 <- Sys.time()
set.seed(1)

CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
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
# Rarefaction without replacement. Returns NULL for a sample too shallow.
rar1 <- function(x, d) {
  if (sum(x) < d) return(NULL)
  idx <- rep.int(seq_along(x), as.integer(x))
  tabulate(sample(idx, d), nbins = length(x))
}
rarefy <- function(M, d) {
  keep <- which(rowSums(M) >= d)
  if (!length(keep)) return(NULL)
  R <- t(vapply(keep, function(i) rar1(M[i, ], d), numeric(ncol(M))))
  rownames(R) <- rownames(M)[keep]; colnames(R) <- colnames(M)
  R
}
# One five-fold same-study evaluation of a case/control set on a given matrix.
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

G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
load1 <- function(tag) {
  f <- sprintf("reanalysis_paper2/data/cc_%s.tsv", tag)
  if (!file.exists(f)) return(NULL)
  d <- read.delim(f, stringsAsFactors = FALSE)
  d <- d[d$run_accession %in% rownames(G), , drop = FALSE]
  d$y <- as.integer(d$arm == "case")
  d$depth <- rowSums(G[d$run_accession, , drop = FALSE])
  d
}
TEST <- c("iga_nephropathy", "chronic_tonsillitis")
CTRLC <- "hnscc"
D <- lapply(c(TEST, CTRLC), load1); names(D) <- c(TEST, CTRLC)
D <- D[!vapply(D, is.null, logical(1))]
say("loaded: %s\n\n", paste(sprintf("%s (%d/%d)", names(D),
    vapply(D, function(z) sum(z$y == 1), 1L),
    vapply(D, function(z) sum(z$y == 0), 1L)), collapse = ", "))

# -------------------------------------------------- Part A: the depth ladder
say("[A] depth ladder, five independent rarefaction draws per level\n\n")
LEV <- c(6000, 5000, 4000, 3000); REP <- 5
LAD <- list()
for (tag in names(D)) {
  d <- D[[tag]]
  say("  %s  depth: cases median %s, controls median %s, Wilcoxon P %.4g\n", tag,
      format(median(d$depth[d$y == 1]), big.mark = ","),
      format(median(d$depth[d$y == 0]), big.mark = ","),
      suppressWarnings(wilcox.test(depth ~ y, d)$p.value))
  M0 <- G[d$run_accession, , drop = FALSE]
  a0 <- fit5(M0, d$y)
  say("    %-12s n %3d/%3d   AUC %s\n", "unrarefied", sum(d$y == 1), sum(d$y == 0),
      if (is.na(a0)) "   NA" else sprintf("%.3f", a0))
  LAD[[length(LAD) + 1]] <- data.frame(condition = tag, level = NA_integer_,
    n_case = sum(d$y == 1), n_ctrl = sum(d$y == 0), auc_mean = a0, auc_sd = NA_real_,
    stringsAsFactors = FALSE)
  for (L in LEV) {
    kp <- d$depth >= L
    nc <- sum(kp & d$y == 1); nk <- sum(kp & d$y == 0)
    if (nc < 6 || nk < 6) {
      say("    %-12s n %3d/%3d   too few samples retained\n",
          format(L, big.mark = ","), nc, nk)
      LAD[[length(LAD) + 1]] <- data.frame(condition = tag, level = L, n_case = nc,
        n_ctrl = nk, auc_mean = NA_real_, auc_sd = NA_real_, stringsAsFactors = FALSE)
      next
    }
    dk <- d[kp, , drop = FALSE]
    av <- rep(NA_real_, REP)
    for (r in seq_len(REP)) {
      set.seed(1000 + r)
      Mr <- rarefy(G[dk$run_accession, , drop = FALSE], L)
      if (is.null(Mr)) next
      av[r] <- fit5(Mr, dk$y[match(rownames(Mr), dk$run_accession)])
    }
    say("    %-12s n %3d/%3d   AUC %.3f  (sd %.3f over %d draws)\n",
        format(L, big.mark = ","), nc, nk, mean(av, na.rm = TRUE),
        sd(av, na.rm = TRUE), sum(is.finite(av)))
    LAD[[length(LAD) + 1]] <- data.frame(condition = tag, level = L, n_case = nc,
      n_ctrl = nk, auc_mean = mean(av, na.rm = TRUE), auc_sd = sd(av, na.rm = TRUE),
      stringsAsFactors = FALSE)
  }
  say("\n")
}
LD <- do.call(rbind, LAD); rownames(LD) <- NULL
write.table(LD, "reanalysis_paper2/results/p2_step5c_depth_ladder.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)

# ------------------------------------------ Part B: depth-matched subsampling
say("[B] 1:1 depth matching on log depth, 200 repeats, unrarefied counts\n\n")
MATCH <- list()
for (tag in TEST) {
  if (is.null(D[[tag]])) next
  d <- D[[tag]]; ld <- log(d$depth)
  i1 <- which(d$y == 1); i0 <- which(d$y == 0)
  am <- rep(NA_real_, 200); gaps <- rep(NA_real_, 200)
  for (r in 1:200) {
    set.seed(5000 + r)
    ord <- i1[sample.int(length(i1))]   # never sample(i1): one element permutes 1:n
    pool <- i0; sel1 <- integer(0); sel0 <- integer(0)
    for (ii in ord) {
      if (!length(pool)) break
      j <- pool[which.min(abs(ld[pool] - ld[ii]))]
      if (abs(ld[j] - ld[ii]) > 0.15) next     # caliper, about 16 percent of depth
      sel1 <- c(sel1, ii); sel0 <- c(sel0, j); pool <- setdiff(pool, j)
    }
    if (length(sel1) < 8) next
    s <- c(sel1, sel0)
    gaps[r] <- median(d$depth[sel1]) - median(d$depth[sel0])
    am[r] <- fit5(G[d$run_accession[s], , drop = FALSE], d$y[s])
  }
  ok <- is.finite(am)
  say("  %-22s matched pairs %d | AUC %.3f [%.3f, %.3f] over %d repeats\n", tag,
      length(sel1), mean(am[ok]), quantile(am[ok], 0.025), quantile(am[ok], 0.975), sum(ok))
  say("  %-22s residual median depth gap after matching: %s reads\n", "",
      format(round(median(gaps, na.rm = TRUE)), big.mark = ","))
  MATCH[[tag]] <- am[ok]
}
say("\n")

# ---------------------------------------------- Part C: permutation null
say("[C] permutation null, labels shuffled within cohort, 200 draws\n")
say("    run at the deepest rarefaction level each comparison supports\n\n")
for (tag in TEST) {
  if (is.null(D[[tag]])) next
  d <- D[[tag]]
  sub <- LD[LD$condition == tag & is.finite(LD$level) & is.finite(LD$auc_mean), ]
  if (!nrow(sub)) { say("  %-22s no usable rarefaction level\n", tag); next }
  L <- max(sub$level); obs <- sub$auc_mean[sub$level == L]
  dk <- d[d$depth >= L, , drop = FALSE]
  set.seed(99)
  Mr <- rarefy(G[dk$run_accession, , drop = FALSE], L)
  yv <- dk$y[match(rownames(Mr), dk$run_accession)]
  nul <- rep(NA_real_, 200)
  for (p in 1:200) {
    set.seed(7000 + p)
    nul[p] <- fit5(Mr, yv[sample.int(length(yv))])
    if (p %% 50 == 0) say("    %s: %d/200\n", tag, p)
  }
  nul <- nul[is.finite(nul)]
  pv <- (1 + sum(nul >= obs)) / (1 + length(nul))
  say("  %-22s at %s reads: observed %.3f | null mean %.3f sd %.3f max %.3f | P = %.4f\n\n",
      tag, format(L, big.mark = ","), obs, mean(nul), sd(nul), max(nul), pv)
}

# ------------------------------------------------------------- Part D: verdict
say("[D] reading the result\n\n")
say("  The rule, stated before the numbers are looked at:\n")
say("  - If the AUC falls toward 0.5 as the rarefaction target drops, the signal\n")
say("    tracked sequencing depth and the comparison does not belong in the\n")
say("    specificity panel as evidence of a biological signature.\n")
say("  - If it holds while HNSCC also holds on the same ladder, the signal is not\n")
say("    an artifact of shallow rarefaction, and the specificity claim must be\n")
say("    rewritten around mucosal involvement rather than around anatomy.\n")
say("  - If both JAPAN_10651 comparisons AND HNSCC collapse together, the ladder\n")
say("    itself is destroying signal and the test is uninformative at these depths.\n\n")
for (tag in c(TEST, CTRLC)) {
  s <- LD[LD$condition == tag, ]
  if (!nrow(s)) next
  u <- s$auc_mean[is.na(s$level)]
  lo <- s[is.finite(s$level) & is.finite(s$auc_mean), ]
  if (!nrow(lo)) { say("  %-22s unrarefied %.3f, no level evaluable\n", tag, u); next }
  dp <- lo$auc_mean[which.min(lo$level)] - u
  say("  %-22s unrarefied %.3f -> %.3f at %s reads   change %+.3f\n", tag, u,
      lo$auc_mean[which.min(lo$level)], format(min(lo$level), big.mark = ","), dp)
}
say("\nelapsed: %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote p2_step5c_depth_test.txt and p2_step5c_depth_ladder.tsv\n")
sink()
