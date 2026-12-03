# --------------------------------------------------------------------------
# Step 4: age model on the verified-healthy corpus
#
# Model specification is identical to the superseded analysis so the figures are
# comparable: elastic net, alpha = 0.5, lambda by inner 5-fold CV inside each
# training fold, fixed fold assignment (no RNG), CLR with pseudocount 0.5.
# The feature set is rederived on each corpus, never carried over.
#
# Reports leave-one-cohort-out against random 5-fold on the SAME samples, which
# is the paper's central contrast, at two fold-eligibility thresholds.
#
# Writes: reanalysis/results/age_<corpus>_span<N>.rds
#         reanalysis/results/step4_summary.txt
# --------------------------------------------------------------------------
suppressMessages({library(glmnet); library(vegan)})
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/step4_summary.txt", split = TRUE)

FF  <- function(n) rep(1:5, length.out = n)            # fixed folds, no RNG
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")

G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
cat("genus matrix:", nrow(G), "x", ncol(G), "\n")

age_analysis <- function(sm, span_min, n_min, label) {
  keep <- intersect(sm$run_accession, rownames(G))
  sm   <- sm[match(keep, sm$run_accession), , drop = FALSE]
  M    <- G[keep, , drop = FALSE]
  sm$age <- suppressWarnings(as.numeric(sm$age))
  ok <- !is.na(sm$age) & sm$age > 0
  sm <- sm[ok, , drop = FALSE]; M <- M[ok, , drop = FALSE]

  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  X <- clr(M[, K, drop = FALSE])
  y <- sm$age; co <- sm$cohort_id

  ag <- tapply(y, co, function(v) diff(range(v))); nn <- table(co)
  folds <- names(ag)[ag >= span_min & nn[names(ag)] >= n_min]
  i  <- co %in% folds
  Xf <- X[i, , drop = FALSE]; yf <- y[i]; cf <- co[i]

  cat(sprintf("\n=========================================================\n"))
  cat(sprintf("%s | span >= %d, n >= %d\n", label, span_min, n_min))
  cat(sprintf("  %d folds, %d samples, %d genera after filtering\n",
              length(folds), sum(i), length(K)))
  if (length(folds) < 3) { cat("  fewer than 3 folds: skipped\n"); return(invisible(NULL)) }
  cat(sprintf("  folds: %s\n", paste(sprintf("%s(%d)", folds, as.integer(nn[folds])),
                                     collapse = ", ")))

  # --- leave-one-cohort-out
  P <- c(); A <- c(); C <- c()
  for (f in folds) {
    te <- cf == f
    cv <- cv.glmnet(Xf[!te, , drop = FALSE], yf[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    P <- c(P, as.numeric(predict(cv, Xf[te, , drop = FALSE], s = "lambda.min")))
    A <- c(A, yf[te]); C <- c(C, rep(f, sum(te)))
  }
  nullv <- sapply(folds, function(f) mean(abs(yf[cf == f] - mean(yf[cf != f]))))
  wr    <- sapply(folds, function(f) { k <- C == f; suppressWarnings(cor(P[k], A[k])) })

  # --- random 5-fold on exactly the same samples
  fid <- FF(length(yf)); Pr <- numeric(length(yf))
  for (k in 1:5) {
    te <- fid == k
    cv <- cv.glmnet(Xf[!te, , drop = FALSE], yf[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    Pr[te] <- as.numeric(predict(cv, Xf[te, , drop = FALSE], s = "lambda.min"))
  }

  loco <- c(MAE = mean(abs(P - A)),
            nullMAE = weighted.mean(nullv, as.integer(table(C)[folds])),
            r = cor(P, A),
            R2 = 1 - sum((P - A)^2) / sum((A - mean(A))^2),
            medWithinR = median(wr, na.rm = TRUE))
  rand <- c(MAE = mean(abs(Pr - yf)), r = cor(Pr, yf),
            R2 = 1 - sum((Pr - yf)^2) / sum((yf - mean(yf))^2))

  per <- data.frame(cohort = folds,
                    n = as.integer(table(C)[folds]),
                    age_min = round(sapply(folds, function(f) min(yf[cf == f])), 1),
                    age_max = round(sapply(folds, function(f) max(yf[cf == f])), 1),
                    null_MAE = round(nullv, 3),
                    MAE = round(sapply(folds, function(f) mean(abs(P[C == f] - A[C == f]))), 3),
                    r = round(wr, 3),
                    improvement_pct = round(100 * (nullv -
                       sapply(folds, function(f) mean(abs(P[C == f] - A[C == f])))) / nullv, 1),
                    row.names = NULL)

  cat("\n  leave-one-cohort-out:\n"); print(round(loco, 4))
  cat("  random 5-fold, same samples:\n"); print(round(rand, 4))
  cat(sprintf("  gap (LOCO - random): %.3f years\n", loco["MAE"] - rand["MAE"]))
  cat("\n  per cohort:\n"); print(per)

  res <- list(label = label, span_min = span_min, n_min = n_min,
              folds = folds, n = sum(i), genera = K,
              loco = loco, randomcv = rand, per_cohort = per,
              pred = data.frame(pred = P, actual = A, cohort = C))
  saveRDS(res, sprintf("reanalysis/results/age_%s_span%d.rds",
                       gsub("[^A-Za-z0-9]+", "_", label), span_min))
  invisible(res)
}

for (mode in c("triad_excluded_A", "triad_all_A")) {
  f <- sprintf("reanalysis/data/analysis_set_%s.tsv", mode)
  if (!file.exists(f)) { cat("\nnot found:", f, "\n"); next }
  sm <- read.delim(f, stringsAsFactors = FALSE)
  for (sp in c(40, 20)) age_analysis(sm, sp, 40, mode)
}

# --------------------------------------------------------------------------
# robustness check requested: PERMANOVA restricted to cohorts with n >= 20,
# so the cohort term cannot be inflated by cohorts of 2 or 3 samples
# --------------------------------------------------------------------------
cat("\n=========================================================\n")
cat("PERMANOVA restricted to cohorts with at least 20 samples\n")
for (mode in c("triad_excluded_A", "triad_all_A")) {
  f <- sprintf("reanalysis/data/analysis_set_%s.tsv", mode)
  if (!file.exists(f)) next
  sm <- read.delim(f, stringsAsFactors = FALSE)
  keep <- intersect(sm$run_accession, rownames(G))
  sm <- sm[match(keep, sm$run_accession), , drop = FALSE]
  big <- names(which(table(sm$cohort_id) >= 20))
  sm <- sm[sm$cohort_id %in% big, , drop = FALSE]
  M <- G[sm$run_accession, , drop = FALSE]
  A <- M[, colnames(M)[colMeans(M > 0) > 0.10], drop = FALSE]
  RA <- A / pmax(rowSums(A), 1)
  sm$age <- suppressWarnings(as.numeric(sm$age)); sm$cohort <- factor(sm$cohort_id)
  cand <- c("age", "sex", "region", "route")
  use <- cand[sapply(cand, function(v) v %in% names(sm) &&
                     length(unique(na.omit(sm[[v]]))) > 1)]
  okr <- stats::complete.cases(sm[, c(use, "cohort"), drop = FALSE])
  sm <- sm[okr, , drop = FALSE]; RA <- RA[okr, , drop = FALSE]
  D <- vegdist(RA, method = "bray")
  a1 <- adonis2(as.formula(paste("D ~ cohort +", paste(use, collapse = " + "))),
                data = sm, permutations = 999, by = "terms")
  a2 <- adonis2(as.formula(paste("D ~", paste(use, collapse = " + "), "+ cohort")),
                data = sm, permutations = 999, by = "terms")
  pct <- function(a) { v <- a$R2; names(v) <- rownames(a)
                       round(100 * v[!names(v) %in% c("Residual", "Total")], 3) }
  cat(sprintf("\n%s : %d samples, %d cohorts of >= 20\n", mode, nrow(sm), length(big)))
  cat("  study-first:\n"); print(pct(a1))
  cat("  age-first:\n");   print(pct(a2))
}
cat("\nwrote reanalysis/results/age_*.rds and step4_summary.txt\n")
sink()
