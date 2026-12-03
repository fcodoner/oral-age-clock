# --------------------------------------------------------------------------
# Step 5: is the apparent age signal on the original corpus driven by
#         undetected disease?
#
# Design. On the ORIGINAL 18-fold, 2,986-sample corpus, remove samples and
# refit, comparing two arms that differ only in which pool is drawn from:
#
#   Arm A  remove k samples drawn from the now-verified CASES
#   Arm B  remove k samples drawn from the genuinely HEALTHY, repeated
#
# Same corpus, same model, same k. If the signal is disease-driven, Arm A
# degrades steeply and Arm B barely moves.
#
# The feature set K is held FIXED at the original definition throughout, so the
# only thing changing is which samples are present.
#
# Writes: reanalysis/results/step5_counterfactual.rds
#         reanalysis/results/step5_summary.txt
# Runtime: expect 20 to 40 minutes.
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/step5_summary.txt", split = TRUE)
set.seed(1)

FF  <- function(n) rep(1:5, length.out = n)
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]
K  <- setdiff(colnames(G)[colMeans(G > 0) > 0.10], CT)   # original definition, fixed
XG <- clr(G[, K, drop = FALSE])
cat("features held fixed at the original definition:", length(K), "genera\n")

# --- original fold definition, reproduced exactly
tr <- which(sm$class == "train"); y <- sm$age[tr]; co <- sm$cohort_id[tr]
ag <- tapply(y, co, function(v) diff(range(v))); nn <- table(co)
folds <- names(ag)[ag >= 40 & nn[names(ag)] >= 40]
inf <- tr[co %in% folds]
cat(sprintf("original corpus: %d folds, %d fold-eligible samples\n",
            length(folds), length(inf)))

# --- the now-verified cases among those samples
aud <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
case_runs <- aud$run_accession[aud$status == "disease"]
is_case   <- sm$run_accession[inf] %in% case_runs
cat(sprintf("of these, %d are now-verified cases and %d remain healthy\n",
            sum(is_case), sum(!is_case)))
cat("\ncases by condition:\n")
print(sort(table(aud$condition[aud$run_accession %in% sm$run_accession[inf] &
                               aud$status == "disease"]), decreasing = TRUE))

# --- LOCO on an arbitrary subset of `inf`
loco <- function(idx) {
  yy <- sm$age[idx]; cc <- sm$cohort_id[idx]; X <- XG[idx, , drop = FALSE]
  ff <- intersect(folds, unique(cc))
  ff <- ff[sapply(ff, function(f) sum(cc == f) >= 10 && sum(cc != f) >= 50)]
  if (length(ff) < 5) return(c(MAE = NA, r = NA, nullMAE = NA, nfold = length(ff)))
  P <- c(); A <- c(); C <- c()
  for (f in ff) {
    te <- cc == f
    cv <- cv.glmnet(X[!te, , drop = FALSE], yy[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    P <- c(P, as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min")))
    A <- c(A, yy[te]); C <- c(C, rep(f, sum(te)))
  }
  nu <- sapply(ff, function(f) mean(abs(yy[cc == f] - mean(yy[cc != f]))))
  c(MAE = mean(abs(P - A)), r = cor(P, A),
    nullMAE = weighted.mean(nu, as.integer(table(C)[ff])), nfold = length(ff))
}

# --- 1. reproduce the published baseline
cat("\n=========================================================\n")
cat("baseline on the untouched corpus (expect MAE 12.0026, r 0.4695)\n")
base <- loco(inf)
print(round(base, 4))
if (!is.na(base["MAE"]) && abs(base["MAE"] - 12.0026) > 0.05) {
  cat("\n!! baseline does not reproduce the published figure. Stop and investigate\n",
      "   before interpreting anything below.\n")
}

# --- 2. the two arms
NC     <- sum(is_case)
LEVELS <- unique(round(NC * c(0.25, 0.50, 0.75, 1.00)))
REP_A  <- 3; REP_B <- 5
case_i <- inf[is_case]; heal_i <- inf[!is_case]
res <- list()

cat("\n=========================================================\n")
cat(sprintf("Arm A: remove k of the %d cases | Arm B: remove k of the %d healthy\n",
            NC, length(heal_i)))
cat(sprintf("%6s %5s  %-28s  %-28s\n", "k", "arm", "MAE (mean [min, max])", "r (mean [min, max])"))

for (k in LEVELS) {
  for (arm in c("A", "B")) {
    pool <- if (arm == "A") case_i else heal_i
    nrep <- if (arm == "A" && k == NC) 1 else if (arm == "A") REP_A else REP_B
    M <- matrix(NA_real_, nrep, 4,
                dimnames = list(NULL, c("MAE", "r", "nullMAE", "nfold")))
    for (b in seq_len(nrep)) {
      drop <- if (k == length(pool)) pool else sample(pool, k)
      M[b, ] <- loco(setdiff(inf, drop))
    }
    res[[paste0(arm, "_", k)]] <- M
    cat(sprintf("%6d %5s  %6.3f [%6.3f, %6.3f]        %6.3f [%6.3f, %6.3f]\n",
                k, arm, mean(M[, "MAE"]), min(M[, "MAE"]), max(M[, "MAE"]),
                mean(M[, "r"]), min(M[, "r"]), max(M[, "r"])))
  }
}

cat("\nthe decisive comparison, removing all cases against the same number of healthy:\n")
A1 <- res[[paste0("A_", NC)]]; B1 <- res[[paste0("B_", NC)]]
cat(sprintf("  baseline                      MAE %6.3f  r %6.3f\n", base["MAE"], base["r"]))
cat(sprintf("  remove %4d cases   (arm A)    MAE %6.3f  r %6.3f\n",
            NC, mean(A1[, "MAE"]), mean(A1[, "r"])))
cat(sprintf("  remove %4d healthy (arm B)    MAE %6.3f  r %6.3f   [%.3f, %.3f over %d draws]\n",
            NC, mean(B1[, "MAE"]), mean(B1[, "r"]),
            min(B1[, "r"]), max(B1[, "r"]), nrow(B1)))
cat(sprintf("  arm A r falls outside the arm B range: %s\n",
            ifelse(mean(A1[, "r"]) < min(B1[, "r"]) || mean(A1[, "r"]) > max(B1[, "r"]),
                   "YES", "no")))

# --- 3. does the baseline residual track case status, adjusting for true age?
cat("\n=========================================================\n")
cat("residual analysis on the untouched corpus\n")
yy <- sm$age[inf]; cc <- sm$cohort_id[inf]
P <- rep(NA_real_, length(inf))
for (f in folds) {
  te <- cc == f
  cv <- cv.glmnet(XG[inf[!te], , drop = FALSE], yy[!te], alpha = 0.5,
                  foldid = FF(sum(!te)), standardize = TRUE)
  P[te] <- as.numeric(predict(cv, XG[inf[te], , drop = FALSE], s = "lambda.min"))
}
d <- data.frame(resid = P - yy, age = yy, case = as.integer(is_case),
                cohort = factor(cc))
m <- lm(resid ~ age + case + cohort, data = d)
s <- summary(m)$coefficients
cat("  resid ~ age + case + cohort\n")
print(round(s[c("age", "case"), , drop = FALSE], 4))
cat(sprintf("\n  mean residual: cases %+.3f years, healthy %+.3f years\n",
            mean(d$resid[d$case == 1]), mean(d$resid[d$case == 0])))

# --- 4. are the mislabelled conditions age-associated?
cat("\n  age of cases vs healthy within the same corpus:\n")
cat(sprintf("    cases   n=%4d  mean %.1f  median %.1f\n",
            sum(is_case), mean(yy[is_case]), median(yy[is_case])))
cat(sprintf("    healthy n=%4d  mean %.1f  median %.1f\n",
            sum(!is_case), mean(yy[!is_case]), median(yy[!is_case])))
print(wilcox.test(yy[is_case], yy[!is_case]))

saveRDS(list(baseline = base, arms = res, levels = LEVELS, n_case = NC,
             resid_model = s, resid = d),
        "reanalysis/results/step5_counterfactual.rds")
cat("\nwrote reanalysis/results/step5_counterfactual.rds and step5_summary.txt\n")
sink()
