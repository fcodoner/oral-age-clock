# --------------------------------------------------------------------------
# Paper 1, revision round 7: Major 1 and Question 1.
#
# The reviewer's objection, restated fairly: the study-mean predictor shows
# that study identity, when SUPPLIED EXPLICITLY, is highly informative under
# random folds. It does not show that the elastic net ITSELF recognises study
# identity. The model might simply benefit from a training distribution that
# overlaps the test distribution, which is a different mechanism with the same
# symptom. Until that is separated, "is study recognition, not age" is an
# inference, not a demonstration.
#
# Four tests, cheapest and most decisive first. All reuse revision_round5's
# machinery verbatim so the numbers are comparable with the manuscript.
#
#   T1  Is study identity recoverable from the features at all?
#       Multinomial elastic net predicting COHORT from the same CLR matrix,
#       on the same folds. Compared against two baselines: always guessing the
#       largest cohort, and 1/k. If the features cannot identify the study,
#       the whole mechanism is dead and the claim must be withdrawn.
#
#   T2  Do the model's PREDICTIONS cluster by study more than age does?
#       This is the direct test. Decompose the variance of predicted age, and
#       of true age, by cohort (one-way ANOVA R-squared). A model predicting
#       age should reproduce age's own between-study structure. A model leaning
#       on study identity will make predictions MORE study-stratified than age
#       itself. The difference is the mechanism, measured on the real fit.
#
#   T3  Where does the accuracy live, between studies or within them?
#       Correlate per-study MEAN predicted age against per-study MEAN true age
#       across studies, and compare with the pooled WITHIN-study correlation
#       already reported (0.324 under random folds). Also split the mean
#       absolute error into its between- and within-study parts.
#
#   T4  Does supplying study identity explicitly add anything the features
#       have not already supplied? Refit under random folds with k-1 cohort
#       indicator columns appended to X. If the features already encode study,
#       the indicators are redundant and the error barely moves. If they are
#       not, the error drops toward the study-mean predictor's 9.446 years.
#
# Pre-stated reading, so this is not decided after seeing the numbers:
#   - T1 accuracy near the largest-cohort baseline  -> mechanism unsupported,
#     withdraw "is study recognition, not age" and report only the study-mean
#     predictor as a bound on what study identity CAN buy.
#   - T1 high AND T2 showing predictions more study-stratified than age
#     -> mechanism supported, wording stands.
#   - T1 high but T2 showing predictions NO more stratified than age
#     -> partial: the information is available and used, but not in excess of
#     what age itself justifies. Temper to "is largely study-level, not
#     individual" and say so plainly.
#   - T4 large drop -> the features do NOT already encode study, which argues
#     against the recognition mechanism and for the training-distribution
#     explanation. Report that instead.
#
# Writes: reanalysis/results/revision7_summary.txt
#         reanalysis/results/revision7.rds
# Runtime: a few minutes. T1 is the slow part.
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision7_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }
suppressMessages({library(glmnet)})

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
N_MIN <- 20; SPAN_MIN <- 20

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]

load_set <- function(f) {
  d <- read.delim(f, stringsAsFactors = FALSE)
  j <- match(d$run_accession, sm$run_accession)
  data.frame(run = d$run_accession, age = suppressWarnings(as.numeric(d$age)),
             cohort = d$cohort_id, region = sm$region[j], route = sm$route[j],
             stringsAsFactors = FALSE)
}
prep <- function(d) {
  d <- d[!is.na(d$age) & d$age > 0 & d$run %in% rownames(G), , drop = FALSE]
  d <- d[!duplicated(d$run), , drop = FALSE]
  M <- G[d$run, , drop = FALSE]
  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  X <- clr(M[, K, drop = FALSE])
  list(d = d, X = X, K = K)
}
pool_r <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(k = k, r = NA, lo = NA, hi = NA))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zr <- sum(w2 * z) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(k = k, r = tanh(zr), lo = tanh(zr - 1.96 * sr), hi = tanh(zr + 1.96 * sr))
}
# one-way ANOVA R-squared of y on a grouping factor
eta2 <- function(y, g) {
  ok <- is.finite(y); y <- y[ok]; g <- as.character(g)[ok]
  gm <- mean(y); mu <- tapply(y, g, mean); nn <- table(g)
  ssb <- sum(nn[names(mu)] * (mu - gm)^2); sst <- sum((y - gm)^2)
  if (sst <= 0) return(NA_real_)
  as.numeric(ssb / sst)
}

P  <- prep(load_set("reanalysis/data/analysis_set_triad_excluded_AB.tsv"))
d  <- P$d; X <- P$X
say("corpus: %d samples, %d cohorts, %d genera\n", nrow(d), length(unique(d$cohort)), ncol(X))

# evaluable cohorts, as the manuscript defines them
ag <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
EV <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
inf <- which(d$cohort %in% EV)
say("evaluable cohorts: %d, samples %d\n\n", length(EV), length(inf))

# the random-fold fit on the evaluable rows, exactly as the manuscript reports
dd <- d[inf, , drop = FALSE]; XX <- X[inf, , drop = FALSE]
k  <- FF(nrow(dd))
pred <- numeric(nrow(dd)); sm_pred <- rep(NA_real_, nrow(dd))
for (i in 1:5) {
  te <- k == i
  cv <- cv.glmnet(XX[!te, , drop = FALSE], dd$age[!te], alpha = 0.5,
                  foldid = FF(sum(!te)), standardize = TRUE)
  pred[te] <- as.numeric(predict(cv, XX[te, , drop = FALSE], s = "lambda.min"))
  mu <- tapply(dd$age[!te], dd$cohort[!te], mean)
  sm_pred[te] <- mu[as.character(dd$cohort[te])]
}
say("reproduced random-fold MAE          : %.3f  (manuscript 9.656)\n", mean(abs(pred - dd$age)))
say("reproduced study-mean predictor MAE : %.3f  (manuscript 9.446)\n\n", mean(abs(sm_pred - dd$age), na.rm = TRUE))

# ---------------------------------------------------------------- T1
say("=========================================================\n")
say("T1  is study identity recoverable from the features?\n\n")
T1 <- NULL
ok <- try({
  y  <- factor(as.character(dd$cohort))
  hit <- rep(NA, nrow(dd))
  for (i in 1:5) {
    te <- k == i
    ytr <- droplevels(y[!te])
    # cohorts with a single training sample cannot be fitted; drop those rows
    keep <- !te & (as.character(y) %in% levels(ytr))
    fit <- glmnet(XX[keep, , drop = FALSE], droplevels(y[keep]),
                  family = "multinomial", alpha = 0.5, nlambda = 30,
                  standardize = TRUE)
      lam <- fit$lambda[length(fit$lambda)]
    pr  <- predict(fit, XX[te, , drop = FALSE], s = lam, type = "class")
    hit[te] <- as.character(pr) == as.character(y[te])
  }
  T1 <- mean(hit, na.rm = TRUE)
  base_major <- max(table(dd$cohort)) / nrow(dd)
  base_unif  <- 1 / length(unique(dd$cohort))
  say("  top-1 accuracy, cohort predicted from the features : %.3f\n", T1)
  say("  baseline, always guess the largest cohort          : %.3f\n", base_major)
  say("  baseline, uniform over %2d cohorts                  : %.3f\n", length(unique(dd$cohort)), base_unif)
  say("  accuracy divided by largest-cohort baseline        : %.1f x\n", T1 / base_major)
  TRUE
}, silent = TRUE)
if (inherits(ok, "try-error")) say("  T1 FAILED: %s\n", conditionMessage(attr(ok, "condition")))

# ---------------------------------------------------------------- T2
say("\n=========================================================\n")
say("T2  do the predictions cluster by study more than age does?\n\n")
e_age  <- eta2(dd$age,  dd$cohort)
e_pred <- eta2(pred,    dd$cohort)
e_sm   <- eta2(sm_pred, dd$cohort)
say("  between-study share of variance in TRUE age      : %.3f\n", e_age)
say("  between-study share of variance in PREDICTED age : %.3f\n", e_pred)
say("  between-study share for the study-mean predictor : %.3f  (1.000 by construction)\n", e_sm)
say("  ratio, predicted to true                         : %.2f\n", e_pred / e_age)
say("\n  Reading: a ratio near 1 means the model reproduces age's own\n")
say("  between-study structure and no more. A ratio well above 1 means the\n")
say("  predictions are more study-stratified than age itself, which is\n")
say("  study recognition in excess of what age justifies.\n")

# ---------------------------------------------------------------- T3
say("\n=========================================================\n")
say("T3  where does the accuracy live?\n\n")
mu_true <- tapply(dd$age, dd$cohort, mean)
mu_pred <- tapply(pred,   dd$cohort, mean)
r_between <- cor(mu_pred, mu_true[names(mu_pred)])
wr <- sapply(unique(dd$cohort), function(c0) {
  i <- dd$cohort == c0
  if (sum(i) >= N_MIN && diff(range(dd$age[i])) >= SPAN_MIN)
    suppressWarnings(cor(pred[i], dd$age[i])) else NA })
nnc <- sapply(unique(dd$cohort), function(c0) sum(dd$cohort == c0))
pw  <- pool_r(wr, nnc)
say("  BETWEEN-study correlation of mean predicted on mean true age : %.3f  (%d cohorts)\n",
    r_between, length(mu_pred))
say("  pooled WITHIN-study correlation on the same fit              : %.3f [%.3f, %.3f]\n",
    pw["r"], pw["lo"], pw["hi"])
# decompose the absolute error
err <- pred - dd$age
bias_c <- tapply(err, dd$cohort, mean)
say("\n  mean absolute error, as fitted                    : %.3f\n", mean(abs(err)))
say("  after removing each cohort's own mean error        : %.3f\n",
    mean(abs(err - bias_c[as.character(dd$cohort)])))
say("  so locating the study mean is worth               : %.3f years\n",
    mean(abs(err)) - mean(abs(err - bias_c[as.character(dd$cohort)])))

# ---------------------------------------------------------------- T4
say("\n=========================================================\n")
say("T4  does supplying study identity explicitly add anything?\n\n")
T4 <- NULL
ok4 <- try({
  cohs <- sort(unique(as.character(dd$cohort)))
  Dm <- matrix(0, nrow(dd), length(cohs) - 1,
               dimnames = list(NULL, paste0("study_", cohs[-1])))
  for (j in seq_along(cohs[-1])) Dm[, j] <- as.integer(dd$cohort == cohs[-1][j])
  XD <- cbind(XX, Dm)
  pd <- numeric(nrow(dd))
  for (i in 1:5) {
    te <- k == i
    cv <- cv.glmnet(XD[!te, , drop = FALSE], dd$age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    pd[te] <- as.numeric(predict(cv, XD[te, , drop = FALSE], s = "lambda.min"))
  }
  T4 <- mean(abs(pd - dd$age))
  say("  features only                        : %.3f\n", mean(abs(pred - dd$age)))
  say("  features + explicit study indicators : %.3f\n", T4)
  say("  study-mean predictor alone           : %.3f\n", mean(abs(sm_pred - dd$age), na.rm = TRUE))
  say("  change from adding the indicators    : %+.3f years\n", T4 - mean(abs(pred - dd$age)))
  say("\n  Reading: a change near zero means the features already carry the\n")
  say("  study information, so nothing is gained by naming it. A large drop\n")
  say("  means they do not, and the random-fold advantage is then better\n")
  say("  explained by overlapping training and test distributions than by\n")
  say("  the model recognising studies.\n")
  TRUE
}, silent = TRUE)
if (inherits(ok4, "try-error")) say("  T4 FAILED: %s\n", conditionMessage(attr(ok4, "condition")))

saveRDS(list(T1_acc = T1, eta2_age = e_age, eta2_pred = e_pred,
             r_between = r_between, pooled_within = pw, T4_mae = T4,
             mae_random = mean(abs(pred - dd$age)),
             mae_studymean = mean(abs(sm_pred - dd$age), na.rm = TRUE),
             per_cohort_bias = bias_c),
        "reanalysis/results/revision7.rds")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote revision7_summary.txt and revision7.rds\n")
sink()
