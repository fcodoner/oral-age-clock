# --------------------------------------------------------------------------
# PAPER 2, STEP 3: age matching and confidence intervals
#
# Step 2 gave point estimates with no intervals, and three of nine comparisons
# sit within 0.07 of their age-only benchmark:
#
#   OSCC  KUMPITSCH20_EU   +0.023   case-control age gap 13.3 y
#   OSCC  WOLF17_EU        +0.065   age gap 14.4 y, and only 10 cases / 10 controls
#   peri  PORTUGAL_74247   -0.028   age gap 10.6 y
#
# Adding age as a model covariate does not settle those. It asks whether the
# microbiome adds to age, not whether the microbiome works when age is held
# fixed. Only matching asks the second question, and the second question is the
# one a referee will ask.
#
# Two procedures, both applied to the predictions from step 2's folds so that
# nothing is refitted on matched data (which would leak):
#
#   A  Stratified bootstrap of each held-out cohort, 2,000 draws, resampling
#      cases and controls separately so the class balance is preserved. Gives a
#      percentile confidence interval for every AUC in step 2.
#
#   B  One-to-one age matching within a tolerance, repeated 200 times with the
#      case order shuffled, computing the AUC on each matched subset. The
#      age-only AUC is computed on the identical matched subsets and should
#      collapse toward 0.5: that is the check that the matching worked, and it
#      is reported rather than assumed.
#
# A microbiome AUC that stays high on matched pairs while the age-only AUC
# falls to chance is evidence of a microbial signal independent of age. One
# that falls with it was an age effect.
#
# Writes: reanalysis_paper2/results/p2_step3_matching.txt
#         reanalysis_paper2/results/p2_step3_matched_auc.tsv
#         reanalysis_paper2/results/p2_step3.rds
# Runtime: a few minutes; the refitting is one model per fold, the rest is
# arithmetic.
# --------------------------------------------------------------------------
suppressMessages({library(glmnet); library(vegan)})
dir.create("reanalysis_paper2/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis_paper2/results/p2_step3_matching.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
set.seed(1)

DEPTH <- 10000; NBOOT <- 2000; NMATCH <- 200
TOL   <- c(5, 10)      # age-matching tolerances in years, both reported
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

G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
dep <- rowSums(G); keepd <- dep >= DEPTH
GR <- matrix(NA_real_, nrow(G), ncol(G), dimnames = dimnames(G))
GR[keepd, ] <- suppressWarnings(rrarefy(G[keepd, , drop = FALSE], DEPTH))
say("rarefied to %s reads: %d of %d samples retained\n\n",
    format(DEPTH, big.mark = ","), sum(keepd), nrow(G))

load_cc <- function(tag) {
  f <- sprintf("reanalysis_paper2/data/cc_%s.tsv", tag)
  if (!file.exists(f)) return(NULL)
  d <- read.delim(f, stringsAsFactors = FALSE)
  d <- d[d$run_accession %in% rownames(G), , drop = FALSE]
  d$y <- as.integer(d$arm == "case")
  d$age <- suppressWarnings(as.numeric(d$age))
  d
}

# --- fit one split and RETURN THE PREDICTIONS, not a summary
predict_split <- function(d, tr, te) {
  r <- d$run_accession; ok <- !is.na(GR[r, 1])
  tr <- tr & ok; te <- te & ok
  if (sum(d$y[tr] == 1) < 5 || sum(d$y[tr] == 0) < 5 ||
      sum(d$y[te] == 1) < 3 || sum(d$y[te] == 0) < 3) return(NULL)
  Mtr <- GR[r[tr], , drop = FALSE]
  K <- setdiff(colnames(Mtr)[colMeans(Mtr > 0) > 0.10], CT)
  if (length(K) < 10) return(NULL)
  X <- clr(GR[r, K, drop = FALSE])
  cv <- cv.glmnet(X[tr, , drop = FALSE], d$y[tr], family = "binomial", alpha = 0.5,
                  foldid = sfold(d$y[tr]), standardize = TRUE)
  sc <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
  ga <- suppressWarnings(glm(y ~ age, binomial, data = d[tr & is.finite(d$age), ]))
  sa <- as.numeric(predict(ga, d[te, ]))
  list(y = d$y[te], age = d$age[te], micro = sc, ageonly = sa, n_genera = length(K))
}

# --- A: stratified bootstrap confidence interval
boot_ci <- function(s, y, B = NBOOT) {
  i1 <- which(y == 1); i0 <- which(y == 0)
  if (length(i1) < 3 || length(i0) < 3) return(c(NA, NA))
  v <- replicate(B, {
    b <- c(i1[sample.int(length(i1), length(i1), replace = TRUE)],
           i0[sample.int(length(i0), length(i0), replace = TRUE)])
    AUC(s[b], y[b]) })
  unname(quantile(v, c(0.025, 0.975), na.rm = TRUE))
}

# --- B: one-to-one age matching, repeated
match_once <- function(age, y, tol) {
  i1 <- which(y == 1)
  ci <- i1[sample.int(length(i1))]          # never sample(x) on a length-1 vector
  oi <- which(y == 0); used <- logical(length(oi))
  keep <- integer(0)
  for (a in ci) {
    cand <- which(!used & is.finite(age[oi]) & abs(age[oi] - age[a]) <= tol)
    if (!length(cand)) next
    p <- cand[sample.int(length(cand), 1)]
    used[p] <- TRUE
    keep <- c(keep, a, oi[p])
  }
  keep
}
matched <- function(z, tol, R = NMATCH) {
  ok <- is.finite(z$age)
  if (sum(ok) < 10) return(NULL)
  am <- aa <- np <- rep(NA_real_, R)
  for (b in seq_len(R)) {
    k <- match_once(z$age, z$y, tol)
    if (length(k) < 10) next
    np[b] <- length(k) / 2
    am[b] <- AUC(z$micro[k], z$y[k])
    aa[b] <- AUC(z$ageonly[k], z$y[k])
  }
  if (sum(is.finite(am)) < 20) return(NULL)
  c(pairs = round(mean(np, na.rm = TRUE), 1),
    micro = mean(am, na.rm = TRUE),
    micro_lo = unname(quantile(am, 0.025, na.rm = TRUE)),
    micro_hi = unname(quantile(am, 0.975, na.rm = TRUE)),
    age = mean(aa, na.rm = TRUE),
    age_lo = unname(quantile(aa, 0.025, na.rm = TRUE)),
    age_hi = unname(quantile(aa, 0.975, na.rm = TRUE)))
}

ROWS <- list(); PRED <- list()
run_condition <- function(tag, label) {
  d <- load_cc(tag); if (is.null(d)) { say("  missing cc_%s.tsv\n", tag); return(invisible()) }
  cohs <- sort(unique(d$cohort_id))
  say("=========================================================\n%s\n\n", label)
  for (f in cohs) {
    z <- predict_split(d, d$cohort_id != f, d$cohort_id == f)
    if (is.null(z)) { say("  %-18s skipped\n", f); next }
    PRED[[paste(tag, f, sep = "|")]] <<- z
    am <- AUC(z$micro, z$y); aa <- AUC(z$ageonly, z$y)
    cm <- boot_ci(z$micro, z$y); ca <- boot_ci(z$ageonly, z$y)
    say("  %-18s n %3d case / %3d control\n", f, sum(z$y == 1), sum(z$y == 0))
    say("    unmatched   microbiome %.3f [%.3f, %.3f] | age %.3f [%.3f, %.3f]\n",
        am, cm[1], cm[2], aa, ca[1], ca[2])
    row <- data.frame(condition = tag, cohort = f, n_case = sum(z$y == 1),
                      n_ctrl = sum(z$y == 0), auc = am, lo = cm[1], hi = cm[2],
                      auc_age = aa, age_lo = ca[1], age_hi = ca[2],
                      analysis = "unmatched", tol = NA, pairs = NA,
                      stringsAsFactors = FALSE)
    ROWS[[length(ROWS) + 1]] <<- row
    for (tl in TOL) {
      mm <- matched(z, tl)
      if (is.null(mm)) { say("    matched +-%2dy  too few matchable pairs\n", tl); next }
      say("    matched +-%2dy  microbiome %.3f [%.3f, %.3f] | age %.3f [%.3f, %.3f]  (%.0f pairs)\n",
          tl, mm["micro"], mm["micro_lo"], mm["micro_hi"],
          mm["age"], mm["age_lo"], mm["age_hi"], mm["pairs"])
      ROWS[[length(ROWS) + 1]] <<- data.frame(condition = tag, cohort = f,
        n_case = sum(z$y == 1), n_ctrl = sum(z$y == 0),
        auc = mm["micro"], lo = mm["micro_lo"], hi = mm["micro_hi"],
        auc_age = mm["age"], age_lo = mm["age_lo"], age_hi = mm["age_hi"],
        analysis = "matched", tol = tl, pairs = mm["pairs"],
        stringsAsFactors = FALSE)
    }
    cat("\n")
  }
}

run_condition("oscc",               "OSCC: four cohorts")
run_condition("oral_lichen_planus", "Oral lichen planus: three cohorts")
run_condition("periodontitis",      "Periodontitis: two cohorts")

# --------------------------------------------------------------------------
say("=========================================================\n")
say("EXTERNAL VALIDATION: OSCC-trained, tested on SOUTHKORE_13236 (HNSCC)\n\n")
o <- load_cc("oscc"); h <- load_cc("hnscc")
if (!is.null(o) && !is.null(h)) {
  cmb <- rbind(o[, c("run_accession","cohort_id","arm","age","y")],
               h[, c("run_accession","cohort_id","arm","age","y")])
  z <- predict_split(cmb, cmb$cohort_id != "SOUTHKORE_13236",
                     cmb$cohort_id == "SOUTHKORE_13236")
  if (!is.null(z)) {
    PRED[["hnscc_external"]] <- z
    am <- AUC(z$micro, z$y); aa <- AUC(z$ageonly, z$y)
    cm <- boot_ci(z$micro, z$y); ca <- boot_ci(z$ageonly, z$y)
    say("  n %3d case / %3d control\n", sum(z$y == 1), sum(z$y == 0))
    say("    unmatched   microbiome %.3f [%.3f, %.3f] | age %.3f [%.3f, %.3f]\n",
        am, cm[1], cm[2], aa, ca[1], ca[2])
    ROWS[[length(ROWS) + 1]] <- data.frame(condition = "hnscc_external",
      cohort = "SOUTHKORE_13236", n_case = sum(z$y == 1), n_ctrl = sum(z$y == 0),
      auc = am, lo = cm[1], hi = cm[2], auc_age = aa, age_lo = ca[1], age_hi = ca[2],
      analysis = "unmatched", tol = NA, pairs = NA, stringsAsFactors = FALSE)
    for (tl in TOL) {
      mm <- matched(z, tl)
      if (is.null(mm)) { say("    matched +-%2dy  too few matchable pairs\n", tl); next }
      say("    matched +-%2dy  microbiome %.3f [%.3f, %.3f] | age %.3f [%.3f, %.3f]  (%.0f pairs)\n",
          tl, mm["micro"], mm["micro_lo"], mm["micro_hi"],
          mm["age"], mm["age_lo"], mm["age_hi"], mm["pairs"])
      ROWS[[length(ROWS) + 1]] <- data.frame(condition = "hnscc_external",
        cohort = "SOUTHKORE_13236", n_case = sum(z$y == 1), n_ctrl = sum(z$y == 0),
        auc = mm["micro"], lo = mm["micro_lo"], hi = mm["micro_hi"],
        auc_age = mm["age"], age_lo = mm["age_lo"], age_hi = mm["age_hi"],
        analysis = "matched", tol = tl, pairs = mm["pairs"], stringsAsFactors = FALSE)
    }
  }
} else say("  cc_oscc.tsv or cc_hnscc.tsv not found\n")

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("SUMMARY: matched at +-5 years, which is the figure to report\n\n")
A <- do.call(rbind, ROWS); rownames(A) <- NULL
write.table(A, "reanalysis_paper2/results/p2_step3_matched_auc.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)
m5 <- A[A$analysis == "matched" & !is.na(A$tol) & A$tol == 5, ]
if (nrow(m5)) {
  print(data.frame(condition = m5$condition, cohort = m5$cohort,
                   pairs = m5$pairs,
                   microbiome = sprintf("%.3f [%.3f, %.3f]", m5$auc, m5$lo, m5$hi),
                   age = sprintf("%.3f [%.3f, %.3f]", m5$auc_age, m5$age_lo, m5$age_hi),
                   beats_age = ifelse(m5$lo > m5$auc_age, "yes, interval above",
                               ifelse(m5$auc > m5$auc_age, "yes, intervals overlap", "no"))),
        row.names = FALSE)
  say("\n  'yes, interval above' means the microbiome's lower bound exceeds the\n")
  say("  age-only point estimate on the same matched pairs. That is the strongest\n")
  say("  per-cohort claim available from this design.\n")
  say("\n  Check the age column: on matched pairs it should sit near 0.500. Where it\n")
  say("  does not, the matching failed for that cohort and the matched microbiome\n")
  say("  figure is not interpretable either.\n")
}
saveRDS(list(rows = A, pred = PRED), "reanalysis_paper2/results/p2_step3.rds")
say("\nwrote reanalysis_paper2/results/p2_step3_matching.txt, p2_step3_matched_auc.tsv, p2_step3.rds\n")
sink()
