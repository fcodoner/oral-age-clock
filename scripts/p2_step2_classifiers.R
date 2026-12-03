# --------------------------------------------------------------------------
# PAPER 2, STEP 2: cross-cohort disease classification, with the benchmarks
#
# Three comparisons have enough cohorts for a cross-study classifier:
#   OSCC                4 cohorts, 234 cases, 184 controls
#   oral lichen planus  3 cohorts,  94 cases,  51 controls
#   periodontitis       2 cohorts,  74 cases,  50 controls
#
# SOUTHKORE_13236 holds 168 head-and-neck cancer cases and 141 controls and is
# the only cohort with that diagnosis. It is therefore NOT added to the OSCC
# training pool. It is held out entirely as an external validation: a different
# population and a broader diagnostic category, never seen in training. That is
# a stronger generalisation test than 168 extra training cases, and it is the
# only external validation this corpus can provide.
#
# Why every AUC is reported beside two benchmarks. Step 1 showed case-control
# age gaps above 10 years in eight comparisons, including 13.3 and 14.4 years in
# two of the four OSCC cohorts, and significant depth differences in seven,
# including a 3.3-fold difference between the lichen planus cases and controls
# of WANG16_CN. A classifier can reach a high AUC from either. So each fold
# reports, on identical samples and identical folds:
#   microbiome         elastic net on CLR genus abundances
#   age only           logistic regression on age
#   depth only         logistic regression on log sequencing depth
#   microbiome + age   both, to show what the microbiome adds over age
# A microbiome AUC that does not exceed the age-only AUC is not evidence of a
# microbial signal, however high it is.
#
# Rarefaction to a common depth is the primary analysis because of the depth
# differences; the unrarefied result is reported beside it as a sensitivity.
# The prevalence filter is computed on the TRAINING cohorts only, so no
# information from the held-out cohort enters feature selection.
#
# Writes: reanalysis_paper2/results/p2_step2_classifiers.txt
#         reanalysis_paper2/results/p2_step2_auc.tsv
#         reanalysis_paper2/results/p2_step2.rds
# Runtime: a few minutes.
# --------------------------------------------------------------------------
suppressMessages({library(glmnet); library(vegan)})
dir.create("reanalysis_paper2/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis_paper2/results/p2_step2_classifiers.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
set.seed(1)

DEPTH   <- 10000   # rarefaction target
MIN_CV  <- 30      # samples needed before within-cohort cross-validation is attempted
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }

# Mann-Whitney AUC, so no extra package is needed
AUC <- function(score, y) {
  ok <- is.finite(score) & !is.na(y); score <- score[ok]; y <- y[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 2 || n0 < 2) return(NA_real_)
  r <- rank(score)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
# stratified fold assignment, so no inner fold can end up single-class
sfold <- function(y, k = 5) {
  f <- integer(length(y))
  for (lv in unique(y)) { i <- which(y == lv); f[i] <- rep(1:k, length.out = length(i)) }
  f
}

G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
say("genus matrix: %d samples x %d genera\n", nrow(G), ncol(G))

# rarefied counts, once
dep <- rowSums(G)
keepd <- dep >= DEPTH
GR <- matrix(NA_real_, nrow(G), ncol(G), dimnames = dimnames(G))
GR[keepd, ] <- suppressWarnings(rrarefy(G[keepd, , drop = FALSE], DEPTH))
say("rarefied to %s reads: %d of %d samples retained\n",
    format(DEPTH, big.mark = ","), sum(keepd), nrow(G))

load_cc <- function(tag) {
  f <- sprintf("reanalysis_paper2/data/cc_%s.tsv", tag)
  if (!file.exists(f)) { say("  missing: %s\n", f); return(NULL) }
  d <- read.delim(f, stringsAsFactors = FALSE)
  d <- d[d$run_accession %in% rownames(G), , drop = FALSE]
  d$y <- as.integer(d$arm == "case")
  d$age <- suppressWarnings(as.numeric(d$age))
  d$depth <- rowSums(G[d$run_accession, , drop = FALSE])
  d
}

# --------------------------------------------------------------------------
# one train/test split, four models, identical samples
# --------------------------------------------------------------------------
fit_split <- function(d, tr, te, rare = TRUE) {
  M <- if (rare) GR else G
  r  <- d$run_accession
  ok <- !is.na(M[r, 1])                      # rarefaction drops shallow samples
  tr <- tr & ok; te <- te & ok
  if (sum(d$y[tr] == 1) < 5 || sum(d$y[tr] == 0) < 5 ||
      sum(d$y[te] == 1) < 3 || sum(d$y[te] == 0) < 3) return(NULL)
  Mtr <- M[r[tr], , drop = FALSE]
  K <- setdiff(colnames(Mtr)[colMeans(Mtr > 0) > 0.10], CT)   # training only
  if (length(K) < 10) return(NULL)
  X <- clr(M[r, K, drop = FALSE])
  y <- d$y
  out <- c(n_case = sum(y[te] == 1), n_ctrl = sum(y[te] == 0), n_train = sum(tr),
           n_genera = length(K))

  cv <- cv.glmnet(X[tr, , drop = FALSE], y[tr], family = "binomial", alpha = 0.5,
                  foldid = sfold(y[tr]), standardize = TRUE)
  out["auc_micro"] <- AUC(as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min")), y[te])

  ag <- is.finite(d$age)
  if (sum(ag & tr) > 10 && sum(ag & te) > 5) {
    gm <- suppressWarnings(glm(y ~ age, binomial, data = d[tr & ag, ]))
    out["auc_age"] <- AUC(predict(gm, d[te & ag, ]), y[te & ag])
  } else out["auc_age"] <- NA
  gd <- suppressWarnings(glm(y ~ log(depth), binomial, data = d[tr, ]))
  out["auc_depth"] <- AUC(predict(gd, d[te, ]), y[te])

  if (sum(ag & tr) > 10 && sum(ag & te) > 5) {
    XA <- cbind(X, age = ifelse(is.finite(d$age), d$age, mean(d$age, na.rm = TRUE)))
    cv2 <- cv.glmnet(XA[tr, , drop = FALSE], y[tr], family = "binomial", alpha = 0.5,
                     foldid = sfold(y[tr]), standardize = TRUE)
    out["auc_micro_age"] <- AUC(as.numeric(predict(cv2, XA[te, , drop = FALSE],
                                                   s = "lambda.min")), y[te])
  } else out["auc_micro_age"] <- NA
  out
}

RES <- list()
report <- function(tag, label) {
  d <- load_cc(tag); if (is.null(d)) return(invisible(NULL))
  cohs <- sort(unique(d$cohort_id))
  say("\n=========================================================\n")
  say("%s\n", label)
  say("  %d samples, %d cases, %d controls, %d cohorts\n\n",
      nrow(d), sum(d$y == 1), sum(d$y == 0), length(cohs))
  for (rare in c(TRUE, FALSE)) {
    say("  %s\n", ifelse(rare, sprintf("rarefied to %s reads (primary)",
        format(DEPTH, big.mark = ",")), "unrarefied (sensitivity)"))
    if (length(cohs) >= 2) {
      say("  %-18s %5s %5s %6s | %8s %8s %8s %8s\n", "held-out cohort", "case", "ctrl",
          "genera", "microb", "age", "depth", "micr+age")
      rows <- list()
      for (f in cohs) {
        z <- fit_split(d, d$cohort_id != f, d$cohort_id == f, rare)
        if (is.null(z)) { say("  %-18s skipped, an arm is too small\n", f); next }
        rows[[f]] <- z
        say("  %-18s %5d %5d %6d | %8.3f %8.3f %8.3f %8.3f\n", f, z["n_case"], z["n_ctrl"],
            z["n_genera"], z["auc_micro"], z["auc_age"], z["auc_depth"], z["auc_micro_age"])
      }
      if (length(rows)) {
        A <- as.data.frame(do.call(rbind, rows)); A$cohort <- rownames(A)
        A$condition <- tag; A$design <- "leave-one-cohort-out"
        A$rarefied <- rare
        say("  %-18s %5s %5s %6s | %8.3f %8.3f %8.3f %8.3f   <- median\n", "", "", "", "",
            median(A$auc_micro, na.rm = TRUE), median(A$auc_age, na.rm = TRUE),
            median(A$auc_depth, na.rm = TRUE), median(A$auc_micro_age, na.rm = TRUE))
        say("  microbiome beats age-only in %d of %d held-out cohorts\n",
            sum(A$auc_micro > A$auc_age, na.rm = TRUE), sum(is.finite(A$auc_age)))
        RES[[paste(tag, rare, "loco", sep = "_")]] <<- A
      }
    }
    # within-cohort five-fold, for the comparison that matters to paper 1
    say("\n  within-cohort five-fold, same samples:\n")
    wrows <- list()
    for (f in cohs) {
      i <- d$cohort_id == f
      if (sum(i) < MIN_CV) { say("  %-18s only %d samples, skipped\n", f, sum(i)); next }
      k <- integer(nrow(d)); k[i] <- sfold(d$y[i])
      fa <- rep(NA_real_, 5)
      for (q in 1:5) {
        z <- fit_split(d, i & k != q, i & k == q, rare)
        if (!is.null(z)) fa[q] <- z["auc_micro"]
      }
      if (sum(is.finite(fa)) < 3) {
        say("  %-18s fewer than 3 usable folds, skipped\n", f); next }
      a <- mean(fa, na.rm = TRUE)
      wrows[[f]] <- c(n = sum(i), auc_within = a)
      say("  %-18s n %4d | microbiome AUC %.3f  (%d of 5 folds usable)\n",
          f, sum(i), a, sum(is.finite(fa)))
    }
    if (length(wrows)) {
      W <- as.data.frame(do.call(rbind, wrows)); W$cohort <- rownames(W)
      W$condition <- tag; W$rarefied <- rare
      RES[[paste(tag, rare, "within", sep = "_")]] <<- W
      say("  median within-cohort AUC %.3f\n", median(W$auc_within, na.rm = TRUE))
    }
    cat("\n")
  }
}

report("oscc",               "OSCC: four cohorts, leave-one-cohort-out")
report("oral_lichen_planus", "Oral lichen planus: three cohorts")
report("periodontitis",      "Periodontitis: two cohorts")

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("EXTERNAL VALIDATION: train on all four OSCC cohorts, test on SOUTHKORE_13236\n")
say("  a different population and a broader diagnostic category (HNSCC), never\n")
say("  seen in training. SOUTHKORE is not in the OSCC training pool.\n\n")
o <- load_cc("oscc"); h <- load_cc("hnscc")
if (!is.null(o) && !is.null(h)) {
  cmb <- rbind(o[, c("run_accession","cohort_id","arm","age","y","depth")],
               h[, c("run_accession","cohort_id","arm","age","y","depth")])
  for (rare in c(TRUE, FALSE)) {
    z <- fit_split(cmb, cmb$cohort_id != "SOUTHKORE_13236",
                   cmb$cohort_id == "SOUTHKORE_13236", rare)
    if (is.null(z)) { say("  %s: an arm too small\n", ifelse(rare, "rarefied", "unrarefied")); next }
    say("  %-12s test %d cases / %d controls | microbiome %.3f  age %.3f  depth %.3f  micr+age %.3f\n",
        ifelse(rare, "rarefied", "unrarefied"), z["n_case"], z["n_ctrl"],
        z["auc_micro"], z["auc_age"], z["auc_depth"], z["auc_micro_age"])
    RES[[paste("hnscc_external", rare, sep = "_")]] <- as.data.frame(as.list(z))
  }
  say("\n  If the microbiome AUC here clearly exceeds the age-only AUC, an OSCC\n")
  say("  signature transfers to head-and-neck cancer in an unseen population.\n")
  say("  If it does not, the signature is anatomically or population specific,\n")
  say("  which is equally worth reporting.\n")
} else say("  cc_oscc.tsv or cc_hnscc.tsv not found\n")

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("SUMMARY\n\n")
if (length(RES)) {
  lo <- do.call(rbind, lapply(RES[grep("_loco$", names(RES))], function(z)
    z[, c("condition","design","rarefied","cohort","n_case","n_ctrl",
          "auc_micro","auc_age","auc_depth","auc_micro_age")]))
  if (!is.null(lo)) {
    lo <- lo[lo$rarefied, ]
    print(data.frame(condition = lo$condition, cohort = lo$cohort,
                     case = lo$n_case, ctrl = lo$n_ctrl,
                     microbiome = round(lo$auc_micro, 3), age = round(lo$auc_age, 3),
                     depth = round(lo$auc_depth, 3),
                     micro_minus_age = round(lo$auc_micro - lo$auc_age, 3)),
          row.names = FALSE)
    write.table(lo, "reanalysis_paper2/results/p2_step2_auc.tsv", sep = "\t",
                row.names = FALSE, quote = FALSE)
  }
}
saveRDS(RES, "reanalysis_paper2/results/p2_step2.rds")
say("  %d result blocks saved\n", length(RES))
say("\n  Read the micro_minus_age column first. A positive value is the only\n")
say("  evidence that the microbiome adds anything over knowing the age.\n")
say("\nwrote reanalysis_paper2/results/p2_step2_classifiers.txt, p2_step2_auc.tsv, p2_step2.rds\n")
sink()
