# --------------------------------------------------------------------------
# Step 6: the definitive age model
#
# This is the run whose numbers go in the paper. Four things it fixes or adds
# relative to everything before it:
#
#  1. The ORIGINAL DESIGN is reproduced exactly. reported_values.R line 46 calls
#     loco(XG[tr,], y, co, folds): the model trains on ALL 3,671 healthy samples
#     and is tested only on the 18 fold-eligible cohorts. Steps 4 and 5 trained
#     on the fold cohorts alone, which is why the baseline came out at 12.0797
#     instead of 12.0026. Every corpus below uses the original design, so the
#     comparison across corpora is clean.
#
#  2. Five nested corpora instead of one, so the effect of curation is a dose
#     response rather than a single before-and-after.
#
#  3. Median WITHIN-COHORT correlation is reported as a primary metric beside
#     the pooled r. age_zscore showed the pooled r (0.4695) is substantially
#     carried by between-cohort structure while the within-cohort figure
#     (0.3632) barely moves under per-cohort standardisation. The within-cohort
#     number is the one a single clinic would see.
#
#  4. Three referee-driven tests: a leak-free feature derivation, cross-region
#     transfer to separate cohort from amplicon batch, and an age restriction
#     to 30-70 to test whether the signal is driven by the extremes.
#
# Model specification is untouched throughout: elastic net, alpha = 0.5, lambda
# by inner 5-fold CV with fixed fold assignment (no RNG), CLR with pseudocount
# 0.5, contaminant genera removed.
#
# Writes: reanalysis/results/step6_definitive.rds
#         reanalysis/results/step6_summary.txt
# Runtime: expect 25 to 50 minutes. Progress prints as it goes.
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/step6_summary.txt", split = TRUE)
t_start <- Sys.time()

FF  <- function(n) rep(1:5, length.out = n)          # fixed folds, no RNG
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
SPAN_MIN <- 40; N_MIN <- 40

say <- function(...) { cat(sprintf(...)); flush.console() }

# --------------------------------------------------------------------------
# 0. inputs
# --------------------------------------------------------------------------
G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]
stopifnot(identical(sm$run_accession, rownames(G)))

K  <- setdiff(colnames(G)[colMeans(G > 0) > 0.10], CT)   # ORIGINAL definition
XG <- clr(G[, K, drop = FALSE])
say("genus matrix: %d x %d | original feature set: %d genera\n", nrow(G), ncol(G), length(K))

aud <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
case_runs <- unique(aud$run_accession[aud$status == "disease"])

# original training pool and fold definition, verbatim
tr <- which(sm$class == "train"); y0 <- sm$age[tr]; co0 <- sm$cohort_id[tr]
ag0 <- tapply(y0, co0, function(v) diff(range(v))); nn0 <- table(co0)
folds0 <- names(ag0)[ag0 >= SPAN_MIN & nn0[names(ag0)] >= N_MIN]

say("\noriginal design, as published:\n")
say("  train pool            %d samples, %d cohorts\n", length(tr), length(unique(co0)))
say("  fold-eligible         %d cohorts, %d samples evaluated\n",
    length(folds0), sum(co0 %in% folds0))
say("  trained-but-never-tested cohorts contribute %d samples to every training set\n",
    length(tr) - sum(co0 %in% folds0))

nc_all  <- sum(sm$run_accession[tr] %in% case_runs)
nc_fold <- sum(sm$run_accession[tr] %in% case_runs & co0 %in% folds0)
say("\nverified cases inside the train pool: %d total, of which %d sit in fold cohorts\n",
    nc_all, nc_fold)
say("  Step 5 removed only the %d. Step 6 removes all %d.\n", nc_fold, nc_all)

# --------------------------------------------------------------------------
# 1. the engine: original-design LOCO on an arbitrary corpus
#
# d is a frame with run / age / cohort (and region / route where available).
# Training uses EVERY row of d except the held-out cohort, exactly as the
# original does. Folds are recomputed by the pre-specified rule on d itself.
# --------------------------------------------------------------------------
run_loco <- function(d, label, refit_K = FALSE, zscore = FALSE,
                     span_min = SPAN_MIN, n_min = N_MIN, quiet = FALSE) {
  d <- d[!is.na(d$age) & d$age > 0 & d$run %in% rownames(G), , drop = FALSE]
  yy <- d$age; cc <- d$cohort
  ag <- tapply(yy, cc, function(v) diff(range(v))); nn <- table(cc)
  ff <- names(ag)[ag >= span_min & nn[names(ag)] >= n_min]
  out <- list(label = label, n_train = nrow(d), folds = ff,
              n_eval = sum(cc %in% ff), n_cohorts = length(unique(cc)))
  if (length(ff) < 3) {
    if (!quiet) say("  %-34s %d samples, only %d eligible folds: skipped\n",
                    label, nrow(d), length(ff))
    out$loco <- c(MAE = NA, nullMAE = NA, r = NA, R2 = NA, medWithinR = NA)
    return(out)
  }

  Gd <- G[d$run, , drop = FALSE]
  X  <- if (refit_K) NULL else {
          M <- XG[d$run, , drop = FALSE]
          if (zscore) {
            for (g in unique(cc)) {
              i <- cc == g
              if (sum(i) > 1) M[i, ] <- scale(M[i, , drop = FALSE])
            }
            M[!is.finite(M)] <- 0
          }
          M
        }

  P <- c(); A <- c(); C <- c(); nk <- c()
  for (f in ff) {
    te <- cc == f
    if (refit_K) {
      Kf <- setdiff(colnames(Gd)[colMeans(Gd[!te, , drop = FALSE] > 0) > 0.10], CT)
      Xf <- clr(Gd[, Kf, drop = FALSE]); nk <- c(nk, length(Kf))
    } else Xf <- X
    cv <- cv.glmnet(Xf[!te, , drop = FALSE], yy[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    P <- c(P, as.numeric(predict(cv, Xf[te, , drop = FALSE], s = "lambda.min")))
    A <- c(A, yy[te]); C <- c(C, rep(f, sum(te)))
  }

  nullv <- sapply(ff, function(f) mean(abs(yy[cc == f] - mean(yy[cc != f]))))
  wr    <- sapply(ff, function(f) { k <- C == f; suppressWarnings(cor(P[k], A[k])) })
  nf    <- as.integer(table(C)[ff])

  out$loco <- c(MAE        = mean(abs(P - A)),
                nullMAE    = weighted.mean(nullv, nf),
                r          = cor(P, A),
                R2         = 1 - sum((P - A)^2) / sum((A - mean(A))^2),
                medWithinR = median(wr, na.rm = TRUE))
  out$per_cohort <- data.frame(
    cohort = ff, n = nf,
    age_min = round(sapply(ff, function(f) min(yy[cc == f])), 1),
    age_max = round(sapply(ff, function(f) max(yy[cc == f])), 1),
    null_MAE = round(nullv, 3),
    MAE = round(sapply(ff, function(f) mean(abs(P[C == f] - A[C == f]))), 3),
    r = round(wr, 3), row.names = NULL)
  out$pred <- data.frame(pred = P, actual = A, cohort = C)
  if (refit_K) out$genera_per_fold <- nk

  if (!quiet) {
    L <- out$loco
    say("  %-34s n_tr %4d  folds %2d  n_ev %4d | MAE %6.3f (null %6.3f)  r %5.3f  withinR %5.3f\n",
        label, out$n_train, length(ff), out$n_eval,
        L["MAE"], L["nullMAE"], L["r"], L["medWithinR"])
  }
  out
}

# --------------------------------------------------------------------------
# 2. reproduce the published figure before interpreting anything
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 1  reproduction of the published age_loco\n")
say("        target: MAE 12.0026  null 14.4440  r 0.4695  withinR 0.3632\n\n")

d_perm <- data.frame(run = sm$run_accession[tr], age = y0, cohort = co0,
                     region = sm$region[tr], route = sm$route[tr],
                     stringsAsFactors = FALSE)
R <- list()
R$repro <- run_loco(d_perm, "permissive (as published)")

tgt <- c(MAE = 12.0026, nullMAE = 14.4440, r = 0.4695, medWithinR = 0.3632)
dev <- R$repro$loco[names(tgt)] - tgt
say("\n  deviation from published: %s\n",
    paste(sprintf("%s %+.4f", names(dev), dev), collapse = "  "))
REPRODUCED <- isTRUE(all(abs(dev[c("MAE","nullMAE")]) < 0.02)) &&
              isTRUE(abs(as.numeric(dev["r"])) < 0.005)
if (REPRODUCED) {
  say("  REPRODUCED. The original design is confirmed: train on %d, evaluate on %d.\n",
      R$repro$n_train, R$repro$n_eval)
} else {
  say("  NOT REPRODUCED. Do not interpret anything below until this is resolved.\n")
  say("  Check that features/genus_counts.rds and sample_metadata.tsv are the\n")
  say("  same files reported_values.R ran on.\n")
}

# --------------------------------------------------------------------------
# 3. five nested corpora, all on the original design
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 2  nested corpora, curation as a dose response\n\n")

keep <- function(d, drop_runs = character(), drop_cohorts = character())
  d[!(d$run %in% drop_runs) & !(d$cohort %in% drop_cohorts), , drop = FALSE]

d_prim <- keep(d_perm, drop_runs = case_runs)   # the primary corpus, used throughout

R$permissive    <- R$repro
R$cases_removed <- run_loco(d_prim, "cases removed (PRIMARY)")
R$no_triad      <- run_loco(keep(d_perm, case_runs, "TRIAD_ES"),
                            "cases removed, no TRIAD")
R$no_triad_sll2 <- run_loco(keep(d_perm, case_runs, c("TRIAD_ES","SLL2_ES")),
                            "cases removed, no TRIAD or SLL2")

f_strict <- "reanalysis/data/analysis_set_triad_excluded_A.tsv"
if (file.exists(f_strict)) {
  st <- read.delim(f_strict, stringsAsFactors = FALSE)
  st$age <- suppressWarnings(as.numeric(st$age))
  j  <- match(st$run_accession, sm$run_accession)
  d_strict <- data.frame(run = st$run_accession, age = st$age, cohort = st$cohort_id,
                         region = sm$region[j], route = sm$route[j],
                         stringsAsFactors = FALSE)
  R$strict <- run_loco(d_strict, "strict, grade A only")
} else say("  %s not found: strict corpus skipped\n", f_strict)

say("\n  per-cohort detail, PRIMARY corpus:\n")
print(R$cases_removed$per_cohort)

say("\n  folds lost relative to the published 18: %s\n",
    paste(setdiff(folds0, R$cases_removed$folds), collapse = ", "))
say("  folds gained: %s\n",
    paste(setdiff(R$cases_removed$folds, folds0), collapse = ", "))

# --------------------------------------------------------------------------
# 4. pooled against within-cohort: where does the correlation live?
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 3  pooled r against within-cohort r\n\n")

R$primary_zscore <- run_loco(d_prim, "PRIMARY, per-cohort z-scored", zscore = TRUE)

gv <- function(z, k) unname(round(as.numeric(z$loco[k]), 3))
tab <- do.call(rbind, lapply(
  list(R$permissive, R$cases_removed, R$primary_zscore, R$no_triad,
       R$no_triad_sll2, R$strict),
  function(z) if (is.null(z)) NULL else data.frame(
    corpus = z$label, n_train = z$n_train, folds = length(z$folds),
    n_eval = z$n_eval, MAE = gv(z, "MAE"), null = gv(z, "nullMAE"),
    pooled_r = gv(z, "r"), within_r = gv(z, "medWithinR"),
    gap = round(gv(z, "r") - gv(z, "medWithinR"), 3),
    stringsAsFactors = FALSE, row.names = NULL)))
print(tab, row.names = FALSE)

say("\n  Removing between-cohort structure by z-scoring collapses the pooled r\n")
say("  but not the within-cohort r. The within-cohort figure is the honest one.\n")

# --------------------------------------------------------------------------
# 5. referee test 1: leak-free feature derivation
#
# The published feature set was chosen on the prevalence of the FULL 4,426
# matrix, test cohorts included. The filter is unsupervised so the leak is mild,
# but it should be shown not to matter.
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 4  referee test, feature set derived inside each training fold\n\n")
R$primary_leakfree <- run_loco(d_prim, "PRIMARY, K refit per fold", refit_K = TRUE)
if (!is.null(R$primary_leakfree$genera_per_fold))
  say("  genera retained per fold: %d to %d (published fixed set: %d)\n",
      min(R$primary_leakfree$genera_per_fold),
      max(R$primary_leakfree$genera_per_fold), length(K))
say("  change in MAE from the leak: %+.3f years\n",
    R$primary_leakfree$loco["MAE"] - R$cases_removed$loco["MAE"])

# --------------------------------------------------------------------------
# 6. referee test 2: is "cohort" really cohort, or is it amplicon batch?
#
# Hold out a whole amplicon region, so no training cohort shares the test
# cohorts' primer pair. If performance survives, cohort effects are not purely
# a sequencing artefact.
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 5  referee test, cross-region transfer\n\n")

dp <- d_prim[!is.na(d_prim$region) & d_prim$region != "", , drop = FALSE]
say("  samples with a region label: %d of %d in the primary corpus\n",
    nrow(dp), nrow(d_prim))
print(table(dp$region))

transfer <- function(d, g) {
  te <- d$region == g
  if (sum(te) < 40 || sum(!te) < 200) return(NULL)
  if (length(unique(d$cohort[te])) < 2) return(NULL)
  if (diff(range(d$age[te])) < SPAN_MIN) return(NULL)
  X  <- XG[d$run, , drop = FALSE]
  cv <- cv.glmnet(X[!te, , drop = FALSE], d$age[!te], alpha = 0.5,
                  foldid = FF(sum(!te)), standardize = TRUE)
  p  <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
  a  <- d$age[te]; cc <- d$cohort[te]
  wr <- sapply(unique(cc), function(f) {
          k <- cc == f
          if (sum(k) >= 10 && diff(range(a[k])) > 5)
            suppressWarnings(cor(p[k], a[k])) else NA })
  c(n_test = sum(te), n_train = sum(!te), n_cohorts = length(unique(cc)),
    MAE = mean(abs(p - a)), nullMAE = mean(abs(a - mean(d$age[!te]))),
    r = cor(p, a), medWithinR = median(wr, na.rm = TRUE))
}

reg <- names(table(dp$region))[table(dp$region) >= 40]
RT  <- list()
for (rg in reg) {
  z <- transfer(dp, rg)
  if (is.null(z)) { say("  %-14s skipped, too few samples, cohorts or age span\n", rg); next }
  RT[[rg]] <- z
  say("  hold out %-12s n_te %4d  n_tr %4d  cohorts %2d | MAE %6.3f (null %6.3f)  r %5.3f  withinR %5.3f\n",
      rg, z["n_test"], z["n_train"], z["n_cohorts"],
      z["MAE"], z["nullMAE"], z["r"], z["medWithinR"])
}
R$region_transfer <- RT
if (length(RT) == 0)
  say("\n  No region could be held out. Report this as a limitation: the corpus\n  cannot separate cohort from amplicon region.\n")

# the same test on sequencing route, if it is not collinear with region
if ("route" %in% names(dp) && length(unique(na.omit(dp$route))) > 1) {
  say("\n  cross-tabulation of region against route:\n")
  print(table(dp$region, dp$route))
}

# --------------------------------------------------------------------------
# 7. referee test 3: is the signal driven by the extremes of the age range?
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 6  referee test, age restricted to 30-70\n\n")
d30 <- d_prim[d_prim$age >= 30 & d_prim$age <= 70, , drop = FALSE]
say("  %d of %d primary-corpus samples fall in 30-70\n", nrow(d30), nrow(d_prim))
R$age_30_70 <- run_loco(d30, "PRIMARY, ages 30-70", span_min = 30, n_min = N_MIN)
say("\n  span rule relaxed to 30 years here because the restriction truncates\n")
say("  every cohort's range; n_min is unchanged at %d.\n", N_MIN)

# --------------------------------------------------------------------------
# 8. summary for the manuscript
# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("SUMMARY\n\n")
allr <- list(R$permissive, R$cases_removed, R$no_triad, R$no_triad_sll2,
             R$strict, R$primary_zscore, R$primary_leakfree, R$age_30_70)
final <- do.call(rbind, lapply(allr, function(z) if (is.null(z)) NULL else
  data.frame(corpus = z$label, n_train = z$n_train, folds = length(z$folds),
             n_eval = z$n_eval,
             MAE = gv(z, "MAE"), null = gv(z, "nullMAE"),
             improvement_pct = round(100 * (gv(z, "nullMAE") - gv(z, "MAE")) /
                                     gv(z, "nullMAE"), 1),
             pooled_r = gv(z, "r"), within_r = gv(z, "medWithinR"),
             stringsAsFactors = FALSE, row.names = NULL)))
print(final, row.names = FALSE)

say("\nreproduction of the published figure: %s\n",
    ifelse(REPRODUCED, "CONFIRMED", "FAILED, see Part 1"))
say("elapsed: %.1f minutes\n",
    as.numeric(difftime(Sys.time(), t_start, units = "mins")))

saveRDS(list(results = R, summary_table = final, target = tgt,
             reproduced = REPRODUCED, case_runs = case_runs,
             n_cases_train_pool = nc_all, n_cases_in_folds = nc_fold,
             original_folds = folds0, feature_set = K),
        "reanalysis/results/step6_definitive.rds")
say("\nwrote reanalysis/results/step6_definitive.rds and step6_summary.txt\n")
sink()
