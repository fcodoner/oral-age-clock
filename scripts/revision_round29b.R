# --------------------------------------------------------------------------
# Paper 1, revision round 29b: does the validation-design effect survive a
# change of model class?
#
# WHY THIS EXISTS. The paper argues about salivary microbiome age clocks as a
# class, and tests one model: an elastic net at alpha = 0.5 on centred
# log-ratio genus features. The published clocks it criticises use random
# forests, gradient boosting and other nonlinear learners. A reviewer will
# ask, correctly, whether the gap between random five-fold and
# leave-one-cohort-out validation is a property of validation design or a
# property of this particular linear model. Until that is answered the
# conclusion has to be narrowed to the specification evaluated, which would
# cost the paper most of its reach.
#
# THIS IS NOT A MODEL COMPETITION. The question is whether the dissociation
# survives model class, not which learner predicts age best. No learner is
# tuned harder than another, none is selected on test performance, and the
# text that comes out of this must not claim any model is better. If the
# nonlinear learners turn out to predict better, that is reported as a fact
# about the learners and changes nothing about the design argument.
#
# WHAT IT DOES. Three learners through one harness, on identical outer folds,
# identical features, identical evaluated participants and identical metrics:
#
#   enet  elastic net, alpha = 0.5, lambda.min        the published model
#   rf    random forest, mtry tuned on inner folds    ranger or randomForest
#   gbm   gradient boosting, rounds tuned on inner    xgboost or gbm
#
# For each learner, all three designs the manuscript reports: leave-one-cohort-
# out on the full training pool, random five-fold over participant groups on
# the evaluated samples, and leave-one-cohort-out on matched pools, which is
# the comparison behind the paired study-level figure.
#
# Inner tuning folds are assigned by position, FF(length(tr)), because that is
# what the published pipeline does and Gate J below cannot pass otherwise. The
# grouped-inner-fold variant is round 24a's Part 2 nested control, which moved
# the error by 0.039 years; it is a separate question from model class and is
# not repeated here. Whatever the inner folds, the held-out study contributes
# nothing to them, because it is not in the training block at all.
#
# GATE J. The elastic net through this harness must reproduce round 24a on the
# primary corpus: sample-weighted leave-one-cohort-out MAE within 0.02 of
# 12.505, random five-fold within 0.02 of 9.847, and the two pooled
# correlations within 0.01 of 0.3165 and 0.3186. If it does not, this harness
# differs from the one that produced the paper and no nonlinear result from it
# means anything. That gate is the whole reason the elastic net is rerun here
# rather than its published numbers being quoted.
#
# PRE-STATED READINGS. Written before the script was run.
#
#   If both nonlinear learners show a positive MAE gap of broadly similar size
#   and a difference in pooled within-cohort correlation that stays near zero,
#   the dissociation is a property of validation design. The Results gain one
#   sentence and a supplementary table, and the conclusion keeps its current
#   scope.
#
#   If either nonlinear learner shows no MAE gap, the claim is narrowed to the
#   linear specification in the abstract, the Results and the Discussion, and
#   the title is reconsidered. That is a large loss and it is accepted if the
#   data say so.
#
#   If a nonlinear learner shows a materially higher leave-one-cohort-out
#   correlation than the elastic net, the paper has been understating what a
#   salivary clock can do across cohorts. That is reported in the Results and
#   in the Discussion's limitations, against our own argument, because a
#   reader deciding whether to build such a model needs it.
#
#   If a learner fails to fit or its package is unavailable, that is reported
#   as a gap rather than papered over with the two that worked.
#
# PACKAGES. Needs at least one of ranger or randomForest, and at least one of
# xgboost or gbm. If none is present the script stops immediately with the
# install line rather than running for half an hour and then failing.
#
# Expect 15 to 45 minutes. Writes:
#   reanalysis/results/revision29b_summary.txt
#   reanalysis/results/r29b_model_class.csv
#   reanalysis/results/r29b_per_study.csv
# --------------------------------------------------------------------------

suppressPackageStartupMessages(library(glmnet))
t0 <- Sys.time()
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision29b_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

N_MIN <- 20; SPAN_MIN <- 20
NTREE <- 500L
CT <- c("Variovorax", "Acinetobacter", "Stenotrophomonas", "Pseudomonas", "Ralstonia",
        "Sphingomonas", "Bradyrhizobium", "Methylobacterium", "Delftia", "Comamonas",
        "Burkholderia", "Cutibacterium", "Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
pool_z <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(r = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zz <- sum(w2 * z) / sum(w2); se <- sqrt(1 / sum(w2))
  c(r = tanh(zz), se = se, lo = tanh(zz - 1.96 * se), hi = tanh(zz + 1.96 * se))
}

have <- function(p) requireNamespace(p, quietly = TRUE)
RFPKG  <- if (have("ranger")) "ranger" else if (have("randomForest")) "randomForest" else NA
GBMPKG <- if (have("xgboost")) "xgboost" else if (have("gbm")) "gbm" else NA
say("round 29b  model-class benchmark\nstarted %s\n\n", format(t0))
say("random forest package     %s\n", ifelse(is.na(RFPKG), "NONE FOUND", RFPKG))
say("gradient boosting package %s\n", ifelse(is.na(GBMPKG), "NONE FOUND", GBMPKG))
if (is.na(RFPKG) && is.na(GBMPKG)) {
  say("\nNeither a random forest nor a boosting package is installed. Install one\n")
  say("of each and rerun:\n\n")
  say('  install.packages(c("ranger", "xgboost"))\n\n')
  say("Nothing was computed.\n")
  sink(); stop("no nonlinear learner available")
}

R24 <- readRDS("reanalysis/results/r24_corpus.rds")
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
d <- R24$CORP[[R24$PRIMARY]]
if (!("grp" %in% colnames(d))) { sink(); stop("corpus has no grp column; rerun round 24a") }
say("\ncorpus %s: %d runs, %d cohorts\n", R24$PRIMARY, nrow(d), length(unique(d$cohort)))

feat <- function(runs_fit, runs_apply) {
  s <- G[runs_fit, , drop = FALSE]
  K <- setdiff(colnames(s)[colMeans(s > 0) > 0.10], CT)
  list(fit = clr(G[runs_fit, K, drop = FALSE]),
       app = clr(G[runs_apply, K, drop = FALSE]), K = K)
}
eligible <- function(d) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v)))
  nn <- table(d$cohort)
  names(sp)[sp >= SPAN_MIN & nn[names(sp)] >= N_MIN]
}

# ---- one learner, one split ---------------------------------------------
# fid carries the grouped inner tuning folds. Every learner tunes on fid and
# nothing else, so no held-out study informs the model that predicts it.
fitpred <- function(learner, Xtr, ytr, Xte, fid) {
  if (learner == "enet") {
    cv <- cv.glmnet(Xtr, ytr, alpha = 0.5, foldid = fid, standardize = TRUE)
    return(as.numeric(predict(cv, Xte, s = "lambda.min")))
  }
  inner_mae <- function(f) {
    e <- numeric(0)
    for (k in sort(unique(fid))) {
      i2 <- which(fid == k); j2 <- which(fid != k)
      if (!length(i2) || length(j2) < 20) next
      pk <- f(Xtr[j2, , drop = FALSE], ytr[j2], Xtr[i2, , drop = FALSE])
      if (!length(pk) || anyNA(pk)) next
      e <- c(e, abs(pk - ytr[i2]))
    }
    if (!length(e)) return(Inf)
    mean(e)
  }
  if (learner == "rf") {
    p <- ncol(Xtr)
    grid <- unique(pmax(1L, as.integer(c(sqrt(p), p / 10, p / 3))))
    mk <- function(mt) function(A, y, B) {
      if (RFPKG == "ranger") {
        m <- ranger::ranger(x = A, y = y, num.trees = NTREE, mtry = mt,
                            min.node.size = 5, respect.unordered.factors = "ignore",
                            seed = 291, num.threads = 1, verbose = FALSE)
        as.numeric(stats::predict(m, data = B)$predictions)
      } else {
        set.seed(291)
        m <- randomForest::randomForest(x = A, y = y, ntree = NTREE, mtry = mt)
        as.numeric(stats::predict(m, newdata = B))
      }
    }
    sc <- vapply(grid, function(mt) inner_mae(mk(mt)), numeric(1))
    best <- grid[which.min(sc)]
    return(mk(best)(Xtr, ytr, Xte))
  }
  if (learner == "gbm") {
    if (GBMPKG == "xgboost") {
      grid <- c(100L, 300L, 600L)
      # xgb.train rather than the top-level xgboost() wrapper, whose argument
      # list changed between major versions.
      mk <- function(nr) function(A, y, B) {
        dtr <- xgboost::xgb.DMatrix(data = as.matrix(A), label = y)
        m <- xgboost::xgb.train(
          params = list(eta = 0.05, max_depth = 3L, subsample = 0.8,
                        colsample_bytree = 0.8, nthread = 1,
                        objective = "reg:squarederror"),
          data = dtr, nrounds = nr, verbose = 0)
        as.numeric(stats::predict(m, xgboost::xgb.DMatrix(data = as.matrix(B))))
      }
    } else {
      grid <- c(300L, 800L, 1500L)
      mk <- function(nr) function(A, y, B) {
        df <- data.frame(y = y, as.data.frame(A), check.names = TRUE)
        m <- gbm::gbm(y ~ ., data = df, distribution = "gaussian",
                      n.trees = nr, interaction.depth = 3,
                      shrinkage = 0.05, bag.fraction = 0.8, verbose = FALSE)
        as.numeric(stats::predict(m, newdata = data.frame(as.data.frame(B),
                                                          check.names = TRUE),
                                  n.trees = nr))
      }
    }
    sc <- vapply(grid, function(nr) inner_mae(mk(nr)), numeric(1))
    best <- grid[which.min(sc)]
    return(mk(best)(Xtr, ytr, Xte))
  }
  stop("unknown learner ", learner)
}

# ---- the three designs, learner-agnostic --------------------------------
loco_g <- function(d, learner) {
  EV <- eligible(d); Zc <- feat(d$run, d$run)$fit
  out <- data.frame()
  for (f in EV) {
    te <- which(d$cohort == f); tr <- which(d$cohort != f)
    p <- fitpred(learner, Zc[tr, , drop = FALSE], d$age[tr],
                 Zc[te, , drop = FALSE], FF(length(tr)))
    out <- rbind(out, data.frame(cohort = f, n = length(te),
                                 mae = mean(abs(p - d$age[te])),
                                 r = suppressWarnings(stats::cor(p, d$age[te])),
                                 null_mae = mean(abs(mean(d$age[tr]) - d$age[te])),
                                 stringsAsFactors = FALSE))
  }
  list(per = out, mae_s = weighted.mean(out$mae, out$n), mae_c = mean(out$mae),
       null_s = weighted.mean(out$null_mae, out$n))
}
randcv_g <- function(d, learner) {
  EV <- eligible(d); keep <- d$cohort %in% EV
  dd <- d[keep, , drop = FALSE]
  Zc <- feat(d$run, d$run)$fit[keep, , drop = FALSE]
  ids <- unique(dd$grp); kv <- FF(length(ids))[match(dd$grp, ids)]
  p <- rep(NA_real_, nrow(dd))
  for (i in 1:5) {
    te <- which(kv == i); tr <- which(kv != i)
    if (!length(te) || !length(tr)) next
    p[te] <- fitpred(learner, Zc[tr, , drop = FALSE], dd$age[tr],
                     Zc[te, , drop = FALSE], FF(length(tr)))
  }
  per <- do.call(rbind, lapply(EV, function(c0) {
    i <- which(dd$cohort == c0)
    data.frame(cohort = c0, n = length(i), mae = mean(abs(p[i] - dd$age[i])),
               r = suppressWarnings(stats::cor(p[i], dd$age[i])),
               stringsAsFactors = FALSE)
  }))
  list(per = per, mae_s = weighted.mean(per$mae, per$n), mae_c = mean(per$mae))
}
loco_matched_g <- function(d, learner) {
  EV <- eligible(d); keep <- d$cohort %in% EV
  dd <- d[keep, , drop = FALSE]
  Z <- feat(d$run, d$run)$fit[keep, , drop = FALSE]
  do.call(rbind, lapply(EV, function(f) {
    te <- which(dd$cohort == f); tr <- which(dd$cohort != f)
    p <- fitpred(learner, Z[tr, , drop = FALSE], dd$age[tr],
                 Z[te, , drop = FALSE], FF(length(tr)))
    data.frame(cohort = f, n = length(te), mae = mean(abs(p - dd$age[te])),
               r = suppressWarnings(stats::cor(p, dd$age[te])),
               stringsAsFactors = FALSE)
  }))
}

LEARNERS <- c("enet", if (!is.na(RFPKG)) "rf", if (!is.na(GBMPKG)) "gbm")
say("learners to run: %s\n", paste(LEARNERS, collapse = ", "))

ROW <- data.frame(); PS <- data.frame(); RES <- list()
for (lr in LEARNERS) {
  say("\n=========================================================\n")
  say("%s\n", toupper(lr))
  tl <- Sys.time()
  L <- tryCatch(loco_g(d, lr), error = function(e) { say("  loco failed: %s\n",
    conditionMessage(e)); NULL })
  R <- tryCatch(randcv_g(d, lr), error = function(e) { say("  random cv failed: %s\n",
    conditionMessage(e)); NULL })
  M <- tryCatch(loco_matched_g(d, lr), error = function(e) { say("  matched failed: %s\n",
    conditionMessage(e)); NULL })
  if (is.null(L) || is.null(R)) {
    say("  %s did not complete; reported as a gap, not omitted\n", lr); next
  }
  PL <- pool_z(L$per$r, L$per$n); PR <- pool_z(R$per$r, R$per$n)
  say("  leave-one-cohort-out  MAE sample %.3f  study %.3f  null %.3f\n",
      L$mae_s, L$mae_c, L$null_s)
  say("  random five-fold      MAE sample %.3f  study %.3f\n", R$mae_s, R$mae_c)
  say("  gap                   sample %.3f  study %.3f\n",
      L$mae_s - R$mae_s, L$mae_c - R$mae_c)
  say("  pooled r              loco %.4f [%.3f, %.3f]  random %.4f [%.3f, %.3f]\n",
      PL[["r"]], PL[["lo"]], PL[["hi"]], PR[["r"]], PR[["lo"]], PR[["hi"]])
  say("  difference in r       %.4f\n", PL[["r"]] - PR[["r"]])
  pw <- NA_real_; gap_m <- NA_real_
  if (!is.null(M)) {
    mm <- merge(M[, c("cohort", "n", "mae")], R$per[, c("cohort", "mae")],
                by = "cohort", suffixes = c("_loco", "_rand"))
    pw <- suppressWarnings(stats::wilcox.test(mm$mae_loco, mm$mae_rand,
                                              paired = TRUE))$p.value
    gap_m <- weighted.mean(mm$mae_loco, mm$n) - R$mae_s
    say("  matched pools         gap %.3f years, paired P = %.4f over %d studies\n",
        gap_m, pw, nrow(mm))
  }
  say("  elapsed for this learner %.1f min\n",
      as.numeric(difftime(Sys.time(), tl, units = "mins")))
  RES[[lr]] <- list(L = L, R = R, M = M, PL = PL, PR = PR)
  ROW <- rbind(ROW, data.frame(learner = lr,
    mae_loco_sample = L$mae_s, mae_loco_study = L$mae_c,
    mae_rand_sample = R$mae_s, mae_rand_study = R$mae_c,
    null_mae = L$null_s,
    gap_sample = L$mae_s - R$mae_s, gap_study = L$mae_c - R$mae_c,
    gap_matched = gap_m, paired_P = pw,
    r_loco = PL[["r"]], r_loco_lo = PL[["lo"]], r_loco_hi = PL[["hi"]],
    r_rand = PR[["r"]], r_rand_lo = PR[["lo"]], r_rand_hi = PR[["hi"]],
    r_difference = PL[["r"]] - PR[["r"]], stringsAsFactors = FALSE))
  pl <- merge(L$per[, c("cohort", "n", "mae", "r")],
              R$per[, c("cohort", "mae", "r")], by = "cohort",
              suffixes = c("_loco", "_rand"))
  pl$learner <- lr
  PS <- rbind(PS, pl)
}

# ---- Gate J --------------------------------------------------------------
say("\n=========================================================\n")
say("GATE J, the elastic net through this harness against round 24a\n\n")
gateJ <- FALSE
if ("enet" %in% ROW$learner) {
  e <- ROW[ROW$learner == "enet", ]
  chk <- c(abs(e$mae_loco_sample - 12.505) < 0.02,
           abs(e$mae_rand_sample - 9.847) < 0.02,
           abs(e$r_loco - 0.3165) < 0.01,
           abs(e$r_rand - 0.3186) < 0.01)
  say("  loco MAE     here %.3f   published 12.505   %s\n", e$mae_loco_sample,
      if (chk[1]) "ok" else "MISMATCH")
  say("  random MAE   here %.3f   published  9.847   %s\n", e$mae_rand_sample,
      if (chk[2]) "ok" else "MISMATCH")
  say("  loco r       here %.4f  published 0.3165   %s\n", e$r_loco,
      if (chk[3]) "ok" else "MISMATCH")
  say("  random r     here %.4f  published 0.3186   %s\n", e$r_rand,
      if (chk[4]) "ok" else "MISMATCH")
  gateJ <- all(chk)
  say("\n  GATE J: %s\n", if (gateJ) "PASS, the harness is the published one" else
      "FAIL, this harness differs from the one behind the paper; no result here is usable")
} else {
  say("  the elastic net did not complete, so the harness is unverified\n")
}

write.csv(ROW, "reanalysis/results/r29b_model_class.csv", row.names = FALSE)
write.csv(PS, "reanalysis/results/r29b_per_study.csv", row.names = FALSE)
say("\nsummary across learners:\n")
print(ROW[, c("learner", "mae_loco_sample", "mae_rand_sample", "gap_sample",
              "gap_matched", "paired_P", "r_loco", "r_rand", "r_difference")],
      row.names = FALSE, digits = 4)

# ---- what the text must say ---------------------------------------------
say("\n=========================================================\n")
say("WHAT THE TEXT MUST SAY\n\n")
if (!gateJ) {
  say("  Gate J failed. Resolve the harness difference before reading anything\n")
  say("  below, because the nonlinear numbers are then not comparable with the\n")
  say("  published ones.\n")
} else {
  nl <- ROW[ROW$learner != "enet", , drop = FALSE]
  if (!nrow(nl)) {
    say("  No nonlinear learner completed. Report that the comparison could not\n")
    say("  be made and keep the conclusion scoped to the linear model.\n")
  } else {
    allgap <- all(nl$gap_sample > 0.5)
    rnear  <- all(abs(nl$r_difference) < 0.06)
    say("  nonlinear learners with a positive MAE gap above 0.5 years: %d of %d\n",
        sum(nl$gap_sample > 0.5), nrow(nl))
    say("  nonlinear learners whose r difference stays inside 0.06:    %d of %d\n",
        sum(abs(nl$r_difference) < 0.06), nrow(nl))
    if (allgap && rnear) {
      say("\n  KEEP THE SCOPE. The dissociation holds across model class. Add one\n")
      say("  Results sentence giving the gap for each learner and a supplementary\n")
      say("  table, and say in the Discussion that the effect is a property of\n")
      say("  validation design rather than of the linear specification.\n")
    } else if (!allgap) {
      say("\n  NARROW THE CLAIM. At least one nonlinear learner shows no gap, so\n")
      say("  the abstract, Results and Discussion must scope the conclusion to\n")
      say("  the elastic-net specification, and the title is reconsidered.\n")
    } else {
      say("\n  REPORT THE DIVERGENCE. The gap holds but the correlation difference\n")
      say("  does not stay near zero for every learner, so the discrimination\n")
      say("  half of the claim is model-dependent and must say so.\n")
    }
    bestloco <- nl$learner[which.max(nl$r_loco)]
    en <- ROW$r_loco[ROW$learner == "enet"]
    if (max(nl$r_loco) - en > 0.05) {
      say("\n  AGAINST OUR OWN ARGUMENT: %s reaches a leave-one-cohort-out\n", bestloco)
      say("  correlation of %.3f against the elastic net's %.3f. The paper has\n",
          max(nl$r_loco), en)
      say("  been understating cross-cohort discrimination. Report it in the\n")
      say("  Results and in the limitations.\n")
    }
  }
}
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote revision29b_summary.txt, r29b_model_class.csv, r29b_per_study.csv\n")
sink()
