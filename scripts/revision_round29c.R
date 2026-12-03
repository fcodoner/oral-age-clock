# --------------------------------------------------------------------------
# Paper 1, revision round 29c: uncertainty on the range-restriction benchmark.
#
# WHY THIS EXISTS. The paper currently reverses its own earlier claim. It says
# the fall in within-cohort correlation between ages 30 and 70 EXCEEDS what
# range restriction alone predicts: observed 0.095 with an interval of −0.009
# to 0.196, against an expected 0.223. The reversal rests on the expected
# value sitting outside the observed interval.
#
# That comparison treats the expectation as a fixed number. It is not. It is
# built from two estimated quantities, the full-range leave-one-cohort-out
# correlation in each study and the ratio of restricted to full age standard
# deviation in that study, and then pooled across about a dozen studies. An
# expectation with its own uncertainty, compared against an interval, is not
# a test. The external review is right to ask for this, and it matters more
# than the other items because the paper has already changed a claim on the
# strength of it. If the uncertainty is wide enough, we reversed a sentence
# on a comparison that cannot support either direction.
#
# WHAT THIS COMPUTES. The complete calculation is bootstrapped, models held
# fixed. Predictions are computed once per study under both the restricted
# and the full-range fits, then resampled, so no glmnet refitting happens
# inside the bootstrap.
#
#   PRIMARY, two-level. Resample the scored studies with replacement; within
#   each selected study resample its participants with replacement; define
#   the restricted subset of that resample by age; recompute the observed
#   correlation, the full-range correlation, the age standard deviation
#   ratio, and therefore the Thorndike expectation; pool both across the
#   replicate's studies and take expected minus observed.
#
#   SECONDARY, between-study only. Resample studies with replacement but keep
#   each study's own point estimates. This isolates how much of the
#   uncertainty is the small number of eligible cohorts rather than the
#   sampling of participants inside them.
#
# WHAT IT DOES NOT DO. The fitted models are held fixed, so the bootstrap
# does not propagate uncertainty in the elastic-net fit itself. That would
# require refitting two models per study per replicate and is not feasible
# here. The effect of holding the fit fixed is to UNDERSTATE total
# uncertainty, so a wide interval from this procedure is a lower bound on
# how wide the honest interval is. This is stated in the Methods rather than
# left implicit.
#
# PRE-STATED READINGS. Written before the script was run.
#
#   If the 95% interval for expected minus observed lies wholly above zero,
#   the fall exceeds range restriction, the reversal stands, and the sentence
#   as currently written is correct.
#
#   If that interval contains zero, the reversal is NOT supported. The
#   sentence does not revert to the earlier claim either, because that claim
#   was never supported on this corpus. The honest text is that the
#   comparison cannot distinguish a fall driven by range restriction from a
#   larger one at this precision, and the Figure 5 panel carries the interval
#   so a reader can see why. This is the outcome that costs us a result, and
#   it is reported as readily as the other.
#
#   If that interval lies wholly below zero, the fall is SMALLER than range
#   restriction predicts, which is a second reversal and is reported as one.
#
#   GATE I. The observed pass must reproduce the published pair on the
#   primary corpus: observed within 0.005 of 0.095 and expected within 0.01
#   of 0.223, at the folds-first rule with the minimum that round 25d's Gate
#   G identified. If it does not, the construction has drifted, nothing here
#   is carried into the text, and the discrepancy is run down first.
#
# Expect 4 to 8 minutes, nearly all of it the glmnet fits in the observed
# pass. Writes:
#   reanalysis/results/revision29c_summary.txt
#   reanalysis/results/r29c_range_restriction.csv
# --------------------------------------------------------------------------

suppressPackageStartupMessages(library(glmnet))
t0 <- Sys.time()
sink("reanalysis/results/revision29c_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

N_MIN <- 20L; SPAN_MIN <- 20L   # the primary fold criteria, as elsewhere
MIN_SUB <- 20L                  # the folds-first minimum from round 25d, Gate G
NBOOT <- 10000L
AGE_LO <- 30; AGE_HI <- 70
TARGET_OBS <- 0.095; TARGET_EXP <- 0.223

CT <- c("Variovorax", "Acinetobacter", "Stenotrophomonas", "Pseudomonas", "Ralstonia",
        "Sphingomonas", "Bradyrhizobium", "Methylobacterium", "Delftia", "Comamonas",
        "Burkholderia", "Cutibacterium", "Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
pool_z <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(r = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, k = k))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zz <- sum(w2 * z) / sum(w2); se <- sqrt(1 / sum(w2))
  c(r = tanh(zz), se = se, lo = tanh(zz - 1.96 * se), hi = tanh(zz + 1.96 * se), k = k)
}
thorndike <- function(rf, u) {
  if (!is.finite(rf) || !is.finite(u) || u <= 0) return(NA_real_)
  rf * u / sqrt(1 - rf^2 + rf^2 * u^2)
}

R24 <- readRDS("reanalysis/results/r24_corpus.rds")
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
dP <- R24$CORP[[R24$PRIMARY]]
say("round 29c  range-restriction bootstrap\nstarted %s\n", format(t0))
say("corpus %s, %d runs, %d cohorts\n\n", R24$PRIMARY, nrow(dP), length(unique(dP$cohort)))

Xof <- function(d) {
  M <- G[d$run, , drop = FALSE]
  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  clr(M[, K, drop = FALSE])
}
folds_of <- function(d) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  names(sp)[sp >= SPAN_MIN & nn[names(sp)] >= N_MIN]
}

# ---- observed pass: predictions per study under both fits ----------------
# Folds-first, exactly as round 25d: the eligible studies are those that were
# already folds on the UNRESTRICTED corpus, then each is restricted and scored.
say("observed pass, folds-first with a minimum of %d restricted samples\n", MIN_SUB)
EV <- folds_of(dP)
d30 <- dP[dP$age >= AGE_LO & dP$age <= AGE_HI, , drop = FALSE]
X30 <- Xof(d30); Xfu <- Xof(dP)
pres <- intersect(EV, unique(d30$cohort))
say("  folds on the unrestricted corpus: %d; present after restriction: %d\n",
    length(EV), length(pres))

STU <- list()
for (f in pres) {
  te <- which(d30$cohort == f); tr <- which(d30$cohort != f)
  if (length(te) < 4 || length(tr) < 50) next
  cv <- cv.glmnet(X30[tr, , drop = FALSE], d30$age[tr], alpha = 0.5,
                  foldid = FF(length(tr)), standardize = TRUE)
  p <- as.numeric(predict(cv, X30[te, , drop = FALSE], s = "lambda.min"))
  tf <- which(dP$cohort == f); trf <- which(dP$cohort != f)
  cvf <- cv.glmnet(Xfu[trf, , drop = FALSE], dP$age[trf], alpha = 0.5,
                   foldid = FF(length(trf)), standardize = TRUE)
  pf <- as.numeric(predict(cvf, Xfu[tf, , drop = FALSE], s = "lambda.min"))
  # Exact position map from the full set to the restricted set for this
  # study. d30 is dP filtered by age, so both preserve order and the full
  # members in range correspond one to one, in order, to the restricted
  # members. Matching on age value would misassign predictions wherever two
  # participants share an age.
  inrange <- dP$age[tf] >= AGE_LO & dP$age[tf] <= AGE_HI
  stopifnot(sum(inrange) == length(te))
  map <- rep(NA_integer_, length(tf))
  map[inrange] <- seq_len(length(te))
  STU[[f]] <- list(cohort = f,
                   a30 = d30$age[te], p30 = p,
                   afu = dP$age[tf],  pfu = pf, map = map)
  say("    %-20s restricted n = %3d, full n = %3d\n", f, length(te), length(tf))
}
say("  studies with predictions: %d\n\n", length(STU))

summarise <- function(S) {
  per <- do.call(rbind, lapply(S, function(z) {
    if (length(z$a30) < MIN_SUB) return(NULL)
    ro <- suppressWarnings(stats::cor(z$p30, z$a30))
    rf <- suppressWarnings(stats::cor(z$pfu, z$afu))
    u  <- stats::sd(z$a30) / stats::sd(z$afu)
    data.frame(cohort = z$cohort, n30 = length(z$a30), nfull = length(z$afu),
               r_obs = ro, r_full = rf, u = u, r_exp = thorndike(rf, u),
               stringsAsFactors = FALSE)
  }))
  if (is.null(per) || nrow(per) < 3) return(NULL)
  po <- pool_z(per$r_obs, per$n30); pe <- pool_z(per$r_exp, per$n30)
  list(per = per, obs = po[["r"]], obs_lo = po[["lo"]], obs_hi = po[["hi"]],
       exp = pe[["r"]], k = nrow(per))
}
O <- summarise(STU)
if (is.null(O)) { sink(); stop("fewer than three studies scored; check MIN_SUB") }
say("per study:\n"); print(O$per, row.names = FALSE, digits = 3)
say("\n  pooled observed  %.4f [%.3f, %.3f] over %d studies\n",
    O$obs, O$obs_lo, O$obs_hi, O$k)
say("  pooled expected  %.4f\n", O$exp)
say("  expected minus observed  %.4f\n", O$exp - O$obs)

gateI <- abs(O$obs - TARGET_OBS) < 0.005 && abs(O$exp - TARGET_EXP) < 0.01
say("\n  GATE I, against the published pair (%.3f observed, %.3f expected)\n",
    TARGET_OBS, TARGET_EXP)
say("    observed  here %.4f, published %.3f, difference %.4f\n",
    O$obs, TARGET_OBS, O$obs - TARGET_OBS)
say("    expected  here %.4f, published %.3f, difference %.4f\n",
    O$exp, TARGET_EXP, O$exp - TARGET_EXP)
say("    GATE I: %s\n", if (gateI) "PASS" else
    "FAIL, the construction has drifted; resolve before anything here is used")

# ---- bootstrap -----------------------------------------------------------
PER <- O$per
say("\nbootstrap, %d replicates, models held fixed\n", NBOOT)
set.seed(293)
nm <- PER$cohort   # only the studies that cleared MIN_SUB in the observed pass
D2 <- rep(NA_real_, NBOOT)   # two-level
D1 <- rep(NA_real_, NBOOT)   # between-study only
for (b in seq_len(NBOOT)) {
  pick <- nm[sample.int(length(nm), length(nm), replace = TRUE)]

  # secondary: study-level resample of the observed point estimates
  s1 <- PER[match(pick, PER$cohort), , drop = FALSE]
  if (nrow(s1) >= 3) {
    a <- pool_z(s1$r_obs, s1$n30)[["r"]]; e <- pool_z(s1$r_exp, s1$n30)[["r"]]
    if (is.finite(a) && is.finite(e)) D1[b] <- e - a
  }

  # primary: resample participants inside each picked study, models fixed
  ro <- re <- nn <- numeric(0)
  for (f in pick) {
    z <- STU[[f]]
    j <- sample.int(length(z$afu), length(z$afu), replace = TRUE)
    afu <- z$afu[j]; pfu <- z$pfu[j]
    mm <- z$map[j]                      # exact restricted-set positions
    keep <- !is.na(mm)
    if (sum(keep) < MIN_SUB) next
    a30 <- afu[keep]; p30 <- z$p30[mm[keep]]
    if (stats::sd(a30) <= 0 || stats::sd(afu) <= 0) next
    r_o <- suppressWarnings(stats::cor(p30, a30))
    r_f <- suppressWarnings(stats::cor(pfu, afu))
    r_e <- thorndike(r_f, stats::sd(a30) / stats::sd(afu))
    if (!is.finite(r_o) || !is.finite(r_e)) next
    ro <- c(ro, r_o); re <- c(re, r_e); nn <- c(nn, length(a30))
  }
  if (length(ro) >= 3) {
    a <- pool_z(ro, nn)[["r"]]; e <- pool_z(re, nn)[["r"]]
    if (is.finite(a) && is.finite(e)) D2[b] <- e - a
  }
  if (b %% 2000 == 0) say("    %d of %d, elapsed %.1f min\n", b, NBOOT,
                          as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

rep_quant <- function(v, label) {
  v <- v[is.finite(v)]
  say("\n%s\n", label)
  say("  usable replicates          %d of %d\n", length(v), NBOOT)
  if (!length(v)) { say("  nothing to report\n"); return(invisible(NULL)) }
  qs <- stats::quantile(v, c(0.025, 0.25, 0.5, 0.75, 0.975))
  say("  expected minus observed    point %.4f\n", O$exp - O$obs)
  say("  bootstrap median           %.4f\n", qs[["50%"]])
  say("  95%% interval               %.4f to %.4f\n", qs[["2.5%"]], qs[["97.5%"]])
  say("  interquartile              %.4f to %.4f\n", qs[["25%"]], qs[["75%"]])
  say("  replicates at or below 0   %d of %d (%.1f%%)\n",
      sum(v <= 0), length(v), 100 * mean(v <= 0))
  excl <- qs[["2.5%"]] > 0
  belo <- qs[["97.5%"]] < 0
  say("  reading: %s\n", if (excl)
    "the interval lies above zero; the fall exceeds range restriction and the sentence stands"
    else if (belo)
    "the interval lies BELOW zero; the fall is smaller than range restriction predicts, a second reversal"
    else
    "the interval CONTAINS zero; the reversal is not supported and the comparison is uninformative at this precision")
  invisible(qs)
}
q2 <- rep_quant(D2, "PRIMARY, two-level bootstrap (studies, then participants)")
q1 <- rep_quant(D1, "SECONDARY, between-study resampling only")

RES <- O$per
RES$pooled_observed <- O$obs
RES$pooled_expected <- O$exp
RES$diff_point <- O$exp - O$obs
if (sum(is.finite(D2))) {
  RES$diff_lo95 <- stats::quantile(D2[is.finite(D2)], 0.025)
  RES$diff_hi95 <- stats::quantile(D2[is.finite(D2)], 0.975)
}
write.csv(RES, "reanalysis/results/r29c_range_restriction.csv", row.names = FALSE)

say("\n=========================================================\n")
say("WHAT THE TEXT MUST SAY\n\n")
if (!gateI) {
  say("  Gate I failed. Nothing here goes into the manuscript until that is\n")
  say("  resolved, because the observed pass does not reproduce the published\n")
  say("  pair and the bootstrap is therefore of a different quantity.\n")
} else if (sum(is.finite(D2)) && stats::quantile(D2[is.finite(D2)], 0.025) > 0) {
  say("  Keep the reversal. Report expected minus observed as %.3f with a 95%%\n",
      O$exp - O$obs)
  say("  interval of %.3f to %.3f, and state that the fit is held fixed so the\n",
      stats::quantile(D2[is.finite(D2)], 0.025), stats::quantile(D2[is.finite(D2)], 0.975))
  say("  interval understates total uncertainty.\n")
} else {
  say("  Withdraw the reversal, and do not restore the earlier claim either.\n")
  say("  The text becomes: within ages %g to %g the pooled within-cohort\n", AGE_LO, AGE_HI)
  say("  correlation was %.3f, and a range-restriction benchmark of %.3f\n", O$obs, O$exp)
  say("  cannot be distinguished from it at the available precision, so the\n")
  say("  comparison does not establish whether the fall exceeds restriction.\n")
  say("  Figure 5b carries the interval. The Discussion sentence asserting\n")
  say("  that the signal is carried by the youngest and oldest participants\n")
  say("  goes with it.\n")
}
say("\nelapsed %.1f minutes\nwrote revision29c_summary.txt and r29c_range_restriction.csv\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
