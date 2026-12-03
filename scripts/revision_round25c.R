# --------------------------------------------------------------------------
# Paper 1, revision round 25c: the age-restricted analysis, with the floor
# calibrated the same way part B calibrated the region experiment.
#
# WHY THIS EXISTS. Part B established that the published cross-region figures
# were produced with a floor of 10 samples spanning 10 years, not the 20/20
# rule the Methods state for the primary folds. Part C used 20/20 and so did
# not reproduce the published age-restricted figure either: it returned 0.195
# across 8 folds where the paper reports 0.120 across 12 studies, on the same
# 772 samples. The conclusion part C drew, that the shortfall against range
# restriction is new to the deduplicated corpus, rests on a comparison that
# was never validated. This redoes it with the floor swept.
#
# This also settles a reporting question for the manuscript. If the
# subsidiary analyses used a looser floor than the primary folds, the Methods
# have to say so, because at present they state one rule and the analyses
# used two.
#
# PRE-STATED READINGS.
#
#   Gate F: some floor must reproduce the published 0.120 within 0.02 across
#   about 12 studies on the full corpus. If none does, the published figure
#   came from something other than a floor change and the sentence is
#   withdrawn rather than reconciled.
#
#   Then, at whichever floor reproduces it: if the expected value from range
#   restriction sits inside the observed interval on the primary corpus, the
#   published sentence stands with new numbers. If it sits outside, the
#   sentence changes to say the fall exceeds what range restriction alone
#   predicts, and the paper reports that as a result that works against its
#   own earlier reading.
#
# Expect 2 to 5 minutes. Writes:
#   reanalysis/results/revision25c_summary.txt
# --------------------------------------------------------------------------

suppressPackageStartupMessages(library(glmnet))
t0 <- Sys.time()
sink("reanalysis/results/revision25c_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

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
R24 <- readRDS("reanalysis/results/r24_corpus.rds")
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
PRIMARY <- R24$PRIMARY
FULLD <- R24$CORP$FULL; dP <- R24$CORP[[PRIMARY]]
feat <- function(fitruns, appruns) {
  s <- G[fitruns, , drop = FALSE]
  K <- setdiff(colnames(s)[colMeans(s > 0) > 0.10], CT)
  list(fit = clr(G[fitruns, K, drop = FALSE]), app = clr(G[appruns, K, drop = FALSE]))
}
say("round 25c  age restriction with the floor calibrated\nstarted %s\n", format(t0))

# Leave-one-cohort-out over whichever studies clear the given floor. Training
# always uses every sample in the corpus outside the held-out study, floor or
# not; the floor only decides which studies are scored.
loco_r <- function(d, nmin, spanmin) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  EV <- names(sp)[sp >= spanmin & nn[names(sp)] >= nmin]
  if (!length(EV)) return(NULL)
  Z <- feat(d$run, d$run)$fit
  do.call(rbind, lapply(EV, function(f) {
    te <- which(d$cohort == f); tr <- which(d$cohort != f)
    cv <- cv.glmnet(Z[tr, , drop = FALSE], d$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, Z[te, , drop = FALSE], s = "lambda.min"))
    data.frame(cohort = f, n = length(te), r = suppressWarnings(cor(p, d$age[te])),
               stringsAsFactors = FALSE)
  }))
}

check <- function(d, nmin, spanmin, label, quiet = FALSE) {
  Rf <- loco_r(d, nmin, spanmin)
  d30 <- d[d$age >= 30 & d$age <= 70, , drop = FALSE]
  R30 <- loco_r(d30, nmin, spanmin)
  if (is.null(Rf) || is.null(R30) || nrow(R30) < 3) return(NULL)
  P30 <- pool_z(R30$r, R30$n)
  sdf <- tapply(d$age, d$cohort, stats::sd); sdr <- tapply(d30$age, d30$cohort, stats::sd)
  cm <- intersect(R30$cohort, Rf$cohort)
  rr <- Rf$r[match(cm, Rf$cohort)]; u <- as.numeric(sdr[cm] / sdf[cm])
  ex <- rr * u / sqrt(1 - rr^2 + rr^2 * u^2)
  PE <- pool_z(ex, R30$n[match(cm, R30$cohort)])
  inside <- is.finite(PE[["r"]]) && PE[["r"]] >= P30[["lo"]] && PE[["r"]] <= P30[["hi"]]
  if (!quiet) {
    say("  %s, floor %d/%d\n", label, nmin, spanmin)
    say("    restricted corpus %d samples, %d scored studies\n", nrow(d30), nrow(R30))
    say("    observed %.4f [%.3f, %.3f]   expected from range restriction %.4f\n",
        P30[["r"]], P30[["lo"]], P30[["hi"]], PE[["r"]])
    say("    observed minus expected %+.4f, expected inside the interval: %s\n\n",
        P30[["r"]] - PE[["r"]], if (inside) "yes" else "NO")
  }
  list(obs = P30[["r"]], lo = P30[["lo"]], hi = P30[["hi"]], exp = PE[["r"]],
       k = nrow(R30), n = nrow(d30), inside = inside)
}

say("\n=========================================================\n")
say("sweeping the floor on the full corpus; the paper reports 0.120 over 12 studies\n\n")
FL <- list(c(5L, 5L), c(10L, 10L), c(12L, 12L), c(15L, 15L), c(20L, 20L))
best <- NULL; bestf <- NULL; bestd <- Inf
for (f in FL) {
  z <- check(FULLD, f[1], f[2], "FULL")
  if (is.null(z)) next
  dd <- abs(z$obs - 0.120)
  say("    distance from the published 0.120: %.4f\n\n", dd)
  if (dd < bestd) { bestd <- dd; best <- z; bestf <- f }
}
gateF <- !is.null(best) && bestd < 0.02
if (is.null(best)) {
  say("  no floor produced a usable restricted analysis at all.\n")
} else {
  say("  closest floor %d/%d, observed %.4f over %d studies\n", bestf[1], bestf[2],
      best$obs, best$k)
}
say("  GATE F: %s\n", if (gateF) "PASS" else
    "FAIL, no floor reproduces the published figure; withdraw the sentence")

if (gateF) {
  say("\n=========================================================\n")
  say("at that floor, the two corpora side by side\n\n")
  zf <- check(FULLD, bestf[1], bestf[2], "FULL")
  zp <- check(dP, bestf[1], bestf[2], sprintf("%s, the primary corpus", PRIMARY))
  if (!is.null(zp)) {
    say("  reading: %s\n", if (zf$inside && !zp$inside)
      "the shortfall against range restriction is new to the deduplicated corpus" else
      if (!zf$inside && !zp$inside)
        "both corpora fall short of range restriction; the published sentence was wrong" else
      if (zp$inside) "range restriction alone accounts for the fall; the sentence stands" else
        "mixed; read the two blocks above directly")
    say("\n  for the manuscript, at floor %d/%d on the primary corpus:\n", bestf[1], bestf[2])
    say("    %d samples, %d scored studies, pooled r %.3f [%.3f, %.3f]\n",
        zp$n, zp$k, zp$obs, zp$lo, zp$hi)
    say("    range restriction alone would predict %.3f\n", zp$exp)
  }
  say("\n  NOTE for Methods: the primary folds use 20 samples and 20 years, but this\n")
  say("  analysis and the cross-region one reproduce only at %d/%d. The manuscript\n", bestf[1], bestf[2])
  say("  states one rule and the analyses used two, which has to be disclosed.\n")
}
say("\nelapsed %.1f minutes\nwrote revision25c_summary.txt\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
