# --------------------------------------------------------------------------
# Paper 1, revision round 25d: the age-restricted analysis, reconstructed by
# the rule that actually produced it.
#
# WHY THIS EXISTS. Round 25c swept five floors and none reproduced the
# published figure of 0.120 over 12 studies; the closest, 10/10, gave 0.1408
# over 20. Every floor it tried re-derived eligibility on the age-restricted
# corpus, starting from all 33 studies. The likelier reconstruction is the
# other order: take the studies already serving as held-out folds, restrict
# those to ages 30 to 70, and score whichever still carry enough samples.
# Seventeen folds falling to twelve after an age filter is exactly the kind
# of number the paper reports.
#
# PRE-STATED READINGS.
#
#   Gate G: some minimum must give about 12 scored studies and a pooled
#   correlation within 0.02 of 0.120 on the full corpus. If one does, that is
#   the rule, it is applied to the primary corpus, and the Methods state it
#   explicitly because it differs from the floor used elsewhere.
#
#   If none does, the published 0.120 cannot be reconstructed from the data
#   and is not carried forward under any circumstances. The manuscript then
#   reports the primary-corpus value under the clearly stated folds-first
#   rule, and says in the text that the earlier figure could not be
#   reproduced. A number we cannot regenerate does not go into a paper
#   arguing that other people's numbers should be reproducible.
#
#   Either way the substantive question is the same: on the primary corpus,
#   does the expected value from range restriction sit inside the observed
#   interval. Inside, and the fall is explained by range restriction and the
#   sentence stands. Outside, and the paper says the fall is larger than
#   range restriction predicts, which is a result against its own earlier
#   reading and is reported as such.
#
# Expect 2 to 4 minutes. Writes:
#   reanalysis/results/revision25d_summary.txt
# --------------------------------------------------------------------------

suppressPackageStartupMessages(library(glmnet))
t0 <- Sys.time()
sink("reanalysis/results/revision25d_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

N_MIN <- 20L; SPAN_MIN <- 20L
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
R24 <- readRDS("reanalysis/results/r24_corpus.rds")
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
PRIMARY <- R24$PRIMARY
FULLD <- R24$CORP$FULL; dP <- R24$CORP[[PRIMARY]]
Xof <- function(d) {
  M <- G[d$run, , drop = FALSE]
  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  clr(M[, K, drop = FALSE])
}
folds_of <- function(d) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  names(sp)[sp >= SPAN_MIN & nn[names(sp)] >= N_MIN]
}
say("round 25d  folds-first reconstruction\nstarted %s\n", format(t0))

# Hold out each study that was already a fold on the unrestricted corpus,
# fit on the rest of the restricted corpus, and score it.
restricted <- function(d, mins) {
  EV <- folds_of(d)
  d30 <- d[d$age >= 30 & d$age <= 70, , drop = FALSE]
  X30 <- Xof(d30); Xfu <- Xof(d)
  pres <- intersect(EV, unique(d30$cohort))
  per <- do.call(rbind, lapply(pres, function(f) {
    te <- which(d30$cohort == f); tr <- which(d30$cohort != f)
    if (length(te) < 4 || length(tr) < 50) return(NULL)
    cv <- cv.glmnet(X30[tr, , drop = FALSE], d30$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, X30[te, , drop = FALSE], s = "lambda.min"))
    tf <- which(d$cohort == f); trf <- which(d$cohort != f)
    cvf <- cv.glmnet(Xfu[trf, , drop = FALSE], d$age[trf], alpha = 0.5,
                     foldid = FF(length(trf)), standardize = TRUE)
    pf <- as.numeric(predict(cvf, Xfu[tf, , drop = FALSE], s = "lambda.min"))
    rf <- suppressWarnings(cor(pf, d$age[tf]))
    u <- stats::sd(d30$age[te]) / stats::sd(d$age[tf])
    data.frame(cohort = f, n30 = length(te),
               r_obs = suppressWarnings(cor(p, d30$age[te])),
               r_exp = rf * u / sqrt(1 - rf^2 + rf^2 * u^2),
               stringsAsFactors = FALSE)
  }))
  out <- list(n30 = nrow(d30), folds = length(EV), per = per)
  lapply(mins, function(m) {
    s <- per[per$n30 >= m, , drop = FALSE]
    if (nrow(s) < 3) return(NULL)
    po <- pool_z(s$r_obs, s$n30); pe <- pool_z(s$r_exp, s$n30)
    list(min = m, k = nrow(s), n30 = out$n30, obs = po[["r"]], lo = po[["lo"]],
         hi = po[["hi"]], exp = pe[["r"]],
         inside = is.finite(pe[["r"]]) && pe[["r"]] >= po[["lo"]] && pe[["r"]] <= po[["hi"]],
         per = s)
  })
}

say("\n=========================================================\n")
say("FULL corpus, folds-first; the paper reports 0.120 over 12 studies\n\n")
MINS <- c(3L, 5L, 8L, 10L, 12L, 15L, 20L)
RF <- restricted(FULLD, MINS)
best <- NULL; bestd <- Inf
for (z in RF) {
  if (is.null(z)) next
  say("  minimum %2d samples: %2d studies, observed %.4f [%.3f, %.3f], expected %.4f, inside %s\n",
      z$min, z$k, z$obs, z$lo, z$hi, z$exp, if (z$inside) "yes" else "NO")
  d <- abs(z$obs - 0.120) + 0.01 * abs(z$k - 12)
  if (d < bestd) { bestd <- d; best <- z }
}
gateG <- !is.null(best) && abs(best$obs - 0.120) < 0.02
if (is.null(best)) {
  say("\n  no minimum produced a usable restricted analysis on the full corpus.\n")
  stop("nothing to reconstruct; check the corpus")
}
say("\n  closest: minimum %d, %d studies, observed %.4f\n", best$min, best$k, best$obs)
say("  GATE G: %s\n", if (gateG) "PASS, this is the published rule" else
    "FAIL, the published 0.120 cannot be reconstructed and is not carried forward")

say("\n=========================================================\n")
say("%s, the primary corpus\n\n", PRIMARY)
RP <- restricted(dP, MINS)
for (z in RP) {
  if (is.null(z)) next
  say("  minimum %2d samples: %2d studies, observed %.4f [%.3f, %.3f], expected %.4f, inside %s\n",
      z$min, z$k, z$obs, z$lo, z$hi, z$exp, if (z$inside) "yes" else "NO")
}
sel <- NULL
for (z in RP) if (!is.null(z) && z$min == best$min) sel <- z
if (!is.null(sel)) {
  say("\n  at the same minimum of %d samples:\n", sel$min)
  say("    %d samples, %d scored studies\n", sel$n30, sel$k)
  say("    observed %.3f [%.3f, %.3f], expected from range restriction %.3f\n",
      sel$obs, sel$lo, sel$hi, sel$exp)
  say("    verdict: %s\n", if (sel$inside)
    "range restriction alone accounts for the fall; the sentence stands with new numbers" else
    "the fall exceeds range restriction alone; the sentence must say so")
  say("\n  per study, for figure 5b:\n")
  print(sel$per, row.names = FALSE, digits = 3)
}
say("\n  FIGURE NOTE: set FLOOR_SUB and the figure 5b block to the folds-first rule\n")
say("  with a minimum of %d samples, not a re-derived floor.\n", best$min)
say("\nelapsed %.1f minutes\nwrote revision25d_summary.txt\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
