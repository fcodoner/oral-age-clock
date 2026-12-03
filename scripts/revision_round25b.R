# --------------------------------------------------------------------------
# Paper 1, revision round 25b: three parts of round 25 redone correctly.
#
# WHY THIS EXISTS. Round 25's gate D failed, and it was right to.
#
#   A. The published 87.9% recognition, 0.885 between-study correlation and
#      64.1% against 45.2% variance shares all describe the RANDOM five-fold
#      fit. That is the point of the passage: under random allocation the
#      model can locate each study's mean age. Round 25 computed them from
#      the leave-one-cohort-out fit, where the model has by construction
#      never seen the held-out study, and returned 0.353. Redone here on the
#      fit the sentence is actually about.
#
#   B. Round 25 filtered test studies for the cross-region experiment with
#      the fold-eligibility rule (20 samples, 20 years). The published figures
#      cover 12 unseen studies per region, so the original used a looser
#      floor. Rather than guess, this script sweeps four floors on the full
#      corpus and reports which one reproduces 0.347 and 0.305, then applies
#      that floor to the primary corpus.
#
#   C. Round 25 found the age-restricted correlation (0.137) well below what
#      range restriction alone predicts (0.292), which contradicts what the
#      manuscript says about it. Before changing the text we need to know
#      whether that is new or whether it was already true on the full corpus
#      and the published sentence was simply wrong. Part C computes observed
#      against expected on both corpora.
#
# PRE-STATED READINGS.
#
#   Gate E: on the full corpus, part A must give recognition within 0.01 of
#   0.879, a between-study correlation within 0.02 of 0.885, and variance
#   shares within 0.02 of 0.641 and 0.452. Otherwise the port is still wrong
#   and the mechanism paragraph is not rewritten from these numbers.
#
#   Part C: if the full corpus also shows observed well below expected, the
#   published sentence was wrong and is corrected as an erratum in the text,
#   not presented as a new finding. If only the primary corpus shows it, the
#   sentence changes to say the fall exceeds range restriction alone.
#
# Expect 3 to 8 minutes. Writes:
#   reanalysis/results/revision25b_summary.txt
# --------------------------------------------------------------------------

suppressPackageStartupMessages(library(glmnet))
t0 <- Sys.time()
sink("reanalysis/results/revision25b_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

N_MIN <- 20; SPAN_MIN <- 20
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
eta2 <- function(x, g) {
  mt <- mean(x); mg <- tapply(x, g, mean); ng <- table(g)
  sum(ng * (mg[names(ng)] - mt)^2) / sum((x - mt)^2)
}

R24 <- readRDS("reanalysis/results/r24_corpus.rds")
G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
SM <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
PRIMARY <- R24$PRIMARY
addreg <- function(d) { d$region <- SM$region[match(d$run, SM$run_accession)]; d }
FULLD <- addreg(R24$CORP$FULL); dP <- addreg(R24$CORP[[PRIMARY]])
feat <- function(fitruns, appruns) {
  s <- G[fitruns, , drop = FALSE]
  K <- setdiff(colnames(s)[colMeans(s > 0) > 0.10], CT)
  list(fit = clr(G[fitruns, K, drop = FALSE]), app = clr(G[appruns, K, drop = FALSE]), K = K)
}
eligible <- function(d) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  names(sp)[sp >= SPAN_MIN & nn[names(sp)] >= N_MIN]
}
say("round 25b  corrections to round 25\nstarted %s\n", format(t0))

# ------------------------------------------------------------------ PART A
say("\n=========================================================\n")
say("PART A  the three mechanism properties, on the random five-fold fit\n\n")
mechanism <- function(d, grouped, label) {
  EV <- eligible(d); keep <- d$cohort %in% EV
  dd <- d[keep, , drop = FALSE]
  Z <- feat(d$run, d$run)$fit[keep, , drop = FALSE]
  kv <- if (grouped) { ids <- unique(dd$grp); FF(length(ids))[match(dd$grp, ids)] }
        else FF(nrow(dd))
  pred <- rep(NA_real_, nrow(dd)); hit <- rep(NA, nrow(dd))
  y <- factor(as.character(dd$cohort))
  for (i in 1:5) {
    te <- which(kv == i); tr <- which(kv != i)
    cv <- cv.glmnet(Z[tr, , drop = FALSE], dd$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    pred[te] <- as.numeric(predict(cv, Z[te, , drop = FALSE], s = "lambda.min"))
    ytr <- droplevels(y[tr]); kp <- tr[as.character(y[tr]) %in% levels(ytr)]
    fit <- glmnet(Z[kp, , drop = FALSE], droplevels(y[kp]), family = "multinomial",
                  alpha = 0.5, nlambda = 30, standardize = TRUE)
    lam <- fit$lambda[length(fit$lambda)]
    pr <- predict(fit, Z[te, , drop = FALSE], s = lam, type = "class")
    hit[te] <- as.character(pr) == as.character(y[te])
  }
  acc <- mean(hit, na.rm = TRUE); base <- max(table(dd$cohort)) / nrow(dd)
  mu_t <- tapply(dd$age, dd$cohort, mean); mu_p <- tapply(pred, dd$cohort, mean)
  rb <- cor(mu_p, mu_t[names(mu_p)])
  rv <- vapply(EV, function(c0) { i <- dd$cohort == c0
    suppressWarnings(cor(pred[i], dd$age[i])) }, numeric(1))
  nv <- vapply(EV, function(c0) sum(dd$cohort == c0), numeric(1))
  pw <- pool_z(rv, nv)
  say("  %s\n", label)
  say("    study identity recoverable        %.3f  (largest-cohort baseline %.3f)\n", acc, base)
  say("    between-study r, predicted on chronological  %.3f\n", rb)
  say("    pooled within-study r on the same fit        %.3f\n", pw[["r"]])
  say("    variance between studies: predicted %.3f, chronological %.3f\n\n",
      eta2(pred, dd$cohort), eta2(dd$age, dd$cohort))
  c(acc = acc, base = base, rb = rb, rw = pw[["r"]],
    ep = eta2(pred, dd$cohort), ea = eta2(dd$age, dd$cohort))
}
AF <- mechanism(FULLD, FALSE, "FULL, random folds ungrouped, as the published analysis ran")
AG <- mechanism(FULLD, TRUE,  "FULL, random folds participant-grouped")
AP <- mechanism(dP, TRUE, sprintf("%s, the primary corpus", PRIMARY))
gateE <- abs(AF[["acc"]] - 0.879) < 0.01 && abs(AF[["rb"]] - 0.885) < 0.02 &&
         abs(AF[["ep"]] - 0.641) < 0.02 && abs(AF[["ea"]] - 0.452) < 0.02
say("  GATE E: %s\n", if (gateE) "PASS" else "FAIL, do not rewrite the mechanism paragraph from these")
if (!gateE) say("    published 0.879 / 0.885 / 0.641 / 0.452 against %.3f / %.3f / %.3f / %.3f\n",
                AF[["acc"]], AF[["rb"]], AF[["ep"]], AF[["ea"]])

# ------------------------------------------------------------------ PART B
say("\n=========================================================\n")
say("PART B  cross-region transfer, finding the floor the original used\n\n")
region_run <- function(d, nmin, spanmin) {
  do.call(rbind, lapply(sort(unique(d$region[!is.na(d$region)])), function(rg) {
    te <- which(d$region == rg & !is.na(d$region))
    tr <- which(d$region != rg & !is.na(d$region))
    if (length(tr) < 50 || !length(te)) return(NULL)
    cs <- unique(d$cohort[te])
    evc <- cs[vapply(cs, function(c0) { i <- te[d$cohort[te] == c0]
      length(i) >= nmin && diff(range(d$age[i])) >= spanmin }, logical(1))]
    if (length(evc) < 3) return(data.frame(region = rg, floor = sprintf("%d/%d", nmin, spanmin),
      test_samples = length(te), test_studies = length(evc), pooled_r = NA_real_,
      lo = NA_real_, hi = NA_real_, stringsAsFactors = FALSE))
    F2 <- feat(d$run[tr], d$run[te])
    cv <- cv.glmnet(F2$fit, d$age[tr], alpha = 0.5, foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, F2$app, s = "lambda.min"))
    rv <- vapply(evc, function(c0) { i <- which(d$cohort[te] == c0)
      suppressWarnings(cor(p[i], d$age[te][i])) }, numeric(1))
    nv <- vapply(evc, function(c0) sum(d$cohort[te] == c0), numeric(1))
    po <- pool_z(rv, nv)
    data.frame(region = rg, floor = sprintf("%d/%d", nmin, spanmin),
               test_samples = length(te), test_studies = length(evc),
               pooled_r = po[["r"]], lo = po[["lo"]], hi = po[["hi"]],
               stringsAsFactors = FALSE)
  }))
}
FL <- list(c(5L, 5L), c(10L, 10L), c(15L, 15L), c(20L, 20L))
say("  on the FULL corpus, published values are V3-V4 0.347 and V4 0.305\n\n")
BEST <- NA_character_; bestd <- Inf
for (f in FL) {
  RR <- region_run(FULLD, f[1], f[2])
  print(RR, row.names = FALSE, digits = 3)
  v34 <- RR$pooled_r[RR$region == "V3-V4"]; v4 <- RR$pooled_r[RR$region == "V4"]
  if (length(v34) && length(v4) && is.finite(v34) && is.finite(v4)) {
    dd <- abs(v34 - 0.347) + abs(v4 - 0.305)
    say("    distance from the published pair: %.4f\n\n", dd)
    if (dd < bestd) { bestd <- dd; BEST <- f }
  } else say("    one of the two published regions is not estimable at this floor\n\n")
}
if (!is.na(BEST[1])) {
  say("  closest floor: %.0f samples and %.0f years (distance %.4f)\n", BEST[1], BEST[2], bestd)
  say("\n  applying it to the primary corpus:\n")
  print(region_run(dP, BEST[1], BEST[2]), row.names = FALSE, digits = 3)
} else {
  say("  no floor reproduces both published values; the original rule was something else.\n")
}

# ------------------------------------------------------------------ PART C
say("\n=========================================================\n")
say("PART C  age restriction, observed against range restriction alone\n\n")
loco_r <- function(d) {
  EV <- eligible(d); Z <- feat(d$run, d$run)$fit
  do.call(rbind, lapply(EV, function(f) {
    te <- which(d$cohort == f); tr <- which(d$cohort != f)
    cv <- cv.glmnet(Z[tr, , drop = FALSE], d$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, Z[te, , drop = FALSE], s = "lambda.min"))
    data.frame(cohort = f, n = length(te), r = suppressWarnings(cor(p, d$age[te])),
               stringsAsFactors = FALSE)
  }))
}
restrict_check <- function(d, label) {
  Rfull <- loco_r(d)
  d30 <- d[d$age >= 30 & d$age <= 70, , drop = FALSE]
  R30 <- loco_r(d30)
  P30 <- pool_z(R30$r, R30$n)
  sdf <- tapply(d$age, d$cohort, stats::sd); sdr <- tapply(d30$age, d30$cohort, stats::sd)
  cm <- intersect(R30$cohort, Rfull$cohort)
  rr <- Rfull$r[match(cm, Rfull$cohort)]; u <- as.numeric(sdr[cm] / sdf[cm])
  ex <- rr * u / sqrt(1 - rr^2 + rr^2 * u^2)
  PE <- pool_z(ex, R30$n[match(cm, R30$cohort)])
  say("  %s\n", label)
  say("    restricted corpus %d samples, %d evaluable folds\n", nrow(d30), nrow(R30))
  say("    observed pooled r %.4f [%.3f, %.3f]\n", P30[["r"]], P30[["lo"]], P30[["hi"]])
  say("    expected from range restriction alone %.4f\n", PE[["r"]])
  say("    observed minus expected %+.4f; expected inside the observed interval: %s\n\n",
      P30[["r"]] - PE[["r"]],
      if (PE[["r"]] >= P30[["lo"]] && PE[["r"]] <= P30[["hi"]]) "yes" else "NO")
  c(obs = P30[["r"]], lo = P30[["lo"]], hi = P30[["hi"]], exp = PE[["r"]])
}
CF <- restrict_check(FULLD, "FULL, for provenance; the paper reports 0.120 here")
CP <- restrict_check(dP, sprintf("%s, the primary corpus", PRIMARY))
say("  reading: %s\n",
    if (CF[["exp"]] >= CF[["lo"]] && CF[["exp"]] <= CF[["hi"]] &&
        !(CP[["exp"]] >= CP[["lo"]] && CP[["exp"]] <= CP[["hi"]]))
      "the discrepancy is new to the deduplicated corpus" else
    if (!(CF[["exp"]] >= CF[["lo"]] && CF[["exp"]] <= CF[["hi"]]))
      "the published sentence was already wrong on the full corpus; correct it as such" else
      "both corpora agree with range restriction alone; the published sentence stands")

say("\nelapsed %.1f minutes\nwrote revision25b_summary.txt\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
