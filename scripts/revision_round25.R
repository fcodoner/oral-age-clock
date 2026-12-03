# --------------------------------------------------------------------------
# Paper 1, revision round 25: port every remaining reported quantity to the
# primary corpus chosen in round 24a.
#
# WHY THIS EXISTS. Round 24a moved the primary corpus from all 1,095 runs to
# the 993 deduplicated ones. Nine quantities in the manuscript were computed
# on the old corpus and are now inconsistent with the headline: study
# recognition, the variance decomposition, the between-study correlation, the
# leave-one-study-out influence, the permutation null, cross-region transfer,
# the age-restricted correlation, the curation ratio, and the evidence-tier
# sensitivity. A paper that reports its headline on one corpus and its
# controls on another is not reporting a result, so all of them move.
#
# Nothing here is a new test. Every part reruns an analysis the paper already
# contains, on the corpus the paper now uses, with the published figure
# printed alongside so the change is visible rather than silent.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Gate D, provenance. Part 1 run on the full corpus must reproduce the
#   published 87.9% study recognition against a 16.4% baseline, and the
#   published 0.885 between-study correlation, each within 0.01. If not, the
#   port is wrong and nothing below is usable.
#
#   Direction. Whatever the primary corpus gives is what the paper reports.
#   In particular: if study recognition falls below about 70%, or if the
#   between-study correlation falls below the within-study one, the
#   mechanism sentence is withdrawn rather than softened. If the permutation
#   P exceeds 0.05 the signal claim fails outright. If cross-region transfer
#   drops below 0.2 in both well-powered regions, the transfer claim goes.
#
#   The curation ratio keeps whatever interval it returns, including if it
#   now excludes unity in either direction, and the text follows it.
#
# Expect 20 to 40 minutes, almost all of it Part 3. Writes:
#   reanalysis/results/revision25_summary.txt
#   reanalysis/results/r25_numbers.csv     (every value, old and new)
# --------------------------------------------------------------------------

suppressPackageStartupMessages(library(glmnet))
t0 <- Sys.time()
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision25_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

NPERM_R <- 200
NSUB    <- 200
N_MIN    <- 20
SPAN_MIN <- 20
N_META   <- 15
SPAN_META <- 15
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
NUM <- data.frame()
rec <- function(what, published, now) {
  NUM <<- rbind(NUM, data.frame(quantity = what, published = published,
                                primary_corpus = now, stringsAsFactors = FALSE))
}

say("round 25  remaining quantities ported to the primary corpus\n")
say("started %s\n\n", format(t0))

RD <- "reanalysis/results/r24_corpus.rds"
if (!file.exists(RD)) stop("run revision_round24a.R first: this round reads ", RD)
R24 <- readRDS(RD)
if (!isTRUE(R24$gateA)) say("WARNING: round 24a's gate failed. Diagnosis only.\n\n")
G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
SM <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
CU <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
PRIMARY <- R24$PRIMARY
FULLD <- R24$CORP$FULL
dP    <- R24$CORP[[PRIMARY]]
say("primary corpus %s: %d runs, %d cohorts\n", PRIMARY, nrow(dP), length(unique(dP$cohort)))

attach_region <- function(d) {
  j <- match(d$run, SM$run_accession)
  d$region <- SM$region[j]
  d
}
FULLD <- attach_region(FULLD); dP <- attach_region(dP)

feat <- function(runs_fit, runs_apply) {
  s <- G[runs_fit, , drop = FALSE]
  K <- setdiff(colnames(s)[colMeans(s > 0) > 0.10], CT)
  list(fit = clr(G[runs_fit, K, drop = FALSE]),
       app = clr(G[runs_apply, K, drop = FALSE]), K = K)
}
eligible <- function(d) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  names(sp)[sp >= SPAN_MIN & nn[names(sp)] >= N_MIN]
}

# One leave-one-cohort-out pass, returning per-fold error, correlation and
# the prediction vector over the evaluated samples.
loco <- function(d, ages = NULL) {
  if (!is.null(ages)) d$age <- ages
  EV <- eligible(d)
  Z <- feat(d$run, d$run)$fit
  keep <- d$cohort %in% EV
  pred <- rep(NA_real_, nrow(d))
  per <- do.call(rbind, lapply(EV, function(f) {
    te <- which(d$cohort == f); tr <- which(d$cohort != f)
    cv <- cv.glmnet(Z[tr, , drop = FALSE], d$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, Z[te, , drop = FALSE], s = "lambda.min"))
    pred[te] <<- p
    data.frame(cohort = f, n = length(te), mae = mean(abs(p - d$age[te])),
               r = suppressWarnings(cor(p, d$age[te])), stringsAsFactors = FALSE)
  }))
  list(per = per, EV = EV, keep = keep, pred = pred[keep], d = d[keep, , drop = FALSE],
       mae_s = weighted.mean(per$mae, per$n))
}
randcv <- function(d) {
  EV <- eligible(d); keep <- d$cohort %in% EV
  dd <- d[keep, , drop = FALSE]
  Z <- feat(d$run, d$run)$fit[keep, , drop = FALSE]
  ids <- unique(dd$grp); kv <- FF(length(ids))[match(dd$grp, ids)]
  p <- rep(NA_real_, nrow(dd))
  for (i in 1:5) {
    te <- which(kv == i); tr <- which(kv != i)
    cv <- cv.glmnet(Z[tr, , drop = FALSE], dd$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p[te] <- as.numeric(predict(cv, Z[te, , drop = FALSE], s = "lambda.min"))
  }
  per <- do.call(rbind, lapply(EV, function(c0) {
    i <- which(dd$cohort == c0)
    data.frame(cohort = c0, n = length(i), mae = mean(abs(p[i] - dd$age[i])),
               stringsAsFactors = FALSE)
  }))
  weighted.mean(per$mae, per$n)
}

# ------------------------------------------------------------------ PART 1
say("\n=========================================================\n")
say("PART 1  study recognition, on both corpora\n\n")
mech <- function(d, label) {
  L <- loco(d); dd <- L$d; pred <- L$pred
  Z <- feat(d$run, d$run)$fit[L$keep, , drop = FALSE]
  ids <- unique(dd$grp); k <- FF(length(ids))[match(dd$grp, ids)]
  y <- factor(as.character(dd$cohort)); hit <- rep(NA, nrow(dd))
  for (i in 1:5) {
    te <- k == i; ytr <- droplevels(y[!te])
    keep2 <- !te & (as.character(y) %in% levels(ytr))
    fit <- glmnet(Z[keep2, , drop = FALSE], droplevels(y[keep2]),
                  family = "multinomial", alpha = 0.5, nlambda = 30, standardize = TRUE)
    lam <- fit$lambda[length(fit$lambda)]
    pr <- predict(fit, Z[te, , drop = FALSE], s = lam, type = "class")
    hit[te] <- as.character(pr) == as.character(y[te])
  }
  acc  <- mean(hit, na.rm = TRUE)
  base <- max(table(dd$cohort)) / nrow(dd)
  mu_t <- tapply(dd$age, dd$cohort, mean); mu_p <- tapply(pred, dd$cohort, mean)
  rb   <- cor(mu_p, mu_t[names(mu_p)])
  pw   <- pool_z(L$per$r, L$per$n)
  err  <- pred - dd$age; bias <- tapply(err, dd$cohort, mean)
  say("  %s\n", label)
  say("    study identity recoverable      %.3f  (largest-cohort baseline %.3f)\n", acc, base)
  say("    variance between studies: predicted %.3f, chronological %.3f\n",
      eta2(pred, dd$cohort), eta2(dd$age, dd$cohort))
  say("    between-study correlation %.3f against pooled within-study %.3f\n", rb, pw[["r"]])
  say("    locating each study's mean is worth %.3f years of error\n\n",
      mean(abs(err)) - mean(abs(err - bias[as.character(dd$cohort)])))
  list(acc = acc, base = base, rb = rb, rw = pw[["r"]],
       ep = eta2(pred, dd$cohort), ea = eta2(dd$age, dd$cohort), L = L)
}
MF <- mech(FULLD, "FULL, for provenance")
MP <- mech(dP, sprintf("%s, the primary corpus", PRIMARY))
gateD <- abs(MF$acc - 0.879) < 0.01 && abs(MF$rb - 0.885) < 0.01
say("  GATE D: %s\n", if (gateD) "PASS" else "FAIL, the port differs from the original")
rec("study identity recoverable", 0.879, round(MP$acc, 3))
rec("largest-cohort baseline", 0.164, round(MP$base, 3))
rec("between-study r of predicted on chronological", 0.885, round(MP$rb, 3))
rec("pooled within-study r on the same fit", 0.324, round(MP$rw, 4))
rec("between-study variance share, predicted age", 0.641, round(MP$ep, 3))
rec("between-study variance share, chronological age", 0.452, round(MP$ea, 3))

# ------------------------------------------------------------------ PART 2
say("\n=========================================================\n")
say("PART 2  leave-one-study-out influence on the gap\n\n")
base_gap <- MP$L$mae_s - randcv(dP)
say("  gap on the primary corpus: %+.3f\n", base_gap)
INF <- do.call(rbind, lapply(eligible(dP), function(f) {
  d2 <- dP[dP$cohort != f, , drop = FALSE]
  g <- loco(d2)$mae_s - randcv(d2)
  data.frame(dropped = f, n = sum(dP$cohort == f), gap = g, stringsAsFactors = FALSE)
}))
INF <- INF[order(INF$gap), ]
print(INF, row.names = FALSE, digits = 4)
say("\n  range with any single study dropped: %+.3f to %+.3f\n", min(INF$gap), max(INF$gap))
rec("gap, primary", 3.639, round(base_gap, 3))
rec("gap range dropping each study in turn, low", 3.634, round(min(INF$gap), 3))
rec("gap range dropping each study in turn, high", 4.273, round(max(INF$gap), 3))

# ------------------------------------------------------------------ PART 3
say("\n=========================================================\n")
say("PART 3  permutation null for the pooled correlation, %d draws\n\n", NPERM_R)
obs_r <- MP$rw
set.seed(11)
nullr <- numeric(NPERM_R)
for (b in seq_len(NPERM_R)) {
  a2 <- dP$age
  for (c0 in unique(dP$cohort)) { i <- which(dP$cohort == c0); a2[i] <- a2[i][sample.int(length(i))] }
  Lb <- loco(dP, ages = a2)
  nullr[b] <- pool_z(Lb$per$r, Lb$per$n)[["r"]]
  if (b %% 25 == 0) say("    %d of %d, elapsed %.1f min\n", b, NPERM_R,
                        as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
pr <- (sum(nullr >= obs_r) + 1) / (NPERM_R + 1)
say("\n  observed %.4f; null mean %.4f, maximum %.4f, ratio to maximum %.2f\n",
    obs_r, mean(nullr), max(nullr), obs_r / max(nullr))
say("  permutation P = %.4f\n", pr)
rec("permutation null mean", 0.002, round(mean(nullr), 4))
rec("permutation null maximum", 0.158, round(max(nullr), 4))
rec("permutation P for the pooled correlation", 0.005, round(pr, 4))

# ------------------------------------------------------------------ PART 4
say("\n=========================================================\n")
say("PART 4  cross-region transfer\n\n")
RG <- table(dP$region[!is.na(dP$region)])
say("  regions present: %s\n\n", paste(sprintf("%s (%d)", names(RG), as.integer(RG)), collapse = ", "))
TR <- do.call(rbind, lapply(names(RG), function(rg) {
  te <- which(dP$region == rg & !is.na(dP$region))
  tr <- which(dP$region != rg & !is.na(dP$region))
  cs <- unique(dP$cohort[te])
  evc <- cs[vapply(cs, function(c0) {
    i <- te[dP$cohort[te] == c0]
    length(i) >= N_MIN && diff(range(dP$age[i])) >= SPAN_MIN }, logical(1))]
  if (!length(evc) || length(tr) < 50) return(NULL)
  F2 <- feat(dP$run[tr], dP$run[te]);
  cv <- cv.glmnet(F2$fit, dP$age[tr], alpha = 0.5, foldid = FF(length(tr)), standardize = TRUE)
  p <- as.numeric(predict(cv, F2$app, s = "lambda.min"))
  rv <- vapply(evc, function(c0) { i <- which(dP$cohort[te] == c0)
    suppressWarnings(cor(p[i], dP$age[te][i])) }, numeric(1))
  nv <- vapply(evc, function(c0) sum(dP$cohort[te] == c0), numeric(1))
  po <- pool_z(rv, nv)
  data.frame(region = rg, test_samples = length(te), test_studies = length(evc),
             train_studies = length(unique(dP$cohort[tr])), pooled_r = po[["r"]],
             lo = po[["lo"]], hi = po[["hi"]], stringsAsFactors = FALSE)
}))
print(TR, row.names = FALSE, digits = 3)
PUBR <- c("V3-V4" = 0.347, "V4" = 0.305, "V1-V2" = 0.133)
for (i in seq_len(nrow(TR)))
  rec(paste("region transfer", TR$region[i]),
      if (TR$region[i] %in% names(PUBR)) PUBR[[TR$region[i]]] else NA_real_,
      round(TR$pooled_r[i], 3))

# ------------------------------------------------------------------ PART 5
say("\n=========================================================\n")
say("PART 5  restricting the corpus to ages 30 to 70\n\n")
d30 <- dP[dP$age >= 30 & dP$age <= 70, , drop = FALSE]
EV30 <- eligible(d30)
say("  %d samples, %d cohorts, %d evaluable folds\n", nrow(d30), length(unique(d30$cohort)),
    length(EV30))
if (length(EV30) >= 3) {
  L30 <- loco(d30); P30 <- pool_z(L30$per$r, L30$per$n)
  say("  pooled within-cohort correlation %.4f [%.3f, %.3f]\n",
      P30[["r"]], P30[["lo"]], P30[["hi"]])
  rec("pooled r restricted to ages 30 to 70", 0.120, round(P30[["r"]], 4))
  # what range restriction alone predicts, per study, from the full-range fit
  sdf <- tapply(dP$age, dP$cohort, stats::sd); sdr <- tapply(d30$age, d30$cohort, stats::sd)
  cm <- intersect(names(sdf), EV30)
  rr <- MP$L$per$r[match(cm, MP$L$per$cohort)]
  exp30 <- rr * (sdr[cm] / sdf[cm]) /
    sqrt(1 - rr^2 + rr^2 * (sdr[cm] / sdf[cm])^2)
  say("  expected from range restriction alone, pooled: %.4f\n",
      pool_z(as.numeric(exp30), L30$per$n[match(cm, L30$per$cohort)])[["r"]])
} else {
  say("  too few evaluable folds after restriction to pool.\n")
}

# ------------------------------------------------------------------ PART 6
say("\n=========================================================\n")
say("PART 6  curation against precision-matched uncurated subsamples\n\n")
UN <- data.frame(run = SM$run_accession[SM$class == "train"],
                 age = suppressWarnings(as.numeric(SM$age[SM$class == "train"])),
                 cohort = SM$cohort_id[SM$class == "train"], stringsAsFactors = FALSE)
UN <- UN[!is.na(UN$age) & UN$age > 0 & UN$run %in% rownames(G), , drop = FALSE]
say("  uncurated comparison set: %d runs, %d cohorts\n", nrow(UN), length(unique(UN$cohort)))
slopes <- function(d) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  ST <- names(sp)[sp >= SPAN_META & nn[names(sp)] >= N_META]
  d <- d[d$cohort %in% ST, , drop = FALSE]
  if (length(ST) < 3) return(NULL)
  s <- G[d$run, , drop = FALSE]
  K <- setdiff(colnames(s)[colMeans(s > 0) > 0.10], CT)
  X <- clr(G[d$run, K, drop = FALSE])
  v <- vapply(seq_along(K), function(j) {
    rv <- vapply(ST, function(c0) { i <- which(d$cohort == c0)
      suppressWarnings(cor(X[i, j], d$age[i])) }, numeric(1))
    nv <- vapply(ST, function(c0) sum(d$cohort == c0), numeric(1))
    pool_z(rv, nv)[["r"]] }, numeric(1))
  names(v) <- K
  v
}
cur_s <- slopes(dP)
if (is.null(cur_s)) stop("the primary corpus has too few studies meeting the meta-analysis floor")
set.seed(3)
tgt <- table(dP$cohort)
ratios <- numeric(0); shared <- NULL
for (b in seq_len(NSUB)) {
  pick <- sample(unique(UN$cohort), min(length(tgt), length(unique(UN$cohort))))
  idx <- unlist(lapply(seq_along(pick), function(z) {
    i <- which(UN$cohort == pick[z]); m <- min(length(i), as.integer(tgt)[z])
    i[sample.int(length(i), m)] }))
  us <- slopes(UN[idx, , drop = FALSE])
  if (is.null(us)) next
  k <- intersect(names(cur_s), names(us))
  if (length(k) < 20) next
  shared <- k
  ratios <- c(ratios, mean(abs(cur_s[k])) / mean(abs(us[k])))
}
if (length(ratios) > 10) {
  say("  genera estimable in both: %d; subsamples used: %d\n", length(shared), length(ratios))
  say("  curated mean |pooled r| %.4f\n", mean(abs(cur_s[shared])))
  say("  ratio curated to uncurated: median %.3f, 95%% interval %.3f to %.3f\n",
      median(ratios), quantile(ratios, 0.025), quantile(ratios, 0.975))
  say("  interval includes unity: %s\n",
      if (quantile(ratios, 0.025) < 1 && quantile(ratios, 0.975) > 1) "yes" else "NO")
  rec("curation ratio, median", 1.130, round(median(ratios), 3))
  rec("curation ratio, interval low", 0.795, round(quantile(ratios, 0.025), 3))
  rec("curation ratio, interval high", 1.653, round(quantile(ratios, 0.975), 3))
} else {
  say("  too few usable subsamples; the curation comparison could not be rebuilt.\n")
}

# ------------------------------------------------------------------ PART 7
say("\n=========================================================\n")
say("PART 7  descriptives for the evaluated set\n\n")
EVp <- eligible(dP); inel <- setdiff(unique(dP$cohort), EVp)
nev <- table(dP$cohort)[EVp]; nin <- table(dP$cohort)[inel]
spv <- tapply(dP$age, dP$cohort, function(v) diff(range(v)))
say("  eligible   %2d studies, %4d samples, median size %.0f, median span %.1f\n",
    length(EVp), sum(nev), median(as.numeric(nev)), median(spv[EVp]))
say("  ineligible %2d studies, %4d samples, median size %.1f, median span %.1f\n",
    length(inel), sum(nin), median(as.numeric(nin)), median(spv[inel]))
triv <- mean(abs(dP$age[dP$cohort %in% EVp] - mean(dP$age[dP$cohort %in% EVp])))
say("  trivial predictor on the evaluated set: %.2f years\n", triv)
rec("evaluated studies", 17, length(EVp))
rec("evaluated samples", 859, sum(nev))
rec("trivial predictor on the sampled population", 13.86, round(triv, 2))

say("\n=========================================================\n")
say("every quantity, published against primary corpus\n\n")
print(NUM, row.names = FALSE)
write.csv(NUM, "reanalysis/results/r25_numbers.csv", row.names = FALSE)
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote revision25_summary.txt and r25_numbers.csv\n")
sink()
