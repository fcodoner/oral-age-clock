# --------------------------------------------------------------------------
# Paper 1, revision round 24a: the deduplicated corpus as the primary estimand,
# a fully nested pipeline, and the baseline alignment table.
#
# WHY THIS EXISTS. The fourth review makes one substantive request that we
# should grant rather than argue with. Our own thesis is that independence
# between deposits must be audited rather than assumed; we then audited it,
# found duplicates, and kept them in the primary analysis with the clean
# corpus as a sensitivity bound. That is inconsistent, and the reviewer is
# right to say so. Under leave-one-cohort-out the ten WOLF17_EU runs sit in
# training while the same ten people sit in the held-out KUMPITSCH20_EU, so
# the primary design does place the same participant on both sides of a
# nominal study split.
#
# This round therefore computes the headline on three corpora and lets the
# pre-stated gate below decide which becomes primary.
#
#   FULL    every curated run, as published.
#   XDEDUP  cross-study duplication removed only: WOLF17_EU dropped as a
#           re-deposit of KUMPITSCH20_EU, RELVAS21_EU and SPAIN_74796 merged
#           into one cohort because they share participants across regions.
#           Within-study repeats are retained, since under leave-one-cohort-out
#           a repeat sits inside the held-out study and leaks nothing.
#   PDEDUP  XDEDUP plus one run per inferred participant, which is the
#           conservative reading the reviewer asks for. This costs evaluable
#           folds: a study grouped from 20 runs into 10 participants falls
#           below the 20-sample eligibility floor.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Gate A, provenance. The FULL figures must reproduce the manuscript:
#   LOCO sample-weighted MAE within 0.02 of 13.415 and pooled r within 0.01
#   of 0.3256. If either fails, something upstream has changed and every
#   number below is diagnosis only, not a result.
#
#   Choice of primary. PDEDUP becomes primary unless it costs more than a
#   third of the evaluated samples, in which case XDEDUP becomes primary and
#   PDEDUP is reported as the conservative bound. Either way the full corpus
#   stops being primary. This rule is fixed here so the choice cannot be made
#   after seeing which corpus flatters the paper.
#
#   Direction of the gap. Whatever the chosen corpus gives is what the
#   abstract reports, including if the gap shrinks. A gap below 2 years on
#   the chosen corpus would mean the central claim is weaker than published
#   and the manuscript says so in those words.
#
#   Nested pipeline, Part 2. If deriving every preprocessing step inside the
#   outer training split moves the sample-weighted MAE by more than 0.25
#   years or the pooled r by more than 0.02, the nested figures become the
#   reported ones. Otherwise the nested run is reported as a control and the
#   simpler pipeline stands.
#
# Expect 10 to 20 minutes. Writes:
#   reanalysis/results/revision24a_summary.txt
#   reanalysis/results/r24_baselines.csv
#   reanalysis/results/r24_paired_study_r.csv
#   reanalysis/results/r24_calibration.csv
#   reanalysis/results/r24_confounders.csv
#   reanalysis/results/r24_corpus.rds        (read by round 24b)
# --------------------------------------------------------------------------

suppressPackageStartupMessages(library(glmnet))
t0 <- Sys.time()
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision24a_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

N_MIN    <- 20
SPAN_MIN <- 20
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

say("round 24a  deduplicated primary, nested pipeline, baseline alignment\n")
say("started %s\n\n", format(t0))

# ------------------------------------------------------------------ corpus
G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
CU <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
D  <- data.frame(run = CU$run_accession, age = suppressWarnings(as.numeric(CU$age)),
                 cohort = CU$cohort_id, stringsAsFactors = FALSE)
D  <- D[!is.na(D$age) & D$age > 0 & D$run %in% rownames(G), , drop = FALSE]
D  <- D[!duplicated(D$run), , drop = FALSE]
# Row order is left exactly as earlier rounds had it. FF() assigns inner
# tuning folds by position, so reordering would change penalty selection and
# break the provenance gate for reasons that have nothing to do with corpus
# choice.
rownames(D) <- NULL
say("curated corpus: %d runs, %d cohorts\n", nrow(D), length(unique(D$cohort)))

AT <- "reanalysis/results/archive_tests.csv"
if (!file.exists(AT))
  stop("run revision_round23.R first: this round reuses ", AT)
TESTS <- read.csv(AT, stringsAsFactors = FALSE)
GROUPED <- TESTS$cohort[TESTS$grouped %in% c(TRUE, "TRUE")]
CUTS    <- setNames(TESTS$cut, TESTS$cohort)
say("grouped cohorts from round 23: %s\n", paste(GROUPED, collapse = ", "))

for (need in c("WOLF17_EU", "KUMPITSCH20_EU", "RELVAS21_EU", "SPAIN_74796"))
  if (!(need %in% D$cohort))
    stop("cohort ", need, " is not in the curated corpus; check cohort_id labels")

# participant groups, rebuilt exactly as round 23 part 2 did
sub0 <- G[D$run, , drop = FALSE]
K0 <- setdiff(colnames(sub0)[colMeans(sub0 > 0) > 0.10], CT)
Z0 <- clr(sub0[, K0, drop = FALSE])
CO <- suppressWarnings(cor(t(Z0))); diag(CO) <- NA
g <- seq_len(nrow(D))
for (c0 in GROUPED) {
  ii <- which(D$cohort == c0)
  if (length(ii) < 2) next
  thr <- CUTS[[c0]]
  M <- CO[ii, ii, drop = FALSE]
  ap <- which(!is.na(M), arr.ind = TRUE); ap <- ap[ap[, 1] < ap[, 2], , drop = FALSE]
  if (!nrow(ap)) next
  rr <- M[cbind(ap[, 1], ap[, 2])]
  same <- D$age[ii[ap[, 1]]] == D$age[ii[ap[, 2]]]
  for (q in which(rr > thr & same)) {
    x <- ii[ap[q, 1]]; y <- ii[ap[q, 2]]
    if (g[x] != g[y]) g[g == g[y]] <- g[x]
  }
}
D$grp <- match(g, unique(g))
say("participants after grouping: %d from %d runs\n\n", length(unique(D$grp)), nrow(D))

make_corpus <- function(kind) {
  d <- D
  if (kind == "FULL") return(d)
  d <- d[d$cohort != "WOLF17_EU", , drop = FALSE]
  d$cohort[d$cohort %in% c("RELVAS21_EU", "SPAIN_74796")] <- "RELVAS_SPAIN"
  if (kind == "XDEDUP") return(d)
  d <- d[!duplicated(d$grp), , drop = FALSE]
  d
}

eligible <- function(d) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v)))
  nn <- table(d$cohort)
  names(sp)[sp >= SPAN_MIN & nn[names(sp)] >= N_MIN]
}

# ------------------------------------------------------------------ fitting
# Features re-derived on whatever corpus is passed in. CLR is computed per
# sample, so applying it to a training and a test block separately is
# identical to applying it to both at once: no information crosses the split.
feat <- function(runs_fit, runs_apply) {
  s <- G[runs_fit, , drop = FALSE]
  K <- setdiff(colnames(s)[colMeans(s > 0) > 0.10], CT)
  list(fit = clr(G[runs_fit, K, drop = FALSE]),
       app = clr(G[runs_apply, K, drop = FALSE]), K = K)
}

# nested = TRUE re-derives the prevalence filter inside each outer training
# split and groups the inner tuning folds; nested = FALSE is the published
# pipeline, with features derived once on the whole corpus.
loco <- function(d, nested = FALSE) {
  EV <- eligible(d)
  if (!length(EV)) stop("no eligible folds in this corpus")
  Zc <- if (nested) NULL else feat(d$run, d$run)$fit
  out <- data.frame()
  pred <- rep(NA_real_, nrow(d))
  for (f in EV) {
    te <- which(d$cohort == f); tr <- which(d$cohort != f)
    if (nested) {
      F2 <- feat(d$run[tr], d$run[te]); Xtr <- F2$fit; Xte <- F2$app
      st <- d$cohort[tr]; us <- unique(st)
      fid <- FF(length(us))[match(st, us)]
    } else {
      Xtr <- Zc[tr, , drop = FALSE]; Xte <- Zc[te, , drop = FALSE]
      fid <- FF(length(tr))
    }
    cv <- cv.glmnet(Xtr, d$age[tr], alpha = 0.5, foldid = fid, standardize = TRUE)
    p <- as.numeric(predict(cv, Xte, s = "lambda.min"))
    pred[te] <- p
    out <- rbind(out, data.frame(cohort = f, n = length(te),
                                 mae = mean(abs(p - d$age[te])),
                                 r = suppressWarnings(cor(p, d$age[te])),
                                 null_mae = mean(abs(mean(d$age[tr]) - d$age[te])),
                                 stringsAsFactors = FALSE))
  }
  list(per = out, pred = pred, EV = EV,
       mae_s = weighted.mean(out$mae, out$n), mae_c = mean(out$mae),
       null_s = weighted.mean(out$null_mae, out$n))
}

# Random five-fold on exactly the evaluated samples. Folds are formed over
# participant groups so that no participant is split across folds; on PDEDUP
# each participant is one run, so this is the same as plain random allocation.
randcv <- function(d, nested = FALSE) {
  EV <- eligible(d)
  dd <- d[d$cohort %in% EV, , drop = FALSE]
  # The published pipeline derived the prevalence filter on the whole corpus
  # and then subset to the evaluated samples. Reproduced here unchanged, so
  # that the nested run in Part 2 is the only thing that differs.
  Zc <- if (nested) NULL else feat(d$run, d$run)$fit[d$cohort %in% EV, , drop = FALSE]
  ids <- unique(dd$grp); kv <- FF(length(ids))[match(dd$grp, ids)]
  p <- rep(NA_real_, nrow(dd))
  for (i in 1:5) {
    te <- which(kv == i); tr <- which(kv != i)
    if (!length(te) || !length(tr)) next
    if (nested) {
      F2 <- feat(dd$run[tr], dd$run[te]); Xtr <- F2$fit; Xte <- F2$app
      gg <- dd$grp[tr]; ug <- unique(gg); fid <- FF(length(ug))[match(gg, ug)]
    } else {
      Xtr <- Zc[tr, , drop = FALSE]; Xte <- Zc[te, , drop = FALSE]
      fid <- FF(length(tr))
    }
    cv <- cv.glmnet(Xtr, dd$age[tr], alpha = 0.5, foldid = fid, standardize = TRUE)
    p[te] <- as.numeric(predict(cv, Xte, s = "lambda.min"))
  }
  per <- do.call(rbind, lapply(EV, function(c0) {
    i <- which(dd$cohort == c0)
    data.frame(cohort = c0, n = length(i), mae = mean(abs(p[i] - dd$age[i])),
               r = suppressWarnings(cor(p[i], dd$age[i])), stringsAsFactors = FALSE)
  }))
  list(per = per, pred = p, d = dd,
       mae_s = weighted.mean(per$mae, per$n), mae_c = mean(per$mae))
}

# Matched pools: leave-one-cohort-out trained only on the evaluated samples,
# so that fold allocation is the only difference between the two designs.
# This is the comparison behind the manuscript's paired study-level figure of
# 2.058 years, and it is not the same quantity as the study-weighted gap
# between the two unmatched designs.
loco_matched <- function(d) {
  EV <- eligible(d)
  keep <- d$cohort %in% EV
  dd <- d[keep, , drop = FALSE]
  Z <- feat(d$run, d$run)$fit[keep, , drop = FALSE]
  do.call(rbind, lapply(EV, function(f) {
    te <- which(dd$cohort == f); tr <- which(dd$cohort != f)
    cv <- cv.glmnet(Z[tr, , drop = FALSE], dd$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, Z[te, , drop = FALSE], s = "lambda.min"))
    data.frame(cohort = f, n = length(te), mae = mean(abs(p - dd$age[te])),
               r = suppressWarnings(cor(p, dd$age[te])), stringsAsFactors = FALSE)
  }))
}

# ------------------------------------------------------------------ PART 0
say("=========================================================\n")
say("PART 0  the three corpora\n\n")
CORP <- list(FULL = make_corpus("FULL"), XDEDUP = make_corpus("XDEDUP"),
             PDEDUP = make_corpus("PDEDUP"))
for (nm in names(CORP)) {
  d <- CORP[[nm]]; EV <- eligible(d)
  say("  %-7s %4d runs  %2d cohorts  %2d evaluable folds  %4d evaluated samples\n",
      nm, nrow(d), length(unique(d$cohort)), length(EV), sum(d$cohort %in% EV))
}
lost <- CORP$FULL$cohort %in% eligible(CORP$FULL)
say("\n  folds lost from FULL to PDEDUP: %s\n",
    paste(setdiff(eligible(CORP$FULL), eligible(CORP$PDEDUP)), collapse = ", "))
say("  folds gained: %s\n",
    paste(setdiff(eligible(CORP$PDEDUP), eligible(CORP$FULL)), collapse = ", "))
frac_lost <- 1 - sum(CORP$PDEDUP$cohort %in% eligible(CORP$PDEDUP)) / sum(lost)
say("  share of evaluated samples lost: %.1f%%\n", 100 * frac_lost)

# ------------------------------------------------------------------ PART 1
say("\n=========================================================\n")
say("PART 1  headline on each corpus\n\n")
RES <- list()
for (nm in names(CORP)) {
  L <- loco(CORP[[nm]]); R <- randcv(CORP[[nm]])
  PL <- pool_z(L$per$r, L$per$n); PR <- pool_z(R$per$r, R$per$n)
  m <- merge(L$per[, c("cohort", "n", "mae", "r")],
             R$per[, c("cohort", "mae", "r")], by = "cohort", suffixes = c("_loco", "_rand"))
  w <- suppressWarnings(wilcox.test(m$mae_loco, m$mae_rand, paired = TRUE))
  RES[[nm]] <- list(L = L, R = R, PL = PL, PR = PR, m = m)
  say("  %s\n", nm)
  say("    LOCO   MAE sample-weighted %.3f  study-weighted %.3f  null %.3f\n",
      L$mae_s, L$mae_c, L$null_s)
  say("    random MAE sample-weighted %.3f  study-weighted %.3f\n", R$mae_s, R$mae_c)
  say("    gap    sample-weighted %+.3f  study-weighted %+.3f  (paired Wilcoxon P = %.4f)\n",
      L$mae_s - R$mae_s, L$mae_c - R$mae_c, w$p.value)
  say("    pooled r  LOCO %.4f [%.3f, %.3f]   random %.4f [%.3f, %.3f]\n",
      PL[["r"]], PL[["lo"]], PL[["hi"]], PR[["r"]], PR[["lo"]], PR[["hi"]])
  say("    difference in pooled r %+.4f\n", PL[["r"]] - PR[["r"]])
  LM <- loco_matched(CORP[[nm]])
  mm <- merge(LM[, c("cohort", "n", "mae")], R$per[, c("cohort", "mae")],
              by = "cohort", suffixes = c("_loco", "_rand"))
  dif <- mm$mae_loco - mm$mae_rand
  set.seed(7)
  bs <- replicate(4000, mean(dif[sample.int(length(dif), replace = TRUE)]))
  wm <- suppressWarnings(wilcox.test(mm$mae_loco, mm$mae_rand, paired = TRUE))
  say("    matched pools: sample-weighted gap %+.3f, paired per study mean %+.3f\n",
      weighted.mean(LM$mae, LM$n) - R$mae_s, mean(dif))
  say("                   95%% CI %.3f to %.3f, median %+.3f, Wilcoxon P = %.4f\n\n",
      quantile(bs, 0.025), quantile(bs, 0.975), median(dif), wm$p.value)
  RES[[nm]]$matched <- list(per = LM, paired = mm, mean = mean(dif),
                            lo = unname(quantile(bs, 0.025)),
                            hi = unname(quantile(bs, 0.975)), p = wm$p.value)
}

gateA <- abs(RES$FULL$L$mae_s - 13.415) < 0.02 && abs(RES$FULL$PL[["r"]] - 0.3256) < 0.01
say("  GATE A, FULL reproduces the manuscript: %s\n", if (gateA) "PASS" else "FAIL")
if (!gateA)
  say("  Everything below is diagnosis only. Do not move numbers into the paper.\n")

PRIMARY <- if (frac_lost <= 1/3) "PDEDUP" else "XDEDUP"
say("  primary corpus by the pre-stated rule: %s (%.1f%% of evaluated samples lost)\n",
    PRIMARY, 100 * frac_lost)
gap_primary <- RES[[PRIMARY]]$L$mae_s - RES[[PRIMARY]]$R$mae_s
say("  primary gap %+.3f years, study-weighted %+.3f\n",
    gap_primary, RES[[PRIMARY]]$L$mae_c - RES[[PRIMARY]]$R$mae_c)
say("  against the published +3.639: change %+.3f\n", gap_primary - 3.639)
if (gap_primary < 2)
  say("  NOTE: below 2 years. The central claim is weaker than published and the\n  manuscript must say so.\n")

# ------------------------------------------------------------------ PART 2
say("\n=========================================================\n")
say("PART 2  fully nested pipeline on the primary corpus\n\n")
dP <- CORP[[PRIMARY]]
LN <- loco(dP, nested = TRUE); RN <- randcv(dP, nested = TRUE)
PLN <- pool_z(LN$per$r, LN$per$n); PRN <- pool_z(RN$per$r, RN$per$n)
say("  nested LOCO   MAE %.3f  pooled r %.4f [%.3f, %.3f]\n",
    LN$mae_s, PLN[["r"]], PLN[["lo"]], PLN[["hi"]])
say("  nested random MAE %.3f  pooled r %.4f [%.3f, %.3f]\n",
    RN$mae_s, PRN[["r"]], PRN[["lo"]], PRN[["hi"]])
say("  nested gap %+.3f  against simple %+.3f  change %+.3f\n",
    LN$mae_s - RN$mae_s, gap_primary, (LN$mae_s - RN$mae_s) - gap_primary)
d_mae <- abs(LN$mae_s - RES[[PRIMARY]]$L$mae_s)
d_r   <- abs(PLN[["r"]] - RES[[PRIMARY]]$PL[["r"]])
say("  nesting moves LOCO MAE by %.3f y and pooled r by %.4f\n", d_mae, d_r)
say("  by the pre-stated rule the reported pipeline is: %s\n",
    if (d_mae > 0.25 || d_r > 0.02) "NESTED (it matters)" else "the simple one (nesting is a control)")

say("\n  genera selected per fold under nesting (prevalence filter inside training):\n")
kk <- vapply(LN$EV, function(f) length(feat(dP$run[dP$cohort != f], dP$run[1])$K), numeric(1))
say("    min %.0f, median %.0f, max %.0f (whole-corpus filter gives %d)\n",
    min(kk), median(kk), max(kk), length(feat(dP$run, dP$run)$K))

# ------------------------------------------------------------------ PART 3
say("\n=========================================================\n")
say("PART 3  every model and baseline on one scale\n\n")
dd <- RES[[PRIMARY]]$R$d
EVp <- eligible(dP)
agep <- dd$age
# The deployable null is the mean age of each fold's own training set, which
# is what the manuscript reports as the null predictor. A single global mean
# computed over the evaluated samples would quietly use the test studies.
nullm <- vapply(EVp, function(c0) mean(dP$age[dP$cohort != c0]), numeric(1))
null_pred <- nullm[match(dd$cohort, EVp)]
study_mean <- ave(agep, dd$cohort, FUN = mean)
per_mae <- function(p) {
  v <- vapply(EVp, function(c0) { i <- dd$cohort == c0; mean(abs(p[i] - agep[i])) }, numeric(1))
  n <- vapply(EVp, function(c0) sum(dd$cohort == c0), numeric(1))
  c(sample = weighted.mean(v, n), study = mean(v))
}
per_r <- function(p) {
  rv <- vapply(EVp, function(c0) { i <- dd$cohort == c0
    suppressWarnings(cor(p[i], agep[i])) }, numeric(1))
  nv <- vapply(EVp, function(c0) sum(dd$cohort == c0), numeric(1))
  pool_z(rv, nv)
}
ids <- unique(dd$grp); kv <- FF(length(ids))[match(dd$grp, ids)]
Zp <- feat(dP$run, dP$run)$fit[dP$cohort %in% EVp, , drop = FALSE]
SI <- model.matrix(~ cohort - 1, data = dd)
pred_si <- rep(NA_real_, nrow(dd)); pred_both <- rep(NA_real_, nrow(dd))
XB <- cbind(Zp, SI)
for (i in 1:5) {
  te <- which(kv == i); tr <- which(kv != i)
  if (!length(te) || !length(tr)) next
  ks <- apply(SI[tr, , drop = FALSE], 2, function(v) sd(v) > 0)
  c1 <- cv.glmnet(SI[tr, ks, drop = FALSE], agep[tr], alpha = 0.5,
                  foldid = FF(length(tr)), standardize = TRUE)
  pred_si[te] <- as.numeric(predict(c1, SI[te, ks, drop = FALSE], s = "lambda.min"))
  kb <- apply(XB[tr, , drop = FALSE], 2, function(v) sd(v) > 0)
  c2 <- cv.glmnet(XB[tr, kb, drop = FALSE], agep[tr], alpha = 0.5,
                  foldid = FF(length(tr)), standardize = TRUE)
  pred_both[te] <- as.numeric(predict(c2, XB[te, kb, drop = FALSE], s = "lambda.min"))
}
rows <- list(
  list("Leave-one-cohort-out elastic net", "every curated sample outside the held-out study",
       "composition only", "deployable", RES[[PRIMARY]]$L$pred[dP$cohort %in% EVp]),
  list("Random five-fold elastic net", "four fifths of the evaluated samples",
       "composition, plus samples from the same study", "not deployable", RES[[PRIMARY]]$R$pred),
  list("Mean age of the fold's own training set", "every curated sample outside the held-out study",
       "nothing about the sample", "deployable", null_pred),
  list("Mean age of the sample's own study", "none; reads the test study's own ages",
       "the held-out study's age distribution", "oracle, not deployable", study_mean),
  list("Study indicators only", "four fifths of the evaluated samples",
       "which study the sample came from", "oracle, not deployable", pred_si),
  list("Study indicators plus composition", "four fifths of the evaluated samples",
       "both", "oracle, not deployable", pred_both))
BT <- do.call(rbind, lapply(rows, function(z) {
  p <- z[[5]]; m <- per_mae(p); rr <- per_r(p)
  data.frame(model = z[[1]], training_data = z[[2]], information_at_prediction = z[[3]],
             status = z[[4]], evaluated_samples = nrow(dd), evaluated_studies = length(EVp),
             mae_sample_weighted = round(m[["sample"]], 3),
             mae_study_weighted = round(m[["study"]], 3),
             pooled_r = round(rr[["r"]], 4), r_lo = round(rr[["lo"]], 3),
             r_hi = round(rr[["hi"]], 3), stringsAsFactors = FALSE)
}))
print(BT[, c("model", "status", "mae_sample_weighted", "mae_study_weighted", "pooled_r")],
      row.names = FALSE)
write.csv(BT, "reanalysis/results/r24_baselines.csv", row.names = FALSE)

# ------------------------------------------------------------------ PART 4
say("\n=========================================================\n")
say("PART 4  paired per-study correlations, and the equivalence question\n\n")
m <- RES[[PRIMARY]]$m
m$z_loco <- atanh(pmin(pmax(m$r_loco, -0.999), 0.999))
m$z_rand <- atanh(pmin(pmax(m$r_rand, -0.999), 0.999))
m$se     <- sqrt(1 / (m$n - 3))
m$diff   <- m$r_loco - m$r_rand
m$diff_lo <- m$diff - 1.96 * sqrt(2) * m$se
m$diff_hi <- m$diff + 1.96 * sqrt(2) * m$se
say("  The per-study interval below treats the two correlations as independent,\n")
say("  which they are not: they are computed on the same held-out samples. It is\n")
say("  therefore wider than the truth, and is reported as a conservative bound.\n\n")
print(m[order(-m$n), c("cohort", "n", "r_loco", "r_rand", "diff", "diff_lo", "diff_hi")],
      row.names = FALSE, digits = 3)
write.csv(m, "reanalysis/results/r24_paired_study_r.csv", row.names = FALSE)
say("\n  studies favouring random folds: %d of %d (Wilcoxon P = %.3f)\n",
    sum(m$r_rand > m$r_loco), nrow(m),
    suppressWarnings(wilcox.test(m$r_loco, m$r_rand, paired = TRUE))$p.value)

say("\n  bootstrap of the pooled difference over studies, 20 seeds x 2000 draws\n")
boot_once <- function(seed, B = 2000) {
  set.seed(seed)
  v <- replicate(B, {
    k <- sample.int(nrow(m), nrow(m), replace = TRUE)
    pool_z(m$r_loco[k], m$n[k])[["r"]] - pool_z(m$r_rand[k], m$n[k])[["r"]]
  })
  quantile(v, c(0.025, 0.975), na.rm = TRUE)
}
BB <- t(vapply(1:20, boot_once, numeric(2)))
inside <- BB[, 1] > -0.05 & BB[, 2] < 0.05
say("    lower bound  min %.4f  max %.4f\n", min(BB[, 1]), max(BB[, 1]))
say("    upper bound  min %.4f  max %.4f\n", min(BB[, 2]), max(BB[, 2]))
say("    seeds whose interval lies inside the 0.05 margin: %d of 20\n", sum(inside))
say("    verdict: %s\n", if (all(inside)) "equivalence holds under every seed" else
    if (!any(inside)) "equivalence fails under every seed; report the bound, claim nothing" else
      "seed-dependent; report the bound, claim nothing")

# ------------------------------------------------------------------ PART 5
say("\n=========================================================\n")
say("PART 5  calibration per held-out study, slope and intercept\n\n")
LP <- RES[[PRIMARY]]$L
dpe <- dP[dP$cohort %in% EVp, , drop = FALSE]
pp  <- LP$pred[dP$cohort %in% EVp]
CAL <- do.call(rbind, lapply(EVp, function(c0) {
  i <- which(dpe$cohort == c0)
  if (length(i) < 4 || sd(pp[i]) == 0) return(NULL)
  fit <- lm(dpe$age[i] ~ pp[i]); ci <- suppressWarnings(confint(fit))
  data.frame(cohort = c0, n = length(i),
             intercept = coef(fit)[1], int_lo = ci[1, 1], int_hi = ci[1, 2],
             slope = coef(fit)[2], slope_lo = ci[2, 1], slope_hi = ci[2, 2],
             stringsAsFactors = FALSE)
}))
print(CAL[order(CAL$slope), ], row.names = FALSE, digits = 3)
write.csv(CAL, "reanalysis/results/r24_calibration.csv", row.names = FALSE)
say("\n  median slope %.3f, studies with a negative slope %d of %d,\n",
    median(CAL$slope), sum(CAL$slope < 0), nrow(CAL))
say("  studies whose slope interval excludes 1: %d\n", sum(CAL$slope_hi < 1 | CAL$slope_lo > 1))

# ------------------------------------------------------------------ PART 6
say("\n=========================================================\n")
say("PART 6  which confounders are recorded, by study\n\n")
pat <- list(sex = "sex|gender", smoking = "smok|tobacc|cigar",
            alcohol = "alcohol|drink|etoh", bmi = "bmi|body_mass",
            periodontal = "periodont|cpi|ppd|bop|gingiv")
have <- function(df, rx) {
  cc <- grep(rx, names(df), ignore.case = TRUE, value = TRUE)
  if (!length(cc)) return(rep(FALSE, nrow(df)))
  Reduce(`|`, lapply(cc, function(x) {
    v <- as.character(df[[x]]); !is.na(v) & nzchar(trimws(v)) &
      !(tolower(trimws(v)) %in% c("na", "nan", "null", "not collected",
                                  "missing", "not applicable", "unknown", "not provided"))
  }))
}
CUa <- CU[CU$run_accession %in% dP$run, , drop = FALSE]
CF <- data.frame(cohort = sort(unique(CUa$cohort_id)), stringsAsFactors = FALSE)
CF$n <- as.integer(table(CUa$cohort_id)[CF$cohort])
for (nm in names(pat)) {
  h <- have(CUa, pat[[nm]])
  CF[[nm]] <- round(100 * as.numeric(tapply(h, CUa$cohort_id, mean)[CF$cohort]), 1)
}
print(CF, row.names = FALSE)
write.csv(CF, "reanalysis/results/r24_confounders.csv", row.names = FALSE)
for (nm in names(pat))
  say("  %-12s recorded for %.1f%% of samples in the primary corpus, %d of %d studies above 80%%\n",
      nm, 100 * mean(have(CUa, pat[[nm]])), sum(CF[[nm]] > 80, na.rm = TRUE), nrow(CF))

# ------------------------------------------------------------------ PART 7
say("\n=========================================================\n")
say("PART 7  the two numbers the reviewer says contradict each other\n\n")
say("  bacterial ASVs behind the genus table and distinct variants across the\n")
say("  49 processing groups are different populations. Printing both:\n")
cand <- c("features/seqtab_merged.rds", "features/seqtab_nochim.rds",
          "features/asv_table.rds", "features/seqtab.rds")
found <- cand[file.exists(cand)]
if (!length(found)) {
  say("    no ASV table found at any of: %s\n", paste(cand, collapse = ", "))
  say("    reconcile from the processing record instead; the manuscript sentence\n")
  say("    must state what each number counts.\n")
} else {
  S <- readRDS(found[1])
  say("    using %s: %d distinct sequences over %d samples\n", found[1], ncol(S), nrow(S))
  say("    in the curated corpus: %d sequences observed at least once\n",
      sum(colSums(S[rownames(S) %in% D$run, , drop = FALSE]) > 0))
}
say("\n  genus-level features actually used on the primary corpus: %d\n",
    length(feat(dP$run, dP$run)$K))

saveRDS(list(D = D, CORP = CORP, PRIMARY = PRIMARY, RES = RES, BT = BT, CAL = CAL,
             paired = m, gateA = gateA),
        "reanalysis/results/r24_corpus.rds")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote revision24a_summary.txt, r24_baselines.csv, r24_paired_study_r.csv,\n")
say("      r24_calibration.csv, r24_confounders.csv, r24_corpus.rds\n")
sink()
