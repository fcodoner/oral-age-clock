# --------------------------------------------------------------------------
# Manuscript figures 1 to 5 and Table 1
#
# npj Biofilms and Microbiomes: maximum 6 figures and tables combined, so this
# produces exactly five figures and one table. Everything else is supplementary.
#
# Widths follow Nature-family guidance: 183 mm double column, 89 mm single.
# Base R graphics throughout, so there is no package dependency beyond glmnet
# and the figures render identically wherever this is run.
#
# Cheap quantities are recomputed here (leave-one-cohort-out predictions, the
# per-cohort association matrix, random five-fold predictions) so the figures do
# not depend on which fields earlier scripts happened to save. The expensive
# ones are loaded: the 200-draw permutation nulls from Step 10 and the 200-draw
# precision-matched subsampling from Step 9.
#
# Writes: reanalysis/figures_v3/Fig1_curation_cascade.pdf
#         reanalysis/figures_v3/Fig2_dissociation.pdf
#         reanalysis/figures_v3/Fig3_validation.pdf
#         reanalysis/figures_v3/Fig4_signature.pdf
#         reanalysis/figures_v3/Fig5_limits.pdf
#         reanalysis/figures_v3/Table1_corpus.csv
#         reanalysis/figures_v3/figure_values.txt   (every number drawn, for checking)
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis/figures_v3", showWarnings = FALSE, recursive = TRUE)
cat(sprintf("make_figures_v3: writing to %s\n",
            normalizePath("reanalysis/figures_v3", mustWork = FALSE)))
sink("reanalysis/figures_v3/figure_values.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
MM <- 1 / 25.4                       # millimetres to inches
W2 <- 183 * MM; W1 <- 89 * MM
PAL <- c(loco = "#1f4e79", rand = "#c0504d", neutral = "#7f7f7f",
         up = "#c0504d", down = "#1f4e79", acc = "#e8a33d", grey = "#d9d9d9")

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
N_MIN <- 20; SPAN_MIN <- 20; MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]
aud <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
a0  <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv",
                  stringsAsFactors = FALSE)
# Round 24a moved the primary corpus off the full set of runs. The figures
# follow it, or they would show a different analysis from the text.
R24 <- readRDS("reanalysis/results/r24_corpus.rds")
PRIMARY <- R24$PRIMARY
D <- R24$CORP[[PRIMARY]][, c("run", "age", "cohort", "grp")]
D_FULL <- data.frame(run = a0$run_accession, age = suppressWarnings(as.numeric(a0$age)),
                     cohort = a0$cohort_id, stringsAsFactors = FALSE)
FLOOR_SUB <- c(10L, 10L)   # the floor the subsidiary analyses reproduce at
say("primary corpus %s: %d runs\n", PRIMARY, nrow(D))

S9  <- if (file.exists("reanalysis/results/step9_referee.rds")) readRDS("reanalysis/results/step9_referee.rds") else NULL
S10 <- if (file.exists("reanalysis/results/step10_confirmations.rds")) readRDS("reanalysis/results/step10_confirmations.rds") else NULL
S8  <- if (file.exists("reanalysis/results/step8_final.rds")) readRDS("reanalysis/results/step8_final.rds") else NULL
say("loaded: step9 %s | step10 %s | step8 %s\n",
    !is.null(S9), !is.null(S10), !is.null(S8))

prep <- function(d) {
  d <- d[!is.na(d$age) & d$age > 0 & d$run %in% rownames(G), , drop = FALSE]
  d <- d[!duplicated(d$run), , drop = FALSE]
  M <- G[d$run, , drop = FALSE]
  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  X <- clr(M[, K, drop = FALSE]); Z <- X
  for (c0 in unique(d$cohort)) {
    i <- d$cohort == c0
    if (sum(i) < 2) { Z[i, ] <- 0; next }
    s <- apply(X[i, , drop = FALSE], 2, sd); m <- colMeans(X[i, , drop = FALSE])
    Zi <- sweep(sweep(X[i, , drop = FALSE], 2, m, "-"), 2, ifelse(s > 0, s, 1), "/")
    Zi[, s == 0] <- 0; Z[i, ] <- Zi
  }
  Z[!is.finite(Z)] <- 0
  list(d = d, X = X, Z = Z, K = K)
}
pool_r <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(k = k, r = NA, lo = NA, hi = NA))
  z <- atanh(pmin(pmax(r, -.999), .999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zr <- sum(w2 * z) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(k = k, r = tanh(zr), lo = tanh(zr - 1.96 * sr), hi = tanh(zr + 1.96 * sr))
}
P <- prep(D)
say("curated corpus: %d samples, %d cohorts, %d genera\n",
    nrow(P$d), length(unique(P$d$cohort)), length(P$K))

# --- leave-one-cohort-out, keeping per-sample predictions for Fig 2
ag <- tapply(P$d$age, P$d$cohort, function(v) diff(range(v))); nn <- table(P$d$cohort)
FOLDS <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
PR <- rep(NA_real_, nrow(P$d))
for (f in FOLDS) {
  te <- P$d$cohort == f
  cv <- cv.glmnet(P$X[!te, , drop = FALSE], P$d$age[!te], alpha = .5,
                  foldid = FF(sum(!te)), standardize = TRUE)
  PR[te] <- as.numeric(predict(cv, P$X[te, , drop = FALSE], s = "lambda.min"))
}
inf <- which(P$d$cohort %in% FOLDS)
LC  <- data.frame(cohort = FOLDS,
  n   = sapply(FOLDS, function(f) sum(P$d$cohort == f)),
  r   = sapply(FOLDS, function(f) { i <- P$d$cohort == f; cor(PR[i], P$d$age[i]) }),
  MAE = sapply(FOLDS, function(f) { i <- P$d$cohort == f; mean(abs(PR[i] - P$d$age[i])) }),
  age_sd = sapply(FOLDS, function(f) sd(P$d$age[P$d$cohort == f])),
  stringsAsFactors = FALSE)
# null exactly as the analysis defines it: mean of every other training sample
LC$nullMAE <- sapply(FOLDS, function(f) { i <- P$d$cohort == f
                     mean(abs(P$d$age[i] - mean(P$d$age[!i]))) })
LOCO_MAE  <- weighted.mean(LC$MAE, LC$n)
LOCO_NULL <- weighted.mean(LC$nullMAE, LC$n)
LOCO_P    <- pool_r(LC$r, LC$n)

# --- random five-fold on exactly the evaluated samples
k5 <- FF(length(inf)); QR <- rep(NA_real_, length(inf))
for (i in 1:5) {
  te <- k5 == i
  cv <- cv.glmnet(P$X[inf[!te], , drop = FALSE], P$d$age[inf[!te]], alpha = .5,
                  foldid = FF(sum(!te)), standardize = TRUE)
  QR[te] <- as.numeric(predict(cv, P$X[inf[te], , drop = FALSE], s = "lambda.min"))
}
RAND_MAE <- mean(abs(QR - P$d$age[inf]))
rc <- sapply(FOLDS, function(f) { i <- P$d$cohort[inf] == f
             if (sum(i) >= 3) cor(QR[i], P$d$age[inf][i]) else NA })
RAND_P <- pool_r(rc, LC$n)
say("\nLOCO  MAE %.3f (null %.3f) pooled r %.3f [%.3f, %.3f]\n",
    LOCO_MAE, LOCO_NULL, LOCO_P["r"], LOCO_P["lo"], LOCO_P["hi"])
say("RAND  MAE %.3f              pooled r %.3f [%.3f, %.3f]\n",
    RAND_MAE, RAND_P["r"], RAND_P["lo"], RAND_P["hi"])
# One subtraction order for both contrasts: leave-one-cohort-out minus random
# five-fold, so a positive number always means the cohort-holdout design did
# worse. The previous version used LOCO minus random for the error and random
# minus LOCO for the correlation, on the same line, which is why Figure 2b
# reported +0.002 while the Results reported -0.002 for the same quantity.
say("gap   MAE %+.3f years, pooled r %+.3f  (both: leave-one-cohort-out minus random)\n",
    LOCO_MAE - RAND_MAE, LOCO_P["r"] - RAND_P["r"])

# --------------------------------------------------------------------------
# Recomputed inputs. Figures 4 and 5 previously read these from step9 and
# step10 archives built on the full corpus; on the primary corpus they have
# to be computed here or the panels would disagree with the text.
# --------------------------------------------------------------------------
floor_folds <- function(d, nmin, spanmin) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn2 <- table(d$cohort)
  names(sp)[sp >= spanmin & nn2[names(sp)] >= nmin]
}
loco_fit <- function(d, X, folds) {
  p <- rep(NA_real_, nrow(d))
  for (f in folds) {
    te <- d$cohort == f
    cv <- cv.glmnet(X[!te, , drop = FALSE], d$age[!te], alpha = .5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    p[te] <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
  }
  p
}

gpool <- function(d) {
  ch <- unique(d$cohort)
  ch <- ch[sapply(ch, function(c0) { i <- d$cohort == c0
    sum(i) >= MIN_ASSOC_N && diff(range(d$age[i])) >= MIN_ASSOC_SPAN })]
  if (length(ch) < 3) return(NULL)
  d <- d[d$cohort %in% ch, , drop = FALSE]
  M <- G[d$run, , drop = FALSE]
  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  X <- clr(M[, K, drop = FALSE])
  v <- sapply(seq_along(K), function(j) {
    rv <- sapply(ch, function(c0) { i <- d$cohort == c0
      suppressWarnings(cor(X[i, j], d$age[i])) })
    nv <- sapply(ch, function(c0) sum(d$cohort == c0))
    pool_r(rv, nv)["r"] })
  names(v) <- K; v
}

FIGCACHE <- "reanalysis/results/fig_inputs_v3.rds"
if (!file.exists(FIGCACHE)) {
say("\n[1/4] permutation null, 200 draws\n")
set.seed(11)
NULLV <- numeric(200)
for (b_ in seq_len(200)) {
  a2 <- P$d$age
  for (c0 in unique(P$d$cohort)) {
    i <- which(P$d$cohort == c0); a2[i] <- a2[i][sample.int(length(i))]
  }
  dper <- P$d; dper$age <- a2
  pp <- loco_fit(dper, P$X, FOLDS)
  rv <- sapply(FOLDS, function(f) { i <- dper$cohort == f
    suppressWarnings(cor(pp[i], dper$age[i])) })
  NULLV[b_] <- pool_r(rv, LC$n)["r"]
  if (b_ %% 50 == 0) say("    %d of 200\n", b_)
}

say("[2/4] cross-region transfer at floor %d/%d\n", FLOOR_SUB[1], FLOOR_SUB[2])
P$d$region <- sm$region[match(P$d$run, sm$run_accession)]
REG <- do.call(rbind, lapply(sort(unique(P$d$region[!is.na(P$d$region)])), function(rgn) {
  te <- which(P$d$region == rgn & !is.na(P$d$region))
  tr <- which(P$d$region != rgn & !is.na(P$d$region))
  if (length(tr) < 50 || !length(te)) return(NULL)
  cs <- unique(P$d$cohort[te])
  evc <- cs[sapply(cs, function(c0) { i <- te[P$d$cohort[te] == c0]
    length(i) >= FLOOR_SUB[1] && diff(range(P$d$age[i])) >= FLOOR_SUB[2] })]
  if (length(evc) < 3) return(NULL)
  cv <- cv.glmnet(P$X[tr, , drop = FALSE], P$d$age[tr], alpha = .5,
                  foldid = FF(length(tr)), standardize = TRUE)
  pz <- as.numeric(predict(cv, P$X[te, , drop = FALSE], s = "lambda.min"))
  rv <- sapply(evc, function(c0) { i <- which(P$d$cohort[te] == c0)
    suppressWarnings(cor(pz[i], P$d$age[te][i])) })
  nv <- sapply(evc, function(c0) sum(P$d$cohort[te] == c0))
  data.frame(region = rgn, r = pool_r(rv, nv)["r"], n = length(te),
             stringsAsFactors = FALSE)
}))

say("[3/4] curation against matched uncurated subsamples, 50 draws\n")
UNC <- data.frame(run = sm$run_accession[sm$class == "train"],
                  age = suppressWarnings(as.numeric(sm$age[sm$class == "train"])),
                  cohort = sm$cohort_id[sm$class == "train"], stringsAsFactors = FALSE)
UNC <- UNC[!is.na(UNC$age) & UNC$age > 0 & UNC$run %in% rownames(G), , drop = FALSE]
cur_g <- gpool(P$d)
tgt <- table(P$d$cohort); set.seed(3)
acc <- list()
for (b_ in seq_len(50)) {
  pick <- sample(unique(UNC$cohort), min(length(tgt), length(unique(UNC$cohort))))
  idx <- unlist(lapply(seq_along(pick), function(z) {
    i <- which(UNC$cohort == pick[z]); m <- min(length(i), as.integer(tgt)[z])
    i[sample.int(length(i), m)] }))
  u <- gpool(UNC[idx, , drop = FALSE])
  if (!is.null(u)) acc[[length(acc) + 1]] <- u
}
shared <- Reduce(intersect, c(list(names(cur_g)), lapply(acc, names)))
AT <- data.frame(genus = shared,
                 r_curated = as.numeric(cur_g[shared]),
                 r_matched = rowMeans(sapply(acc, function(u) as.numeric(u[shared]))),
                 stringsAsFactors = FALSE)

# Round 25d identified the rule behind the published figure: hold out the
# studies that already serve as folds on the full-range corpus, restrict
# those to ages 30 to 70, and score whichever still carry 20 samples. A
# floor re-derived on the restricted corpus, which is what round 25 tried,
# reproduces nothing.
MIN30 <- 20L
say("[4/4] age restriction, folds-first with a minimum of %d samples\n", MIN30)
d30 <- P$d[P$d$age >= 30 & P$d$age <= 70, , drop = FALSE]
P30 <- prep(d30[, c("run", "age", "cohort")])
pres <- intersect(FOLDS, unique(P30$d$cohort))
pr30 <- loco_fit(P30$d, P30$X, pres)
CM <- do.call(rbind, lapply(pres, function(c0) {
  i3 <- which(P30$d$cohort == c0); iF <- which(P$d$cohort == c0)
  if (length(i3) < MIN30) return(NULL)
  rf <- suppressWarnings(cor(PR[iF], P$d$age[iF]))
  u  <- sd(P30$d$age[i3]) / sd(P$d$age[iF])
  data.frame(cohort = c0, n_30 = length(i3),
             r_observed = suppressWarnings(cor(pr30[i3], P30$d$age[i3])),
             r_expected = rf * u / sqrt(1 - rf^2 + rf^2 * u^2),
             stringsAsFactors = FALSE)
}))

saveRDS(list(NULLV = NULLV, REG = REG, AT = AT, CM = CM), FIGCACHE)
}
cz <- readRDS(FIGCACHE)
NULLV <- cz$NULLV; REG <- cz$REG; AT <- cz$AT; CM <- cz$CM

# The panel's point estimate has to be built the same way the text's is, and
# the first version was not. Averaging each genus's matched value across
# subsamples first shrinks it, because the mean of a noisy signed quantity is
# smaller in absolute value than the mean of its absolute values. That is the
# Jensen asymmetry this paper already flags elsewhere, and it inflated the
# ratio from below one to 1.22. The ratio is now formed inside each subsample
# and then summarised, which is what the Results report. The scatter stays as
# a per-genus display, but it is not where the number comes from.
# Name changed from fig_ratios_v3.rds: the absolute-value-first construction
# makes the earlier cache wrong rather than merely stale.
FIGCACHE2 <- "reanalysis/results/fig_ratios_v3b.rds"
if (!file.exists(FIGCACHE2)) {
  say("[curation] re-running the subsampling at 200 draws for the ratio\n")
  UNC <- data.frame(run = sm$run_accession[sm$class == "train"],
                    age = suppressWarnings(as.numeric(sm$age[sm$class == "train"])),
                    cohort = sm$cohort_id[sm$class == "train"], stringsAsFactors = FALSE)
  UNC <- UNC[!is.na(UNC$age) & UNC$age > 0 & UNC$run %in% rownames(G), , drop = FALSE]
  cur_g2 <- gpool(P$d)
  tgt2 <- table(P$d$cohort); set.seed(3)
  acc2 <- list()
  for (b_ in seq_len(200)) {
    pick <- sample(unique(UNC$cohort), min(length(tgt2), length(unique(UNC$cohort))))
    idx <- unlist(lapply(seq_along(pick), function(z) {
      i <- which(UNC$cohort == pick[z]); m <- min(length(i), as.integer(tgt2)[z])
      i[sample.int(length(i), m)] }))
    u <- gpool(UNC[idx, , drop = FALSE])
    if (!is.null(u)) acc2[[length(acc2) + 1]] <- u
    if (b_ %% 50 == 0) say("    %d of 200\n", b_)
  }
  sh2 <- Reduce(intersect, c(list(names(cur_g2)), lapply(acc2, names)))
  RATIOS <- vapply(acc2, function(u)
    mean(abs(cur_g2[sh2])) / mean(abs(as.numeric(u[sh2]))), numeric(1))
  # Absolute value first, then average across subsamples. Averaging the signed
  # values first shrinks them and shifts every point left, which is what made
  # 52 of 90 sit above the line while the ratio was below one.
  AT2 <- data.frame(genus = sh2, r_curated = abs(as.numeric(cur_g2[sh2])),
                    r_matched = rowMeans(sapply(acc2, function(u) abs(as.numeric(u[sh2])))),
                    stringsAsFactors = FALSE)
  saveRDS(list(RATIOS = RATIOS, AT = AT2, shared = sh2), FIGCACHE2)
}
cz2 <- readRDS(FIGCACHE2)
RATIOS <- cz2$RATIOS; AT <- cz2$AT
say("curation ratio over %d subsamples: median %.3f [%.3f, %.3f]\n", length(RATIOS),
    stats::median(RATIOS), stats::quantile(RATIOS, 0.025), stats::quantile(RATIOS, 0.975))
say("figure inputs ready (cached at %s; delete it to recompute)\n", FIGCACHE)

# --------------------------------------------------------------------------
# FIGURE 1  curation cascade
# --------------------------------------------------------------------------
tr_runs <- sm$run_accession[sm$class == "train"]
at <- aud[aud$run_accession %in% tr_runs, ]
st <- table(at$status)
gv <- function(x) if (x %in% names(st)) as.integer(st[[x]]) else 0L
n_harv <- nrow(aud); n_mat <- nrow(G); n_tr <- length(tr_runs)
n_dis <- gv("disease"); n_exc <- gv("exclude"); n_unr <- gv("unresolved")
n_tri <- gv("triad"); n_hA <- gv("healthy"); n_hB <- gv("healthy_B")
n_fin <- nrow(P$d); k_fin <- length(unique(P$d$cohort))
CURD  <- D_FULL[!is.na(D_FULL$age) & D_FULL$age > 0 &
                D_FULL$run %in% rownames(G), , drop = FALSE]
n_cur <- nrow(CURD); k_cur <- length(unique(CURD$cohort))
# Samples carrying usable health evidence, which is the stage the grades add
# up to, and the corpus-assembly step that was missing from this figure. The
# assembly filters are the three on the line above: an age must be present and
# positive and the run must have a genus profile. Deriving the count rather
# than typing it is the whole point: the previous version of this panel typed
# a study count that went stale and drew the TRIAD bar at the wrong width
# because the running total skipped this stage entirely.
n_graded <- n_tr - n_dis - n_exc - n_unr - n_tri
n_asm    <- n_graded - n_cur
k_proc   <- if ("cohort_id" %in% names(aud)) length(unique(aud$cohort_id)) else NA_integer_
say("\ncascade: processed %d | genus matrix %d | labelled healthy %d\n",
    n_harv, n_mat, n_tr)
say("  disease %d | excluded cohorts %d | unresolved %d | TRIAD %d | A %d | B %d\n",
    n_dis, n_exc, n_unr, n_tri, n_hA, n_hB)
say("  graded evidence %d | removed at assembly %d | curated %d in %d studies\n",
    n_graded, n_asm, n_cur, k_cur)
say("  analysed %d in %d studies\n", n_fin, k_fin)
# The cascade must close. If it does not, the figure is wrong and so is the
# Results paragraph built from it, so stop rather than draw it.
if (n_graded != n_hA + n_hB)
  stop(sprintf("cascade does not close: graded %d but A + B = %d", n_graded, n_hA + n_hB))
if (n_asm < 0)
  stop(sprintf("negative assembly step: graded %d, curated %d", n_graded, n_cur))
say("  CHECK: %d - %d - %d - %d - %d = %d = %d A + %d B, then -%d = %d, then -%d = %d\n",
    n_tr, n_dis, n_exc, n_unr, n_tri, n_graded, n_hA, n_hB,
    n_asm, n_cur, n_cur - n_fin, n_fin)

pdf("reanalysis/figures_v3/Fig1_curation_cascade.pdf", width = W2, height = 118 * MM)
par(mar = c(3.2, 0.4, 1.6, 0.4), xpd = NA)
# The first bar used to read "Harvested from public archives" and carried
# nrow(aud), which is the PROCESSED set and identical to the bar below it. The
# harvest of 5,685 from 46 studies is upstream of every table this script
# reads, so it belongs in the legend, where it can be stated, rather than in a
# panel that cannot derive it.
steps <- list(
  c(lab = "Passed sequence processing",          n = n_mat,  type = "keep"),
  c(lab = "Labelled healthy in the original partition", n = n_tr, type = "keep"),
  c(lab = "Verified diagnosis in deposited metadata",   n = -n_dis, type = "cut"),
  c(lab = "Study provides no per-sample health field",  n = -n_exc, type = "cut"),
  c(lab = "Health status unresolved",            n = -n_unr, type = "cut"),
  c(lab = "Health status not verifiable (TRIAD)",n = -n_tri, type = "cut"),
  # PLACEHOLDER. The reason for this stage is not yet evidenced. The audit
  # records nothing that separates these samples from the grade-B samples
  # that were kept, and they have valid ages and genus profiles, so the
  # three filters round 24a applies do not explain them. find_assembly_rule.R
  # is resolving it. Until then this bar states the stage and not a cause.
  c(lab = "Removed at corpus assembly", n = -n_asm, type = "cut"),
  c(lab = "Repeated and re-deposited runs removed", n = -(n_cur - n_fin), type = "cut"),
  c(lab = "Participants analysed, graded health evidence", n = n_fin, type = "final"))
nn2 <- sapply(steps, function(s) as.numeric(s["n"]))
lab <- sapply(steps, function(s) s["lab"]); ty <- sapply(steps, function(s) s["type"])
run <- c(n_mat, n_tr,
         n_tr - n_dis,
         n_tr - n_dis - n_exc,
         n_tr - n_dis - n_exc - n_unr,
         n_graded,
         n_cur,
         n_fin, n_fin)
stopifnot(length(run) == length(steps))
ny <- length(steps); yy <- rev(seq_len(ny))
xtop <- max(run)
plot(NA, xlim = c(0, xtop * 1.02), ylim = c(0.4, ny + 0.9), axes = FALSE,
     xlab = "", ylab = "")
for (i in seq_len(ny)) {
  col <- switch(ty[i], keep = PAL["grey"], cut = PAL["rand"], final = PAL["loco"])
  x0 <- if (ty[i] == "cut") run[i] else 0
  x1 <- if (ty[i] == "cut") run[i - 1] else run[i]
  rect(min(x0, x1), yy[i] - 0.32, max(x0, x1), yy[i] + 0.32, col = col, border = NA)
  txt <- if (ty[i] == "cut") sprintf("-%s", format(-nn2[i], big.mark = ","))
         else format(nn2[i], big.mark = ",")
  text(max(x0, x1) + xtop * 0.012, yy[i], txt, adj = 0, cex = 0.72,
       font = if (ty[i] == "final") 2 else 1)
  text(0, yy[i] + 0.52, lab[i], adj = 0, cex = 0.72,
       font = if (ty[i] == "final") 2 else 1)
}
axis(1, at = pretty(c(0, xtop)), labels = format(pretty(c(0, xtop)), big.mark = ","),
     cex.axis = 0.7, tcl = -0.25, mgp = c(2, 0.4, 0))
mtext("Salivary 16S rRNA samples", side = 1, line = 1.7, cex = 0.78)
# Every number in this line is computed. The previous version typed "44
# studies at harvest" beside a derived analysed count, and the 44 was wrong
# and survived four review rounds because nothing recomputed it.
sub1 <- if (is.na(k_proc))
  sprintf("%d studies curated, %d studies analysed", k_cur, k_fin) else
  sprintf("%d studies processed, %d curated, %d analysed", k_proc, k_cur, k_fin)
text(xtop, ny + 0.8, sub1, adj = 1, cex = 0.72, font = 3)
dev.off()

# --------------------------------------------------------------------------
# FIGURE 2  the dissociation
# --------------------------------------------------------------------------
ILL <- intersect(c("SOUTHKORE_13236", "JAPAN_17623"), FOLDS)
if (length(ILL) < 2) {
  # pick the fold with the best r and worst MAE gain, and the fold with the
  # opposite profile, so the panel still makes the point
  gain <- (LC$nullMAE - LC$MAE) / LC$nullMAE
  ILL <- c(LC$cohort[which.max(rank(LC$r) - rank(gain))],
           LC$cohort[which.max(rank(gain) - rank(LC$r))])
  say("named illustrative cohorts unavailable; using %s and %s\n", ILL[1], ILL[2])
}
pdf("reanalysis/figures_v3/Fig2_dissociation.pdf", width = W2, height = 78 * MM)
layout(matrix(1:4, nrow = 1), widths = c(1, 1, 1, 1))
par(mar = c(3.4, 3.6, 2.2, 0.8), mgp = c(2.1, 0.5, 0), tcl = -0.25, cex.axis = 0.72,
    cex.lab = 0.78)
# a  MAE
bp <- barplot(c(LOCO_MAE, RAND_MAE), names.arg = c("LOCO", "random\n5-fold"),
              col = c(PAL["loco"], PAL["rand"]), border = NA, ylim = c(0, 16),
              ylab = "Mean absolute error (years)")
abline(h = LOCO_NULL, lty = 2, col = PAL["neutral"])
text(bp[1], LOCO_NULL + 0.45, "null", cex = 0.66, col = PAL["neutral"], adj = 0.5)
text(bp, c(LOCO_MAE, RAND_MAE) - 1.1, sprintf("%.1f", c(LOCO_MAE, RAND_MAE)),
     col = "white", cex = 0.76, font = 2)
arrows(mean(bp), RAND_MAE, mean(bp), LOCO_MAE, code = 3, length = 0.03, lwd = 1.1)
text(mean(bp), mean(c(LOCO_MAE, RAND_MAE)), sprintf(" %.1f y", LOCO_MAE - RAND_MAE),
     adj = 0, cex = 0.72, font = 2)
mtext("a", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
# b  within-cohort r
plot(NA, xlim = c(0.6, 2.4), ylim = c(0, 0.55), axes = FALSE, xlab = "",
     ylab = "Within-cohort correlation")
axis(2); axis(1, at = 1:2, labels = c("LOCO", "random 5-fold"), lwd = 0)
for (j in 1:2) {
  v <- if (j == 1) LOCO_P else RAND_P
  cl <- if (j == 1) PAL["loco"] else PAL["rand"]
  segments(j, v["lo"], j, v["hi"], lwd = 1.6, col = cl)
  points(j, v["r"], pch = 19, cex = 1.5, col = cl)
  text(j + 0.16, v["r"], sprintf("%.3f", v["r"]), adj = 0, cex = 0.74)
}
text(1.5, 0.52, sprintf("difference %+.3f", LOCO_P["r"] - RAND_P["r"]),
     cex = 0.74, font = 2)
mtext("b", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
# c, d  the two illustrative cohorts
for (f in ILL) {
  i <- P$d$cohort == f; a <- P$d$age[i]; p <- PR[i]
  rr <- cor(p, a); mm <- mean(abs(p - a)); nu <- LC$nullMAE[LC$cohort == f]
  lim <- range(c(a, p)) + c(-3, 3)
  plot(a, p, pch = 21, bg = rgb(31/255, 78/255, 121/255, 0.45),
       col = NA, cex = 0.8, xlim = lim, ylim = lim,
       xlab = "Chronological age (years)", ylab = "Predicted age (years)")
  abline(0, 1, lty = 3, col = PAL["neutral"])
  abline(lm(p ~ a), col = PAL["acc"], lwd = 1.6)
  # The cohort name is wider than this panel, so it goes in the top margin and
  # the statistics are split into short lines that fit.
  mtext(sprintf("%s, n = %d", f, sum(i)), side = 3, line = 0.1, cex = 0.58,
        adj = 0, at = par("usr")[1], col = PAL["neutral"])
  legend("topleft", bty = "n", cex = 0.64, y.intersp = 1.05,
         legend = c(sprintf("r = %.3f", rr), sprintf("MAE %.1f y", mm),
                    sprintf("null %.1f y", nu)))
  mtext(if (f == ILL[1]) "c" else "d", side = 3, line = 0.8, at = par("usr")[1],
        cex = 0.95, font = 2, adj = 0)
  say("\nFig2 %s: n %d, r %.3f, MAE %.2f, null %.2f\n", f, sum(i), rr, mm, nu)
}
dev.off()

# --------------------------------------------------------------------------
# FIGURE 3  the signature
# --------------------------------------------------------------------------
assoc <- function(P) {
  d <- P$d; Z <- P$Z; ch <- unique(d$cohort)
  ch <- ch[sapply(ch, function(c0) { i <- d$cohort == c0
    sum(i) >= MIN_ASSOC_N && diff(range(d$age[i])) >= MIN_ASSOC_SPAN })]
  B <- V <- matrix(NA_real_, length(ch), ncol(Z), dimnames = list(ch, colnames(Z)))
  for (c0 in ch) { i <- d$cohort == c0; n <- sum(i); sa <- sd(d$age[i])
    rr <- suppressWarnings(as.numeric(cor(Z[i, , drop = FALSE], d$age[i])))
    rr[!is.finite(rr)] <- NA
    B[c0, ] <- rr / sa; V[c0, ] <- ((1 - rr^2) / (n - 2)) / sa^2 }
  list(B = B, V = V, cohorts = ch)
}
pool1 <- function(b, v) {
  ok <- is.finite(b) & is.finite(v) & v > 0; b <- b[ok]; v <- v[ok]; k <- length(b)
  if (k < 3) return(c(beta = NA, lo = NA, hi = NA, p = NA, k = k))
  w <- 1 / v; sw <- sum(w); bf <- sum(w * b) / sw
  Q <- sum(w * (b - bf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); br <- sum(w2 * b) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(beta = br, lo = br - 1.96 * sr, hi = br + 1.96 * sr,
    p = 2 * pnorm(-abs(br / sr)), k = k)
}
A <- assoc(P)
PLL <- t(sapply(colnames(A$B), function(g) pool1(A$B[, g], A$V[, g])))
PLL <- as.data.frame(PLL); PLL$genus <- rownames(PLL)
PLL$fdr <- p.adjust(PLL$p, "BH")
SIG <- PLL[is.finite(PLL$fdr) & PLL$fdr < 0.05, ]
# leave-one-cohort-out sign concordance
SIG$conc <- sapply(SIG$genus, function(g) {
  hit <- 0; tot <- 0
  for (c0 in rownames(A$B)) {
    bi <- A$B[c0, g]; if (!is.finite(bi)) next
    pl <- pool1(A$B[rownames(A$B) != c0, g], A$V[rownames(A$B) != c0, g])
    if (!is.finite(pl["beta"])) next
    tot <- tot + 1; hit <- hit + (sign(bi) == sign(pl["beta"])) }
  hit })
SIG$ncoh <- length(rownames(A$B))
SIG$conc_p <- mapply(function(h, n) binom.test(h, n, 0.5)$p.value, SIG$conc, SIG$ncoh)
SIG <- SIG[order(SIG$beta), ]
say("\nFig3, %d genera at FDR<0.05 on %d cohorts\n", nrow(SIG), nrow(A$B))
print(data.frame(genus = SIG$genus, beta = signif(SIG$beta, 3), k = SIG$k,
                 fdr = signif(SIG$fdr, 3),
                 conc = sprintf("%d/%d", SIG$conc, SIG$ncoh),
                 conc_p = signif(SIG$conc_p, 3)), row.names = FALSE)

# 21 genera clear the false discovery rate on the deduplicated corpus where 11
# did on the full one, so the panel is taller than it was.
pdf("reanalysis/figures_v3/Fig4_signature.pdf", width = W2, height = 185 * MM)
# Bottom margin deepened from 3.4 to 6.2 lines so the legend clears both the
# tick labels and the axis title; at 3.4 it printed on top of them.
par(mar = c(6.2, 11.5, 1.8, 7.2), mgp = c(2.1, 0.5, 0), tcl = -0.25,
    cex.axis = 0.72, xpd = NA)
yv <- seq_len(nrow(SIG))
xr <- range(c(SIG$lo, SIG$hi, as.numeric(A$B[, SIG$genus])), na.rm = TRUE)
xr <- c(max(xr[1], -0.06), min(xr[2], 0.06))
# Headroom for the two-line column header. At +0.6 it was centred barely above
# the first row and "agreeing" printed over that row's count.
plot(NA, xlim = xr, ylim = c(0.4, nrow(SIG) + 1.9), axes = FALSE, xlab = "", ylab = "")
# abline obeys par(xpd = NA) and so ran the full height of the page. Bounded
# to the rows it belongs to.
segments(0, 0.4, 0, nrow(SIG) + 0.6, col = PAL["neutral"], lty = 2)
for (j in yv) {
  g <- SIG$genus[j]
  pts <- as.numeric(A$B[, g]); pts <- pts[is.finite(pts)]
  points(pmin(pmax(pts, xr[1]), xr[2]), rep(j, length(pts)) + runif(length(pts), -.17, .17),
         pch = 16, cex = 0.42, col = rgb(0, 0, 0, 0.22))
  cl <- if (SIG$beta[j] < 0) PAL["down"] else PAL["up"]
  segments(SIG$lo[j], j, SIG$hi[j], j, lwd = 1.8, col = cl)
  points(SIG$beta[j], j, pch = 23, bg = cl, col = "white", cex = 1.15, lwd = 0.7)
}
axis(1, cex.axis = 0.72); axis(2, at = yv, labels = SIG$genus, las = 1, lwd = 0,
                               cex.axis = 0.72, font = 3)
mtext("Change in abundance (SD) per year of age", side = 1, line = 1.8, cex = 0.78)
st2 <- function(p) if (!is.finite(p)) "" else
  if (p < 1e-4) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
# Three generations of mark have been through this panel and only the third is
# defensible. The binomial was invalid, because the 21 directions are compared
# against pooled estimates built from one another. Round 26's permutation null
# fixed the dependence but not the selection: it computed the null for the
# genera the OBSERVED data had already chosen, so it was anti-conservative for
# exactly the genera being marked. Round 29a puts the false-discovery-rate
# selection inside every permutation and asks the family-wise question, does
# any genus reach its concordance once the search over genera is in the null.
# Only a genus that answers yes gets a mark, so at most one asterisk appears
# here by construction. That is the correct behaviour, not a bug.
R29F <- "reanalysis/results/r29a_selection_aware.csv"
R26F <- "reanalysis/results/r26_genus_significance.csv"
if (file.exists(R29F)) {
  R29 <- read.csv(R29F, stringsAsFactors = FALSE)
  SIG$mark_p <- R29$selection_aware_P_familywise[match(SIG$genus, R29$genus)]
  MARKLAB <- "selection-aware, family-wise"
  say("Fig4 marks: selection-aware family-wise value from %s\n", R29F)
  say("Fig4 marks: %d genus marked, which is the family-wise test by design\n",
      sum(is.finite(SIG$mark_p) & SIG$mark_p < 0.05))
} else if (file.exists(R26F)) {
  R26 <- read.csv(R26F, stringsAsFactors = FALSE)
  SIG$mark_p <- R26$q_permutation[match(SIG$genus, R26$genus)]
  MARKLAB <- "calibrated q, NOT selection-aware"
  say("Fig4 marks: WARNING, round 29a output absent; using round 26, which is\n")
  say("  anti-conservative for genera chosen after looking. Run round 29a.\n")
} else {
  SIG$mark_p <- SIG$conc_p
  MARKLAB <- "binomial, descriptive"
  say("Fig4 marks: WARNING, falling back to the descriptive binomial\n")
}
text(xr[2] + diff(xr) * 0.06, nrow(SIG) + 1.45, "cohorts\nagreeing", adj = 0, cex = 0.68, font = 2)
for (j in yv)
  text(xr[2] + diff(xr) * 0.06, j, sprintf("%d/%d %s", SIG$conc[j], SIG$ncoh[j],
       st2(SIG$mark_p[j])), adj = 0, cex = 0.7)
# The inset is a fraction of the plot region, so the -0.24 that worked at
# 118 mm put the legend about 44 mm below a 185 mm panel, off the page. Placed
# in user coordinates instead, a fixed distance under the axis title, so it
# cannot drift again if the panel height changes.
line_u <- diff(par("usr")[3:4]) / par("pin")[2] * par("csi")
legend(x = xr[1], y = par("usr")[3] - 3.3 * line_u,
       bty = "n", cex = 0.66, horiz = TRUE, xjust = 0, yjust = 1,
       legend = c("decreases with age", "increases with age", "individual cohort"),
       pch = c(23, 23, 16), pt.bg = c(PAL["down"], PAL["up"], NA),
       col = c(PAL["down"], PAL["up"], rgb(0, 0, 0, 0.3)))
say("Fig3 mark source: %s\n", MARKLAB)
dev.off()

# --------------------------------------------------------------------------
# FIGURE 4  validation
# --------------------------------------------------------------------------
pdf("reanalysis/figures_v3/Fig3_validation.pdf", width = W2, height = 72 * MM)
layout(matrix(1:3, nrow = 1))
par(mar = c(3.4, 3.6, 2.2, 0.8), mgp = c(2.1, 0.5, 0), tcl = -0.25, cex.axis = 0.72,
    cex.lab = 0.78)
# a  permutation null
nullv <- NULLV
if (!is.null(nullv) && sum(is.finite(nullv)) > 20) {
  nv <- nullv[is.finite(nullv)]
  # Headroom above the tallest bar holds the annotation. Printed beside the
  # observed line it ran off the right edge, because only 0.074 of the x range
  # lies to the right of 0.326.
  hh <- hist(nv, breaks = 22, plot = FALSE)
  hist(nv, breaks = 22, col = PAL["grey"], border = "white", xlim = c(-0.15, 0.40),
       ylim = c(0, max(hh$counts) * 1.52),
       main = "", xlab = "Pooled within-cohort correlation", ylab = "Permutations")
  abline(v = LOCO_P["r"], col = PAL["rand"], lwd = 2)
  nhit <- sum(nv >= LOCO_P["r"])
  legend("topleft", bty = "n", cex = 0.64, text.col = PAL["rand"], text.font = c(2, 1, 1),
         legend = c(sprintf("observed %.3f", LOCO_P["r"]),
                    sprintf("%d of %d draws", nhit, length(nv)),
                    sprintf("P = %.4f", (1 + nhit) / (1 + length(nv)))))
  say("\nFig4a null: n %d, mean %+.3f, sd %.3f, max %+.3f\n",
      length(nv), mean(nv), sd(nv), max(nv))
} else { plot.new(); text(.5, .5, "step10 null not found", cex = .8) }
mtext("a", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
# b  cross-region transfer
if (!is.null(REG) && nrow(REG)) {
  rv <- REG$r; rn <- REG$n; nm <- REG$region
  keep <- is.finite(rv); rv <- rv[keep]; rn <- rn[keep]; nm <- nm[keep]
  bp <- barplot(rv, names.arg = nm, col = PAL["loco"], border = NA,
                ylim = c(0, max(0.45, max(rv) * 1.3)),
                ylab = "Within-cohort correlation", xlab = "Amplicon region held out")
  abline(h = LOCO_P["r"], lty = 2, col = PAL["rand"])
  # The full-corpus reference line passes through any label that happens to sit
  # at its height, as it did for V4. A white panel behind each label masks the
  # line locally so both stay readable.
  for (k in seq_along(bp)) {
    yk <- rv[k] + 0.030
    wk <- max(strwidth(sprintf("%.2f", rv[k]), cex = 0.64),
              strwidth(sprintf("n=%d", rn[k]), cex = 0.64)) / 2 * 1.30
    hk <- strheight("Ag", cex = 0.64) * 1.45
    rect(bp[k] - wk, yk - hk, bp[k] + wk, yk + hk, col = "white", border = NA)
    text(bp[k], yk, sprintf("%.2f\nn=%d", rv[k], rn[k]), cex = 0.64)
  }
  # At the right edge this label landed on the V4 bar's own annotation, which
  # sits at the same height. Moved to the left edge, clear of every bar label.
  text(par("usr")[1] + diff(par("usr")[1:2]) * 0.02, LOCO_P["r"] + 0.016,
       "full corpus", adj = 0, cex = 0.64, col = PAL["rand"])
  say("Fig4b regions: %s\n", paste(sprintf("%s %.3f (n=%d)", nm, rv, rn), collapse = " | "))
} else { plot.new(); text(.5, .5, "no region estimable at this floor", cex = .8) }
mtext("b", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
# c  curation attenuation
if (!is.null(AT) && nrow(AT) > 20) {
  x <- abs(AT$r_matched); y <- abs(AT$r_curated); hi <- y > 0.05
  lim <- c(0, max(c(x, y), na.rm = TRUE) * 1.05)
  plot(x, y, pch = 21, bg = ifelse(hi, PAL["loco"], rgb(0, 0, 0, 0.14)), col = NA,
       cex = ifelse(hi, 0.85, 0.6), xlim = lim, ylim = lim,
       xlab = "Uncurated, precision matched  | r |", ylab = "Curated  | r |")
  abline(0, 1, lty = 2, col = PAL["neutral"])
  legend("topleft", bty = "n", cex = 0.68,
         legend = c(sprintf("%d genera", nrow(AT)),
                    sprintf("%d of %d above the line", sum(y > x, na.rm = TRUE), nrow(AT)),
                    sprintf("ratio %.2f (%.2f to %.2f)", stats::median(RATIOS),
                            stats::quantile(RATIOS, 0.025), stats::quantile(RATIOS, 0.975))))
  say("Fig4c: %d genera, %d above the line, per-subsample ratio %.3f [%.3f, %.3f]\n",
      nrow(AT), sum(y > x, na.rm = TRUE), stats::median(RATIOS),
      stats::quantile(RATIOS, 0.025), stats::quantile(RATIOS, 0.975))
} else { plot.new(); text(.5, .5, "curation comparison not estimable", cex = .8) }
mtext("c", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
dev.off()

# --------------------------------------------------------------------------
# FIGURE 5  the limits
# --------------------------------------------------------------------------
pdf("reanalysis/figures_v3/Fig5_limits.pdf", width = W2, height = 80 * MM)
layout(matrix(1:2, nrow = 1))
par(mar = c(3.6, 3.8, 2.2, 1.0), mgp = c(2.2, 0.5, 0), tcl = -0.25, cex.axis = 0.72,
    cex.lab = 0.78)
# a  accuracy against the cohort's age spread
cr <- cor(LC$age_sd, LC$r, use = "complete.obs")
plot(LC$age_sd, LC$r, pch = 21, bg = PAL["loco"], col = "white",
     cex = 0.7 + 1.5 * sqrt(LC$n / max(LC$n)), xlab = "Age SD within cohort (years)",
     ylab = "Within-cohort correlation")
abline(h = 0, lty = 3, col = PAL["neutral"]); abline(lm(r ~ age_sd, LC),
       col = PAL["acc"], lwd = 1.6)
legend("topleft", bty = "n", cex = 0.72, legend = sprintf("r = %.3f", cr))
mtext("a", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
say("\nFig5a: cor(age_sd, r) = %.3f over %d cohorts\n", cr, nrow(LC))
# b  the 30-70 restriction against attenuation expectation
if (!is.null(CM) && nrow(CM) > 2) {
  lim <- range(c(CM$r_expected, CM$r_observed), na.rm = TRUE) + c(-0.06, 0.06)
  plot(CM$r_expected, CM$r_observed, pch = 21, bg = PAL["loco"], col = "white",
       cex = 1.1, xlim = lim, ylim = lim,
       xlab = "Expected under range restriction alone",
       ylab = "Observed, ages 30 to 70")
  abline(0, 1, lty = 2, col = PAL["neutral"])
  abline(h = 0, v = 0, lty = 3, col = PAL["grey"])
  o <- pool_r(CM$r_observed, CM$n_30); e <- pool_r(CM$r_expected, CM$n_30)
  # The old last line compared a point expectation against the observed
  # interval and declared the expectation outside it. That treats the
  # expectation as fixed when it is built from two estimated quantities and
  # pooled over eleven studies. Round 29c bootstraps the whole calculation,
  # studies then participants, and reports the difference with an interval.
  # Where that file exists its verdict governs this panel, because the panel
  # and the Results must not disagree about the same comparison.
  R29C <- "reanalysis/results/r29c_range_restriction.csv"
  lg <- c(sprintf("pooled observed %.3f", o["r"]),
          sprintf("pooled expected %.3f", e["r"]))
  if (file.exists(R29C)) {
    B <- read.csv(R29C, stringsAsFactors = FALSE)
    dpt <- B$diff_point[1]
    dlo <- if ("diff_lo95" %in% names(B)) B$diff_lo95[1] else NA_real_
    dhi <- if ("diff_hi95" %in% names(B)) B$diff_hi95[1] else NA_real_
    lg <- c(lg, sprintf("difference %.3f (95%% CI %.3f to %.3f)", dpt, dlo, dhi),
            if (is.finite(dlo) && dlo > 0) "interval excludes zero" else
              "interval includes zero: not distinguishable")
    say("Fig5b: difference %.3f with bootstrap interval %.3f to %.3f from %s\n",
        dpt, dlo, dhi, R29C)
  } else {
    lg <- c(lg, sprintf("%d of %d below the line",
                        sum(CM$r_observed < CM$r_expected, na.rm = TRUE), nrow(CM)))
    say("Fig5b: WARNING, round 29c output absent; no uncertainty on the\n")
    say("  expectation is shown and the panel must not be read as a test.\n")
  }
  legend("topleft", bty = "n", cex = 0.68, legend = lg)
  say("Fig5b: pooled observed %.3f, expected %.3f, below line %d of %d\n",
      o["r"], e["r"], sum(CM$r_observed < CM$r_expected, na.rm = TRUE), nrow(CM))
} else { plot.new(); text(.5, .5, "restriction comparison not estimable", cex = .8) }
mtext("b", side = 3, line = 0.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
dev.off()

# --------------------------------------------------------------------------
# TABLE 1  the corpus
# --------------------------------------------------------------------------
j <- match(P$d$run, sm$run_accession); k <- match(P$d$run, aud$run_accession)
T1 <- do.call(rbind, lapply(split(seq_len(nrow(P$d)), P$d$cohort), function(ix) {
  ev <- aud$health_evidence[k[ix]]; ev <- ev[!is.na(ev) & ev != ""]
  gr <- aud$grade[k[ix]];           gr <- gr[!is.na(gr) & gr != ""]
  rgn <- sm$region[j[ix]];          rgn <- rgn[!is.na(rgn) & rgn != ""]
  rt  <- sm$route[j[ix]];           rt  <- rt[!is.na(rt) & rt != ""]
  # Taking the modal value per cohort silently misdescribes every cohort whose
  # samples differ, and the worst case is the one this paper is built on:
  # RELVAS_SPAIN is two deposits merged BECAUSE they share participants across
  # amplicon regions, so reporting one region for it contradicts the reason the
  # merge exists. It also mislabelled the health-evidence basis of 17 of its 45
  # samples, whose basis is a per-sample clinical grade, as the source-label
  # class that belongs to the other 28. Mixtures are now shown.
  # health_evidence needs its own summariser. Many studies establish control
  # status through a per-sample identifier, so "alias=Normal-132" with 27
  # distinct values is one basis with 27 values, not 27 bases, and reporting it
  # as "modal; 27 distinct" reads like a defect when it is not. Few values are
  # listed; many values of one field are reported as that field.
  md_ev <- function(v) {
    if (!length(v)) return("")
    u <- sort(table(v), decreasing = TRUE)
    if (length(u) == 1L) return(names(u)[1])
    if (length(u) <= 3L)
      return(paste(sprintf("%s (%d)", names(u), as.integer(u)), collapse = "; "))
    key <- sub("=.*$", "", v)
    tk <- sort(table(key), decreasing = TRUE)
    if (length(tk) == 1L)
      return(sprintf("%s=... (%d distinct values of one field)",
                     names(tk)[1], length(u)))
    paste(sprintf("%s (%d)", names(tk), as.integer(tk)), collapse = "; ")
  }
  md <- function(v, short = TRUE) {
    if (!length(v)) return("")
    t <- sort(table(v), decreasing = TRUE)
    if (length(t) == 1L) return(names(t)[1])
    if (short && sum(nchar(names(t))) <= 48)
      return(paste(sprintf("%s (%d)", names(t), as.integer(t)), collapse = "; "))
    sprintf("%s (modal; %d distinct bases in this cohort)",
            names(t)[1], length(t))
  }
  data.frame(cohort_id = P$d$cohort[ix[1]], n = length(ix),
             age_median = round(median(P$d$age[ix]), 1),
             age_min = round(min(P$d$age[ix]), 1), age_max = round(max(P$d$age[ix]), 1),
             age_sd = round(sd(P$d$age[ix]), 1),
             amplicon_region = md(rgn), read_layout = md(rt),
             evidence_grade = md(gr),
             health_evidence_field = md_ev(ev),
             test_fold = if (P$d$cohort[ix[1]] %in% FOLDS) "yes" else "no",
             stringsAsFactors = FALSE) }))
T1 <- T1[order(-T1$n), ]
write.csv(T1, "reanalysis/figures_v3/Table1_corpus.csv", row.names = FALSE)

# Two exports so that no downstream table has to infer per-sample facts from a
# per-cohort summary. Supplementary Table S3 was being cross-tabulated from
# Table 1's modal region and layout, which assigned all 31 of JAPAN_10651's
# samples to single_long when 15 are single, all 30 of CHAUDHARI20_IN's to
# single when 6 are merged, and all 45 of RELVAS_SPAIN's to one amplicon region
# when the whole reason that cohort exists is that it spans two. And Table 1's
# evidence-grade sheet reported 698 grade-A samples under a heading that said
# curated, when 698 is the analysed count and the curated one is 794.
SRL <- data.frame(run = P$d$run, cohort = P$d$cohort, age = P$d$age,
                  region = sm$region[j], layout = sm$route[j],
                  evidence_grade = aud$grade[k],
                  status = aud$status[k], stringsAsFactors = FALSE)
write.csv(SRL, "reanalysis/figures_v3/sample_region_layout.csv", row.names = FALSE)
say("wrote sample_region_layout.csv: %d rows, %d regions, %d layouts\n",
    nrow(SRL), length(unique(SRL$region)), length(unique(SRL$layout)))

kc <- match(CURD$run, aud$run_accession)
GC <- data.frame(
  grade = c("A", "B"),
  definition = c("per-sample health or disease field, clinical index, or control designation",
                 "absence of a disease arm, or control status stated only in the source publication"),
  curated_1095 = c(sum(aud$status[kc] == "healthy", na.rm = TRUE),
                   sum(aud$status[kc] == "healthy_B", na.rm = TRUE)),
  analysed_993 = c(sum(aud$status[k] == "healthy", na.rm = TRUE),
                   sum(aud$status[k] == "healthy_B", na.rm = TRUE)),
  stringsAsFactors = FALSE)
write.csv(GC, "reanalysis/figures_v3/grade_counts.csv", row.names = FALSE)
say("grade counts: curated %d A / %d B, analysed %d A / %d B\n",
    GC$curated_1095[1], GC$curated_1095[2], GC$analysed_993[1], GC$analysed_993[2])
if (sum(GC$curated_1095) != n_cur)
  stop(sprintf("grade counts sum to %d, not the curated %d",
               sum(GC$curated_1095), n_cur))
if (sum(GC$analysed_993) != n_fin)
  stop(sprintf("grade counts sum to %d, not the analysed %d",
               sum(GC$analysed_993), n_fin))
say("\nTable 1: %d studies, %d samples, %d serving as test folds\n",
    nrow(T1), sum(T1$n), sum(T1$test_fold == "yes"))
print(T1[, c("cohort_id","n","age_median","age_min","age_max","amplicon_region",
             "evidence_grade","test_fold")], row.names = FALSE)

say("\nwrote five PDFs and Table1_corpus.csv to:\n  %s\n",
    normalizePath("reanalysis/figures_v3", mustWork = FALSE))
sink()
