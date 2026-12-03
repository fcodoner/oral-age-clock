# --------------------------------------------------------------------------
# Paper 1, revision round 11: Majors 2, 1 and 3 from the third review.
#
# MAJOR 2 is the one that can move the headline, so it comes first. The
# Methods currently say the two designs "differ only in allocation". That is
# false, and the reviewer is right to call it out: leave-one-cohort-out trains
# on every curated sample outside the held-out study, which includes the 236
# samples from the 16 studies too small or too narrow to be test sets, while
# random five-fold trains only within the 859 evaluated samples. Capping the
# training SIZE to 687, which the paper already reports, does not make the
# training POPULATIONS the same.
#
#   Part A rebuilds both designs on the 859 samples from the 17 eligible
#   cohorts alone, so the sample pool is identical and allocation is the only
#   difference. The published all-curated-training version is kept as a
#   separate, practically relevant comparison, which is what the reviewer
#   asks for. Per-cohort age distributions are printed because the reviewer
#   asks for those too, and because they are what makes the designs differ.
#
# MAJOR 1 asks for the incremental contribution of study information, by
# comparing feature-only, study-indicator-only and combined models on the
# same splits, reported per study.
#
#   Part B fits all three under one fold assignment and reports per-study MAE
#   and correlation for each, so the contribution can be read per cohort
#   rather than only in aggregate.
#
# MAJOR 3 notes, correctly, that 0.326 and 0.324 do not reconcile with a
# stated difference of -0.004. They do not: -0.004 was the MEAN of the
# bootstrap distribution, while the point estimate is -0.0014. The paper
# conflated an estimator with a resampling artefact.
#
#   Part C reports the point difference, the bootstrap mean and the
#   percentile interval as three clearly separated quantities, with the
#   direction of subtraction stated explicitly.
#
# PRE-STATED READINGS, fixed before this runs.
#
# Part A, the matched-population gap against the published 3.759:
#   - within 0.5 years  -> allocation accounts for the gap; the matched
#     figure becomes primary and the Methods sentence is corrected to say
#     the designs differ in allocation and in training pool, with both
#     reported.
#   - smaller by more than 0.5 years -> part of the published gap came from
#     the larger training pool, not from allocation. The matched figure
#     becomes the headline, the published figure is reported as the
#     practical case, and the abstract changes.
#   - larger by more than 0.5 years -> the published figure was conservative;
#     report both and say which is which. No claim gets stronger on this
#     basis alone, because a smaller training pool is a worse model, not
#     better evidence of study recognition.
#
# Part B, the incremental contribution of study information:
#   - combined clearly better than feature-only -> study information adds
#     beyond the features and must be described as a contributor, not the
#     whole explanation, which is what the review asks for.
#   - combined no better than feature-only -> the features already carry it.
#   Either way the wording becomes "a strongly supported contributor"; this
#   part quantifies it, it does not rescue the stronger claim.
#
# Writes: reanalysis/results/revision11_summary.txt
#         reanalysis/results/revision11.rds
# Runtime: a few minutes.
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision11_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }
suppressMessages({library(glmnet)})

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
N_MIN <- 20; SPAN_MIN <- 20

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
d0 <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
D  <- data.frame(run = d0$run_accession, age = suppressWarnings(as.numeric(d0$age)),
                 cohort = d0$cohort_id, stringsAsFactors = FALSE)
D  <- D[!is.na(D$age) & D$age > 0 & D$run %in% rownames(G), , drop = FALSE]
D  <- D[!duplicated(D$run), , drop = FALSE]
MM <- G[D$run, , drop = FALSE]
KK <- setdiff(colnames(MM)[colMeans(MM > 0) > 0.10], CT)
XA <- clr(MM[, KK, drop = FALSE])

ag <- tapply(D$age, D$cohort, function(v) diff(range(v))); nn <- table(D$cohort)
EV <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
INF <- which(D$cohort %in% EV)
say("curated corpus %d samples, %d cohorts\n", nrow(D), length(unique(D$cohort)))
say("eligible cohorts %d, evaluated samples %d\n", length(EV), length(INF))
say("ineligible samples available to LOCO training only: %d\n\n", nrow(D) - length(INF))

pool_z <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(r = NA_real_, se = NA_real_))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2)
  c(r = tanh(sum(w2 * z) / sum(w2)), se = sqrt(1 / sum(w2)))
}

# ---------------------------------------------------------------- Part A
say("=========================================================\n")
say("PART A  does allocation alone produce the gap?\n\n")

# LOCO, two training pools: all curated (as published) and eligible only (matched)
loco <- function(pool_rows) {
  r <- mae <- n <- setNames(rep(NA_real_, length(EV)), EV)
  for (f in EV) {
    te <- which(D$cohort == f)
    tr <- setdiff(pool_rows, te)
    cv <- cv.glmnet(XA[tr, , drop = FALSE], D$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p  <- as.numeric(predict(cv, XA[te, , drop = FALSE], s = "lambda.min"))
    r[f] <- suppressWarnings(cor(p, D$age[te])); mae[f] <- mean(abs(p - D$age[te]))
    n[f] <- length(te)
  }
  list(r = r, mae = mae, n = n,
       mae_sample = weighted.mean(mae, n), mae_study = mean(mae), pooled = pool_z(r, n))
}
L_all <- loco(seq_len(nrow(D)))     # as published: every curated sample
L_elig <- loco(INF)                 # matched: eligible cohorts only

# random five-fold on the 859, unchanged
dd <- D[INF, , drop = FALSE]; XX <- XA[INF, , drop = FALSE]
k  <- FF(nrow(dd)); pr <- numeric(nrow(dd))
for (i in 1:5) {
  te <- k == i
  cv <- cv.glmnet(XX[!te, , drop = FALSE], dd$age[!te], alpha = 0.5,
                  foldid = FF(sum(!te)), standardize = TRUE)
  pr[te] <- as.numeric(predict(cv, XX[te, , drop = FALSE], s = "lambda.min"))
}
R_mae <- setNames(vapply(EV, function(c0) { i <- dd$cohort == c0; mean(abs(pr[i] - dd$age[i])) }, numeric(1)), EV)
R_r   <- setNames(vapply(EV, function(c0) { i <- dd$cohort == c0; suppressWarnings(cor(pr[i], dd$age[i])) }, numeric(1)), EV)
R_n   <- setNames(vapply(EV, function(c0) sum(dd$cohort == c0), numeric(1)), EV)
R_sample <- weighted.mean(R_mae, R_n); R_study <- mean(R_mae)

say("                              MAE sample-wtd  MAE study-wtd  pooled r\n")
say("  LOCO, all curated training      %7.3f        %7.3f      %.3f\n",
    L_all$mae_sample, L_all$mae_study, L_all$pooled["r"])
say("  LOCO, eligible-only training    %7.3f        %7.3f      %.3f\n",
    L_elig$mae_sample, L_elig$mae_study, L_elig$pooled["r"])
say("  random five-fold                %7.3f        %7.3f      %.3f\n",
    R_sample, R_study, pool_z(R_r, R_n)["r"])
gap_pub <- L_all$mae_sample - R_sample
gap_mat <- L_elig$mae_sample - R_sample
say("\n  gap as published (all-curated training) : %+.3f\n", gap_pub)
say("  gap with matched sample pool           : %+.3f\n", gap_mat)
say("  change                                 : %+.3f years\n", gap_mat - gap_pub)
say("  VERDICT: %s\n", if (abs(gap_mat - gap_pub) < 0.5)
  "within 0.5 y; allocation accounts for the gap, matched figure becomes primary" else
  if (gap_mat < gap_pub) "matched gap SMALLER by >0.5 y; part of the published gap came from the larger training pool" else
  "matched gap LARGER by >0.5 y; the published figure was conservative")

# paired study-level differences, with uncertainty over studies
dif <- L_elig$mae[EV] - R_mae[EV]
bt <- replicate(4000, mean(sample(dif, length(dif), replace = TRUE)))
say("\n  paired study-level difference (matched LOCO minus random)\n")
say("    mean %+.3f   95%% CI %+.3f to %+.3f   studies worse under LOCO %d of %d\n",
    mean(dif), quantile(bt, .025), quantile(bt, .975), sum(dif > 0), length(dif))
w <- suppressWarnings(wilcox.test(dif, mu = 0))
say("    Wilcoxon signed-rank P %.4f\n", w$p.value)

say("\n  per-cohort age distribution and per-design error\n")
A <- data.frame(study = EV, n = as.integer(R_n[EV]),
                age_mean = round(sapply(EV, function(c0) mean(D$age[D$cohort == c0])), 1),
                age_sd   = round(sapply(EV, function(c0) sd(D$age[D$cohort == c0])), 1),
                span     = as.integer(sapply(EV, function(c0) diff(range(D$age[D$cohort == c0])))),
                loco_all = round(L_all$mae[EV], 2), loco_elig = round(L_elig$mae[EV], 2),
                rand = round(R_mae[EV], 2), diff_matched = round(dif, 2),
                stringsAsFactors = FALSE)
print(A[order(-A$n), ], row.names = FALSE)

# ---------------------------------------------------------------- Part B
say("\n=========================================================\n")
say("PART B  feature-only, study-only and combined, same splits\n\n")
cohs <- sort(unique(as.character(dd$cohort)))
Dm <- matrix(0, nrow(dd), length(cohs) - 1,
             dimnames = list(NULL, paste0("study_", cohs[-1])))
for (j in seq_along(cohs[-1])) Dm[, j] <- as.integer(dd$cohort == cohs[-1][j])
fit_pred <- function(X) {
  p <- numeric(nrow(dd))
  for (i in 1:5) {
    te <- k == i
    cv <- cv.glmnet(X[!te, , drop = FALSE], dd$age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    p[te] <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
  }
  p
}
p_feat <- pr
p_stud <- fit_pred(Dm)
p_both <- fit_pred(cbind(XX, Dm))
# the study-mean predictor, for reference
p_mean <- rep(NA_real_, nrow(dd))
for (i in 1:5) {
  te <- k == i; mu <- tapply(dd$age[!te], dd$cohort[!te], mean)
  p_mean[te] <- mu[as.character(dd$cohort[te])]
}
tab <- data.frame(
  model = c("features only","study indicators only","features + study indicators","study mean only"),
  mae_sample = c(mean(abs(p_feat-dd$age)), mean(abs(p_stud-dd$age)),
                 mean(abs(p_both-dd$age)), mean(abs(p_mean-dd$age), na.rm=TRUE)))
tab$mae_sample <- round(tab$mae_sample, 3)
for (nm in c("pooled_r")) tab[[nm]] <- NA_real_
tab$pooled_r <- round(c(pool_z(R_r,R_n)["r"],
  pool_z(setNames(vapply(EV,function(c0){i<-dd$cohort==c0;suppressWarnings(cor(p_stud[i],dd$age[i]))},numeric(1)),EV),R_n)["r"],
  pool_z(setNames(vapply(EV,function(c0){i<-dd$cohort==c0;suppressWarnings(cor(p_both[i],dd$age[i]))},numeric(1)),EV),R_n)["r"],
  pool_z(setNames(vapply(EV,function(c0){i<-dd$cohort==c0;suppressWarnings(cor(p_mean[i],dd$age[i]))},numeric(1)),EV),R_n)["r"]), 3)
print(tab, row.names = FALSE)
say("\n  incremental contribution of study information (features -> combined): %+.3f years\n",
    mean(abs(p_both-dd$age)) - mean(abs(p_feat-dd$age)))
say("  what features add over study indicators alone (study -> combined)   : %+.3f years\n",
    mean(abs(p_both-dd$age)) - mean(abs(p_stud-dd$age)))
say("\n  per-study mean absolute error by model\n")
B <- data.frame(study = EV, n = as.integer(R_n[EV]),
  feat = round(vapply(EV,function(c0){i<-dd$cohort==c0;mean(abs(p_feat[i]-dd$age[i]))},numeric(1)),2),
  study_ind = round(vapply(EV,function(c0){i<-dd$cohort==c0;mean(abs(p_stud[i]-dd$age[i]))},numeric(1)),2),
  both = round(vapply(EV,function(c0){i<-dd$cohort==c0;mean(abs(p_both[i]-dd$age[i]))},numeric(1)),2),
  stringsAsFactors = FALSE)
B$gain_from_study <- round(B$both - B$feat, 2)
print(B[order(-B$n), ], row.names = FALSE)

# ---------------------------------------------------------------- Part C
say("\n=========================================================\n")
say("PART C  reconciling the correlation difference\n\n")
PL <- pool_z(L_all$r, L_all$n); PR <- pool_z(R_r, R_n)
say("  pooled within-cohort r, LOCO (all-curated training) : %.4f\n", PL["r"])
say("  pooled within-cohort r, random five-fold            : %.4f\n", PR["r"])
say("  POINT difference, random minus LOCO                 : %+.4f   <- the estimator\n",
    PR["r"] - PL["r"])
rl <- L_all$r; rr <- R_r; nc <- L_all$n
bd <- replicate(4000, { s <- sample(EV, length(EV), replace = TRUE)
  pool_z(rr[s], nc[s])["r"] - pool_z(rl[s], nc[s])["r"] })
bd <- bd[is.finite(bd)]; ci <- quantile(bd, c(.025,.975))
say("  bootstrap MEAN of that difference                   : %+.4f   <- a resampling summary, not the estimate\n", mean(bd))
say("  bootstrap 95%% percentile interval                   : %+.4f to %+.4f\n", ci[1], ci[2])
say("\n  The manuscript must report the point difference with this interval,\n")
say("  and must not present the bootstrap mean as the difference.\n")

saveRDS(list(loco_all=L_all, loco_elig=L_elig, rand=list(mae=R_mae,r=R_r,n=R_n),
             gap_published=gap_pub, gap_matched=gap_mat, per_cohort=A,
             models=tab, per_study_models=B,
             point_diff=as.numeric(PR["r"]-PL["r"]), boot_mean=mean(bd), boot_ci=ci),
        "reanalysis/results/revision11.rds")
say("\nelapsed %.1f minutes\nwrote revision11_summary.txt and revision11.rds\n",
    as.numeric(difftime(Sys.time(), t0, units="mins")))
sink()
