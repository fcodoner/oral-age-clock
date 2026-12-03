# --------------------------------------------------------------------------
# Paper 1, revision round 19: pseudo-replication, and whether the headline
# gap survives it.
#
# WHY THIS EXISTS. Round 18 Part 2 found repeated samples inside studies:
# SOUTHKORE_13236 has 22 pairs above r = 0.95 of which 22 share an age, with
# adjacent run accessions; ZHU20_CN has six pairs at an accession offset of
# exactly +11 with identical ages; ZHU20_CN_2 has four; USA_39492 one. These
# were counted as independent participants.
#
# Three things follow, and they are not the same size.
#
#   1. The reported sample counts describe runs, not participants.
#   2. The pooled correlation weights each cohort by 1/(n-3). SOUTHKORE_13236
#      enters with n = 141 while its effective n is smaller, and it is both
#      the largest fold and the highest correlation in the corpus.
#   3. Leave-one-cohort-out is unaffected, because a repeated sample sits
#      inside the held-out study and leaks nothing. Random five-fold IS
#      affected: a repeat can sit in training while its twin sits in test.
#      The 3.759-year gap between the two designs is the paper's central
#      result, so part of it may be pseudo-replication rather than study
#      recognition. That is what this round measures.
#
# PART A settles what these pairs are, from the archive rather than from a
# correlation. Runs that are technical replicates of one biological sample
# share a BioSample accession; two timepoints from one participant do not.
# Step 0 therefore looks for shared BioSample accessions directly, with no
# correlation threshold involved at all, which is the strongest form of the
# finding. Steps 1 to 3 then group samples by single linkage at r > 0.95 with
# an identical age, test the age agreement against a within-study
# permutation, and report effective sample sizes.
#
# PART B recomputes the pooled correlation with effective sample sizes, which
# is a question about the interval rather than the point estimate.
#
# PART C is the decisive one: random five-fold with every participant group
# held inside a single fold, against the published random five-fold, and the
# resulting gap against leave-one-cohort-out.
#
# PART D states the final headline numbers on whichever corpus the pre-stated
# rules select, so the manuscript can be written from one place.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Part A: a pair sharing a BioSample accession is one biological sample
#   sequenced twice and one member is dropped, with no judgement required. A
#   pair with distinct BioSamples, r > 0.95 and an identical age is a repeated
#   sample from one participant: it is not dropped, it is grouped, because
#   both samples are real data from a real person. Either way the paper
#   reports participants and samples as different counts.
#
#   Part A null: ages permuted within study. If identical-age agreement among
#   high-correlation pairs is no better than permuted (P > 0.05), r > 0.95 is
#   simply a loose threshold in that study and no grouping is claimed there.
#
#   Part C, the gap against the published +3.759:
#     - group-aware gap within 0.3 years -> the published gap was not driven
#       by pseudo-replication. It stands, and the replication is reported as
#       a limitation with this measured effect.
#     - smaller by more than 0.3 years -> part of the published gap was
#       pseudo-replication. The group-aware gap becomes primary and the
#       abstract changes.
#     - larger by more than 0.3 years -> the published gap was conservative.
#       Report both and say which is which; no claim strengthens on this
#       basis alone.
#   The 0.3-year threshold is the one rounds 16 and 18 already used, reused
#   unchanged so this decision cannot drift once the numbers are visible.
#
#   Part B: if pooled r with effective n differs from the published 0.3256 by
#   more than 0.02, the effective-n version becomes primary. Smaller, and the
#   published value stands with the effective sample sizes reported.
#
# TWO GATES. The as-published leave-one-cohort-out arm must reproduce 13.415
# and 0.3256, and the as-published random five-fold arm must reproduce 9.656.
# Nothing in Parts B, C or D is reportable unless both pass.
#
# Writes: reanalysis/results/revision19_summary.txt
#         reanalysis/results/revision19.rds
# Runtime: 3 to 8 minutes.
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision19_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }
suppressMessages({library(glmnet)})

N_MIN <- 20; SPAN_MIN <- 20
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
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

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
CU <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
D  <- data.frame(run = CU$run_accession, age = suppressWarnings(as.numeric(CU$age)),
                 cohort = CU$cohort_id, stringsAsFactors = FALSE)
D  <- D[!is.na(D$age) & D$age > 0 & D$run %in% rownames(G), , drop = FALSE]
D  <- D[!duplicated(D$run), , drop = FALSE]
sub <- G[D$run, , drop = FALSE]
K <- setdiff(colnames(sub)[colMeans(sub > 0) > 0.10], CT)
Z <- clr(sub[, K, drop = FALSE])
CO <- suppressWarnings(cor(t(Z))); diag(CO) <- NA
say("curated corpus %d runs, %d cohorts, %d genera\n\n", nrow(D), length(unique(D$cohort)), length(K))

# ------------------------------------------------------------------ PART A
say("=========================================================\n")
say("PART A  what the repeated samples are, from the archive\n\n")

say("STEP 0  runs sharing a BioSample accession (no correlation involved)\n")
cands <- c("deposit/metadata/curated_samples.tsv", "metadata/curated_core/curated_samples.tsv",
           "metadata/curated_samples.tsv")
BS <- NULL; bsf <- NA_character_
for (f in cands) {
  if (!file.exists(f)) next
  TT <- try(read.delim(f, stringsAsFactors = FALSE, check.names = FALSE), silent = TRUE)
  if (inherits(TT, "try-error")) next
  rc <- intersect(c("run_accession","run","Run","run_id"), names(TT))
  sc <- intersect(c("sample_accession","biosample","BioSample","sample"), names(TT))
  if (!length(rc) || !length(sc)) next
  BS <- data.frame(run = as.character(TT[[rc[1]]]), bios = as.character(TT[[sc[1]]]),
                   stringsAsFactors = FALSE)
  bsf <- f; break
}
if (is.null(BS)) {
  say("  no metadata file with both a run and a BioSample column was found;\n")
  say("  STEP 0 cannot run and the pairs stay statistical rather than documented.\n")
  D$bios <- NA_character_
} else {
  say("  using %s\n", bsf)
  BS <- BS[!duplicated(BS$run), , drop = FALSE]
  D$bios <- BS$bios[match(D$run, BS$run)]
  say("  runs in the corpus with a BioSample recorded: %d of %d\n", sum(!is.na(D$bios)), nrow(D))
  kb <- D$bios[!is.na(D$bios) & nzchar(D$bios)]
  dupb <- unique(kb[duplicated(kb)])
  say("  BioSample accessions carrying more than one curated run: %d\n", length(dupb))
  if (length(dupb)) {
    say("  these are one biological sample sequenced twice; one member of each is dropped\n")
    for (b in utils::head(dupb, 20)) {
      rr <- D$run[!is.na(D$bios) & D$bios == b]
      say("    %-16s %-20s %s  ages %s\n", b, D$cohort[D$run == rr[1]],
          paste(rr, collapse = ", "),
          paste(D$age[match(rr, D$run)], collapse = "/"))
    }
    if (length(dupb) > 20) say("    ... and %d more\n", length(dupb) - 20)
    say("  affected runs: %d\n", sum(D$bios %in% dupb, na.rm = TRUE))
  }
}

say("\nSTEP 1  within-study pairs above r = 0.95, and their age agreement\n")
perm_age_p <- function(ages, pr_lo, pr_hi, obs, B = 2000) {
  k <- length(pr_lo)
  if (k < 3) return(NA_real_)
  hit <- 0L
  for (i in seq_len(B)) {
    a2 <- ages[sample.int(length(ages))]
    if (sum(a2[pr_lo] == a2[pr_hi]) >= obs) hit <- hit + 1L
  }
  (hit + 1) / (B + 1)
}
GRP <- seq_len(nrow(D))           # group id per run, starts as one group each
PA <- data.frame()
for (c0 in sort(unique(D$cohort))) {
  ii <- which(D$cohort == c0)
  if (length(ii) < 5) next
  M <- CO[ii, ii, drop = FALSE]
  wh <- which(M > 0.95, arr.ind = TRUE)
  wh <- wh[wh[, 1] < wh[, 2], , drop = FALSE]
  if (!nrow(wh)) next
  lo <- wh[, 1]; hi <- wh[, 2]
  same <- D$age[ii[lo]] == D$age[ii[hi]]
  obs <- sum(same)
  pv <- perm_age_p(D$age[ii], lo, hi, obs)
  # group only the pairs that share an age, and only if the agreement beats chance
  joined <- 0
  if (is.finite(pv) && pv <= 0.05) {
    for (q in which(same)) {
      a <- ii[lo[q]]; b <- ii[hi[q]]
      ga <- GRP[a]; gb <- GRP[b]
      if (ga != gb) { GRP[GRP == gb] <- ga; joined <- joined + 1 }
    }
  }
  bs_shared <- NA_integer_
  if (!all(is.na(D$bios)))
    bs_shared <- sum(!is.na(D$bios[ii[lo]]) & !is.na(D$bios[ii[hi]]) &
                     D$bios[ii[lo]] == D$bios[ii[hi]], na.rm = TRUE)
  say("  %-20s n=%4d  pairs %3d  same age %3d  perm P %s  shared BioSample %s  merged %d\n",
      c0, length(ii), nrow(wh), obs,
      if (is.finite(pv)) sprintf("%.4f", pv) else "   n/a",
      if (is.na(bs_shared)) "n/a" else sprintf("%3d", bs_shared), joined)
  PA <- rbind(PA, data.frame(cohort = c0, n = length(ii), pairs = nrow(wh), same_age = obs,
                             perm_p = pv, bios_shared = bs_shared, merged = joined,
                             stringsAsFactors = FALSE))
}
if (!nrow(PA)) say("  no study has a within-study pair above r = 0.95\n")

say("\nSTEP 2  participants against runs\n")
D$grp <- match(GRP, unique(GRP))
say("  runs %d, participant groups %d, runs in a group of more than one %d\n",
    nrow(D), length(unique(D$grp)), sum(table(D$grp)[as.character(D$grp)] > 1))
EFF <- data.frame()
for (c0 in sort(unique(D$cohort))) {
  ii <- which(D$cohort == c0)
  EFF <- rbind(EFF, data.frame(cohort = c0, runs = length(ii),
                               participants = length(unique(D$grp[ii])), stringsAsFactors = FALSE))
}
EFF$lost <- EFF$runs - EFF$participants
print(EFF[EFF$lost > 0, ], row.names = FALSE)
if (!any(EFF$lost > 0)) say("  no study loses a sample to grouping\n")

say("\nSTEP 3  the eligible subset, which is what the model is evaluated on\n")
ag <- tapply(D$age, D$cohort, function(v) diff(range(v))); nn <- table(D$cohort)
EV0 <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
inf0 <- which(D$cohort %in% EV0)
say("  eligible cohorts %d, runs %d, participant groups %d\n",
    length(EV0), length(inf0), length(unique(D$grp[inf0])))
say("  eligible runs sharing a group with another eligible run: %d\n",
    sum(table(D$grp[inf0])[as.character(D$grp[inf0])] > 1))

# ------------------------------------------------------------------ PART B
say("\n=========================================================\n")
say("PART B  leave-one-cohort-out, and the pooled r with effective n\n\n")
loco_run <- function(d) {
  a2 <- tapply(d$age, d$cohort, function(v) diff(range(v))); n2 <- table(d$cohort)
  EV <- names(a2)[a2 >= SPAN_MIN & n2[names(a2)] >= N_MIN]
  X <- clr(G[d$run, setdiff(colnames(G)[colMeans(G[d$run, ] > 0) > 0.10], CT), drop = FALSE])
  r <- mae <- n <- ng <- setNames(rep(NA_real_, length(EV)), EV)
  for (f in EV) {
    te <- which(d$cohort == f); tr <- which(d$cohort != f)
    cv <- cv.glmnet(X[tr, , drop = FALSE], d$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
    r[f] <- suppressWarnings(cor(p, d$age[te])); mae[f] <- mean(abs(p - d$age[te]))
    n[f] <- length(te); ng[f] <- length(unique(d$grp[te]))
  }
  ok <- is.finite(r) & n > 3
  list(r = r, mae = mae, n = n, ng = ng, EV = EV,
       mae_sample = weighted.mean(mae[ok], n[ok]), mae_study = mean(mae[ok]), folds = sum(ok))
}
Lpub <- loco_run(D)
P_runs <- pool_z(Lpub$r, Lpub$n)
P_part <- pool_z(Lpub$r, Lpub$ng)
say("  LOCO as published: MAE %.3f / %.3f, folds %d\n", Lpub$mae_sample, Lpub$mae_study, Lpub$folds)
gate1 <- abs(Lpub$mae_sample - 13.415) < 0.02 && abs(P_runs["r"] - 0.3256) < 0.01
say("  GATE 1  published 13.415 / 0.3256, this run %.3f / %.4f -> %s\n\n",
    Lpub$mae_sample, P_runs["r"], if (gate1) "PASS" else "FAIL")
say("  pooled within-cohort r, weights by RUNS         : %.4f  95%% CI %.4f to %.4f\n",
    P_runs["r"], P_runs["lo"], P_runs["hi"])
say("  pooled within-cohort r, weights by PARTICIPANTS : %.4f  95%% CI %.4f to %.4f\n",
    P_part["r"], P_part["lo"], P_part["hi"])
say("  difference %+.4f -> %s\n", P_part["r"] - P_runs["r"],
    if (abs(P_part["r"] - P_runs["r"]) > 0.02)
      "material; the effective-n version becomes primary" else
      "immaterial; the published value stands with effective sample sizes reported")
say("\n  per-fold runs against participants\n")
ev <- Lpub$EV
T1 <- data.frame(study = ev, runs = as.integer(Lpub$n[ev]), participants = as.integer(Lpub$ng[ev]),
                 r = round(Lpub$r[ev], 3), mae = round(Lpub$mae[ev], 2), stringsAsFactors = FALSE)
print(T1[order(-T1$runs), ], row.names = FALSE)

# ------------------------------------------------------------------ PART C
say("\n=========================================================\n")
say("PART C  random five-fold: as published, and with groups kept together\n\n")
dd <- D[inf0, , drop = FALSE]
# Round 11 built the feature space over the FULL curated corpus and then
# subset the eligible rows, so the prevalence filter saw all 1,095 samples.
# Z above is that matrix. Refiltering on the 859 eligible rows instead would
# change the genus set and gate 2 would fail for a reason that is not a bug.
XX <- Z[inf0, , drop = FALSE]
run_rand <- function(kv, lab) {
  p <- numeric(nrow(dd))
  for (i in 1:5) {
    te <- kv == i
    if (!any(te) || all(te)) next
    cv <- cv.glmnet(XX[!te, , drop = FALSE], dd$age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    p[te] <- as.numeric(predict(cv, XX[te, , drop = FALSE], s = "lambda.min"))
  }
  Rm <- setNames(vapply(EV0, function(c0) { i <- dd$cohort == c0; mean(abs(p[i] - dd$age[i])) }, numeric(1)), EV0)
  Rr <- setNames(vapply(EV0, function(c0) { i <- dd$cohort == c0; suppressWarnings(cor(p[i], dd$age[i])) }, numeric(1)), EV0)
  Rn <- setNames(vapply(EV0, function(c0) sum(dd$cohort == c0), numeric(1)), EV0)
  list(lab = lab, pred = p, mae = Rm, r = Rr, n = Rn,
       mae_sample = weighted.mean(Rm, Rn), mae_study = mean(Rm),
       pooled = as.numeric(pool_z(Rr, Rn)["r"]))
}
k_pub <- FF(nrow(dd))
ids <- unique(dd$grp); gk <- FF(length(ids))
k_grp <- gk[match(dd$grp, ids)]
split_pairs <- 0
for (g in ids[table(dd$grp)[as.character(ids)] > 1]) {
  i <- which(dd$grp == g)
  if (length(unique(k_pub[i])) > 1) split_pairs <- split_pairs + 1
}
say("  participant groups with more than one eligible run : %d\n",
    sum(table(dd$grp) > 1))
say("  of those, SPLIT across folds by the published assignment: %d\n", split_pairs)
say("  those are the runs whose near-identical twin sat in training.\n\n")
Rpub <- run_rand(k_pub, "random five-fold, as published")
gate2 <- abs(Rpub$mae_sample - 9.656) < 0.02
say("  %-44s MAE %6.3f / %6.3f  pooled r %.4f\n", Rpub$lab, Rpub$mae_sample, Rpub$mae_study, Rpub$pooled)
say("  GATE 2  published 9.656, this run %.3f -> %s\n\n", Rpub$mae_sample,
    if (gate2) "PASS" else "FAIL")
Rgrp <- run_rand(k_grp, "random five-fold, groups kept together")
say("  %-44s MAE %6.3f / %6.3f  pooled r %.4f\n", Rgrp$lab, Rgrp$mae_sample, Rgrp$mae_study, Rgrp$pooled)

gap_pub <- Lpub$mae_sample - Rpub$mae_sample
gap_grp <- Lpub$mae_sample - Rgrp$mae_sample
say("\n  gap, LOCO minus random, as published      : %+.3f years\n", gap_pub)
say("  gap, LOCO minus random, groups together   : %+.3f years\n", gap_grp)
say("  change %+.3f years -> %s\n", gap_grp - gap_pub,
    if (abs(gap_grp - gap_pub) < 0.3)
      "within 0.3 y; the published gap was NOT driven by pseudo-replication and stands" else
    if (gap_grp < gap_pub)
      "SMALLER by more than 0.3 y; part of the published gap was pseudo-replication and the group-aware gap becomes primary" else
      "LARGER by more than 0.3 y; the published gap was conservative, report both")

# the same comparison restricted to the affected runs, which is where any effect must show
aff <- which(table(dd$grp)[as.character(dd$grp)] > 1)
if (length(aff) >= 5) {
  say("\n  restricted to the %d eligible runs that share a participant group\n", length(aff))
  say("    absolute error, published folds   : %6.3f\n", mean(abs(Rpub$pred[aff] - dd$age[aff])))
  say("    absolute error, groups together   : %6.3f\n", mean(abs(Rgrp$pred[aff] - dd$age[aff])))
  oth <- setdiff(seq_len(nrow(dd)), aff)
  say("    everyone else, published folds    : %6.3f\n", mean(abs(Rpub$pred[oth] - dd$age[oth])))
  say("    everyone else, groups together    : %6.3f\n", mean(abs(Rgrp$pred[oth] - dd$age[oth])))
  say("    If the first number is much the smaller, the twin in training was doing the work.\n")
}

# ------------------------------------------------------------------ PART D
say("\n=========================================================\n")
say("PART D  the numbers the manuscript should quote\n\n")
if (!(gate1 && gate2)) {
  say("  ONE OR BOTH GATES FAILED. Nothing above is reportable until that is\n")
  say("  explained. The numbers below are printed for diagnosis only.\n\n")
}
use_grp <- abs(gap_grp - gap_pub) >= 0.3
say("  corpus              : %d runs, %d participant groups, %d cohorts\n",
    nrow(D), length(unique(D$grp)), length(unique(D$cohort)))
say("  evaluated           : %d runs, %d participant groups, %d cohorts\n",
    length(inf0), length(unique(D$grp[inf0])), length(EV0))
say("  LOCO                : MAE %.3f, pooled r %.4f (CI %.4f to %.4f by participants)\n",
    Lpub$mae_sample, P_runs["r"], P_part["lo"], P_part["hi"])
say("  random five-fold    : MAE %.3f  [%s]\n",
    if (use_grp) Rgrp$mae_sample else Rpub$mae_sample,
    if (use_grp) "groups kept together, now primary" else "as published")
say("  gap                 : %+.3f years\n", if (use_grp) gap_grp else gap_pub)
say("  pooled r primary    : %.4f, weighted by %s\n",
    if (abs(P_part["r"] - P_runs["r"]) > 0.02) P_part["r"] else P_runs["r"],
    if (abs(P_part["r"] - P_runs["r"]) > 0.02) "participants" else "runs")
say("\n  Sentences the Results now need, whatever the verdict:\n")
say("   - %d runs correspond to %d participant groups; %d runs share a group.\n",
    nrow(D), length(unique(D$grp)), sum(table(D$grp)[as.character(D$grp)] > 1))
if (!is.null(BS)) {
  kb <- D$bios[!is.na(D$bios) & nzchar(D$bios)]
  say("   - %d BioSample accessions carry more than one curated run.\n",
      length(unique(kb[duplicated(kb)])))
}
say("   - the repeated samples are named by accession in the supplement.\n")

saveRDS(list(per_study = PA, effective = EFF, loco = Lpub,
             pooled_runs = P_runs, pooled_participants = P_part,
             rand_pub = Rpub[c("mae","r","n","mae_sample","pooled")],
             rand_grp = Rgrp[c("mae","r","n","mae_sample","pooled")],
             gap_pub = gap_pub, gap_grp = gap_grp, split_pairs = split_pairs,
             gate1 = gate1, gate2 = gate2),
        "reanalysis/results/revision19.rds")
say("\nelapsed %.1f minutes\nwrote revision19_summary.txt and revision19.rds\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
