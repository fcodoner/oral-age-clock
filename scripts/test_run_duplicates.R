# --------------------------------------------------------------------------
# Paper 1: test whether the 91 removed runs are repeat sequencing runs of
# samples that were kept, using the instrument that can actually tell.
#
# WHY THE LAST TEST DID NOT SETTLE IT. It asked whether each removed run has a
# retained run at the same age in the same cohort, and all 91 did. That result
# is close to meaningless, and I should have seen it before writing the test.
# USA_48040 has 15 distinct ages across 56 runs and ANTARCTIC_19274 has 10
# across 35, so a same-age partner exists for almost any run by construction.
# The gate could barely fail. Having just rewritten the genus analysis because
# a statistic was judged against a null that was too easy, I then wrote one of
# my own. The only real evidence in that output was the accession structure:
# USA_48040's removed and retained runs alternate with a median accession
# distance of 1, and JAPAN_17623's early range pairs the same way.
#
# The residual-duplication screen in the same script has the same defect.
# Counting runs against distinct ages flagged 26 of 31 cohorts, but ZHU20_CN_2
# spans ages 23 to 28, so six distinct ages across 20 runs is what integer
# ages in a five-year range look like, not evidence of anything.
#
# WHAT ACTUALLY DISCRIMINATES. If two runs are the same biological sample
# sequenced twice, their genus profiles are nearly identical, far more similar
# than two different people from the same cohort. This is the instrument the
# independence audit already used on the re-deposited deposit, where
# correlations reached 0.9995. It is applied here to the 91, and then to the
# analysed corpus as a residual screen, which is the honest replacement for
# the age count.
#
# PRE-STATED READINGS.
#
#   If the 91 removed runs have best-match correlations to retained runs that
#   sit far above the within-cohort background, they are repeat runs of kept
#   samples. Collapsing them is correct and standard practice, it is a
#   run-level operation and therefore a different thing from the participant
#   overlap the independence audit reports, and the Methods gain a sentence
#   saying so. Figure 1's bar becomes a stated replicate collapse.
#
#   If their best-match correlations look like ordinary within-cohort
#   correlations, they are not repeat runs. The honest statement is then that
#   91 runs were removed by a step that no script in the repository records
#   and that we cannot reconstruct, and that belongs in the limitations and
#   in the Code availability section, not in a footnote.
#
#   If the retained 993 contains pairs at or above whatever threshold the
#   removed set establishes, the independence audit missed residual
#   duplication and has to be rerun on those cohorts before submission,
#   whatever that does to the headline. This is the reading that costs the
#   most and it is the reason the screen is here.
#
# A minute or two. Reads only. Writes:
#   reanalysis/results/run_duplicate_report.txt
#   reanalysis/results/r30_run_duplicates.csv
# --------------------------------------------------------------------------

t0 <- Sys.time()
sink("reanalysis/results/run_duplicate_report.txt", split = TRUE)
say <- function(...) cat(sprintf(...))
say("run-duplicate test\nstarted %s\n", format(t0))

aud <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE,
                  check.names = FALSE)
sm  <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE,
                  check.names = FALSE)
cur <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv",
                  stringsAsFactors = FALSE, check.names = FALSE)
ana <- readLines("reanalysis/results/Supplementary_Data_S1_analysed_accessions.txt",
                 warn = FALSE); ana <- ana[nzchar(ana)]
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))

aud$age <- suppressWarnings(as.numeric(sm$age))[match(aud$run_accession,
                                                      sm$run_accession)]
aud <- aud[aud$run_accession %in% rownames(G), , drop = FALSE]
inc <- aud$run_accession %in% cur$run_accession
say("audit rows with a genus profile: %d; of those in the curated set: %d\n",
    nrow(aud), sum(inc))

# Profiles for every run we need, on a common genus set.
M <- G[aud$run_accession, , drop = FALSE]
K <- colnames(M)[colMeans(M > 0) > 0.05]
L <- log(M[, K, drop = FALSE] + 0.5); Z <- t(L - rowMeans(L))   # genera x runs
say("genera used for the similarity test: %d\n", length(K))

best_match <- function(target_runs, pool_runs) {
  # max Pearson correlation of each target profile against the pool, and which
  do.call(rbind, lapply(target_runs, function(r0) {
    pool <- setdiff(pool_runs, r0)
    if (!length(pool)) return(data.frame(run = r0, best = NA_real_,
      partner = NA_character_, stringsAsFactors = FALSE))
    cc <- suppressWarnings(as.numeric(stats::cor(Z[, r0], Z[, pool, drop = FALSE])))
    cc[!is.finite(cc)] <- NA
    if (all(is.na(cc))) return(data.frame(run = r0, best = NA_real_,
      partner = NA_character_, stringsAsFactors = FALSE))
    i <- which.max(cc)
    data.frame(run = r0, best = cc[i], partner = pool[i], stringsAsFactors = FALSE)
  }))
}

# ---- 1. the 91 against the samples that were kept ------------------------
say("\n=========================================================\n")
say("1. THE 91 REMOVED RUNS AGAINST THE RETAINED RUNS OF THEIR COHORT\n\n")
rm91 <- aud$run_accession[aud$status == "healthy_B" & !inc]
say("removed runs with a profile: %d\n", length(rm91))
OUT <- do.call(rbind, lapply(unique(aud$cohort_id[match(rm91, aud$run_accession)]),
  function(c0) {
    tg <- intersect(rm91, aud$run_accession[aud$cohort_id == c0])
    pl <- aud$run_accession[aud$cohort_id == c0 & inc]
    if (!length(tg) || !length(pl)) return(NULL)
    B <- best_match(tg, pl); B$cohort <- c0; B$set <- "removed"
    # background: retained runs of the same cohort against each other
    BG <- best_match(pl, pl); BG$cohort <- c0; BG$set <- "retained_background"
    rbind(B, BG)
  }))
OUT$age <- aud$age[match(OUT$run, aud$run_accession)]
OUT$partner_age <- aud$age[match(OUT$partner, aud$run_accession)]
OUT$age_equal <- is.finite(OUT$age) & is.finite(OUT$partner_age) &
                 OUT$age == OUT$partner_age

for (c0 in unique(OUT$cohort)) {
  a <- OUT$best[OUT$cohort == c0 & OUT$set == "removed"]
  b <- OUT$best[OUT$cohort == c0 & OUT$set == "retained_background"]
  say("%s\n", c0)
  say("   removed, best match to a retained run : n %2d, median %.4f, range %.4f to %.4f\n",
      sum(is.finite(a)), stats::median(a, na.rm = TRUE),
      min(a, na.rm = TRUE), max(a, na.rm = TRUE))
  say("   retained, best match to another       : n %2d, median %.4f, range %.4f to %.4f\n",
      sum(is.finite(b)), stats::median(b, na.rm = TRUE),
      min(b, na.rm = TRUE), max(b, na.rm = TRUE))
  say("   removed whose best match shares its age: %d of %d\n",
      sum(OUT$age_equal[OUT$cohort == c0 & OUT$set == "removed"], na.rm = TRUE),
      sum(OUT$set == "removed" & OUT$cohort == c0))
  say("\n")
}
A <- OUT$best[OUT$set == "removed"]; B <- OUT$best[OUT$set == "retained_background"]
say("pooled across the four cohorts:\n")
say("   removed  median %.4f, 10th percentile %.4f, min %.4f\n",
    stats::median(A, na.rm = TRUE), stats::quantile(A, 0.10, na.rm = TRUE),
    min(A, na.rm = TRUE))
say("   retained median %.4f, 90th percentile %.4f, max %.4f\n",
    stats::median(B, na.rm = TRUE), stats::quantile(B, 0.90, na.rm = TRUE),
    max(B, na.rm = TRUE))
sep <- stats::quantile(A, 0.10, na.rm = TRUE) > stats::quantile(B, 0.90, na.rm = TRUE)
say("\nGATE: %s\n", if (sep)
  "the removed runs sit above the retained background; the repeat-run reading holds" else
  "the two distributions overlap; the repeat-run reading is NOT established")
say("   note: the retained background is itself contaminated if the audit left\n")
say("   repeat runs in, which is what section 2 tests.\n")

# ---- 2. residual screen on the analysed corpus ---------------------------
say("\n=========================================================\n")
say("2. RESIDUAL SCREEN ON THE %d ANALYSED PARTICIPANTS\n\n", length(ana))
anaud <- aud[aud$run_accession %in% ana, , drop = FALSE]
SC <- do.call(rbind, lapply(unique(anaud$cohort_id), function(c0) {
  pl <- anaud$run_accession[anaud$cohort_id == c0]
  if (length(pl) < 2) return(NULL)
  B <- best_match(pl, pl); B$cohort <- c0; B
}))
SC$age <- aud$age[match(SC$run, aud$run_accession)]
SC$partner_age <- aud$age[match(SC$partner, aud$run_accession)]
thr <- if (sum(is.finite(A))) as.numeric(stats::quantile(A, 0.10, na.rm = TRUE)) else 0.99
say("threshold from the removed set's 10th percentile: %.4f\n", thr)
flag <- SC[is.finite(SC$best) & SC$best >= thr, , drop = FALSE]
say("analysed runs whose nearest neighbour reaches that threshold: %d of %d\n",
    nrow(flag), nrow(SC))
if (nrow(flag)) {
  flag <- flag[order(-flag$best), ]
  print(utils::head(flag[, c("cohort", "run", "partner", "best", "age",
                            "partner_age")], 40), row.names = FALSE, digits = 4)
  say("\n  by cohort:\n")
  tb <- table(flag$cohort)
  for (q in seq_along(tb)) say("    %-18s %d\n", names(tb)[q], as.integer(tb[q]))
  say("\n  of these, pairs that also share an age: %d\n",
      sum(is.finite(flag$age) & is.finite(flag$partner_age) &
          flag$age == flag$partner_age))
} else {
  say("  none. The analysed corpus shows no pair as similar as the collapsed runs.\n")
}
write.csv(rbind(OUT[, c("cohort","run","partner","best","age","partner_age","set")],
                transform(SC[, c("cohort","run","partner","best","age","partner_age")],
                          set = "analysed")),
          "reanalysis/results/r30_run_duplicates.csv", row.names = FALSE)

say("\n=========================================================\n")
say("WHAT THE TEXT MUST SAY\n\n")
if (sep && nrow(flag) == 0) {
  say("  Both readings are clean. The 91 were repeat sequencing runs of samples\n")
  say("  that were kept, which is a run-level collapse and a different operation\n")
  say("  from the participant overlap the independence audit reports. Methods\n")
  say("  gain one sentence distinguishing runs per sample from samples per\n")
  say("  participant, Figure 1's bar states the replicate collapse, and\n")
  say("  Supplementary Table S1 carries the per-run flag. No reanalysis.\n")
} else if (sep && nrow(flag) > 0) {
  say("  The 91 were repeat runs, AND the analysed corpus still contains pairs\n")
  say("  as similar as those. The independence audit has to be rerun on the\n")
  say("  cohorts listed above before submission. Do not submit until it is.\n")
} else {
  say("  The repeat-run reading is not established. State in Methods and in the\n")
  say("  limitations that 91 runs were removed at analysis-set assembly by a\n")
  say("  step not recorded in any script in the repository, and that the\n")
  say("  operation is consistent with but not demonstrated to be a collapse of\n")
  say("  repeat sequencing runs. A paper arguing for checkable provenance has to\n")
  say("  say this plainly rather than describe the stage and leave the cause out.\n")
}
say("\nelapsed %.2f minutes\nwrote run_duplicate_report.txt and r30_run_duplicates.csv\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
