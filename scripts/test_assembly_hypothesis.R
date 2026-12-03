# --------------------------------------------------------------------------
# Paper 1: test what the 91 removals actually were, and screen the analysed
# corpus for residual within-study duplication.
#
# WHAT THE LAST REPORT ESTABLISHED, AND WHY IT MATTERS.
#
# No script in the repository writes analysis_set_triad_excluded_AB.tsv. All
# 36 mentions across 277 files are reads. The rule that removed the 91 is
# therefore not recorded anywhere in the analysis code, which is a real gap in
# a paper whose argument is that provenance must be checkable.
#
# But the accessions give the rule away. In USA_48040 the retained and removed
# runs alternate exactly: ERR7013439 kept, 440 removed, 441 kept, 442 removed,
# and so on through 463. The removed and retained sets span the same 15
# distinct ages. In JAPAN_17623 the early range pairs the same way, 534315
# kept against 534316 removed, 317 against 318, 320 against 321. In
# ANTARCTIC_19274 the 23 removed and 12 retained runs cover the same 10
# distinct ages between them.
#
# That is the signature of more than one run per biological sample, collapsed
# to one. It is not an age filter and not a feature filter, so the label I put
# on Figure 1 was wrong and is already removed.
#
# WHAT THIS SCRIPT DOES. It tests that reading instead of asserting it. If
# every removed run has a retained partner in the same cohort at the same age,
# and the pairs are adjacent or near-adjacent in accession order, the rule is
# established from the data even though the script that applied it is gone,
# and the paper can state it as evidenced.
#
# IT ALSO ASKS A QUESTION THE PAPER NEEDS ANSWERED. The manuscript reports the
# independence audit as a finding: three studies with undisclosed repeated
# sampling, 141 runs resolving to 65 and so on. If 91 runs were already
# collapsed before that audit ran, then two separate run-collapsing operations
# happened and the paper describes only one. Worse, if the analysed corpus
# still contains cohorts with fewer distinct ages than runs, the audit may
# have missed residual duplication. ANTARCTIC_19274 retains 12 runs across 10
# distinct ages, which is exactly that pattern. A shared age is not proof of a
# shared participant, so this is a screen and not a verdict; the audit's own
# correlation-plus-archive-structure test is the stronger instrument. But the
# screen decides whether that test needs to be rerun.
#
# PRE-STATED READINGS.
#
#   If every removed run pairs to a retained run at the same age, Figure 1's
#   bar becomes a stated replicate collapse, the Methods gain a sentence, and
#   the Results reconcile it with the independence audit in one clause.
#
#   If some removed runs have no same-age retained partner, the rule is not a
#   replicate collapse and the honest statement is that 91 runs were removed
#   by a step not recorded in the analysis scripts. That goes in the Methods
#   and in the limitations, not in a footnote.
#
#   If the analysed corpus holds cohorts with materially fewer distinct ages
#   than runs, the independence audit is rerun on those cohorts before
#   submission, whatever that does to the headline.
#
# Seconds to run. Reads only. Writes:
#   reanalysis/results/assembly_hypothesis_report.txt
# --------------------------------------------------------------------------

t0 <- Sys.time()
sink("reanalysis/results/assembly_hypothesis_report.txt", split = TRUE)
say <- function(...) cat(sprintf(...))
say("assembly hypothesis and residual duplication screen\nstarted %s\n", format(t0))

aud <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE,
                  check.names = FALSE)
sm  <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE,
                  check.names = FALSE)
cur <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv",
                  stringsAsFactors = FALSE, check.names = FALSE)
ana <- readLines("reanalysis/results/Supplementary_Data_S1_analysed_accessions.txt",
                 warn = FALSE)
ana <- ana[nzchar(ana)]
R24 <- readRDS("reanalysis/results/r24_corpus.rds")
dP  <- R24$CORP[[R24$PRIMARY]]

aud$age <- suppressWarnings(as.numeric(sm$age))[match(aud$run_accession,
                                                      sm$run_accession)]
inc <- aud$run_accession %in% cur$run_accession
numpart <- function(x) suppressWarnings(as.numeric(gsub("[^0-9]", "", x)))

# ---- 1. does every removed run pair to a retained run at the same age? ----
say("\n=========================================================\n")
say("1. REPLICATE-PAIR TEST\n\n")
rm91 <- which(aud$status == "healthy_B" & !inc)
say("removed runs to account for: %d\n\n", length(rm91))
PAIR <- do.call(rbind, lapply(rm91, function(i) {
  c0 <- aud$cohort_id[i]; a0 <- aud$age[i]
  pool <- which(inc & aud$cohort_id == c0 & is.finite(aud$age) & aud$age == a0)
  if (!length(pool)) return(data.frame(run = aud$run_accession[i], cohort = c0,
    age = a0, partner = NA_character_, gap = NA_real_, stringsAsFactors = FALSE))
  d <- abs(numpart(aud$run_accession[pool]) - numpart(aud$run_accession[i]))
  b <- pool[which.min(d)]
  data.frame(run = aud$run_accession[i], cohort = c0, age = a0,
             partner = aud$run_accession[b], gap = min(d, na.rm = TRUE),
             stringsAsFactors = FALSE)
}))
say("removed runs with a same-age retained partner in the same cohort: %d of %d\n",
    sum(!is.na(PAIR$partner)), nrow(PAIR))
say("of those, accession distance to the nearest such partner:\n")
g <- PAIR$gap[is.finite(PAIR$gap)]
if (length(g)) {
  say("   distance 1 (immediately adjacent)  %d\n", sum(g == 1))
  say("   distance 2 to 5                    %d\n", sum(g >= 2 & g <= 5))
  say("   distance 6 to 50                   %d\n", sum(g >= 6 & g <= 50))
  say("   distance above 50                  %d\n", sum(g > 50))
  say("   median distance                    %.0f\n", stats::median(g))
}
if (any(is.na(PAIR$partner))) {
  say("\nremoved runs with NO same-age retained partner:\n")
  print(PAIR[is.na(PAIR$partner), c("run", "cohort", "age")], row.names = FALSE)
}
say("\nby cohort:\n")
for (c0 in unique(PAIR$cohort)) {
  z <- PAIR[PAIR$cohort == c0, ]
  say("   %-18s %2d removed, %2d paired, median accession distance %s\n",
      c0, nrow(z), sum(!is.na(z$partner)),
      if (any(is.finite(z$gap))) sprintf("%.0f", stats::median(z$gap[is.finite(z$gap)]))
      else "n/a")
}
ok1 <- all(!is.na(PAIR$partner))
say("\nGATE: %s\n", if (ok1)
  "every removed run pairs to a retained run at the same age; the replicate reading holds" else
  "some removed runs have no same-age partner; the replicate reading does NOT hold")

# ---- 2. residual within-study duplication in the analysed corpus ----------
say("\n=========================================================\n")
say("2. RESIDUAL DUPLICATION SCREEN ON THE %d ANALYSED PARTICIPANTS\n\n", nrow(dP))
SC <- do.call(rbind, lapply(split(seq_len(nrow(dP)), dP$cohort), function(ix) {
  a <- dP$age[ix]
  data.frame(cohort = dP$cohort[ix[1]], runs = length(ix),
             distinct_ages = length(unique(a)),
             excess = length(ix) - length(unique(a)),
             stringsAsFactors = FALSE)
}))
SC <- SC[order(-SC$excess, -SC$runs), ]
print(SC, row.names = FALSE)
say("\ncohorts where runs exceed distinct ages: %d of %d\n",
    sum(SC$excess > 0), nrow(SC))
say("total excess runs over distinct ages: %d\n", sum(SC$excess))
say("\n  A shared age is not a shared participant, so this is a screen. In a\n")
say("  cohort of 100 adults spanning 40 years, repeated ages are expected. The\n")
say("  signal to worry about is a small cohort with many fewer distinct ages\n")
say("  than runs, which is what repeated sampling looks like.\n")
worst <- SC[SC$runs <= 40 & SC$excess >= 2, , drop = FALSE]
if (nrow(worst)) {
  say("\n  small cohorts with an excess of two or more, worth the audit's\n")
  say("  correlation-plus-archive test again:\n")
  print(worst, row.names = FALSE)
} else {
  say("\n  no small cohort shows an excess of two or more.\n")
}

# ---- 3. what the paper currently says about run collapsing ---------------
say("\n=========================================================\n")
say("3. THE TWO COLLAPSES, SIDE BY SIDE\n\n")
say("  at analysis-set assembly, undocumented   %d runs\n", length(rm91))
say("  at the independence audit, reported      %d runs\n", nrow(cur) - length(ana))
say("\n  The manuscript reports the second as a finding and does not mention the\n")
say("  first. If gate 1 passed, both are run-level collapses and the Methods\n")
say("  must say so, distinguishing runs per sample from samples per participant.\n")

say("\nelapsed %.2f minutes\nwrote assembly_hypothesis_report.txt\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
