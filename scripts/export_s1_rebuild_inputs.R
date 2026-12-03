# --------------------------------------------------------------------------
# Paper 1: export the inputs needed to rebuild Supplementary Table S1.
# FOURTH VERSION. The third one read the wrong column.
#
# WHAT WENT WRONG THIS TIME. I filtered on `grade %in% c("A","B")`. The audit's
# `grade` column is assigned to all 4,426 processed samples including disease
# cases, so it marks 2,519 rows as A, not the 794 the paper reports. The
# health-evidence classes the paper uses live in `status`, as `healthy_A` and
# `healthy_B`, which is what the figure script counts. So the third version
# produced 1,816 candidates instead of 91 and called all of them unexplained.
# My error, caught by its own gate rather than by inspection.
#
# WHAT ITS OUTPUT NEVERTHELESS REVEALED, AND WHY FIGURE 1 IS NOW ON HOLD. The
# unexplained rows it printed were real members of the 91: 23 runs from
# ANTARCTIC_19274, grade B, with valid ages of 24 to 55 and present in the
# genus matrix. Neither a missing age nor a missing genus profile explains
# them. I had already labelled that bar in Figure 1 "No age or no genus
# profile at corpus assembly", reasoning from round 24a's three filters. Those
# filters operate on a file that already holds exactly 1,095 rows, so they
# remove nothing, and my label is an inference rather than a derivation. It
# may simply be wrong. Figure 1 must not be published with that label until
# this script says what the real reason is.
#
# The audit carries `site` and `site_evidence`, so a non-salivary sampling
# site is the obvious candidate, but this script tests rather than assumes:
# it prints every audit column for all 91 so the reason is read off the data.
#
# It also checks one thing in Table 1 that does not add up. The manuscript
# says grade A divides into 495 established by a health or disease field or
# clinical index, 249 by a control designation, and 50 across two studies
# where control status is in the source publication but not recoverable from
# the deposit. Table 1 shows that last description against RELVAS_SPAIN (45)
# and PORTUGAL_74247 (22), which is 67 samples in the 993, and the 993 is a
# subset of the 1,095 in which the paper counts 50. Either the 50 is wrong,
# or Table 1's health_evidence_field is a per-study summary that cannot be
# summed. This prints the real per-sample counts.
#
# Seconds to run, nothing recomputed. Writes:
#   reanalysis/results/s1_rebuild_inputs.tsv
#   reanalysis/results/s1_rebuild_report.txt
# --------------------------------------------------------------------------

t0 <- Sys.time()
sink("reanalysis/results/s1_rebuild_report.txt", split = TRUE)
say <- function(...) cat(sprintf(...))
say("S1 rebuild inputs, fourth version\nstarted %s\n\n", format(t0))

AUDF <- "reanalysis/data/inclusion_audit.tsv"
SMF  <- "features/sample_metadata.tsv"
CURF <- "reanalysis/data/analysis_set_triad_excluded_AB.tsv"
ANAF <- "reanalysis/results/Supplementary_Data_S1_analysed_accessions.txt"
for (f in c(AUDF, SMF, CURF, ANAF)) if (!file.exists(f)) { sink(); stop("missing: ", f) }

aud <- read.delim(AUDF, stringsAsFactors = FALSE, check.names = FALSE)
sm  <- read.delim(SMF,  stringsAsFactors = FALSE, check.names = FALSE)
cur <- read.delim(CURF, stringsAsFactors = FALSE, check.names = FALSE)
ana <- readLines(ANAF, warn = FALSE); ana <- ana[nzchar(ana)]
G   <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))

say("audit %d rows | metadata %d | curated %d | analysed %d | genus matrix %d\n\n",
    nrow(aud), nrow(sm), nrow(cur), length(ana), nrow(G))
say("status values in the audit:\n")
tb <- table(aud$status)
for (q in seq_along(tb)) say("    %-28s %d\n", names(tb)[q], as.integer(tb[q]))

ag  <- suppressWarnings(as.numeric(sm$age))[match(aud$run_accession, sm$run_accession)]
inc <- aud$run_accession %in% cur$run_accession
ina <- aud$run_accession %in% ana
ing <- aud$run_accession %in% rownames(G)

OUT <- data.frame(run_accession = aud$run_accession, cohort_id = aud$cohort_id,
                  status = aud$status, condition = aud$condition,
                  health_evidence = aud$health_evidence,
                  site = aud$site, site_evidence = aud$site_evidence,
                  grade = aud$grade, age = ag, in_genus_matrix = ing,
                  in_curated_1095 = inc, in_analysed_993 = ina,
                  stringsAsFactors = FALSE)

# The paper's health-evidence classes are in `status`, not `grade`.
HB <- c("healthy_A", "healthy_B")
cand <- OUT$status %in% HB & !OUT$in_curated_1095
say("\nhealthy_A + healthy_B            %d\n", sum(OUT$status %in% HB))
say("of those, in the curated 1,095   %d\n", sum(OUT$status %in% HB & OUT$in_curated_1095))
say("of those, NOT in the 1,095       %d   <- the 91\n", sum(cand))
say("rows in the 1,095 whose status is neither healthy_A nor healthy_B: %d\n",
    sum(OUT$in_curated_1095 & !(OUT$status %in% HB)))

OUT$assembly_removal_reason <- NA_character_
OUT$assembly_removal_reason[cand] <- ifelse(
  !is.finite(OUT$age[cand]),         "no age in the deposited metadata",
  ifelse(OUT$age[cand] <= 0,         "age recorded as zero or negative",
  ifelse(!OUT$in_genus_matrix[cand], "no genus profile after sequence processing",
                                     "UNEXPLAINED by age or genus profile")))
write.table(OUT, "reanalysis/results/s1_rebuild_inputs.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE, na = "")
say("wrote %d rows to s1_rebuild_inputs.tsv\n", nrow(OUT))

say("\n=========================================================\n")
say("WHY THE %d LEFT: FIRST PASS ON AGE AND FEATURES\n\n", sum(cand))
if (any(cand)) {
  rr <- table(OUT$assembly_removal_reason[cand])
  for (q in seq_along(rr)) say("    %-48s %d\n", names(rr)[q], as.integer(rr[q]))
}

say("\n=========================================================\n")
say("EVERY AUDIT FIELD FOR THOSE %d ROWS\n\n", sum(cand))
if (any(cand)) {
  R <- OUT[cand, ]
  say("by cohort and status:\n"); print(table(R$cohort_id, R$status))
  for (col in c("site", "site_evidence", "condition", "health_evidence", "grade",
                "exclusion_reason")) {
    if (!(col %in% colnames(aud))) next
    v <- if (col == "exclusion_reason") aud$exclusion_reason[cand] else R[[col]]
    say("\n%s, among the removed:\n", col)
    tt <- table(ifelse(is.na(v) | v == "", "(blank)", v))
    for (q in seq_along(tt)) say("    %-62s %d\n",
                                 substr(names(tt)[q], 1, 62), as.integer(tt[q]))
    # the same field among the grade-B rows that were KEPT, for contrast
    kv <- if (col == "exclusion_reason")
      aud$exclusion_reason[OUT$status %in% HB & OUT$in_curated_1095] else
      OUT[[col]][OUT$status %in% HB & OUT$in_curated_1095]
    tk <- table(ifelse(is.na(kv) | kv == "", "(blank)", kv))
    say("  same field among the %d KEPT:\n", length(kv))
    for (q in seq_along(tk)) say("    %-62s %d\n",
                                 substr(names(tk)[q], 1, 62), as.integer(tk[q]))
  }
  say("\nGATE: a field whose values differ between the removed and the kept is\n")
  say("the reason. If no field separates them, the analysis-set builder applied\n")
  say("a rule that the audit does not record, and Figure 1's bar label and\n")
  say("Supplementary Table S1 both have to say exactly that instead of\n")
  say("naming a filter we cannot evidence.\n")
}

say("\n=========================================================\n")
say("GRADE-A BASIS COUNTS IN THE CURATED 1,095, AGAINST THE PAPER'S 495/249/50\n\n")
K <- OUT[OUT$in_curated_1095, ]
say("status within the 1,095:\n")
t1 <- table(K$status)
for (q in seq_along(t1)) say("    %-28s %d\n", names(t1)[q], as.integer(t1[q]))
say("\nhealth_evidence within the 1,095, grade A only:\n")
t2 <- table(ifelse(K$health_evidence == "" | is.na(K$health_evidence),
                   "(blank)", K$health_evidence)[K$status == "healthy_A"])
t2 <- sort(t2, decreasing = TRUE)
for (q in seq_along(t2)) say("    %-62s %d\n", substr(names(t2)[q], 1, 62),
                             as.integer(t2[q]))
say("\nper cohort, grade A, for the two studies Table 1 calls source-label only:\n")
for (c0 in c("RELVAS_SPAIN", "RELVAS21_EU", "SPAIN_74796", "PORTUGAL_74247")) {
  n1 <- sum(K$cohort_id == c0)
  if (n1 == 0) next
  say("    %-18s in the 1,095 %3d | in the 993 %3d\n", c0, n1,
      sum(OUT$in_analysed_993 & OUT$cohort_id == c0))
}
say("\n  reading: if the source-label class totals 50 across two studies here,\n")
say("  the manuscript is right and Table 1's field is a per-study summary that\n")
say("  must not be summed. If it totals 67, the manuscript's 50 is wrong and\n")
say("  the grade breakdown sentence has to be recomputed.\n")

say("\nelapsed %.2f minutes\nwrote s1_rebuild_inputs.tsv and s1_rebuild_report.txt\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
