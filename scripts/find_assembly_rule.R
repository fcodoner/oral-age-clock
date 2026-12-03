# --------------------------------------------------------------------------
# Paper 1: find the rule that removed the 91, and settle the grade-A basis
# counts.
#
# WHERE WE ARE. Export v4 established that the 91 are all status healthy_B,
# that 392 minus 301 equals 91 exactly, and that NOTHING in the inclusion
# audit distinguishes them from the 301 grade-B samples that were kept. Site
# is "ok" for both. Condition is blank for both. health_evidence, grade and
# exclusion_reason carry identical strings for both. Even site_evidence fails
# to separate them: the same four strings appear on both sides, 34 removed
# against 22 kept for one, 32 against 108 for another, 23 against 28, 2
# against 23.
#
# So the audit does not record why they left, and neither age nor the genus
# matrix explains it. The rule lives in whatever script wrote
# reanalysis/data/analysis_set_triad_excluded_AB.tsv. This finds it.
#
# Until it is found, Figure 1's bar for those 91 is labelled "No age or no
# genus profile at corpus assembly", which I inferred from round 24a's
# filters and which the data contradicts. That label cannot be published.
#
# IT ALSO SETTLES A SECOND THING. The manuscript says grade A divides into
# 495 established by a health or disease field or clinical index, 249 by a
# control designation, and 50 across two studies where control status is in
# the source publication but not recoverable from the deposit. Table 1 shows
# that last description against RELVAS_SPAIN (45) and PORTUGAL_74247 (22),
# which is 67. Export v4 gave the deposit-level counts: RELVAS21_EU 17,
# SPAIN_74796 28, PORTUGAL_74247 22. Since 28 + 22 = 50 exactly, and
# 495 + 249 + 50 = 794 exactly, the likely reading is that the 50 is correct
# and that Table 1 over-applies the description to the merged cohort, whose
# other 17 samples have a different basis. v4 could not confirm this because
# it filtered on status "healthy_A" when the audit's value is "healthy". That
# is fixed here. Do not take my arithmetic for it; this prints the counts.
#
# Seconds to run. Reads only. Writes:
#   reanalysis/results/assembly_rule_report.txt
# --------------------------------------------------------------------------

t0 <- Sys.time()
sink("reanalysis/results/assembly_rule_report.txt", split = TRUE)
say <- function(...) cat(sprintf(...))
say("assembly rule and grade-A basis\nstarted %s\n", format(t0))

AUDF <- "reanalysis/data/inclusion_audit.tsv"
SMF  <- "features/sample_metadata.tsv"
CURF <- "reanalysis/data/analysis_set_triad_excluded_AB.tsv"
aud <- read.delim(AUDF, stringsAsFactors = FALSE, check.names = FALSE)
sm  <- read.delim(SMF,  stringsAsFactors = FALSE, check.names = FALSE)
cur <- read.delim(CURF, stringsAsFactors = FALSE, check.names = FALSE)

# ---- 1. which script writes the analysis set -----------------------------
say("\n=========================================================\n")
say("1. SCRIPTS THAT MENTION THE ANALYSIS SET\n\n")
code <- list.files(".", pattern = "\\.(R|r|Rmd|py|sh|ipynb)$",
                   recursive = TRUE, full.names = TRUE)
code <- code[!grepl("(^|/)(\\.git|renv|node_modules)(/|$)", code)]
sz <- file.info(code)$size
code <- code[is.finite(sz) & sz < 5e6]
say("searching %d script files\n\n", length(code))
hits <- 0L
for (f in code) {
  L <- tryCatch(readLines(f, warn = FALSE), error = function(e) character(0))
  k <- grep("analysis_set_triad", L)
  if (!length(k)) next
  hits <- hits + 1L
  say("  %s\n", f)
  for (i in k) say("      line %5d: %s\n", i, substr(trimws(L[i]), 1, 110))
  # a writer is more interesting than a reader
  w <- grep("write\\.(table|csv|delim)|writeLines|fwrite|saveRDS", L)
  near <- w[vapply(w, function(z) any(abs(z - k) <= 12), logical(1))]
  if (length(near)) {
    say("      ---- write calls within 12 lines of a mention ----\n")
    for (i in near) say("      line %5d: %s\n", i, substr(trimws(L[i]), 1, 110))
  }
  say("\n")
}
if (hits == 0L) say("  NO script mentions it. The file may have been written\n  interactively, in which case the rule is not recorded anywhere.\n")

# ---- 2. the grade-A basis counts -----------------------------------------
say("\n=========================================================\n")
say("2. GRADE-A BASIS WITHIN THE CURATED 1,095\n\n")
inc <- aud$run_accession %in% cur$run_accession
A <- aud[inc & aud$status == "healthy", , drop = FALSE]
B <- aud[inc & aud$status == "healthy_B", , drop = FALSE]
say("status healthy (grade A) in the 1,095: %d\n", nrow(A))
say("status healthy_B           in the 1,095: %d\n\n", nrow(B))
say("health_evidence among the grade A, by count:\n")
tA <- sort(table(ifelse(A$health_evidence == "" | is.na(A$health_evidence),
                        "(blank)", A$health_evidence)), decreasing = TRUE)
for (q in seq_along(tA)) say("  %5d  %s\n", as.integer(tA[q]),
                             substr(names(tA)[q], 1, 92))
say("\nthe source-publication class, by cohort:\n")
pat <- "source (label|publication)|not verifiable|not recoverable"
isrc <- grepl(pat, A$health_evidence, ignore.case = TRUE)
say("  rows matching /%s/: %d\n", pat, sum(isrc))
if (any(isrc)) {
  tc <- table(A$cohort_id[isrc])
  for (q in seq_along(tc)) say("    %-18s %d\n", names(tc)[q], as.integer(tc[q]))
  say("  TOTAL %d\n", sum(isrc))
  say("\n  reading: 50 means the manuscript is right and Table 1's per-study\n")
  say("  field over-applies the description to the merged cohort. 67 means the\n")
  say("  manuscript's 495 / 249 / 50 breakdown has to be recomputed.\n")
} else {
  say("  no health_evidence string matches that pattern, so the class is\n")
  say("  defined somewhere other than this column and the breakdown in the\n")
  say("  manuscript cannot be checked from the audit alone.\n")
}

# ---- 3. structure of the 91, in case the rule is inferable ----------------
say("\n=========================================================\n")
say("3. THE 91, BY COHORT, REMOVED AGAINST KEPT\n\n")
ag <- suppressWarnings(as.numeric(sm$age))[match(aud$run_accession, sm$run_accession)]
rm91 <- aud$status == "healthy_B" & !inc
kp   <- aud$status == "healthy_B" & inc
for (c0 in unique(aud$cohort_id[rm91])) {
  r <- sort(aud$run_accession[rm91 & aud$cohort_id == c0])
  k <- sort(aud$run_accession[kp   & aud$cohort_id == c0])
  say("%s: %d removed, %d kept\n", c0, length(r), length(k))
  say("   removed: %s\n", paste(utils::head(r, 12), collapse = " "))
  say("   kept   : %s\n", paste(utils::head(k, 12), collapse = " "))
  ar <- ag[rm91 & aud$cohort_id == c0]; ak <- ag[kp & aud$cohort_id == c0]
  say("   ages removed: n %d, unique %d, range %.0f to %.0f\n",
      length(ar), length(unique(ar)), min(ar, na.rm = TRUE), max(ar, na.rm = TRUE))
  say("   ages kept   : n %d, unique %d, range %.0f to %.0f\n",
      length(ak), length(unique(ak)), min(ak, na.rm = TRUE), max(ak, na.rm = TRUE))
  # if the kept count equals the number of distinct ages, the rule was almost
  # certainly one-sample-per-participant keyed on age
  say("   distinct ages across removed and kept combined: %d; kept: %d  %s\n",
      length(unique(c(ar, ak))), length(k),
      if (length(unique(c(ar, ak))) == length(k))
        "<- kept equals the distinct-age count: a per-participant collapse" else "")
  say("\n")
}
say("GATE: if in every cohort the kept count equals the number of distinct ages\n")
say("across removed and kept, the rule was a one-run-per-participant collapse\n")
say("keyed on age, and Figure 1's bar is a repeated-sampling removal, not an\n")
say("age or feature removal. If not, the writer found in section 1 has to be\n")
say("read directly.\n")

say("\nelapsed %.2f minutes\nwrote assembly_rule_report.txt\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
