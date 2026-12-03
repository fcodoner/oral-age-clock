# --------------------------------------------------------------------------
# TRIAD join check. Run this before anything else is built on the file.
#
# The metadata uses participant identifiers of the form PB_001 to PB_470. The
# question is whether those appear anywhere in the deposited record for
# TRIAD_ES, so that the control designation and the periodontal measures can be
# attached to specific sequencing runs. If they do not, the file cannot be used,
# exactly as happened with the Willis deposit.
#
# This reports the match rate against four candidate fields, and writes the
# mapping only if a field matches cleanly. It computes nothing else: no model,
# no corpus change. Those come after the join is confirmed.
#
# Reads : metadata/FINAL_sample_set_M1.tsv   (the harvest, 5,685 rows)
#         reanalysis/data/triad_controls.tsv (the file I prepared from the xlsx)
# Writes: reanalysis/data/triad_join_report.txt
#         reanalysis/data/triad_run_map.tsv  (only on a clean match)
# --------------------------------------------------------------------------
dir.create("reanalysis/data", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/data/triad_join_report.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

H <- "metadata/FINAL_sample_set_M1.tsv"
TF <- "reanalysis/data/triad_controls.tsv"
for (f in c(H, TF)) if (!file.exists(f)) { say("!! missing: %s\n", f); sink(); quit(status = 1) }

hv <- read.delim(H, stringsAsFactors = FALSE, quote = "", comment.char = "")
tc <- read.delim(TF, stringsAsFactors = FALSE)
say("harvest: %d rows, %d columns\n", nrow(hv), ncol(hv))
say("TRIAD metadata: %d rows | controls %d, symptomatic %d, grade-A clean %d\n",
    nrow(tc), sum(tc$triad_group == "control"), sum(tc$triad_group == "symptomatic"),
    sum(tc$triad_grade_A == "yes"))

tr <- hv[hv$cohort_id == "TRIAD_ES", , drop = FALSE]
say("\nTRIAD_ES rows in the harvest: %d\n", nrow(tr))
if (!nrow(tr)) { say("!! no TRIAD_ES rows. Check the cohort_id spelling in the harvest.\n")
                 print(grep("TRIAD|PRJNA1162741|SRP533546", unique(hv$cohort_id),
                            value = TRUE, ignore.case = TRUE)); sink(); quit(status = 1) }

ids <- tc$Seq_ID
say("\n=========================================================\n")
say("match rate of PB_nnn identifiers against candidate fields\n\n")
CAND <- intersect(c("sample_alias", "sample_title", "subject_id", "participant",
                    "run_accession", "sample_accession", "all_attributes"), names(tr))
best <- NULL
for (f in CAND) {
  v <- as.character(tr[[f]]); v[is.na(v)] <- ""
  exact <- sum(ids %in% v)
  # substring match, for fields that embed the identifier in a longer string
  sub <- sum(sapply(ids, function(i)
         any(grepl(paste0("(^|[^A-Za-z0-9])", i, "([^0-9]|$)"), v, perl = TRUE))))
  say("  %-18s exact %3d/%d   embedded %3d/%d\n", f, exact, length(ids), sub, length(ids))
  if (is.null(best) || max(exact, sub) > best$n) best <- list(field = f, n = max(exact, sub),
                                                              exact = exact >= sub)
}
say("\nbest field: %s with %d of %d matched (%s)\n", best$field, best$n, length(ids),
    ifelse(best$exact, "exact", "embedded"))

if (best$n < 0.95 * length(ids)) {
  say("\nMATCH RATE TOO LOW. Do not build on this file.\n")
  say("The identifiers in the metadata are internal participant codes that the\n")
  say("deposit does not carry, which is the same obstacle as the Willis deposit.\n")
  say("The next step would be to ask Dr Malan-Muller for a two-column mapping of\n")
  say("PB_nnn to the ENA run or sample accession, which she can produce without\n")
  say("sharing anything further.\n")
  say("\nFor reference, the first few values of each candidate field:\n")
  for (f in CAND) {
    v <- as.character(tr[[f]]); v <- v[!is.na(v) & v != ""]
    say("  %-18s %s\n", f, paste(substr(head(v, 4), 1, 46), collapse = " | "))
  }
  sink(); quit(status = 0)
}

# --- clean match: write the map
v <- as.character(tr[[best$field]]); v[is.na(v)] <- ""
idx <- if (best$exact) match(ids, v) else
       sapply(ids, function(i) { k <- grep(paste0("(^|[^A-Za-z0-9])", i, "([^0-9]|$)"),
              v, perl = TRUE); if (length(k) == 1) k[1] else NA_integer_ })
map <- data.frame(Seq_ID = ids, run_accession = tr$run_accession[idx],
                  sample_accession = tr$sample_accession[idx],
                  harvest_age = tr$age_years[idx], stringsAsFactors = FALSE)
map <- cbind(map, tc[, c("Age", "Sex", "triad_group", "triad_grade_A",
                         "Periodontitis_current", "SeverePerioCDCAAP",
                         "Gingivitis_current", "IBS_coeliacs_crohn_current",
                         "Psych_meds_current")])
dup <- sum(duplicated(na.omit(map$run_accession)))
say("\nmapped %d of %d | unmapped %d | duplicate run accessions %d\n",
    sum(!is.na(map$run_accession)), nrow(map), sum(is.na(map$run_accession)), dup)

# --- the decisive consistency check: does her age agree with the archive's?
ok <- !is.na(map$run_accession) & !is.na(suppressWarnings(as.numeric(map$harvest_age)))
if (sum(ok) > 10) {
  a1 <- as.numeric(map$Age[ok]); a2 <- as.numeric(map$harvest_age[ok])
  say("\nage agreement on %d mapped samples: identical %d, within 1 year %d, correlation %.4f\n",
      sum(ok), sum(a1 == a2), sum(abs(a1 - a2) <= 1), cor(a1, a2))
  if (cor(a1, a2) < 0.99)
    say("  !! ages disagree. The join is wrong even though the identifiers matched.\n")
  else
    say("  ages agree, so the join is correct and not coincidental.\n")
} else say("\n!! could not compare ages; verify the join by hand before using it.\n")

write.table(map, "reanalysis/data/triad_run_map.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)
say("\nwrote reanalysis/data/triad_run_map.tsv\n")
say("\nIf the ages agree, the next step adds %d grade-A TRIAD controls to the corpus\n",
    sum(map$triad_grade_A == "yes" & !is.na(map$run_accession)))
say("and runs the within-study attenuation and periodontal tests.\n")
sink()
