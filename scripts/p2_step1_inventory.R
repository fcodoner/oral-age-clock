# --------------------------------------------------------------------------
# PAPER 2, STEP 1: inventory and case-control set construction
#
# This script fits NOTHING. It reads the corrected health labels produced for
# paper 1 and reports exactly what case-control comparisons the corpus can
# support, then writes one file per comparison.
#
# Why inventory first. In paper 1 I wrote a modelling script before checking
# what the audit's status field actually contained, assumed a single value
# meant "not healthy", and produced results in which seven of thirteen test
# folds were cohorts that should have been excluded entirely. Everything below
# is printed so that the sets can be checked before anything is fitted.
#
# What it looks for:
#   - every value of the audit's status and condition fields, by cohort
#   - disagreements between the original partition's disease label and the
#     audit's condition, which would indicate a mislabelled sample
#   - cohorts holding BOTH cases of a given condition AND controls, which is
#     what a within-study case-control comparison requires
#   - the case-control age gap and depth gap per cohort, because both are
#     known confounders in this corpus
#
# Writes: reanalysis_paper2/results/p2_step1_inventory.txt
#         reanalysis_paper2/data/cc_<condition>.tsv   (one per comparison)
#         reanalysis_paper2/data/cc_summary.tsv
# Runtime: seconds. Nothing is modelled.
# --------------------------------------------------------------------------
dir.create("reanalysis_paper2/data",    showWarnings = FALSE, recursive = TRUE)
dir.create("reanalysis_paper2/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis_paper2/results/p2_step1_inventory.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }

MIN_CASES <- 8      # per cohort, to include that cohort in a comparison
MIN_CTRL  <- 8
MIN_COH   <- 2      # cohorts needed before a comparison is worth building

# --------------------------------------------------------------------------
say("=========================================================\n")
say("PART 1  inputs\n\n")
need <- c("features/genus_counts.rds", "features/sample_metadata.tsv",
          "reanalysis/data/inclusion_audit.tsv")
for (f in need) say("  %-45s %s\n", f, ifelse(file.exists(f), "found", "MISSING"))
if (!all(file.exists(need))) { say("\nStopping: an input is missing.\n"); sink(); quit(status = 1) }

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
au <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
say("\n  genus matrix        %d samples x %d genera\n", nrow(G), ncol(G))
say("  sample metadata     %d rows: %s\n", nrow(sm), paste(names(sm), collapse = ", "))
say("  inclusion audit     %d rows: %s\n", nrow(au), paste(names(au), collapse = ", "))

D <- merge(sm, au[, intersect(c("run_accession","status","condition","health_evidence",
                                "grade","site"), names(au))],
           by = "run_accession", all.x = TRUE)
D <- D[D$run_accession %in% rownames(G), , drop = FALSE]
D$age <- suppressWarnings(as.numeric(D$age))
if (!"bact_depth" %in% names(D)) D$bact_depth <- rowSums(G[D$run_accession, , drop = FALSE])
say("  merged and restricted to the feature matrix: %d samples, %d cohorts\n",
    nrow(D), length(unique(D$cohort_id)))
say("  audit status missing for %d samples\n", sum(is.na(D$status)))

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 2  the status and condition vocabularies\n\n")
say("  status, overall:\n"); print(table(D$status, useNA = "ifany"))
say("\n  the original partition's class against the audit's status:\n")
print(table(partition = D$class, audit = D$status, useNA = "ifany"))
say("\n  conditions recorded for status == 'disease':\n")
dis <- D[!is.na(D$status) & D$status == "disease", , drop = FALSE]
print(sort(table(dis$condition, useNA = "ifany"), decreasing = TRUE))
if ("label" %in% names(D)) {
  say("\n  the original partition's disease label against the audit's condition,\n")
  say("  restricted to samples the audit calls disease (disagreements matter):\n")
  tb <- table(partition_label = dis$label, audit_condition = dis$condition)
  print(tb[rowSums(tb) > 0, colSums(tb) > 0, drop = FALSE])
  say("\n  samples the ORIGINAL partition called disease but the audit does not:\n")
  od <- D[D$class != "train" & (is.na(D$status) | D$status != "disease"), , drop = FALSE]
  if (nrow(od)) print(table(cohort = od$cohort_id, audit_status = od$status)) else
    say("    none\n")
  say("\n  samples the ORIGINAL partition called healthy but the audit calls disease:\n")
  nd <- D[D$class == "train" & !is.na(D$status) & D$status == "disease", , drop = FALSE]
  if (nrow(nd)) print(sort(table(nd$cohort_id), decreasing = TRUE)) else say("    none\n")
}

say("\n=========================================================\n")
say("PART 3  status by cohort, so we can see which hold both arms\n\n")
tt <- table(D$cohort_id, D$status, useNA = "ifany")
tt <- tt[order(-rowSums(tt)), , drop = FALSE]
print(tt)

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 4  candidate case-control comparisons\n")
say("        a cohort qualifies with >= %d cases and >= %d controls of its own\n\n",
    MIN_CASES, MIN_CTRL)
CTRL_ST <- c("healthy", "healthy_B")
is_ctrl <- !is.na(D$status) & D$status %in% CTRL_ST
conds <- sort(unique(dis$condition[!is.na(dis$condition) & dis$condition != ""]))
say("  conditions to consider: %s\n\n", paste(conds, collapse = " | "))

SUM <- list()
for (cd in conds) {
  cas <- !is.na(D$status) & D$status == "disease" & !is.na(D$condition) & D$condition == cd
  coh <- intersect(unique(D$cohort_id[cas]), unique(D$cohort_id[is_ctrl]))
  # vapply, not sapply: sapply over a zero-length vector returns an empty LIST,
  # which cannot be used as a subscript. A condition whose only cohort holds no
  # controls of its own produces exactly that case.
  keep <- if (!length(coh)) character(0) else coh[vapply(coh, function(k)
    sum(cas & D$cohort_id == k) >= MIN_CASES && sum(is_ctrl & D$cohort_id == k) >= MIN_CTRL,
    logical(1))]
  say("  %-34s cases in %2d cohorts | both arms in %2d | qualifying %2d\n",
      cd, length(unique(D$cohort_id[cas])), length(coh), length(keep))
  if (!length(keep)) next
  sel <- (cas | is_ctrl) & D$cohort_id %in% keep
  out <- data.frame(run_accession = D$run_accession[sel], cohort_id = D$cohort_id[sel],
                    arm = ifelse(cas[sel], "case", "control"), condition = cd,
                    age = D$age[sel], sex = D$sex[sel], depth = D$bact_depth[sel],
                    region = D$region[sel], route = D$route[sel],
                    status = D$status[sel], grade = D$grade[sel],
                    health_evidence = D$health_evidence[sel], stringsAsFactors = FALSE)
  fn <- sprintf("reanalysis_paper2/data/cc_%s.tsv",
                gsub("[^A-Za-z0-9]+", "_", tolower(cd)))
  write.table(out, fn, sep = "\t", row.names = FALSE, quote = FALSE)
  for (k in keep) {
    a <- out[out$cohort_id == k, ]
    ca <- a$age[a$arm == "case"]; co <- a$age[a$arm == "control"]
    dc <- a$depth[a$arm == "case"]; dl <- a$depth[a$arm == "control"]
    pw <- tryCatch(suppressWarnings(wilcox.test(ca, co)$p.value), error = function(e) NA)
    pd <- tryCatch(suppressWarnings(wilcox.test(dc, dl)$p.value), error = function(e) NA)
    SUM[[length(SUM) + 1]] <- data.frame(
      condition = cd, cohort = k, n_case = sum(a$arm == "case"),
      n_control = sum(a$arm == "control"),
      age_case = round(mean(ca, na.rm = TRUE), 1), age_control = round(mean(co, na.rm = TRUE), 1),
      age_gap = round(mean(ca, na.rm = TRUE) - mean(co, na.rm = TRUE), 1),
      age_p = signif(pw, 3),
      depth_case = round(median(dc, na.rm = TRUE)), depth_control = round(median(dl, na.rm = TRUE)),
      depth_p = signif(pd, 3),
      region = paste(unique(a$region), collapse = "/"),
      ctrl_grade = paste(unique(a$grade[a$arm == "control"]), collapse = "/"),
      stringsAsFactors = FALSE)
  }
}
if (length(SUM)) {
  S <- do.call(rbind, SUM)
  S <- S[order(S$condition, -S$n_case), ]
  say("\n  per-cohort detail for every qualifying comparison:\n\n")
  print(S, row.names = FALSE)
  write.table(S, "reanalysis_paper2/data/cc_summary.tsv", sep = "\t",
              row.names = FALSE, quote = FALSE)
  say("\n  comparisons with at least %d qualifying cohorts, which is the minimum\n", MIN_COH)
  say("  for a cross-cohort classifier:\n")
  nb <- table(S$condition)
  for (cd in names(nb)) say("    %-34s %d cohorts, %d cases, %d controls  %s\n", cd, nb[[cd]],
      sum(S$n_case[S$condition == cd]), sum(S$n_control[S$condition == cd]),
      ifelse(nb[[cd]] >= MIN_COH, "USABLE", "single cohort only"))
} else say("\n  no qualifying comparison found. Check the condition vocabulary above.\n")

say("\n=========================================================\n")
say("PART 5  what to look at in this output\n\n")
say("  1. In Part 2, any sample the original partition called healthy but the audit\n")
say("     calls disease was a contaminated control in the previous analysis.\n")
say("  2. In Part 4, SOUTHKORE_13236 should now appear as a head-and-neck cancer\n")
say("     cohort. It was absent from the previous analysis because the partition\n")
say("     labelled all 309 of its samples healthy.\n")
say("  3. The age_gap and age_p columns decide how much age matching each cohort\n")
say("     needs. Where the gap exceeds about 10 years, age alone can outperform the\n")
say("     microbiome and the comparison has to be matched before it means anything.\n")
say("  4. ctrl_grade records the evidence grade of each control arm, so a comparison\n")
say("     resting on weak control evidence is visible rather than buried.\n")
say("\nwrote reanalysis_paper2/results/p2_step1_inventory.txt\n")
say("      reanalysis_paper2/data/cc_*.tsv and cc_summary.tsv\n")
sink()
