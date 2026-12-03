# --------------------------------------------------------------------------
# Two questions, one cheap pass over the audit table. No modelling.
#
# Q1  Is SOUTHKORE_13236 the control arm of the head-and-neck cancer study?
#     The manuscript reports 168 head-and-neck cancer cases "within one study
#     of 309 samples". SOUTHKORE_13236 contributes 141 analysed samples, and
#     309 - 168 = 141. That arithmetic is suggestive, not evidence, so this
#     checks it directly against the deposited cohort identifiers. It matters
#     because SOUTHKORE_13236 is the single most influential study for the
#     validation gap, and if its controls were recruited in a cancer clinic
#     that is worth one sentence in the Discussion.
#
# Q2  Is the within-study comparison of included controls against excluded
#     cases feasible? Major 5 and Question 7 ask for a comparison that
#     separates an effect of disease exclusion from differences in study
#     selection. That requires studies holding BOTH analysed controls and
#     excluded diseased samples, with enough of each and enough age span.
#     This lists them. If too few qualify, the analysis is not run and the
#     Discussion keeps the hypothesis wording it now has.
#
# Prints only. Writes nothing.
# --------------------------------------------------------------------------
f <- "reanalysis/data/inclusion_audit.tsv"
if (!file.exists(f)) stop("not found: ", f, " -- run from the project root")
a <- read.delim(f, stringsAsFactors = FALSE)
cat("audit rows:", nrow(a), "\ncolumns:", paste(names(a), collapse = ", "), "\n\n")

ccol <- intersect(c("cohort_id", "cohort", "study", "study_id"), names(a))[1]
scol <- intersect(c("status", "health_status", "class"), names(a))[1]
icol <- intersect(c("included", "include", "in_analysis"), names(a))[1]
acol <- intersect(c("age", "age_years", "analysis_age"), names(a))[1]
cat("using columns -> cohort:", ccol, "| status:", scol, "| included:", icol,
    "| age:", acol, "\n\n")

cat("=========================================================\n")
cat("Q1  cohorts whose identifier mentions SOUTHKORE or KOREA\n\n")
hit <- grep("SOUTHKORE|KOREA", a[[ccol]], ignore.case = TRUE)
if (!length(hit)) {
  cat("  none matched; print all cohorts holding 'disease' samples instead\n")
} else {
  print(table(a[[ccol]][hit], a[[scol]][hit]))
}
cat("\n  any cohort with roughly 168 disease samples:\n")
dis <- table(a[[ccol]][a[[scol]] == "disease"])
print(sort(dis[dis >= 100], decreasing = TRUE))

cat("\n=========================================================\n")
cat("Q2  studies holding BOTH analysed controls and excluded cases\n\n")
inc <- if (is.logical(a[[icol]])) a[[icol]] else a[[icol]] %in% c("yes", "TRUE", "true", "1")
ctrl <- inc
case <- a[[scol]] == "disease"
tb <- data.frame(cohort = names(table(a[[ccol]])),
                 controls = as.integer(table(a[[ccol]][ctrl])[names(table(a[[ccol]]))]),
                 cases    = as.integer(table(a[[ccol]][case])[names(table(a[[ccol]]))]),
                 stringsAsFactors = FALSE)
tb[is.na(tb)] <- 0L
both <- tb[tb$controls >= 10 & tb$cases >= 10, ]
both <- both[order(-pmin(both$controls, both$cases)), ]
if (nrow(both) == 0) {
  cat("  no study has at least 10 of each. The within-study comparison is\n")
  cat("  not feasible and Major 5 stays as the hypothesis wording.\n")
} else {
  cat("  studies with at least 10 analysed controls and 10 excluded cases:\n")
  print(both, row.names = FALSE)
  if (!is.na(acol)) {
    cat("\n  age span within those studies (controls and cases pooled):\n")
    for (c0 in both$cohort) {
      i <- a[[ccol]] == c0 & is.finite(suppressWarnings(as.numeric(a[[acol]])))
      v <- suppressWarnings(as.numeric(a[[acol]][i]))
      if (length(v) > 1) cat(sprintf("    %-18s n=%3d  age %.0f to %.0f\n",
                                     c0, sum(i), min(v), max(v)))
    }
  }
  cat(sprintf("\n  %d studies qualify. Three or more with an age span of 15 years\n", nrow(both)))
  cat("  or more makes the comparison worth running; fewer does not.\n")
}
