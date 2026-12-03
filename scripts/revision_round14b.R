# --------------------------------------------------------------------------
# Paper 1, revision round 14b: correcting round 14's periodontal subset.
#
# Round 14 defined the subset with a case-insensitive search for, among
# others, "CAL", across health_evidence AND site_evidence. Two faults:
#
#   1. "CAL" with ignore.case matches "lo-CAL-_scale", so every sample whose
#      site_evidence contains env_local_scale was swept in. That alone
#      accounts for SOUTHKORE_13236 (141) and JAPAN_17623 (108).
#   2. site_evidence records what the sample material was, not the
#      participant's health, so it should never have been searched for
#      evidence of periodontal status.
#
# The reported 433 samples across 7 studies is therefore wrong. This defines
# the subset from explicit periodontal field names in the health evidence
# only, with case-sensitive acronyms and word boundaries, and prints every
# matched string with its study so the definition is auditable rather than
# asserted.
#
# Round 14's Part 3 is unaffected: it split by the grade column, not by this
# pattern, and its result stands. Not repeated here.
#
# PRE-STATED READING, unchanged from round 14:
#   - fewer than three contributing studies in the corrected subset -> the
#     periodontally-healthy sentence is deleted from the Results.
#   - three or more, and both named genera exclude zero -> the sentence
#     stands with the corrected subset size.
#   - three or more, either interval includes zero -> rewritten as
#     consistent but unestablished.
# Round 14 already failed the third branch on an over-inclusive subset, so a
# smaller, cleaner subset is not expected to rescue it.
#
# Writes: reanalysis/results/revision14b_summary.txt
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision14b_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }

MIN_ASSOC_N <- 15; MIN_ASSOC_SPAN <- 15
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
SELECTED <- c("Alloprevotella","Peptococcus","Bacteroidetes_[G-5]","Porphyromonas",
              "Slackia","Peptostreptococcus","Aggregatibacter","Haemophilus",
              "Peptostreptococcaceae_[XI][G-7]","Bifidobacterium","Lautropia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
AU <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
CU <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
inc <- AU$run_accession %in% CU$run_accession
say("curated rows in the audit: %d\n\n", sum(inc))

# ---- a defensible definition, from the health evidence only -------------
# case-insensitive only for words that cannot collide; acronyms are
# case-sensitive and bounded so they cannot match inside other tokens.
ci_pat <- "periodont|gingiv|pocket depth|bleeding on probing|plaque index"
cs_pat <- "\\bCPITN\\b|\\bCPI\\b|\\bPPD\\b|\\bBOP\\b|\\bCAL\\b|\\bGI\\b|\\bPI\\b|perio__index"
he <- as.character(AU$health_evidence); he[is.na(he)] <- ""
hit <- (grepl(ci_pat, he, ignore.case = TRUE) | grepl(cs_pat, he, perl = TRUE)) & inc
say("=========================================================\n")
say("MATCHED HEALTH-EVIDENCE STRINGS, with study and count\n\n")
if (!any(hit)) say("  none\n") else {
  tb <- table(paste0(AU$cohort_id[hit], " | ", he[hit]))
  tb <- sort(tb, decreasing = TRUE)
  for (q in seq_along(tb)) say("  %5d  %s\n", as.integer(tb[q]), substr(names(tb)[q], 1, 110))
}
say("\n  total curated samples with explicit periodontal evidence: %d\n", sum(hit))
say("  studies: %d\n", length(unique(AU$cohort_id[hit])))

say("\n=========================================================\n")
say("FOR COMPARISON, what round 14's faulty pattern swept in\n\n")
old <- rep(FALSE, nrow(AU))
for (cl in c("health_evidence","condition","site_evidence"))
  old <- old | grepl("periodont|CPI|CAL|BOP|pocket|gingiv|PPD|PI\\b|bleeding",
                     as.character(AU[[cl]]), ignore.case = TRUE)
old <- old & inc
say("  round 14 subset: %d samples. Corrected: %d. False positives: %d\n",
    sum(old), sum(hit), sum(old & !hit))
fp <- sort(table(AU$cohort_id[old & !hit]), decreasing = TRUE)
if (length(fp)) { say("\n  falsely included, by study:\n")
  for (q in seq_along(fp)) say("    %-20s %4d\n", names(fp)[q], as.integer(fp[q])) }

# ---- can a pooled estimate be formed at all? ---------------------------
build <- function(runs) {
  d <- data.frame(run = runs, stringsAsFactors = FALSE)
  j <- match(d$run, CU$run_accession)
  d$age <- suppressWarnings(as.numeric(CU$age[j])); d$cohort <- CU$cohort_id[j]
  d <- d[!is.na(d$age) & d$age > 0 & !is.na(d$cohort) & d$run %in% rownames(G), , drop=FALSE]
  d <- d[!duplicated(d$run), , drop=FALSE]
  if (nrow(d) < 10) return(NULL)
  M <- G[d$run, , drop=FALSE]
  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  X <- clr(M[, K, drop=FALSE]); Z <- X
  for (c0 in unique(d$cohort)) {
    i <- d$cohort == c0
    if (sum(i) < 2) { Z[i, ] <- 0; next }
    s <- apply(X[i, , drop=FALSE], 2, sd); m <- colMeans(X[i, , drop=FALSE])
    Zi <- sweep(sweep(X[i, , drop=FALSE], 2, m, "-"), 2, ifelse(s > 0, s, 1), "/")
    Zi[, s == 0] <- 0; Z[i, ] <- Zi
  }
  Z[!is.finite(Z)] <- 0
  list(d = d, Z = Z, K = K)
}
pool1 <- function(rr, nn) {
  ok <- is.finite(rr) & nn > 3; rr <- rr[ok]; nn <- nn[ok]; k <- length(rr)
  if (k < 3) return(c(k=k, r=NA, lo=NA, hi=NA))
  z <- atanh(pmin(pmax(rr,-.999),.999)); v <- 1/(nn-3)
  w <- 1/v; sw <- sum(w); zf <- sum(w*z)/sw
  Q <- sum(w*(z-zf)^2); cc <- sw - sum(w^2)/sw
  t2 <- if (cc > 0) max(0,(Q-(k-1))/cc) else 0
  w2 <- 1/(v+t2); zr <- sum(w2*z)/sum(w2); sr <- sqrt(1/sum(w2))
  c(k=k, r=tanh(zr), lo=tanh(zr-1.96*sr), hi=tanh(zr+1.96*sr))
}

say("\n=========================================================\n")
say("PER-STUDY DETAIL OF THE CORRECTED SUBSET\n\n")
P <- build(AU$run_accession[hit])
if (is.null(P)) {
  say("  fewer than 10 usable samples. VERDICT: delete the sentence.\n")
} else {
  tb <- table(P$d$cohort)
  for (c0 in names(tb)) {
    i <- P$d$cohort == c0
    say("  %-20s n=%4d  age %.0f to %.0f  span %2.0f  %s\n", c0, sum(i),
        min(P$d$age[i]), max(P$d$age[i]), diff(range(P$d$age[i])),
        if (sum(i) >= MIN_ASSOC_N && diff(range(P$d$age[i])) >= MIN_ASSOC_SPAN)
          "CONTRIBUTES" else "below threshold")
  }
  ch <- unique(P$d$cohort)
  ch <- ch[vapply(ch, function(c0) { i <- P$d$cohort==c0
    sum(i) >= MIN_ASSOC_N && diff(range(P$d$age[i])) >= MIN_ASSOC_SPAN }, logical(1))]
  say("\n  contributing studies: %d of %d\n", length(ch), length(tb))
  if (length(ch) < 3) {
    say("\n  VERDICT: fewer than three contributing studies, so no pooled estimate\n")
    say("  can be formed. The periodontally-healthy sentence must be DELETED from\n")
    say("  the Results. The six reproducible genera do not depend on it.\n")
  } else {
    gs <- intersect(SELECTED, colnames(P$Z))
    out <- do.call(rbind, lapply(gs, function(g) {
      rr <- vapply(ch, function(c0) { i <- P$d$cohort==c0
        suppressWarnings(cor(P$Z[i, g], P$d$age[i])) }, numeric(1))
      nn <- vapply(ch, function(c0) sum(P$d$cohort==c0), numeric(1))
      p <- pool1(rr, nn)
      data.frame(genus=g, studies=as.integer(p["k"]), r=round(p["r"],4),
                 lo=round(p["lo"],4), hi=round(p["hi"],4),
                 excl_zero=!is.na(p["lo"]) && (p["lo"]>0 || p["hi"]<0),
                 stringsAsFactors=FALSE) }))
    say("\n")
    print(out, row.names = FALSE)
    two <- out[out$genus %in% c("Porphyromonas","Aggregatibacter"), ]
    say("\n  VERDICT: %s\n", if (nrow(two) == 2 && all(two$excl_zero))
      "both named genera exclude zero; the sentence stands with n stated" else
      "at least one named genus includes zero; the sentence is deleted or rewritten as unestablished")
  }
}
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units="mins")))
sink()
