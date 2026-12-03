# --------------------------------------------------------------------------
# Paper 1, revision round 14: Major 5 from the third review.
#
# The Results currently say, of two genera: "among verified periodontally
# healthy adults, Porphyromonas and Aggregatibacter decreased with age in the
# opposite direction". The reviewer is right that this overstates the
# evidence. Periodontal status is established only for the samples whose
# deposit carries a periodontal index; for the rest, the curated corpus
# establishes an absence of whatever condition each study's health field
# records, which is not periodontal health. A claim about periodontally
# healthy adults can only be made in the subset that supports it.
#
# This script does three things.
#
#   PART 1  Print the evidence vocabulary. The audit table records, per
#           sample, the field that justified its health grade. This lists
#           the distinct values so the periodontal subset is defined from
#           what is actually recorded rather than from an assumption. If no
#           periodontal evidence can be identified, the script says so and
#           the claim must simply be deleted.
#
#   PART 2  Define the periodontal-evidence subset, report its size, studies
#           and age span, and recompute the per-genus meta-analysis within
#           it. Report the estimates for the eleven selected genera, and in
#           particular for Porphyromonas and Aggregatibacter, which are the
#           two the manuscript names.
#
#   PART 3  Tier-specific effect sizes with uncertainty, which the reviewer
#           asks to be shown prominently rather than only as the correlation
#           sensitivity already in Supplementary Table S4. Per-genus pooled
#           estimates and intervals for grade A only, and for A and B
#           together, so the reader can see how much each genus depends on
#           the weaker tier.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Part 2, the two named genera in the periodontal subset:
#     - both retain their direction with intervals excluding zero -> the
#       sentence stands, with the subset named and its size given.
#     - direction retained but intervals include zero -> the sentence is
#       rewritten to say the subset is too small to establish it, and the
#       observation is reported as consistent but unestablished.
#     - fewer than three contributing studies in the subset -> the claim
#       cannot be made at all and the sentence is deleted. This is a real
#       possibility and the paper loses nothing essential: the six
#       reproducible genera do not depend on it.
#
#   Part 3: any genus whose grade-A-only interval includes zero is reported
#   as dependent on the weaker tier, in the Results, by name.
#
# Writes: reanalysis/results/revision14_summary.txt
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision14_summary.txt", split = TRUE)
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
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
AU <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
CU <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
say("audit %d rows | curated %d rows\n", nrow(AU), nrow(CU))
say("audit columns: %s\n\n", paste(names(AU), collapse = ", "))

# ------------------------------------------------------------- PART 1
say("=========================================================\n")
say("PART 1  what the deposits actually record\n\n")
inc <- AU$run_accession %in% CU$run_accession
say("audit rows that are in the curated corpus: %d\n\n", sum(inc))
for (cl in intersect(c("health_evidence","site_evidence","grade","status","condition"), names(AU))) {
  v <- as.character(AU[[cl]][inc]); v[is.na(v) | v == ""] <- "<blank>"
  tb <- sort(table(v), decreasing = TRUE)
  say("--- %s, within the curated corpus (%d distinct) ---\n", cl, length(tb))
  for (q in seq_len(min(25, length(tb))))
    say("    %6d  %s\n", as.integer(tb[q]), substr(names(tb)[q], 1, 100))
  if (length(tb) > 25) say("    ... %d more\n", length(tb) - 25)
  say("\n")
}

# periodontal evidence, identified from the recorded justification
pcol <- intersect(c("health_evidence","condition","site_evidence"), names(AU))
perio <- rep(FALSE, nrow(AU))
for (cl in pcol)
  perio <- perio | grepl("periodont|CPI|CAL|BOP|pocket|gingiv|PPD|PI\\b|bleeding",
                         as.character(AU[[cl]]), ignore.case = TRUE)
say("curated samples whose recorded evidence mentions a periodontal measure: %d\n",
    sum(perio & inc))
perio_runs <- AU$run_accession[perio & inc]
if (length(perio_runs) < 30) {
  say("\n  Fewer than 30 such samples. The claim about periodontally healthy\n")
  say("  adults cannot be supported and the sentence must be deleted from the\n")
  say("  Results. Printing the per-study breakdown anyway for the record.\n")
}
if (length(perio_runs)) {
  j <- match(perio_runs, AU$run_accession)
  tb <- sort(table(AU$cohort_id[j]), decreasing = TRUE)
  say("\n  by study:\n")
  for (q in seq_along(tb)) say("    %-20s %4d\n", names(tb)[q], as.integer(tb[q]))
}

# ---- shared machinery, from step9 -------------------------------------
build <- function(runs) {
  d <- data.frame(run = runs, stringsAsFactors = FALSE)
  j <- match(d$run, CU$run_accession)
  d$age <- suppressWarnings(as.numeric(CU$age[j])); d$cohort <- CU$cohort_id[j]
  d <- d[!is.na(d$age) & d$age > 0 & !is.na(d$cohort) & d$run %in% rownames(G), , drop=FALSE]
  d <- d[!duplicated(d$run), , drop=FALSE]
  if (!nrow(d)) return(NULL)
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
per_genus <- function(P, genera) {
  if (is.null(P)) return(NULL)
  ch <- unique(P$d$cohort)
  ch <- ch[vapply(ch, function(c0) { i <- P$d$cohort==c0
    sum(i) >= MIN_ASSOC_N && diff(range(P$d$age[i])) >= MIN_ASSOC_SPAN }, logical(1))]
  if (length(ch) < 3) return(list(k_studies=length(ch), tab=NULL))
  gs <- intersect(genera, colnames(P$Z))
  out <- do.call(rbind, lapply(gs, function(g) {
    rr <- vapply(ch, function(c0) { i <- P$d$cohort==c0
      suppressWarnings(cor(P$Z[i, g], P$d$age[i])) }, numeric(1))
    nn <- vapply(ch, function(c0) sum(P$d$cohort==c0), numeric(1))
    p <- pool1(rr, nn)
    data.frame(genus=g, studies=as.integer(p["k"]), r=round(p["r"],4),
               lo=round(p["lo"],4), hi=round(p["hi"],4),
               excl_zero = !is.na(p["lo"]) && (p["lo"] > 0 || p["hi"] < 0),
               stringsAsFactors=FALSE) }))
  list(k_studies=length(ch), tab=out)
}

# ------------------------------------------------------------- PART 2
say("\n=========================================================\n")
say("PART 2  the eleven selected genera within the periodontal subset\n\n")
PS <- build(perio_runs)
RS <- per_genus(PS, SELECTED)
if (is.null(PS) || is.null(RS$tab)) {
  say("  only %d contributing studies: the subset cannot support a pooled\n",
      if (is.null(RS)) 0 else RS$k_studies)
  say("  estimate. VERDICT: delete the periodontally-healthy sentence.\n")
} else {
  say("  subset: %d samples, %d studies, %d contributing at n>=%d and span>=%d\n",
      nrow(PS$d), length(unique(PS$d$cohort)), RS$k_studies, MIN_ASSOC_N, MIN_ASSOC_SPAN)
  say("  age range %.0f to %.0f\n\n", min(PS$d$age), max(PS$d$age))
  print(RS$tab, row.names = FALSE)
  for (g in c("Porphyromonas","Aggregatibacter")) {
    r <- RS$tab[RS$tab$genus == g, ]
    if (nrow(r)) say("\n  %-16s r = %+.4f [%+.4f, %+.4f]  excludes zero: %s\n",
                     g, r$r, r$lo, r$hi, r$excl_zero)
  }
  say("\n  VERDICT: %s\n", if (all(RS$tab$excl_zero[RS$tab$genus %in% c("Porphyromonas","Aggregatibacter")]))
    "both intervals exclude zero; the sentence stands with the subset named" else
    "at least one interval includes zero; rewrite as consistent but unestablished")
}

# ------------------------------------------------------------- PART 3
say("\n=========================================================\n")
say("PART 3  tier-specific per-genus estimates with intervals\n\n")
gcol <- if ("grade" %in% names(AU)) "grade" else NA
if (is.na(gcol)) say("  no grade column; cannot split by tier\n") else {
  gr <- setNames(as.character(AU$grade), AU$run_accession)
  runs_A  <- CU$run_accession[gr[CU$run_accession] == "A"]
  runs_AB <- CU$run_accession
  for (lab in c("grade A only","grades A and B")) {
    rn <- if (lab == "grade A only") runs_A else runs_AB
    rn <- rn[!is.na(rn)]
    P <- build(rn); R <- per_genus(P, SELECTED)
    say("--- %s: %d samples, %d contributing studies ---\n",
        lab, if (is.null(P)) 0 else nrow(P$d), if (is.null(R)) 0 else R$k_studies)
    if (!is.null(R$tab)) print(R$tab, row.names = FALSE) else say("    too few studies\n")
    say("\n")
  }
  say("  Any genus whose grade-A-only interval includes zero depends on the\n")
  say("  weaker study-level tier and must be named as such in the Results.\n")
}
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units="mins")))
sink()
