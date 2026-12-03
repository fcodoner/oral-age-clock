# --------------------------------------------------------------------------
# Paper 1, revision round 12: Major 6 from the third review.
#
# The objection is narrow and correct. The curation claim rests on a paired
# Wilcoxon test across 110 genera, treating each genus as an independent
# observation. Genera in a compositional dataset are not independent: a
# centred log-ratio transform makes every genus a function of every other,
# and the per-genus pooled correlations share the same studies. So the
# reported P of 0.0021 and the sign-test P of 9.8e-5 are not valid
# inferential statements, whatever the ratio of 1.27 is worth descriptively.
#
# The fix the reviewer asks for is to make the STUDY the inferential unit.
# This script does that: it resamples studies with replacement and recomputes
# the entire statistic inside each resample, so the interval reflects
# between-study variability rather than between-genus variability.
#
# STEP 0 IS A REPRODUCTION CHECK, AND THE SCRIPT STOPS IF IT FAILS.
# The published figures are a mean absolute pooled correlation of 0.0528 in
# the curated corpus against 0.0417 in precision-matched subsamples of the
# uncurated corpus, across 110 genera estimable in both, a ratio of 1.27.
# Reproducing those requires knowing exactly which samples formed the
# uncurated comparison set, which is the set a previous partition of this
# corpus labelled healthy, numbering 3,671. That membership is not in the
# audit table, whose status column was produced by the NEW curation. So the
# script searches the project for a file that can reconstruct it, prints
# every candidate and the count it yields, and proceeds only if one gives
# 3,671 and reproduces the published statistic to within rounding.
#
# If nothing reproduces it, the script stops and says so. Do not let it
# guess: a bootstrap built on the wrong comparison set would give a
# confident interval around the wrong number. In that case send me the
# script that produced the 0.0528 and 0.0417 figures and I will adapt this
# one to its definitions.
#
# PRE-STATED READING, fixed before this runs.
#   - study-level interval for the ratio excludes 1.0  -> the curation
#     association survives a valid inferential unit. The paper reports the
#     ratio with this interval and drops both genus-level P values.
#   - interval includes 1.0 -> the association does not survive. The ratio
#     becomes a descriptive statement about these two corpora with no P
#     value attached, the Results say so plainly, and the Discussion drops
#     any suggestion that curation strengthens associations beyond chance.
#     This is a real possible outcome and the paper can carry it: the
#     curation argument rests on the auditable exclusions, not on this ratio.
#
# Writes: reanalysis/results/revision12_summary.txt
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision12_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }

TARGET_N      <- 3671
TARGET_CUR    <- 0.0528
TARGET_UNCUR  <- 0.0417
NSUB          <- 200     # precision-matched subsamples, as published
NBOOT         <- 2000    # study-level bootstrap replicates
MIN_ASSOC_N   <- 15; MIN_ASSOC_SPAN <- 15

clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
cur <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
say("curated set: %d rows\n", nrow(cur))
say("feature matrix: %d samples, %d genera\n\n", nrow(G), ncol(G))

# ---- STEP 0: find the uncurated comparison set -------------------------
say("=========================================================\n")
say("STEP 0  locating the uncurated comparison set (target n = %d)\n\n", TARGET_N)
cands <- character(0)
for (d in c(".", "reanalysis/data", "metadata", "features", "results", "reanalysis/results")) {
  if (dir.exists(d)) cands <- c(cands, list.files(d, pattern="\\.tsv$|\\.csv$", full.names=TRUE))
}
cands <- unique(cands)
found <- NULL
LAND  <- list()
for (f in cands) {
  z <- try(read.delim(f, stringsAsFactors=FALSE, nrows=3, sep=if(grepl("csv$",f)) "," else "\t"),
           silent=TRUE)
  if (inherits(z,"try-error") || !nrow(z)) next
  kcol <- intersect(c("run_accession","run","Run"), names(z))[1]
  if (is.na(kcol)) next
  z <- try(read.delim(f, stringsAsFactors=FALSE, sep=if(grepl("csv$",f)) "," else "\t"), silent=TRUE)
  if (inherits(z,"try-error")) next
  say("  scanning %-44s %5d rows, %2d cols\n", basename(f), nrow(z), ncol(z))
  # any column whose values split the rows into a group of about TARGET_N.
  # Indexed by POSITION, not by name: a name that is "" or NA makes [[ ]] throw.
  for (cl in names(z)) {
    v <- as.character(z[[cl]]); v[is.na(v)] <- "<NA>"; v[v == ""] <- "<blank>"
    tb <- table(v)
    if (length(tb) > 60) next                      # an identifier, not a grouping column
    for (q in seq_along(tb)) {
      cnt <- as.integer(tb[q]); lv <- names(tb)[q]
      if (!is.na(cnt) && abs(cnt - TARGET_N) <= 5) {
        say("  CANDIDATE  %-46s col '%s' == '%s'  -> n = %d\n", basename(f), cl, lv, cnt)
        if (is.null(found)) found <- list(file=f, col=cl, lv=lv, key=kcol, data=z)
      }
    }
    # record the landscape, so a failed search is still informative
    LAND[[length(LAND)+1]] <- data.frame(
      file=basename(f), col=cl, levels=length(tb),
      biggest=paste(utils::head(sprintf("%s=%d", names(tb), as.integer(tb))[order(-as.integer(tb))], 4),
                    collapse="  "), stringsAsFactors=FALSE)
    if (all(v %in% c("TRUE","FALSE","yes","no","1","0","<NA>","<blank>"))) {
      nt <- sum(v %in% c("TRUE","yes","1"))
      if (abs(nt - TARGET_N) <= 5) {
        say("  CANDIDATE  %-46s col '%s' TRUE      -> n = %d\n", basename(f), cl, nt)
        if (is.null(found)) found <- list(file=f, col=cl, lv="TRUE", key=kcol, data=z)
      }
    }
  }
}
if (is.null(found)) {
  say("\n  NO file yields a group of %d samples.\n\n", TARGET_N)
  say("  Every grouping column found, so the right one can be identified:\n\n")
  if (length(LAND)) {
    LD <- do.call(rbind, LAND)
    LD <- LD[LD$levels <= 12 & LD$levels >= 2, , drop=FALSE]
    LD <- LD[!duplicated(paste(LD$file, LD$col)), , drop=FALSE]
    for (q in seq_len(nrow(LD)))
      say("    %-40s %-22s %2d levels | %s\n",
          LD$file[q], LD$col[q], LD$levels[q], LD$biggest[q])
  }
  say("\n  STOP. Send me this output plus the script that produced the 0.0528\n")
  say("  and 0.0417 figures, and I will adapt the comparison set. Nothing\n")
  say("  below this line ran, so there is no partial result to interpret.\n")
  sink(); quit(save="no")
}
say("\n  using: %s, column '%s' == '%s'\n", found$file, found$col, found$lv)
unc_runs <- found$data[[found$key]][as.character(found$data[[found$col]]) == found$lv]
unc_runs <- intersect(unc_runs, rownames(G))
say("  uncurated samples with features: %d\n", length(unc_runs))

# ---- assemble both corpora ---------------------------------------------
mk <- function(runs) {
  j <- match(runs, sm$run_accession)
  a <- suppressWarnings(as.numeric(sm$age[j]))
  c0 <- sm$cohort_id[j]
  if (all(is.na(c0))) c0 <- sm$study[j]
  ok <- is.finite(a) & a > 0 & !is.na(c0)
  data.frame(run=runs[ok], age=a[ok], cohort=as.character(c0[ok]), stringsAsFactors=FALSE)
}
CU <- mk(intersect(cur$run_accession, rownames(G)))
if (!nrow(CU) || all(is.na(CU$cohort))) {            # fall back to the curated file's own cohort column
  CU <- data.frame(run=cur$run_accession, age=suppressWarnings(as.numeric(cur$age)),
                   cohort=cur$cohort_id, stringsAsFactors=FALSE)
  CU <- CU[is.finite(CU$age) & CU$age>0 & CU$run %in% rownames(G), ]
}
UN <- mk(unc_runs)
say("  curated %d samples / %d studies | uncurated %d samples / %d studies\n\n",
    nrow(CU), length(unique(CU$cohort)), nrow(UN), length(unique(UN$cohort)))

# per-genus pooled correlation with age, studies as the unit
feat <- function(d) {
  M <- G[d$run, , drop=FALSE]
  K <- setdiff(colnames(M)[colMeans(M>0) > 0.10], CT)
  list(X = clr(M[, K, drop=FALSE]), K = K)
}
pooled_abs_r <- function(d, Kuse=NULL) {
  f <- feat(d); X <- f$X
  if (!is.null(Kuse)) { keep <- intersect(colnames(X), Kuse); X <- X[, keep, drop=FALSE] }
  studies <- names(which(table(d$cohort) >= MIN_ASSOC_N))
  studies <- studies[vapply(studies, function(c0)
    diff(range(d$age[d$cohort==c0])) >= MIN_ASSOC_SPAN, logical(1))]
  if (length(studies) < 3) return(list(r=NULL, k=0))
  R <- matrix(NA_real_, length(studies), ncol(X), dimnames=list(studies, colnames(X)))
  for (c0 in studies) {
    i <- d$cohort == c0
    R[c0, ] <- suppressWarnings(as.numeric(cor(X[i, , drop=FALSE], d$age[i])))
  }
  pr <- apply(R, 2, function(v) { v<-v[is.finite(v)]; if (length(v)<3) NA else tanh(mean(atanh(pmin(pmax(v,-.999),.999)))) })
  list(r=pr, k=length(studies))
}
PC <- pooled_abs_r(CU)
say("  curated: %d studies contribute, %d genera estimable\n", PC$k, sum(is.finite(PC$r)))

# precision-matched subsamples of the uncurated corpus
nC <- table(CU$cohort); nC <- sort(as.integer(nC), decreasing=TRUE)
match_draw <- function() {
  studies <- sample(unique(UN$cohort), min(length(unique(UN$cohort)), length(nC)))
  rows <- unlist(lapply(seq_along(studies), function(q) {
    i <- which(UN$cohort == studies[q]); take <- min(length(i), nC[q])
    sample(i, take) }))
  UN[rows, , drop=FALSE]
}
say("  drawing %d precision-matched subsamples...\n", NSUB)
UB <- vector("list", NSUB)
for (b in seq_len(NSUB)) UB[[b]] <- pooled_abs_r(match_draw())$r
common <- Reduce(intersect, c(list(names(PC$r)[is.finite(PC$r)]),
                              lapply(UB, function(v) names(v)[is.finite(v)])))
say("  genera estimable in the curated corpus and every subsample: %d\n\n", length(common))

mC <- mean(abs(PC$r[common]))
mU <- mean(vapply(UB, function(v) mean(abs(v[common])), numeric(1)))
say("  REPRODUCTION CHECK\n")
say("    curated   mean |pooled r| : %.4f   (published %.4f)\n", mC, TARGET_CUR)
say("    uncurated mean |pooled r| : %.4f   (published %.4f)\n", mU, TARGET_UNCUR)
say("    ratio                     : %.3f   (published 1.27)\n", mC/mU)
ok <- abs(mC-TARGET_CUR) < 0.008 && abs(mU-TARGET_UNCUR) < 0.008
say("    reproduced: %s\n", if (ok) "YES" else "NO")
if (!ok) {
  say("\n  STOP. The comparison set does not reproduce the published figures, so a\n")
  say("  bootstrap on it would put a confident interval around the wrong number.\n")
  say("  Send me the script that produced 0.0528 and 0.0417.\n")
  sink(); quit(save="no")
}

# ---- study-level bootstrap ---------------------------------------------
say("\n=========================================================\n")
say("STUDY-LEVEL BOOTSTRAP, %d replicates, studies as the unit\n\n", NBOOT)
cs <- unique(CU$cohort)
rat <- numeric(0)
for (b in seq_len(NBOOT)) {
  s <- sample(cs, length(cs), replace=TRUE)
  d2 <- do.call(rbind, lapply(seq_along(s), function(q) {
    x <- CU[CU$cohort==s[q], , drop=FALSE]; x$cohort <- paste0(x$cohort,"_",q); x }))
  a <- pooled_abs_r(d2)$r
  u <- pooled_abs_r(match_draw())$r
  k <- intersect(names(a)[is.finite(a)], names(u)[is.finite(u)])
  if (length(k) < 30) next
  rat <- c(rat, mean(abs(a[k])) / mean(abs(u[k])))
  if (b %% 500 == 0) say("    %d/%d\n", b, NBOOT)
}
ci <- quantile(rat, c(.025,.975))
say("\n  ratio, curated to precision-matched uncurated\n")
say("    point estimate      : %.3f\n", mC/mU)
say("    bootstrap median    : %.3f\n", median(rat))
say("    95%% interval        : %.3f to %.3f\n", ci[1], ci[2])
say("    replicates used     : %d of %d\n", length(rat), NBOOT)
say("\n  VERDICT (per the rule fixed in the header):\n")
if (ci[1] > 1) {
  say("  Interval excludes 1.0. The association survives a study-level unit.\n")
  say("  Report the ratio with this interval and drop both genus-level P values.\n")
} else {
  say("  Interval includes 1.0. The association does NOT survive a valid unit.\n")
  say("  The ratio becomes descriptive, with no P value, and the Discussion\n")
  say("  must drop any claim that curation strengthens associations beyond chance.\n")
}
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units="mins")))
sink()
