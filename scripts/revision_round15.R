# --------------------------------------------------------------------------
# Paper 1, revision round 15: Majors 7 and 9 from the third review.
#
# MAJOR 7. "Genus-level resolution was selected using evaluation cohorts...
# the impact of the resolution choice remains uncertain. Document which
# operations used all samples versus training samples, and report sensitivity
# to selecting feature resolution within training data."
#
# This is the paper's one acknowledged leak. The Methods say so plainly, and
# the fold-wise prevalence refit bounds the FILTER but not the RESOLUTION
# choice. Part A chooses resolution inside each training fold: both a
# genus-level and an amplicon-variant-level model are fitted on the training
# studies only, the one with the better inner cross-validated error is
# selected, and that choice is applied to the held-out study. If the result
# matches the fixed-genus analysis, the leak is bounded and can be reported
# as such. If it does not, the fixed-genus figure is evaluation-informed and
# the paper must say so and report the in-fold figure as primary.
#
# MAJOR 9. "One accession is said to contain separately recruited studies.
# Without a clear cohort definition and overlap audit, readers cannot assess
# selection bias or independence... document checks for participant or
# dataset overlap."
#
# Part B audits overlap three ways: exact duplicate run accessions, exact
# duplicate count profiles across different studies, and near-duplicate
# profiles across studies by correlation. It also reconciles partition.tsv
# at 4,491 rows against the 4,426-sample feature matrix, a 65-row
# discrepancy noticed while searching for the curation comparison and not
# yet explained.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Part A, in-fold resolution selection against the published 13.415:
#     - within 0.5 years -> the resolution leak is bounded; report the
#       in-fold figure alongside and keep the fixed-genus analysis primary,
#       stating that the choice was verified in-fold.
#     - better by more than 0.5 -> the fixed choice was conservative; report
#       both and keep the published figure as primary, since a leak that
#       hurts the model is not a leak that inflates the claim.
#     - worse by more than 0.5 -> the published figure WAS
#       evaluation-informed. The in-fold figure becomes primary and the
#       abstract changes. This is the outcome that would matter and it must
#       be reported if it occurs.
#     - ASV table not found -> Part A cannot run; the Methods must then say
#       the resolution choice remains evaluation-informed and unbounded,
#       which is weaker than the paper currently implies.
#
#   Part B: any cross-study duplicate or near-duplicate pair is reported in
#   the paper by accession, whatever it does to the cohort count.
#
# Writes: reanalysis/results/revision15_summary.txt
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision15_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }
suppressMessages({library(glmnet)})

N_MIN <- 20; SPAN_MIN <- 20
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
CU <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
D  <- data.frame(run = CU$run_accession, age = suppressWarnings(as.numeric(CU$age)),
                 cohort = CU$cohort_id, stringsAsFactors = FALSE)
D  <- D[!is.na(D$age) & D$age > 0 & D$run %in% rownames(G), , drop = FALSE]
D  <- D[!duplicated(D$run), , drop = FALSE]
ag <- tapply(D$age, D$cohort, function(v) diff(range(v))); nn <- table(D$cohort)
EV <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
say("curated %d samples, %d cohorts | evaluable %d\n\n", nrow(D), length(unique(D$cohort)), length(EV))

# ------------------------------------------------------------- PART A
say("=========================================================\n")
say("PART A  choosing feature resolution inside each training fold\n\n")
say("searching for an amplicon-variant-level table...\n")
cands <- c("features/asv_counts.rds","features/seqtab.rds","features/asv_table.rds",
           "features/seqtab_nochim.rds","features/asv_counts_filtered.rds",
           "features/variant_counts.rds")
extra <- list.files("features", pattern="\\.rds$", full.names=TRUE)
cands <- unique(c(cands, extra))
A <- NULL; aname <- NA_character_
for (f in cands) {
  if (!file.exists(f)) next
  obj <- try(readRDS(f), silent = TRUE)
  if (inherits(obj, "try-error") || !is.matrix(obj)) { say("  %-44s not a matrix\n", f); next }
  say("  %-44s %d x %d\n", f, nrow(obj), ncol(obj))
  if (ncol(obj) > 2000 && length(intersect(rownames(obj), D$run)) > 500) {
    A <- obj; aname <- f
  }
}
if (is.null(A)) {
  say("\n  No amplicon-variant table found with enough features and overlap.\n")
  say("  PART A CANNOT RUN. Consequence for the manuscript: the Methods must\n")
  say("  state that the genus-level resolution choice remains\n")
  say("  evaluation-informed and that its effect is NOT bounded, which is\n")
  say("  weaker than the current wording implies. If an ASV table exists\n")
  say("  elsewhere, tell me the path and I will rerun this part.\n\n")
} else {
  say("\n  using %s (%d variants)\n", aname, ncol(A))
  rownames(A) <- unname(rownames(A))
  keep <- intersect(D$run, rownames(A))
  say("  samples present in both tables: %d of %d\n\n", length(keep), nrow(D))
  dA <- D[D$run %in% keep, , drop = FALSE]
  mk <- function(tab, rows) {
    M <- tab[rows, , drop = FALSE]
    K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
    clr(M[, K, drop = FALSE])
  }
  res <- data.frame()
  for (f in intersect(EV, unique(dA$cohort))) {
    te <- which(dA$cohort == f); tr <- which(dA$cohort != f)
    if (length(te) < N_MIN) next
    # both feature spaces built from TRAINING rows only
    inner <- FF(length(tr))
    pick <- c(genus = NA_real_, asv = NA_real_)
    fits <- list()
    for (sp in c("genus","asv")) {
      tab <- if (sp == "genus") G else A
      Xtr <- mk(tab, dA$run[tr])
      cv  <- cv.glmnet(Xtr, dA$age[tr], alpha = 0.5, foldid = inner, standardize = TRUE)
      pick[sp] <- min(cv$cvm)
      fits[[sp]] <- list(cv = cv, K = colnames(Xtr), tab = tab)
    }
    chosen <- names(pick)[which.min(pick)]
    fo <- fits[[chosen]]
    Mte <- fo$tab[dA$run[te], fo$K, drop = FALSE]
    p <- as.numeric(predict(fo$cv, clr(Mte), s = "lambda.min"))
    res <- rbind(res, data.frame(study = f, n = length(te), chosen = chosen,
      cvm_genus = round(pick["genus"],1), cvm_asv = round(pick["asv"],1),
      mae = round(mean(abs(p - dA$age[te])), 3),
      r = round(suppressWarnings(cor(p, dA$age[te])), 3), stringsAsFactors = FALSE))
    say("    %-20s n=%4d  chose %-5s  MAE %6.3f\n", f, length(te), chosen,
        mean(abs(p - dA$age[te])))
  }
  if (nrow(res)) {
    sw <- weighted.mean(res$mae, res$n)
    say("\n  in-fold resolution selection: MAE sample-weighted %.3f, study-weighted %.3f\n",
        sw, mean(res$mae))
    say("  published fixed-genus figure : 13.415\n")
    say("  difference                   : %+.3f years\n", sw - 13.415)
    say("  folds choosing genus: %d of %d\n", sum(res$chosen=="genus"), nrow(res))
    say("\n  VERDICT: %s\n", if (abs(sw - 13.415) < 0.5)
      "within 0.5 y; the resolution leak is bounded" else if (sw < 13.415)
      "in-fold is BETTER by >0.5 y; the fixed choice was conservative" else
      "in-fold is WORSE by >0.5 y; the published figure was evaluation-informed and must be replaced")
    print(res, row.names = FALSE)
  }
}

# ------------------------------------------------------------- PART B
say("\n=========================================================\n")
say("PART B  overlap and independence audit\n\n")
say("1. duplicate run accessions within the curated corpus\n")
dup <- CU$run_accession[duplicated(CU$run_accession)]
say("   %d\n\n", length(dup))

say("2. exact duplicate count profiles ACROSS different studies\n")
sub <- G[D$run, , drop = FALSE]
h <- apply(sub, 1, function(v) paste(v, collapse = ","))
tb <- table(h); rep_h <- names(tb)[tb > 1]
cross <- 0
for (hh in rep_h) {
  rr <- names(h)[h == hh]
  cs <- unique(D$cohort[match(rr, D$run)])
  if (length(cs) > 1) {
    cross <- cross + 1
    say("   IDENTICAL across studies: %s  (%s)\n", paste(rr, collapse=", "), paste(cs, collapse=" / "))
  }
}
say("   identical profiles found in >1 study: %d\n", cross)
say("   identical profiles within one study: %d\n\n", length(rep_h) - cross)

say("3. near-duplicate profiles across studies (CLR correlation > 0.99)\n")
K <- setdiff(colnames(sub)[colMeans(sub > 0) > 0.10], CT)
Z <- clr(sub[, K, drop = FALSE])
CO <- suppressWarnings(cor(t(Z)))
diag(CO) <- NA
flag <- 0
idx <- which(CO > 0.99, arr.ind = TRUE)
if (length(idx)) {
  idx <- idx[idx[,1] < idx[,2], , drop = FALSE]
  for (q in seq_len(nrow(idx))) {
    a <- rownames(Z)[idx[q,1]]; b <- rownames(Z)[idx[q,2]]
    ca <- D$cohort[D$run == a]; cb <- D$cohort[D$run == b]
    if (length(ca) && length(cb) && ca != cb) {
      flag <- flag + 1
      if (flag <= 20) say("   %s (%s) ~ %s (%s)  r=%.4f\n", a, ca, b, cb, CO[idx[q,1], idx[q,2]])
    }
  }
}
say("   cross-study near-duplicate pairs: %d\n\n", flag)

say("4. reconciling partition.tsv against the feature matrix\n")
if (file.exists("metadata/partition.tsv") || file.exists("partition.tsv")) {
  pf <- if (file.exists("metadata/partition.tsv")) "metadata/partition.tsv" else "partition.tsv"
  PT <- read.delim(pf, stringsAsFactors = FALSE)
  say("   %s: %d rows, columns %s\n", pf, nrow(PT), paste(names(PT), collapse=", "))
  kc <- intersect(c("run_accession","run","Run"), names(PT))[1]
  if (!is.na(kc)) {
    say("   in partition but not in the feature matrix: %d\n", sum(!PT[[kc]] %in% rownames(G)))
    say("   in the feature matrix but not in partition: %d\n", sum(!rownames(G) %in% PT[[kc]]))
    say("   duplicated accessions in partition: %d\n", sum(duplicated(PT[[kc]])))
    ex <- PT[[kc]][!PT[[kc]] %in% rownames(G)]
    if (length(ex)) say("   first few absent: %s\n", paste(utils::head(ex, 8), collapse=", "))
  }
} else say("   partition.tsv not found at the expected paths\n")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units="mins")))
sink()
