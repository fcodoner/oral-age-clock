# --------------------------------------------------------------------------
# Paper 1, revision round 16: two loose ends from round 15.
#
# PART A. Round 15 found no amplicon-variant table under features/, yet the
# Supplementary Methods report a genus-against-ASV comparison (median
# within-cohort correlation 0.319 against 0.165, ASV worse in five of six
# held-out studies). So that data existed. This searches the whole project
# for it: any .rds holding a wide matrix, any seqtab, and any per-group
# DADA2 output. If it is found, Major 7's in-fold resolution test can run.
# If it is genuinely gone, the Methods must say the resolution choice is
# evaluation-informed and unbounded, and that is the honest end of it.
#
# PART B. Round 15 found six cross-study near-duplicate pairs between
# KUMPITSCH20_EU and WOLF17_EU at correlations to 0.9995. This matters more
# than an independence footnote:
#
#   WOLF17_EU contributes 10 curated samples, below the 20-sample threshold,
#   so it is never a test fold and sits in EVERY training set.
#   KUMPITSCH20_EU contributes 20 and IS evaluable. So when KUMPITSCH20_EU
#   is held out, six near-identical samples remain in its training set.
#   That is leakage in the leave-one-cohort-out design, and
#   KUMPITSCH20_EU's correlation of 0.609 is among the highest in the
#   corpus, which is what leakage would produce.
#
# Part B first maps the full extent of the overlap at a lower threshold, to
# check no other pair of studies is affected, then refits leave-one-cohort-
# out three ways: as published; with WOLF17_EU merged into KUMPITSCH20_EU as
# one cohort, which is the correct treatment if they share participants; and
# with WOLF17_EU dropped entirely.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Part B, KUMPITSCH20_EU's own fold:
#     - its correlation falls materially (by 0.1 or more) when the duplicates
#       are removed from training -> the published per-study figure for that
#       cohort was inflated by leakage. Report the corrected value, and
#       report the overlap in the Results by accession.
#     - little change -> the overlap is real but did not affect the result,
#       which is still reported as an independence limitation.
#
#   Part B, the corpus-level figures:
#     - pooled correlation or MAE shifts by more than 0.02 / 0.3 years under
#       either correction -> the corrected analysis becomes primary and the
#       abstract changes.
#     - smaller shifts -> the published figures stand and the overlap is
#       reported as a limitation with its measured effect.
#
#   Either way the six pairs are named in the paper. A reader who finds them
#   independently should not be the first to mention them.
#
# Writes: reanalysis/results/revision16_summary.txt
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision16_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }
suppressMessages({library(glmnet)})

N_MIN <- 20; SPAN_MIN <- 20
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)

# ------------------------------------------------------------- PART A
say("=========================================================\n")
say("PART A  project-wide search for amplicon-variant data\n\n")
rds <- list.files(".", pattern = "\\.rds$|\\.RDS$", recursive = TRUE, full.names = TRUE)
rds <- rds[!grepl("/\\.git/", rds)]
say("  .rds files in the project: %d\n\n", length(rds))
best <- NULL
for (f in rds) {
  sz <- file.info(f)$size
  if (is.na(sz) || sz < 1e5) next
  obj <- try(readRDS(f), silent = TRUE)
  if (inherits(obj, "try-error")) next
  if (is.matrix(obj) && ncol(obj) > 1000) {
    say("  WIDE MATRIX  %-52s %6d x %6d\n", f, nrow(obj), ncol(obj))
    if (is.null(best) || ncol(obj) > ncol(best$m)) best <- list(f=f, m=obj)
  } else if (is.list(obj)) {
    wide <- vapply(obj, function(x) is.matrix(x) && ncol(x) > 1000, logical(1))
    if (any(wide)) say("  LIST WITH WIDE MATRICES  %-40s %d elements, %d wide\n",
                       f, length(obj), sum(wide))
  }
}
others <- list.files(".", pattern="seqtab|asv|ASV|dada", recursive=TRUE, full.names=TRUE)
others <- others[!grepl("/\\.git/|\\.R$|\\.txt$|\\.log$", others)]
if (length(others)) {
  say("\n  files whose name suggests variant-level data:\n")
  for (f in utils::head(others, 25)) say("    %9.0f  %s\n", file.info(f)$size, f)
}
if (is.null(best)) {
  say("\n  CONCLUSION: no variant-level table survives in the project. Major 7's\n")
  say("  in-fold resolution test cannot be run, and the Methods must state that\n")
  say("  the genus-level choice is evaluation-informed with its effect unbounded.\n")
} else {
  say("\n  CANDIDATE FOUND: %s (%d features). Tell me and I will run the in-fold\n", best$f, ncol(best$m))
  say("  resolution test against it.\n")
}

# ------------------------------------------------------------- PART B
say("\n=========================================================\n")
say("PART B  extent of the cross-study overlap, and its effect\n\n")
G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
CU <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
D  <- data.frame(run = CU$run_accession, age = suppressWarnings(as.numeric(CU$age)),
                 cohort = CU$cohort_id, stringsAsFactors = FALSE)
D  <- D[!is.na(D$age) & D$age > 0 & D$run %in% rownames(G), , drop = FALSE]
D  <- D[!duplicated(D$run), , drop = FALSE]
sub <- G[D$run, , drop = FALSE]
K <- setdiff(colnames(sub)[colMeans(sub > 0) > 0.10], CT)
Z <- clr(sub[, K, drop = FALSE])
CO <- suppressWarnings(cor(t(Z))); diag(CO) <- NA

say("1. cross-study pairs by correlation threshold\n")
for (thr in c(0.90, 0.95, 0.97, 0.99, 0.995)) {
  idx <- which(CO > thr, arr.ind = TRUE)
  idx <- idx[idx[,1] < idx[,2], , drop = FALSE]
  n <- 0; prs <- character(0)
  for (q in seq_len(nrow(idx))) {
    ca <- D$cohort[idx[q,1]]; cb <- D$cohort[idx[q,2]]
    if (ca != cb) { n <- n + 1; prs <- c(prs, paste(sort(c(ca,cb)), collapse=" ~ ")) }
  }
  say("   r > %.3f : %4d cross-study pairs", thr, n)
  if (n) { tb <- sort(table(prs), decreasing=TRUE)
    say("  | %s", paste(sprintf("%s (%d)", names(tb), as.integer(tb)), collapse="; ")) }
  say("\n")
}

say("\n2. the KUMPITSCH20_EU / WOLF17_EU pairing in detail\n")
kw <- D[D$cohort %in% c("KUMPITSCH20_EU","WOLF17_EU"), , drop=FALSE]
say("   KUMPITSCH20_EU n=%d  WOLF17_EU n=%d\n",
    sum(kw$cohort=="KUMPITSCH20_EU"), sum(kw$cohort=="WOLF17_EU"))
ki <- which(D$cohort=="KUMPITSCH20_EU"); wi <- which(D$cohort=="WOLF17_EU")
M <- CO[ki, wi, drop=FALSE]; rownames(M) <- D$run[ki]; colnames(M) <- D$run[wi]
say("   best match for each WOLF17_EU sample:\n")
for (q in seq_len(ncol(M))) {
  b <- which.max(M[, q])
  say("     %-12s -> %-12s r=%.4f  ages %2.0f vs %2.0f\n", colnames(M)[q], rownames(M)[b],
      M[b, q], D$age[wi[q]], D$age[ki[b]])
}

# ---- refit three ways --------------------------------------------------
loco_run <- function(d) {
  ag <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  EV <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
  X <- clr(G[d$run, setdiff(colnames(G)[colMeans(G[d$run,] > 0) > 0.10], CT), drop=FALSE])
  r <- mae <- n <- setNames(rep(NA_real_, length(EV)), EV)
  for (f in EV) {
    te <- which(d$cohort == f); tr <- which(d$cohort != f)
    cv <- cv.glmnet(X[tr, , drop=FALSE], d$age[tr], alpha=0.5,
                    foldid=FF(length(tr)), standardize=TRUE)
    p <- as.numeric(predict(cv, X[te, , drop=FALSE], s="lambda.min"))
    r[f] <- suppressWarnings(cor(p, d$age[te])); mae[f] <- mean(abs(p - d$age[te])); n[f] <- length(te)
  }
  ok <- is.finite(r) & n > 3
  z <- atanh(pmin(pmax(r[ok],-.999),.999)); v <- 1/(n[ok]-3)
  w <- 1/v; sw <- sum(w); zf <- sum(w*z)/sw
  Q <- sum(w*(z-zf)^2); cc <- sw - sum(w^2)/sw
  t2 <- if (cc>0) max(0,(Q-(sum(ok)-1))/cc) else 0
  w2 <- 1/(v+t2)
  list(r=r, mae=mae, n=n, pooled=tanh(sum(w2*z)/sum(w2)),
       mae_sample=weighted.mean(mae[ok], n[ok]), mae_study=mean(mae[ok]), folds=sum(ok))
}
say("\n3. leave-one-cohort-out, three treatments of the overlap\n\n")
D2 <- D; D2$cohort[D2$cohort == "WOLF17_EU"] <- "KUMPITSCH20_EU"   # merged
D3 <- D[D$cohort != "WOLF17_EU", , drop=FALSE]                      # dropped
out <- list()
for (lab in c("as published","WOLF17_EU merged into KUMPITSCH20_EU","WOLF17_EU dropped")) {
  dd <- switch(lab, "as published"=D, "WOLF17_EU merged into KUMPITSCH20_EU"=D2, D3)
  L <- loco_run(dd); out[[lab]] <- L
  say("   %-38s folds %2d  MAE %6.3f / %6.3f  pooled r %.4f\n",
      lab, L$folds, L$mae_sample, L$mae_study, L$pooled)
}
say("\n   KUMPITSCH20_EU's own fold\n")
for (lab in names(out)) {
  L <- out[[lab]]
  say("     %-38s r = %+.4f  MAE %6.3f  n=%d\n", lab,
      L$r["KUMPITSCH20_EU"], L$mae["KUMPITSCH20_EU"], L$n["KUMPITSCH20_EU"])
}
dr <- out[["as published"]]$r["KUMPITSCH20_EU"] - out[["WOLF17_EU dropped"]]$r["KUMPITSCH20_EU"]
say("\n   change in that cohort's correlation when the duplicates leave training: %+.4f\n", dr)
say("   VERDICT: %s\n", if (abs(dr) >= 0.1)
  "0.1 or more; that per-study figure was inflated by leakage and must be corrected" else
  "under 0.1; the overlap is real but did not materially affect the result")
pd <- out[["as published"]]$pooled
say("\n   corpus-level shift, pooled r : %+.4f (merged) %+.4f (dropped)\n",
    out[[2]]$pooled - pd, out[[3]]$pooled - pd)
say("   corpus-level shift, MAE      : %+.3f (merged) %+.3f (dropped)\n",
    out[[2]]$mae_sample - out[[1]]$mae_sample, out[[3]]$mae_sample - out[[1]]$mae_sample)
say("   VERDICT: %s\n", if (max(abs(c(out[[2]]$pooled-pd, out[[3]]$pooled-pd))) > 0.02 ||
                            max(abs(c(out[[2]]$mae_sample-out[[1]]$mae_sample,
                                      out[[3]]$mae_sample-out[[1]]$mae_sample))) > 0.3)
  "material; the corrected analysis becomes primary and the abstract changes" else
  "immaterial; published figures stand, overlap reported as a limitation with this effect")
say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units="mins")))
sink()
