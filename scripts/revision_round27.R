# --------------------------------------------------------------------------
# Paper 1, revision round 27: evidence-tier sensitivity on the primary corpus.
#
# WHY THIS EXISTS. Two claims in the manuscript rest on restricting the
# corpus by health-evidence grade, and both are still computed on the old
# corpus: that the model's pooled correlation falls from 0.326 to 0.201 as
# the weaker grades are dropped, and that the taxonomic result does not,
# with every selected genus holding an interval excluding zero on grade A
# alone. Supplementary Table S4 is built from the first and Supplementary
# Table S7 from the second. Neither has been ported, so both are stale, and
# the sentence they support, that health-evidence grade constrains the clock
# more than it constrains the taxonomy, is currently unsupported.
#
# This script reruns both on the deduplicated corpus. It first prints
# whatever grade labels the audit actually carries, rather than assuming the
# two-tier split, so that if finer tiers exist we can see them before
# deciding what the manuscript reports.
#
# PRE-STATED READINGS.
#
#   If the pooled correlation on grade A alone stays within 0.05 of the
#   full-corpus value while the taxonomic result also holds, the contrast
#   the manuscript draws between the two disappears and the sentence is
#   withdrawn. It is only worth saying if the clock really is the more
#   fragile of the two.
#
#   Whatever the grade A genus result gives is what Table S7 reports,
#   including if fewer genera survive than on the full corpus.
#
# Expect 2 to 4 minutes. Writes:
#   reanalysis/results/revision27_summary.txt
#   reanalysis/results/r27_tier_genera.csv
# --------------------------------------------------------------------------

suppressPackageStartupMessages(library(glmnet))
t0 <- Sys.time()
sink("reanalysis/results/revision27_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

N_MIN <- 20L; SPAN_MIN <- 20L; MIN_ASSOC_N <- 15L; MIN_ASSOC_SPAN <- 15L
CT <- c("Variovorax", "Acinetobacter", "Stenotrophomonas", "Pseudomonas", "Ralstonia",
        "Sphingomonas", "Bradyrhizobium", "Methylobacterium", "Delftia", "Comamonas",
        "Burkholderia", "Cutibacterium", "Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
pool_z <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(r = NA_real_, lo = NA_real_, hi = NA_real_, k = k))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zz <- sum(w2 * z) / sum(w2); se <- sqrt(1 / sum(w2))
  c(r = tanh(zz), lo = tanh(zz - 1.96 * se), hi = tanh(zz + 1.96 * se), k = k)
}
pool1 <- function(b, v) {
  ok <- is.finite(b) & is.finite(v) & v > 0; b <- b[ok]; v <- v[ok]; k <- length(b)
  if (k < 3) return(c(beta = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, k = k))
  w <- 1 / v; sw <- sum(w); bf <- sum(w * b) / sw
  Q <- sum(w * (b - bf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); br <- sum(w2 * b) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(beta = br, lo = br - 1.96 * sr, hi = br + 1.96 * sr,
    p = 2 * stats::pnorm(-abs(br / sr)), k = k)
}

R24 <- readRDS("reanalysis/results/r24_corpus.rds")
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
aud <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
d <- R24$CORP[[R24$PRIMARY]]
say("round 27  evidence-tier sensitivity\nstarted %s\ncorpus %s, %d runs\n\n",
    format(t0), R24$PRIMARY, nrow(d))

gcol <- intersect(c("grade", "evidence_grade", "health_grade", "status"), names(aud))
if (!length(gcol)) stop("no grade column in the inclusion audit; columns are: ",
                        paste(names(aud), collapse = ", "))
say("grade column used: %s\n", gcol[1])
d$grade <- aud[[gcol[1]]][match(d$run, aud$run_accession)]
say("grade labels present in the primary corpus:\n")
print(table(d$grade, useNA = "ifany"))
say("\nby cohort:\n")
print(table(d$cohort, d$grade))

# The prevalence filter is derived once, on the whole primary corpus, and then
# held fixed. Deriving it inside each restriction changes the gene set and so
# the multiple-testing denominator, which is why the first run reported 121
# genera here, 125 on grade A and 113 on grade B while round 26 and the
# figures use 120. One basis, or the tables disagree with the figure.
K_FIXED <- setdiff(colnames(G[d$run, , drop = FALSE])[
  colMeans(G[d$run, , drop = FALSE] > 0) > 0.10], CT)
Xof <- function(dd) {
  list(X = clr(G[dd$run, K_FIXED, drop = FALSE]), K = K_FIXED)
}
model_on <- function(dd, label) {
  sp <- tapply(dd$age, dd$cohort, function(v) diff(range(v))); nn <- table(dd$cohort)
  EV <- names(sp)[sp >= SPAN_MIN & nn[names(sp)] >= N_MIN]
  if (length(EV) < 3) { say("  %-28s too few evaluable folds (%d)\n", label, length(EV))
    return(NULL) }
  FX <- Xof(dd)
  per <- do.call(rbind, lapply(EV, function(f) {
    te <- which(dd$cohort == f); tr <- which(dd$cohort != f)
    cv <- cv.glmnet(FX$X[tr, , drop = FALSE], dd$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, FX$X[te, , drop = FALSE], s = "lambda.min"))
    data.frame(n = length(te), mae = mean(abs(p - dd$age[te])),
               r = suppressWarnings(cor(p, dd$age[te])), stringsAsFactors = FALSE)
  }))
  P <- pool_z(per$r, per$n)
  say("  %-28s %4d samples  %2d folds  MAE %.3f  pooled r %.4f [%.3f, %.3f]\n",
      label, nrow(dd), length(EV), weighted.mean(per$mae, per$n),
      P[["r"]], P[["lo"]], P[["hi"]])
  c(r = P[["r"]], lo = P[["lo"]], hi = P[["hi"]], folds = length(EV), n = nrow(dd))
}

say("\n=========================================================\n")
say("PART 1  the model under each restriction\n\n")
TIERS <- list()
TIERS[["all grades, primary"]] <- d
for (g in sort(unique(d$grade[!is.na(d$grade)])))
  TIERS[[paste("grade", g, "only")]] <- d[!is.na(d$grade) & d$grade == g, , drop = FALSE]
MOD <- lapply(names(TIERS), function(nm) model_on(TIERS[[nm]], nm))
names(MOD) <- names(TIERS)

say("\n=========================================================\n")
say("PART 2  the taxonomy under the strictest restriction\n\n")
assoc_on <- function(dd, label) {
  ch <- unique(dd$cohort)
  ch <- ch[vapply(ch, function(c0) { i <- dd$cohort == c0
    sum(i) >= MIN_ASSOC_N && diff(range(dd$age[i])) >= MIN_ASSOC_SPAN }, logical(1))]
  if (length(ch) < 3) { say("  %s: too few studies\n", label); return(NULL) }
  dd <- dd[dd$cohort %in% ch, , drop = FALSE]
  FX <- Xof(dd); K <- FX$K; X <- FX$X
  B <- V <- matrix(NA_real_, length(ch), length(K), dimnames = list(ch, K))
  for (z in seq_along(ch)) {
    i <- which(dd$cohort == ch[z]); a <- dd$age[i]; n <- length(i); sa <- stats::sd(a)
    if (!is.finite(sa) || sa == 0) next
    Zi <- scale(X[i, , drop = FALSE])
    Zi[!is.finite(Zi)] <- 0
    rr <- suppressWarnings(as.numeric(stats::cor(Zi, a))); rr[!is.finite(rr)] <- NA
    B[z, ] <- rr / sa; V[z, ] <- ((1 - rr^2) / (n - 2)) / sa^2
  }
  PO <- t(vapply(seq_along(K), function(j) pool1(B[, j], V[, j]), numeric(5)))
  rownames(PO) <- K
  q <- stats::p.adjust(PO[, "p"], method = "BH")
  say("  %s: %d studies, %d genera tested, %d at a false discovery rate below 5%%\n",
      label, length(ch), length(K), sum(is.finite(q) & q < 0.05))
  data.frame(set = label, genus = K, beta = PO[, "beta"], lo = PO[, "lo"],
             hi = PO[, "hi"], q = q, studies = PO[, "k"], stringsAsFactors = FALSE)
}
A_ALL <- assoc_on(d, "all grades")
TIERGEN <- list()
for (nm in names(TIERS)[-1]) {
  A_T <- assoc_on(TIERS[[nm]], nm)
  if (is.null(A_T)) next
  sel <- A_ALL$genus[is.finite(A_ALL$q) & A_ALL$q < 0.05]
  k <- intersect(sel, A_T$genus)
  keep <- A_T[match(k, A_T$genus), ]
  excl <- is.finite(keep$lo) & (keep$lo > 0 | keep$hi < 0)
  say("    of the %d genera selected on all grades, %d are estimable here and %d keep an interval excluding zero\n",
      length(sel), length(k), sum(excl))
  allo <- keep[keep$genus == "Alloprevotella", , drop = FALSE]
  if (nrow(allo))
    say("    Alloprevotella %.5f [%.5f, %.5f], q %.4f\n", allo$beta, allo$lo, allo$hi, allo$q)
  TIERGEN[[nm]] <- keep
}
if (length(TIERGEN))
  write.csv(do.call(rbind, TIERGEN), "reanalysis/results/r27_tier_genera.csv",
            row.names = FALSE)

say("\n=========================================================\n")
say("reading\n\n")
# Grade labels are whatever the audit carries, so every single-grade tier is
# reported rather than guessing which one is the strict one.
r_all <- MOD[["all grades, primary"]]
if (!is.null(r_all)) {
  say("  pooled r on all grades: %.4f over %d folds\n", r_all[["r"]], as.integer(r_all[["folds"]]))
  for (nm in setdiff(names(MOD), "all grades, primary")) {
    z <- MOD[[nm]]
    if (is.null(z)) { say("  %-22s not evaluable\n", nm); next }
    say("  %-22s %.4f over %2d folds, change %+.4f  -> %s\n", nm, z[["r"]],
        as.integer(z[["folds"]]), z[["r"]] - r_all[["r"]],
        if (abs(z[["r"]] - r_all[["r"]]) < 0.05) "clock holds under this restriction" else
          "clock is materially weaker here")
  }
  say("\n  The manuscript's sentence, that health-evidence grade constrains the clock\n")
  say("  more than the taxonomy, is only worth keeping if a restriction that leaves\n")
  say("  the genus intervals intact moves the pooled correlation by more than 0.05.\n")
}
say("\nelapsed %.1f minutes\nwrote revision27_summary.txt and r27_tier_genera.csv\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
