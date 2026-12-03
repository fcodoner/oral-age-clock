# --------------------------------------------------------------------------
# Two corrections found by reconciling the figures against the manuscript text.
#
# PART 1  Figure 1 is wrong. The script built the cascade from
#         inclusion_audit.tsv, which covers only the 4,426 samples that reached
#         the feature matrix, so the harvest stage was missing and the first two
#         bars were both 4,426. The 5,685 harvested samples live in
#         metadata/FINAL_sample_set_M1.tsv. This rebuilds the figure with every
#         stage, and reconciles the 91 samples that leave between the
#         grade A+B pool (1,186) and the analysed corpus (1,095).
#
# PART 2  The grade-A definition in Methods does not match what was
#         implemented. Table 1 shows grade A spanning three kinds of evidence:
#           (i)   an explicit health field (host_disease=healthy, condition=
#                 healthy, disorder=healthy, Diseased=n, health_status_raw)
#           (ii)  a clinical index (perio__index=No, Periodontal.DX=0,
#                 Global_Grade_0)
#           (iii) a naming convention in a title, alias or isolate field
#                 (sample_title=Control, alias=HC001, alias=H_15, isolate=C001)
#         and, in two studies, no deposited evidence at all: SPAIN_74796 and
#         PORTUGAL_74247 both record "source label, not verifiable from the
#         deposited record" yet are graded A and both serve as test folds.
#
#         A paper arguing that health status must come from deposited
#         per-sample fields cannot rest two of its test folds on a label that
#         is not in the deposit. This runs the primary analysis again without
#         them, and again without the weaker naming-convention tier, so the
#         manuscript can state what the headline figure depends on.
#
# Writes: reanalysis/figures/Fig1_curation_cascade.pdf   (replaced)
#         reanalysis/results/grade_sensitivity.txt
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis/figures", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/grade_sensitivity.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
MM <- 1 / 25.4; W2 <- 183 * MM
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
CT  <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
         "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
         "Burkholderia","Cutibacterium","Escherichia")
N_MIN <- 20; SPAN_MIN <- 20

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
sm <- sm[match(rownames(G), sm$run_accession), ]
aud <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
a0  <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)

HARV <- "metadata/FINAL_sample_set_M1.tsv"
if (file.exists(HARV)) {
  hv <- read.delim(HARV, stringsAsFactors = FALSE, quote = "", comment.char = "")
  n_harv <- nrow(hv); k_harv <- length(unique(hv$cohort_id))
} else { n_harv <- NA; k_harv <- NA
  say("!! %s not found. Figure 1 will be drawn without the harvest stage.\n", HARV) }

# --------------------------------------------------------------------------
say("=========================================================\n")
say("PART 1  the cascade, every stage reconciled\n\n")
tr <- sm$run_accession[sm$class == "train"]
at <- aud[aud$run_accession %in% tr, ]
g  <- function(x) sum(at$status == x)
n_dis <- g("disease"); n_exc <- g("exclude"); n_unr <- g("unresolved")
n_tri <- g("triad");   n_hA  <- g("healthy"); n_hB <- g("healthy_B")
n_mat <- nrow(G); n_tr <- length(tr)
d <- a0; d$age <- suppressWarnings(as.numeric(d$age))
d <- d[!is.na(d$age) & d$age > 0 & d$run_accession %in% rownames(G), ]
d <- d[!duplicated(d$run_accession), ]
n_fin <- nrow(d); k_fin <- length(unique(d$cohort_id))

say("  harvested from the archives          %6s  (%s studies)\n",
    ifelse(is.na(n_harv), "?", format(n_harv, big.mark = ",")), ifelse(is.na(k_harv), "?", k_harv))
say("  in the feature matrix                %6s\n", format(n_mat, big.mark = ","))
say("  labelled healthy by the prior split  %6s\n", format(n_tr, big.mark = ","))
say("    verified diagnosis                 -%5d\n", n_dis)
say("    no per-sample health field         -%5d\n", n_exc)
say("    health status unresolved           -%5d\n", n_unr)
say("    not verifiable (community cohort)  -%5d\n", n_tri)
say("  grade A + grade B pool               %6s   (A %d, B %d)\n",
    format(n_hA + n_hB, big.mark = ","), n_hA, n_hB)
say("  analysed corpus                      %6s  (%d studies)\n",
    format(n_fin, big.mark = ","), k_fin)
say("  reconciling the gap: %d - %d = %d removed at corpus assembly\n",
    n_hA + n_hB, n_fin, n_hA + n_hB - n_fin)
gap <- setdiff(aud$run_accession[aud$status %in% c("healthy", "healthy_B") &
                                 aud$run_accession %in% tr], d$run_accession)
if (length(gap)) {
  say("  reasons for those %d, from the audit's exclusion_reason field:\n", length(gap))
  rs <- aud$exclusion_reason[match(gap, aud$run_accession)]
  rs[is.na(rs) | rs == ""] <- "(blank: age under 18, or absent from the feature matrix)"
  print(sort(table(rs), decreasing = TRUE))
}

pdf("reanalysis/figures/Fig1_curation_cascade.pdf", width = W2, height = 112 * MM)
# Right margin widened from 0.4 to 1.6 lines: pretty() puts a tick at 6,000,
# beyond xlim, and its label was clipped by the device edge.
par(mar = c(3.2, 0.4, 1.6, 1.6), xpd = NA)
PAL <- c(keep = "#d9d9d9", cut = "#c0504d", final = "#1f4e79", n = "#7f7f7f")
lab <- c("Harvested from public archives", "Retained after denoising and depth filtering",
         "Labelled healthy by the previous partition",
         "Verified diagnosis in deposited metadata",
         "Study provides no per-sample health field", "Health status unresolved",
         "Health status not verifiable from the deposit",
         "Excluded at corpus assembly (age, body site, matrix)",
         "Verified healthy adults analysed")
val <- c(n_harv, n_mat, n_tr, -n_dis, -n_exc, -n_unr, -n_tri,
         -(n_hA + n_hB - n_fin), n_fin)
ty  <- c("keep", "keep", "keep", "cut", "cut", "cut", "cut", "cut", "final")
run <- c(n_harv, n_mat, n_tr, n_tr - n_dis, n_tr - n_dis - n_exc,
         n_tr - n_dis - n_exc - n_unr, n_hA + n_hB, n_fin, n_fin)
ok  <- !is.na(val) & !is.na(run)
lab <- lab[ok]; val <- val[ok]; ty <- ty[ok]; run <- run[ok]
top <- max(run, na.rm = TRUE)
ny <- length(lab); yy <- rev(seq_len(ny))
plot(NA, xlim = c(0, top * 1.02), ylim = c(0.4, ny + 0.9), axes = FALSE, xlab = "", ylab = "")
for (i in seq_len(ny)) {
  x0 <- if (ty[i] == "cut") run[i] else 0
  x1 <- if (ty[i] == "cut") run[i - 1] else run[i]
  rect(min(x0, x1), yy[i] - 0.31, max(x0, x1), yy[i] + 0.31, col = PAL[ty[i]], border = NA)
  txt <- if (ty[i] == "cut") sprintf("-%s", format(-val[i], big.mark = ","))
         else format(val[i], big.mark = ",")
  text(max(x0, x1) + top * 0.012, yy[i], txt, adj = 0, cex = 0.72,
       font = if (ty[i] == "final") 2 else 1)
  text(0, yy[i] + 0.52, lab[i], adj = 0, cex = 0.72,
       font = if (ty[i] == "final") 2 else 1)
}
axis(1, at = pretty(c(0, top)), labels = format(pretty(c(0, top)), big.mark = ","),
     cex.axis = 0.7, tcl = -0.25, mgp = c(2, 0.4, 0))
mtext("Salivary 16S rRNA samples", side = 1, line = 1.7, cex = 0.78)
text(top, ny + 0.8, sprintf("%s studies at harvest, %d studies analysed",
     ifelse(is.na(k_harv), "?", k_harv), k_fin), adj = 1, cex = 0.72, font = 3)
dev.off()
say("\n  rewrote reanalysis/figures/Fig1_curation_cascade.pdf\n")

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART 2  what the headline figure depends on\n\n")
prep <- function(dd) {
  dd <- dd[!is.na(dd$age) & dd$age > 0 & dd$run %in% rownames(G), , drop = FALSE]
  dd <- dd[!duplicated(dd$run), , drop = FALSE]
  M <- G[dd$run, , drop = FALSE]
  K <- setdiff(colnames(M)[colMeans(M > 0) > 0.10], CT)
  list(d = dd, X = clr(M[, K, drop = FALSE]), K = K)
}
pool_r <- function(r, n) {
  o <- is.finite(r) & n > 3; r <- r[o]; n <- n[o]; k <- length(r)
  if (k < 3) return(c(k = k, r = NA, lo = NA, hi = NA))
  z <- atanh(pmin(pmax(r, -.999), .999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zr <- sum(w2 * z) / sum(w2); sr <- sqrt(1 / sum(w2))
  c(k = k, r = tanh(zr), lo = tanh(zr - 1.96 * sr), hi = tanh(zr + 1.96 * sr))
}
loco <- function(P, label) {
  dd <- P$d; X <- P$X
  ag <- tapply(dd$age, dd$cohort, function(v) diff(range(v))); nn <- table(dd$cohort)
  ff <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
  if (length(ff) < 3) { say("  %-44s fewer than 3 folds\n", label); return(NULL) }
  R <- list()
  for (f in ff) {
    te <- dd$cohort == f
    cv <- cv.glmnet(X[!te, , drop = FALSE], dd$age[!te], alpha = .5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    p <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min")); a <- dd$age[te]
    R[[f]] <- c(n = sum(te), r = suppressWarnings(cor(p, a)), MAE = mean(abs(p - a)),
                nullMAE = mean(abs(a - mean(dd$age[!te]))))
  }
  E <- as.data.frame(do.call(rbind, R)); pr <- pool_r(E$r, E$n)
  say("  %-44s %2d folds %4d samples | MAE %6.3f (null %6.3f) | r %.3f [%.3f, %.3f] med %.3f\n",
      label, length(ff), sum(E$n), weighted.mean(E$MAE, E$n),
      weighted.mean(E$nullMAE, E$n), pr["r"], pr["lo"], pr["hi"], median(E$r, na.rm = TRUE))
  invisible(list(per = E, pooled = pr, folds = ff))
}

base <- data.frame(run = d$run_accession, age = d$age, cohort = d$cohort_id,
                   stringsAsFactors = FALSE)
NOEV  <- c("SPAIN_74796", "PORTUGAL_74247")                     # no deposited evidence
NAMED <- c("SOUTHKORE_13236", "JAPAN_10651", "TAIWAN_39064",
           "LINDHEIM16_EU", "TIAN17_US", "WOLF17_EU")           # naming-convention tier
say("  studies with no deposited health evidence : %s (%d samples)\n",
    paste(NOEV, collapse = ", "), sum(base$cohort %in% NOEV))
say("  studies graded on a naming convention     : %s (%d samples)\n\n",
    paste(NAMED, collapse = ", "), sum(base$cohort %in% NAMED))

A <- loco(prep(base), "as reported (all grade A and B)")
B <- loco(prep(base[!base$cohort %in% NOEV, ]), "excluding the two with no deposited evidence")
C <- loco(prep(base[!base$cohort %in% NAMED, ]), "excluding the naming-convention tier")
D <- loco(prep(base[!base$cohort %in% c(NOEV, NAMED), ]), "excluding both")

if (!is.null(A) && !is.null(B))
  say("\n  change from dropping the two unverifiable studies: pooled r %+.3f\n",
      B$pooled["r"] - A$pooled["r"])
if (!is.null(A) && !is.null(C))
  say("  change from dropping the naming-convention tier  : pooled r %+.3f\n",
      C$pooled["r"] - A$pooled["r"])
if (!is.null(A) && !is.null(D))
  say("  change from dropping both                        : pooled r %+.3f\n",
      D$pooled["r"] - A$pooled["r"])
say("\n  If the headline survives all three, the manuscript reports the primary\n")
say("  analysis on grade A and B and cites this as a sensitivity analysis. If it\n")
say("  does not, the primary analysis must exclude the affected studies.\n")

saveRDS(list(all = A, no_unverifiable = B, no_named = C, neither = D),
        "reanalysis/results/grade_sensitivity.rds")
say("\nwrote reanalysis/results/grade_sensitivity.txt and .rds\n")
sink()
