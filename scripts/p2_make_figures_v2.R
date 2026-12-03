# --------------------------------------------------------------------------
# PAPER 2 figures 1 to 5 and Table 1, corrected layout
#
# Supersedes p2_make_figures.R and p2_fig5_final.R. Same data, same numbers,
# no model refitted. Every change below is a layout fault found by rendering
# the previous version and measuring the overflow.
#
#  Fig 1a  tallest bar ran past the axis, taking its value label with it.
#          -> explicit ylim with headroom.
#  Fig 1b  the per-bar "n coh" labels collided into an unreadable smear and the
#          OSCC bar ran off the top into the legend.
#          -> ylim headroom, and the count is now printed only on the bars that
#             have more than one cohort. The fill already encodes the rest.
#  Fig 2c  the panel title ran off the right edge of the page.
#          -> split over two shorter lines.
#  Fig 3   "periodontitis" and "oscc" end 0.013 apart and their labels sat on
#          top of each other; "oral lichen planus" ran off the right edge.
#          -> wider device and right margin, and labels are pushed apart
#             vertically by spread() before drawing.
#  Fig 4a  only 9 of the 18 genera were labelled. R's axis() silently drops
#          labels that would overlap, which is a dangerous failure because it
#          looks deliberate.
#          -> labels drawn with text(), which never drops. Also explicit xlim,
#             since the top bar ran past the axis.
#  Fig 4c  the legend covered the data and PORTUGAL_74247 was clipped.
#          -> headroom above 1.0 reserved for a two-column legend, ticks still
#             stop at 1.0.
#  Fig 5a  the sample-size line fell inside the plot box.
#          -> deeper top margin, all four lines placed in it explicitly.
#  Fig 5b  the legend sat on the systemic points and the x-axis title was cut
#          off at the page edge.
#          -> four blank rows reserved above the data for the legend, shorter
#             axis title, smaller tick labels so none are dropped.
#
# Writes the five PDFs and P2_Table1_comparisons.csv to reanalysis_paper2/figures/
# --------------------------------------------------------------------------
dir.create("reanalysis_paper2/figures", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis_paper2/figures/p2_figure_values.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
MM <- 1 / 25.4; W2 <- 183 * MM
PAL <- c(micro = "#1f4e79", age = "#c0504d", depth = "#7f7f7f", grey = "#d9d9d9",
         up = "#c0504d", down = "#1f4e79", acc = "#e8a33d", local = "#1f4e79",
         sys = "#c0504d", reg = "#e8a33d")

rd <- function(p) if (file.exists(p)) readRDS(p) else NULL
S2 <- rd("reanalysis_paper2/results/p2_step2.rds")
S4 <- rd("reanalysis_paper2/results/p2_step4.rds")
S5 <- rd("reanalysis_paper2/results/p2_step5.rds")
CCS <- if (file.exists("reanalysis_paper2/data/cc_summary.tsv"))
  read.delim("reanalysis_paper2/data/cc_summary.tsv", stringsAsFactors = FALSE) else NULL
SPEC <- if (file.exists("reanalysis_paper2/results/p2_step5b_specificity_all.tsv"))
  read.delim("reanalysis_paper2/results/p2_step5b_specificity_all.tsv",
             stringsAsFactors = FALSE) else if (!is.null(S5)) S5$specificity else NULL
AUD <- if (file.exists("reanalysis_paper2/results/p2_step5e_batch_audit.tsv"))
  read.delim("reanalysis_paper2/results/p2_step5e_batch_audit.tsv",
             stringsAsFactors = FALSE) else NULL
BELOW <- c("chronic_tonsillitis", "iga_nephropathy")
say("loaded: step2 %s | step4 %s | step5 %s | cc_summary %s | spec %s | audit %s\n",
    !is.null(S2), !is.null(S4), !is.null(S5), !is.null(CCS), !is.null(SPEC), !is.null(AUD))

roc <- function(s, y) {
  o <- order(s, decreasing = TRUE); y <- y[o]
  list(fpr = c(0, cumsum(y == 0) / max(sum(y == 0), 1), 1),
       tpr = c(0, cumsum(y == 1) / max(sum(y == 1), 1), 1))
}
AUCv <- function(s, y) {
  ok <- is.finite(s); s <- s[ok]; y <- y[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 2 || n0 < 2) return(NA_real_)
  (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
lab <- function(i, line = 3.4) mtext(i, side = 3, line = line, at = par("usr")[1],
                                     cex = 0.95, font = 2, adj = 0)
# Category labels drawn with text() rather than axis(). axis() drops labels that
# would overlap, without warning, which silently removes data from the figure.
rowlab <- function(at, labels, cex = 0.6, pad = 0.015) {
  u <- par("usr")
  text(u[1] - pad * diff(u[1:2]), at, labels, xpd = NA, adj = 1, cex = cex)
}
# Push label positions apart to at least mingap, keeping their centre of mass.
spread <- function(y, mingap) {
  if (length(y) < 2) return(y)
  o <- order(y); ys <- y[o]
  for (i in 2:length(ys)) if (ys[i] - ys[i - 1] < mingap) ys[i] <- ys[i - 1] + mingap
  ys <- ys - (mean(ys) - mean(y))
  out <- numeric(length(y)); out[o] <- ys; out
}
pad_up <- function(v, f = 0.15) max(v, na.rm = TRUE) * (1 + f)

# ==========================================================  FIGURE 1
say("\n--- Figure 1: corpus\n")
au <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
D  <- merge(sm, au[, c("run_accession","status","condition")], by = "run_accession")
rc <- sort(table(D$cohort_id[D$class == "train" & D$status == "disease"]),
           decreasing = TRUE)
say("  reclassified healthy -> disease, by cohort (total %d):\n", sum(rc))
print(rc)

pdf("reanalysis_paper2/figures/P2_Fig1_corpus.pdf", width = W2, height = 92 * MM)
layout(matrix(1:2, nrow = 1), widths = c(1, 1.25))
par(mar = c(7.8, 4.2, 3.4, 0.8), mgp = c(2.6, 0.5, 0), tcl = -0.25,
    cex.axis = 0.68, cex.lab = 0.78)
bp <- barplot(as.numeric(rc), names.arg = names(rc), las = 2, col = PAL["age"],
              border = NA, ylab = "Samples reclassified as cases",
              ylim = c(0, pad_up(as.numeric(rc), 0.20)))
text(bp, as.numeric(rc), as.numeric(rc), cex = 0.62, pos = 3, offset = 0.3)
mtext(sprintf("%d samples recorded as healthy carry a diagnosis", sum(rc)),
      side = 3, line = 0.6, cex = 0.66, adj = 0)
lab("a", 2.0)
if (!is.null(CCS)) {
  nb <- table(CCS$condition); cs <- tapply(CCS$n_case, CCS$condition, sum)
  o <- order(-nb, -cs); nb <- nb[o]; cs <- cs[o]
  par(mar = c(7.8, 4.2, 3.4, 0.8))
  mc <- as.numeric(nb) >= 2
  # The cohort count belongs in the category label, not above the bar. Above the
  # bar, "4 cohorts" on the leftmost bar was clipped by the panel edge and the
  # others collided with their neighbours. Names are shortened so that 22
  # vertical labels fit at a size that keeps them clear of each other.
  nmb <- gsub("Global Grade", "grade", gsub("_", " ", names(cs)))
  nmb <- sub("oral disease, unspecified", "oral disease, unspec.", nmb)
  nmb[mc] <- sprintf("%s (%d)", nmb[mc], as.numeric(nb)[mc])
  bp <- barplot(as.numeric(cs), names.arg = nmb, las = 2, cex.names = 0.54,
                col = ifelse(mc, PAL["micro"], PAL["grey"]),
                border = NA, ylab = "Cases available",
                ylim = c(0, pad_up(as.numeric(cs), 0.26)))
  legend("topright", bty = "n", cex = 0.64, fill = c(PAL["micro"], PAL["grey"]),
         border = NA, legend = c("two or more cohorts: cross-study testable",
                                 "single cohort"))
  lab("b", 2.0)
  say("  conditions with >=2 cohorts: %s\n",
      paste(names(nb)[mc], collapse = ", "))
}
dev.off()

# ==========================================================  FIGURE 2
say("\n--- Figure 2: OSCC\n")
pdf("reanalysis_paper2/figures/P2_Fig2_oscc.pdf", width = W2, height = 82 * MM)
layout(matrix(1:3, nrow = 1), widths = c(1.25, 1, 1))
par(mar = c(3.8, 8.6, 4.4, 0.8), mgp = c(2.4, 0.5, 0), tcl = -0.25,
    cex.axis = 0.7, cex.lab = 0.78)
M <- if (!is.null(S4)) S4$matched else NULL
if (!is.null(M)) {
  M <- M[M$condition %in% c("oscc", "hnscc_external"), ]
  M <- M[order(M$condition != "hnscc_external", M$cohort), ]
  yy <- rev(seq_len(nrow(M)))
  plot(NA, xlim = c(0.2, 1.0), ylim = c(0.4, nrow(M) + 0.9), axes = FALSE,
       xlab = "AUC, age-matched pairs", ylab = "")
  abline(v = 0.5, lty = 2, col = PAL["depth"])
  axis(1, at = seq(0.2, 1, 0.2))
  rowlab(yy, M$cohort, cex = 0.66)
  for (j in seq_len(nrow(M))) {
    segments(M$age_lo[j], yy[j] + 0.16, M$age_hi[j], yy[j] + 0.16, lwd = 1.5,
             col = PAL["age"])
    points(M$age_matched[j], yy[j] + 0.16, pch = 19, cex = 0.8, col = PAL["age"])
    segments(M$lo[j], yy[j] - 0.16, M$hi[j], yy[j] - 0.16, lwd = 1.9, col = PAL["micro"])
    points(M$auc_matched[j], yy[j] - 0.16, pch = 23, bg = PAL["micro"],
           col = "white", cex = 1.1, lwd = 0.7)
  }
  legend("topleft", bty = "n", cex = 0.62, pch = c(23, 19), horiz = TRUE,
         pt.bg = c(PAL["micro"], NA), col = c(PAL["micro"], PAL["age"]),
         legend = c("microbiome", "age only"))
  say("  Fig2a forest rows: %s\n", paste(M$cohort, collapse = ", "))
  print(data.frame(cohort = M$cohort, micro = round(M$auc_matched, 3),
                   lo = round(M$lo, 3), hi = round(M$hi, 3),
                   age = round(M$age_matched, 3)), row.names = FALSE)
} else plot.new()
lab("a", 2.7)
par(mar = c(3.8, 4.0, 4.4, 1.2))
F4 <- if (!is.null(S4)) S4$folds else NULL
ks <- grep("^oscc\\|", names(F4), value = TRUE)
if (length(ks)) {
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "False positive rate",
       ylab = "True positive rate")
  abline(0, 1, lty = 3, col = PAL["depth"])
  cols <- c("#1f4e79", "#2e86c1", "#48c9b0", "#e8a33d")
  for (q in seq_along(ks)) {
    r <- roc(F4[[ks[q]]]$micro, F4[[ks[q]]]$y)
    lines(r$fpr, r$tpr, col = cols[q], lwd = 1.7)
  }
  legend("bottomright", bty = "n", cex = 0.58, lwd = 1.7, col = cols[seq_along(ks)],
         legend = sprintf("%s  %.2f", sub("^oscc\\|", "", ks),
                          vapply(ks, function(k) AUCv(F4[[k]]$micro, F4[[k]]$y), 0)))
  mtext("held-out cohort", side = 3, line = 0.6, cex = 0.66, adj = 0)
}
lab("b", 2.7)
par(mar = c(3.8, 4.0, 4.4, 1.2))
if (!is.null(F4) && "hnscc_external" %in% names(F4)) {
  z <- F4[["hnscc_external"]]
  r1 <- roc(z$micro, z$y); r2 <- roc(z$ageonly, z$y)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "False positive rate",
       ylab = "True positive rate")
  abline(0, 1, lty = 3, col = PAL["depth"])
  lines(r1$fpr, r1$tpr, col = PAL["micro"], lwd = 2.1)
  lines(r2$fpr, r2$tpr, col = PAL["age"], lwd = 1.6)
  legend("bottomright", bty = "n", cex = 0.6, lwd = c(2.1, 1.6),
         col = c(PAL["micro"], PAL["age"]),
         legend = c(sprintf("microbiome %.3f", AUCv(z$micro, z$y)),
                    sprintf("age only %.3f", AUCv(z$ageonly, z$y))))
  # Two short lines. One long line ran off the page in the previous version.
  mtext("external cohort", side = 3, line = 1.3, cex = 0.66, adj = 0)
  mtext(sprintf("SOUTHKORE_13236, %d / %d", sum(z$y == 1), sum(z$y == 0)),
        side = 3, line = 0.5, cex = 0.56, adj = 0, col = PAL["depth"])
  say("  Fig2c external: microbiome %.3f, age %.3f\n",
      AUCv(z$micro, z$y), AUCv(z$ageonly, z$y))
}
lab("c", 2.7)
dev.off()

# ==========================================================  FIGURE 3
say("\n--- Figure 3: validation-design gap\n")
gap <- NULL
if (!is.null(S2)) {
  cw <- function(tag, kind) {
    k <- sprintf("%s_TRUE_%s", tag, kind)
    if (!k %in% names(S2)) return(NA_real_)
    z <- S2[[k]]
    median(if (kind == "within") z$auc_within else z$auc_micro, na.rm = TRUE)
  }
  tags <- c("oscc", "periodontitis", "oral_lichen_planus")
  gap <- data.frame(condition = tags, within = vapply(tags, cw, 0, kind = "within"),
                    cross = vapply(tags, cw, 0, kind = "loco"),
                    stringsAsFactors = FALSE)
  if (!is.null(SPEC) && "hnscc" %in% SPEC$condition && !is.null(S4$matched)) {
    hx <- S4$matched[S4$matched$condition == "hnscc_external", ]
    gap <- rbind(gap, data.frame(condition = "hnscc",
      within = SPEC$auc_micro[SPEC$condition == "hnscc"],
      cross = if (nrow(hx)) hx$auc_unmatched[1] else NA_real_))
  }
  gap <- gap[is.finite(gap$within) & is.finite(gap$cross), ]
  print(gap, row.names = FALSE, digits = 3)
}
pdf("reanalysis_paper2/figures/P2_Fig3_validation_gap.pdf", width = 152 * MM,
    height = 84 * MM)
par(mar = c(3.4, 4.2, 3.0, 11.0), mgp = c(2.5, 0.5, 0), tcl = -0.25,
    cex.axis = 0.72, cex.lab = 0.8, xpd = NA)
if (!is.null(gap) && nrow(gap)) {
  plot(NA, xlim = c(0.85, 2.15), ylim = c(0.45, 1.0), axes = FALSE, xlab = "",
       ylab = "AUC")
  axis(2); axis(1, at = 1:2, lwd = 0, padj = 0.5,
                labels = c("same-study\nvalidation", "cross-study\nvalidation"))
  # Stops short of the label column. abline() under xpd = NA ran the full device
  # width and struck through the lowest label.
  segments(0.85, 0.5, 2.02, 0.5, lty = 2, col = PAL["depth"])
  cols <- c("#1f4e79", "#2e86c1", "#e8a33d", "#c0504d")
  # oscc ends at 0.785 and periodontitis at 0.798. Drawn at their true heights
  # the labels overlap, so label positions are spread while the points are not.
  ly <- spread(gap$cross, 0.032)
  for (j in seq_len(nrow(gap))) {
    segments(1, gap$within[j], 2, gap$cross[j], col = cols[j], lwd = 2)
    points(c(1, 2), c(gap$within[j], gap$cross[j]), pch = 19, cex = 1.1, col = cols[j])
    if (abs(ly[j] - gap$cross[j]) > 0.004)
      segments(2.02, gap$cross[j], 2.07, ly[j], col = cols[j], lwd = 0.6)
    text(2.09, ly[j], sprintf("%s  %+.3f", gsub("_", " ", gap$condition[j]),
         gap$cross[j] - gap$within[j]), adj = 0, cex = 0.64, col = cols[j])
  }
  mtext(paste("every point is the same samples and the same model;",
              "only the allocation of samples to training and test differs",
              sep = "\n"), side = 3, line = 0.1, cex = 0.62, adj = 0)
  say("  label offsets applied: %s\n",
      paste(sprintf("%s %+.3f", gap$condition, ly - gap$cross), collapse = ", "))
}
dev.off()

# ==========================================================  FIGURE 4
say("\n--- Figure 4: markers and reduced panel\n")
mk <- function(tag) {
  f <- sprintf("reanalysis_paper2/results/p2_step4_markers_%s.tsv", tag)
  if (!file.exists(f)) return(NULL)
  m <- read.delim(f, stringsAsFactors = FALSE)
  m <- m[m$folds_selected == m$n_folds & (m$same_sign %in% c(TRUE, "TRUE")), , drop = FALSE]
  m[order(m$mean_coef), ]
}
MO <- mk("oscc"); MP <- mk("periodontitis")
pdf("reanalysis_paper2/figures/P2_Fig4_markers.pdf", width = W2, height = 158 * MM)
# Panel a spans the whole top row rather than the left column, so it needs the
# taller share of the height: 18 rows in 35 mm left the labels almost touching.
layout(matrix(c(1, 2, 1, 3), nrow = 2), widths = c(1.35, 1), heights = c(1.45, 1))
par(mar = c(3.8, 12.8, 3.4, 1.4), mgp = c(2.4, 0.5, 0), tcl = -0.25, cex.axis = 0.68)
if (!is.null(MO) && nrow(MO)) {
  say("  OSCC markers selected in all folds: %d\n", nrow(MO))
  print(data.frame(genus = MO$genus, coef = round(MO$mean_coef, 4)), row.names = FALSE)
  rx <- range(MO$mean_coef); px <- diff(rx) * 0.10
  bp <- barplot(MO$mean_coef, names.arg = rep("", nrow(MO)), horiz = TRUE, las = 1,
                border = NA, col = ifelse(MO$mean_coef > 0, PAL["up"], PAL["down"]),
                xlab = "mean elastic-net coefficient",
                xlim = c(rx[1] - px, rx[2] + px))
  rowlab(bp, MO$genus, cex = 0.58)
  abline(v = 0, col = "black", lwd = 0.6)
  mtext(sprintf("OSCC: selected in all %d folds, consistent sign", MO$n_folds[1]),
        side = 3, line = 0.6, cex = 0.68, adj = 0)
  legend("bottomright", bty = "n", cex = 0.6, fill = c(PAL["up"], PAL["down"]),
         border = NA, legend = c("enriched in cases", "depleted in cases"))
} else plot.new()
lab("a", 2.1)
par(mar = c(3.8, 11.8, 3.4, 1.4))
if (!is.null(MP) && nrow(MP)) {
  say("  periodontitis markers: %d\n", nrow(MP))
  print(data.frame(genus = MP$genus, coef = round(MP$mean_coef, 4)), row.names = FALSE)
  rx <- range(MP$mean_coef); px <- diff(rx) * 0.10
  bp <- barplot(MP$mean_coef, names.arg = rep("", nrow(MP)), horiz = TRUE, las = 1,
                border = NA, col = ifelse(MP$mean_coef > 0, PAL["up"], PAL["down"]),
                xlab = "mean coefficient", xlim = c(rx[1] - px, rx[2] + px))
  rowlab(bp, MP$genus, cex = 0.6)
  abline(v = 0, col = "black", lwd = 0.6)
  mtext("periodontitis", side = 3, line = 0.6, cex = 0.68, adj = 0)
} else plot.new()
lab("b", 2.1)
par(mar = c(4.0, 4.2, 3.4, 1.4))
P <- if (!is.null(S4)) S4$panels else NULL
if (!is.null(P)) {
  P <- P[P$condition %in% c("oscc", "periodontitis", "hnscc_external"), ]
  # Headroom above 1.0 holds the legend, which previously covered the data.
  # Ticks still stop at 1.0 so the axis is not misread.
  plot(NA, xlim = c(8, 56), ylim = c(0.40, 1.19), axes = FALSE,
       xlab = "genera in the panel", ylab = "AUC, held-out cohort")
  axis(1); axis(2, at = seq(0.4, 1.0, 0.1))
  box()
  abline(h = 0.5, lty = 2, col = PAL["depth"])
  kk <- unique(paste(P$condition, P$cohort))
  cols <- rep(c("#1f4e79","#2e86c1","#48c9b0","#e8a33d","#c0504d","#7030a0","#4c7a34"),
              length.out = length(kk))
  for (q in seq_along(kk)) {
    z <- P[paste(P$condition, P$cohort) == kk[q], ]
    z <- z[is.finite(z$auc), ]
    if (nrow(z) < 2) next
    lines(z$k, z$auc, col = cols[q], lwd = 1.5, type = "b", pch = 16, cex = 0.6)
    points(54, z$auc_full[1], pch = 4, col = cols[q], cex = 0.8)
  }
  legend("topleft", bty = "n", cex = 0.52, lwd = 1.4, col = cols, ncol = 2,
         legend = sub("^[a-z_]+ ", "", kk))
  mtext("cross marks the full model", side = 3, line = 0.6, cex = 0.64, adj = 0)
  say("  reduced panel series plotted: %d\n", length(kk))
}
lab("c", 2.1)
dev.off()

# ==========================================================  FIGURE 5
say("\n--- Figure 5: gradient and specificity\n")
pdf("reanalysis_paper2/figures/P2_Fig5_gradient_specificity.pdf", width = W2,
    height = 104 * MM)
layout(matrix(1:2, nrow = 1), widths = c(1, 1.55))
par(mar = c(3.8, 4.0, 4.8, 0.8), mgp = c(2.5, 0.5, 0), tcl = -0.25,
    cex.axis = 0.72, cex.lab = 0.8)
RV <- if (!is.null(S5)) S5$relvas else NULL
if (!is.null(RV)) {
  boxplot(score ~ grade, RV, col = PAL["grey"], border = PAL["micro"],
          outline = FALSE, xlab = "clinical oral-health grade",
          ylab = "periodontitis model score", lwd = 0.9, staplewex = 0)
  set.seed(2)
  points(jitter(RV$grade + 1, 0.6), RV$score, pch = 16, cex = 0.55,
         col = rgb(31/255, 78/255, 121/255, 0.5))
  g <- S5$gradient
  # All three lines live in the top margin. At line -0.5 the third one fell
  # inside the plot box in the previous version.
  mtext(sprintf("score vs grade  rho %.3f, P = %.1e", g$rho_score, g$p_score),
        side = 3, line = 2.4, cex = 0.64, adj = 0)
  mtext(sprintf("age vs grade  rho %.3f, P = %.2f", g$rho_age_grade, g$p_age_grade),
        side = 3, line = 1.5, cex = 0.64, adj = 0, col = PAL["age"])
  mtext(sprintf("n = %d, model trained on two unrelated clinical cohorts", nrow(RV)),
        side = 3, line = 0.6, cex = 0.56, adj = 0, col = PAL["depth"])
  say("  gradient: rho %.3f (P %.3g); age rho %.3f (P %.3g)\n",
      g$rho_score, g$p_score, g$rho_age_grade, g$p_age_grade)
  say("  mean score by grade: %s\n",
      paste(round(tapply(RV$score, RV$grade, mean), 3), collapse = ", "))
}
lab("a", 3.6)
par(mar = c(3.8, 11.4, 4.8, 1.8))
if (!is.null(SPEC)) {
  S <- SPEC[order(factor(SPEC$site, levels = c("systemic", "regional", "local oral")),
                  SPEC$auc_micro), ]
  yy <- seq_len(nrow(S))
  cl <- ifelse(S$site == "local oral", PAL["local"],
        ifelse(S$site == "systemic", PAL["sys"], PAL["reg"]))
  bel <- S$condition %in% BELOW
  # Four blank rows above the data hold the legend. At "bottomright" it sat on
  # the systemic points and their age benchmarks.
  plot(NA, xlim = c(0.3, 1.0), ylim = c(0.4, nrow(S) + 6.6), axes = FALSE,
       xlab = "AUC, same-study five-fold", ylab = "")
  abline(v = 0.5, lty = 2, col = PAL["depth"])
  abline(v = 0.8, lty = 3, col = PAL["grey"])
  axis(1, at = seq(0.3, 1, 0.1), cex.axis = 0.62)
  lb <- gsub("_", " ", S$condition); lb[bel] <- paste0(lb[bel], " *")
  rowlab(yy, lb, cex = 0.6)
  segments(S$auc_age, yy, S$auc_micro, yy, col = PAL["grey"], lwd = 1.2)
  points(S$auc_age, yy, pch = 4, cex = 0.7, col = PAL["depth"])
  points(S$auc_micro[!bel], yy[!bel], pch = 19, cex = 1.0, col = cl[!bel])
  points(S$auc_micro[bel], yy[bel], pch = 21, cex = 1.1, lwd = 1.8,
         col = cl[bel], bg = "white")
  legend("topleft", bty = "n", cex = 0.56, ncol = 1,
         pch = c(19, 19, 19, 21, 4), pt.lwd = c(1, 1, 1, 1.8, 1),
         col = c(PAL["local"], PAL["reg"], PAL["sys"], PAL["depth"], PAL["depth"]),
         legend = c("local oral", "regional", "systemic",
                    "* below rarefaction target", "age only"))
  ev <- S[!bel, ]
  say("  evaluable at the pre-specified depth: %d of %d\n", nrow(ev), nrow(S))
  say("  local oral median %.3f | above 0.80: %d of %d\n",
      median(ev$auc_micro[ev$site == "local oral"]),
      sum(ev$auc_micro[ev$site == "local oral"] > 0.8), sum(ev$site == "local oral"))
  sy <- ev[ev$site == "systemic", ]
  say("  systemic median %.3f | maximum %.3f (%s)\n", median(sy$auc_micro),
      max(sy$auc_micro), sy$condition[which.max(sy$auc_micro)])
  for (i in which(bel))
    say("  below target: %-22s %s  micro %.3f, age %.3f\n", S$condition[i],
        S$site[i], S$auc_micro[i], S$auc_age[i])
}
lab("b", 3.6)
dev.off()

# ==========================================================  TABLE 1
say("\n--- Table 1\n")
if (!is.null(CCS)) {
  T1 <- CCS[, c("condition","cohort","n_case","n_control","age_case","age_control",
                "age_gap","age_p","depth_case","depth_control","depth_p","region",
                "ctrl_grade")]
  if (!is.null(SPEC)) T1$site <- SPEC$site[match(
    gsub("[^A-Za-z0-9]+", "_", tolower(T1$condition)), SPEC$condition)]
  nb <- table(CCS$condition)
  T1$cohorts_for_condition <- as.integer(nb[T1$condition])
  T1$used_for <- ifelse(T1$cohorts_for_condition >= 2, "cross-study classifier",
                        "specificity panel")
  if (!is.null(AUD)) T1$deposit_order <- AUD$flag[match(
    paste(gsub("[^A-Za-z0-9]+", "_", tolower(T1$condition)), T1$cohort),
    paste(AUD$comparison, AUD$cohort))]
  T1 <- T1[order(-T1$cohorts_for_condition, T1$condition, -T1$n_case), ]
  write.csv(T1, "reanalysis_paper2/figures/P2_Table1_comparisons.csv", row.names = FALSE)
  say("  %d rows, %d conditions, %d cross-study | site missing: %d\n", nrow(T1),
      length(unique(T1$condition)), sum(T1$used_for == "cross-study classifier"),
      sum(is.na(T1$site)))
}
say("\nwrote five PDFs and P2_Table1_comparisons.csv\n")
sink()
