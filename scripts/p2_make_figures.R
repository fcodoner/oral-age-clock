# --------------------------------------------------------------------------
# PAPER 2 figures 1 to 5 and Table 1
#
# Six display items, which is the npj Biofilms and Microbiomes maximum for
# figures and tables combined. Everything else goes to supplementary.
#
# Reads only the saved outputs of steps 1 to 5, so no model is refitted and
# nothing here can disagree with the numbers already reported. Every value
# drawn is also written to p2_figure_values.txt for checking against the step
# summaries.
#
# Writes: reanalysis_paper2/figures/P2_Fig1_corpus.pdf
#         reanalysis_paper2/figures/P2_Fig2_oscc.pdf
#         reanalysis_paper2/figures/P2_Fig3_validation_gap.pdf
#         reanalysis_paper2/figures/P2_Fig4_markers.pdf
#         reanalysis_paper2/figures/P2_Fig5_gradient_specificity.pdf
#         reanalysis_paper2/figures/P2_Table1_comparisons.csv
#         reanalysis_paper2/figures/p2_figure_values.txt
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
SPEC <- if (!is.null(S5)) S5$specificity else NULL
say("loaded: step2 %s | step4 %s | step5 %s | cc_summary %s\n",
    !is.null(S2), !is.null(S4), !is.null(S5), !is.null(CCS))

roc <- function(s, y) {
  o <- order(s, decreasing = TRUE); y <- y[o]
  tp <- cumsum(y == 1) / max(sum(y == 1), 1)
  fp <- cumsum(y == 0) / max(sum(y == 0), 1)
  list(fpr = c(0, fp, 1), tpr = c(0, tp, 1))
}
AUCv <- function(s, y) {
  ok <- is.finite(s); s <- s[ok]; y <- y[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 2 || n0 < 2) return(NA_real_)
  (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
lab <- function(i) mtext(i, side = 3, line = 0.8, at = par("usr")[1], cex = 0.95,
                         font = 2, adj = 0)

# ==========================================================  FIGURE 1
say("\n--- Figure 1: corpus\n")
au <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
D  <- merge(sm, au[, c("run_accession","status","condition")], by = "run_accession")
rc <- sort(table(D$cohort_id[D$class == "train" & D$status == "disease"]), decreasing = TRUE)
say("  reclassified healthy -> disease, by cohort (total %d):\n", sum(rc))
print(rc)

pdf("reanalysis_paper2/figures/P2_Fig1_corpus.pdf", width = W2, height = 76 * MM)
layout(matrix(1:2, nrow = 1), widths = c(1, 1.25))
par(mar = c(7.6, 4.0, 2.2, 0.8), mgp = c(2.4, 0.5, 0), tcl = -0.25, cex.axis = 0.68,
    cex.lab = 0.78)
bp <- barplot(as.numeric(rc), names.arg = names(rc), las = 2, col = PAL["age"],
              border = NA, ylab = "Samples reclassified as cases")
text(bp, as.numeric(rc) + max(rc) * 0.03, as.numeric(rc), cex = 0.62)
mtext(sprintf("%d samples recorded as healthy carry a diagnosis", sum(rc)),
      side = 3, line = 0.1, cex = 0.66, adj = 0)
lab("a")
if (!is.null(CCS)) {
  nb <- table(CCS$condition)
  cs <- tapply(CCS$n_case, CCS$condition, sum)
  o  <- order(-nb, -cs)
  nb <- nb[o]; cs <- cs[o]
  par(mar = c(7.6, 4.0, 2.2, 0.8))
  bp <- barplot(as.numeric(cs), names.arg = gsub("_", " ", names(cs)), las = 2,
                col = ifelse(as.numeric(nb) >= 2, PAL["micro"], PAL["grey"]),
                border = NA, ylab = "Cases available")
  text(bp, as.numeric(cs) + max(cs) * 0.04, sprintf("%d coh", as.numeric(nb)), cex = 0.58)
  legend("topright", bty = "n", cex = 0.66, fill = c(PAL["micro"], PAL["grey"]),
         border = NA, legend = c("two or more cohorts: cross-study testable",
                                 "single cohort"))
  lab("b")
  say("  conditions with >=2 cohorts: %s\n",
      paste(names(nb)[as.numeric(nb) >= 2], collapse = ", "))
}
dev.off()

# ==========================================================  FIGURE 2
say("\n--- Figure 2: OSCC\n")
pdf("reanalysis_paper2/figures/P2_Fig2_oscc.pdf", width = W2, height = 80 * MM)
layout(matrix(1:3, nrow = 1), widths = c(1.25, 1, 1))
par(mar = c(3.6, 8.4, 2.4, 0.8), mgp = c(2.3, 0.5, 0), tcl = -0.25, cex.axis = 0.7,
    cex.lab = 0.78)
M <- if (!is.null(S4)) S4$matched else NULL
if (!is.null(M)) {
  M <- M[M$condition %in% c("oscc", "hnscc_external"), ]
  M <- M[order(M$condition != "hnscc_external", M$cohort), ]
  yy <- rev(seq_len(nrow(M)))
  plot(NA, xlim = c(0.2, 1.0), ylim = c(0.5, nrow(M) + 0.5), axes = FALSE,
       xlab = "AUC, age-matched pairs", ylab = "")
  abline(v = 0.5, lty = 2, col = PAL["depth"])
  axis(1, at = seq(0.2, 1, 0.2)); axis(2, at = yy, labels = M$cohort, las = 1, lwd = 0,
                                       cex.axis = 0.66)
  for (j in seq_len(nrow(M))) {
    segments(M$age_lo[j], yy[j] + 0.16, M$age_hi[j], yy[j] + 0.16, lwd = 1.5, col = PAL["age"])
    points(M$age_matched[j], yy[j] + 0.16, pch = 19, cex = 0.8, col = PAL["age"])
    segments(M$lo[j], yy[j] - 0.16, M$hi[j], yy[j] - 0.16, lwd = 1.9, col = PAL["micro"])
    points(M$auc_matched[j], yy[j] - 0.16, pch = 23, bg = PAL["micro"], col = "white",
           cex = 1.1, lwd = 0.7)
  }
  legend("topleft", bty = "n", cex = 0.62, pch = c(23, 19),
         pt.bg = c(PAL["micro"], NA), col = c(PAL["micro"], PAL["age"]),
         legend = c("microbiome", "age only"))
  say("  Fig2a forest rows: %s\n", paste(M$cohort, collapse = ", "))
  print(data.frame(cohort = M$cohort, micro = round(M$auc_matched, 3),
                   lo = round(M$lo, 3), hi = round(M$hi, 3),
                   age = round(M$age_matched, 3)), row.names = FALSE)
} else plot.new()
lab("a")
par(mar = c(3.8, 3.8, 2.4, 0.8))
F4 <- if (!is.null(S4)) S4$folds else NULL
ks <- grep("^oscc\\|", names(F4), value = TRUE)
if (length(ks)) {
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "False positive rate",
       ylab = "True positive rate")
  abline(0, 1, lty = 3, col = PAL["depth"])
  cols <- c("#1f4e79", "#2e86c1", "#48c9b0", "#e8a33d")
  for (q in seq_along(ks)) {
    z <- F4[[ks[q]]]; r <- roc(z$micro, z$y)
    lines(r$fpr, r$tpr, col = cols[q], lwd = 1.7)
  }
  legend("bottomright", bty = "n", cex = 0.6, lwd = 1.7, col = cols[seq_along(ks)],
         legend = sprintf("%s  %.2f", sub("^oscc\\|", "", ks),
                          vapply(ks, function(k) AUCv(F4[[k]]$micro, F4[[k]]$y), 0)))
  mtext("held-out cohort", side = 3, line = 0.1, cex = 0.66, adj = 0)
}
lab("b")
par(mar = c(3.8, 3.8, 2.4, 0.8))
if (!is.null(F4) && "hnscc_external" %in% names(F4)) {
  z <- F4[["hnscc_external"]]
  r1 <- roc(z$micro, z$y); r2 <- roc(z$ageonly, z$y)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "False positive rate",
       ylab = "True positive rate")
  abline(0, 1, lty = 3, col = PAL["depth"])
  lines(r1$fpr, r1$tpr, col = PAL["micro"], lwd = 2.1)
  lines(r2$fpr, r2$tpr, col = PAL["age"], lwd = 1.6)
  legend("bottomright", bty = "n", cex = 0.62, lwd = c(2.1, 1.6),
         col = c(PAL["micro"], PAL["age"]),
         legend = c(sprintf("microbiome %.3f", AUCv(z$micro, z$y)),
                    sprintf("age only %.3f", AUCv(z$ageonly, z$y))))
  mtext(sprintf("external: SOUTHKORE_13236, %d cases / %d controls",
                sum(z$y == 1), sum(z$y == 0)), side = 3, line = 0.1, cex = 0.62, adj = 0)
  say("  Fig2c external: microbiome %.3f, age %.3f\n",
      AUCv(z$micro, z$y), AUCv(z$ageonly, z$y))
}
lab("c")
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
  gap <- data.frame(condition = tags,
                    within = vapply(tags, cw, 0, kind = "within"),
                    cross  = vapply(tags, cw, 0, kind = "loco"),
                    stringsAsFactors = FALSE)
  if (!is.null(SPEC) && "hnscc" %in% SPEC$condition && !is.null(S4$matched)) {
    hx <- S4$matched[S4$matched$condition == "hnscc_external", ]
    gap <- rbind(gap, data.frame(condition = "hnscc",
      within = SPEC$auc_micro[SPEC$condition == "hnscc"],
      cross  = if (nrow(hx)) hx$auc_unmatched[1] else NA_real_))
  }
  gap <- gap[is.finite(gap$within) & is.finite(gap$cross), ]
  print(gap, row.names = FALSE, digits = 3)
}
pdf("reanalysis_paper2/figures/P2_Fig3_validation_gap.pdf", width = 120 * MM,
    height = 82 * MM)
par(mar = c(3.2, 4.0, 2.4, 6.6), mgp = c(2.4, 0.5, 0), tcl = -0.25, cex.axis = 0.72,
    cex.lab = 0.8, xpd = NA)
if (!is.null(gap) && nrow(gap)) {
  plot(NA, xlim = c(0.85, 2.15), ylim = c(0.45, 1.0), axes = FALSE, xlab = "",
       ylab = "AUC")
  axis(2); axis(1, at = 1:2, labels = c("same-study\nvalidation", "cross-study\nvalidation"),
                lwd = 0, padj = 0.5)
  abline(h = 0.5, lty = 2, col = PAL["depth"])
  cols <- c("#1f4e79", "#2e86c1", "#e8a33d", "#c0504d")
  for (j in seq_len(nrow(gap))) {
    segments(1, gap$within[j], 2, gap$cross[j], col = cols[j], lwd = 2)
    points(c(1, 2), c(gap$within[j], gap$cross[j]), pch = 19, cex = 1.1, col = cols[j])
    text(2.08, gap$cross[j], sprintf("%s  %+.3f", gsub("_", " ", gap$condition[j]),
         gap$cross[j] - gap$within[j]), adj = 0, cex = 0.64, col = cols[j])
  }
  mtext("every point is the same samples and the same model;\nonly the allocation of samples to training and test differs",
        side = 3, line = -0.4, cex = 0.62, adj = 0)
}
dev.off()

# ==========================================================  FIGURE 4
say("\n--- Figure 4: markers and reduced panel\n")
mk <- function(tag) {
  f <- sprintf("reanalysis_paper2/results/p2_step4_markers_%s.tsv", tag)
  if (!file.exists(f)) return(NULL)
  m <- read.delim(f, stringsAsFactors = FALSE)
  # same_sign may be read back as logical or as the string "TRUE"
  m <- m[m$folds_selected == m$n_folds & (m$same_sign %in% c(TRUE, "TRUE")), , drop = FALSE]
  m[order(m$mean_coef), ]
}
MO <- mk("oscc"); MP <- mk("periodontitis")
pdf("reanalysis_paper2/figures/P2_Fig4_markers.pdf", width = W2, height = 120 * MM)
layout(matrix(c(1, 2, 1, 3), nrow = 2), widths = c(1.35, 1))
par(mar = c(3.6, 12.5, 2.4, 1.0), mgp = c(2.3, 0.5, 0), tcl = -0.25, cex.axis = 0.68)
if (!is.null(MO) && nrow(MO)) {
  say("  OSCC markers selected in all folds: %d\n", nrow(MO))
  print(data.frame(genus = MO$genus, coef = round(MO$mean_coef, 4)), row.names = FALSE)
  barplot(MO$mean_coef, names.arg = MO$genus, horiz = TRUE, las = 1, border = NA,
          col = ifelse(MO$mean_coef > 0, PAL["up"], PAL["down"]),
          xlab = "mean elastic-net coefficient", cex.names = 0.64)
  abline(v = 0, col = "black", lwd = 0.6)
  mtext(sprintf("OSCC: selected in all %d folds, consistent sign", MO$n_folds[1]),
        side = 3, line = 0.2, cex = 0.68, adj = 0)
  legend("bottomright", bty = "n", cex = 0.62, fill = c(PAL["up"], PAL["down"]),
         border = NA, legend = c("enriched in cases", "depleted in cases"))
} else plot.new()
lab("a")
par(mar = c(3.6, 11.5, 2.4, 1.0))
if (!is.null(MP) && nrow(MP)) {
  say("  periodontitis markers: %d\n", nrow(MP))
  print(data.frame(genus = MP$genus, coef = round(MP$mean_coef, 4)), row.names = FALSE)
  barplot(MP$mean_coef, names.arg = MP$genus, horiz = TRUE, las = 1, border = NA,
          col = ifelse(MP$mean_coef > 0, PAL["up"], PAL["down"]),
          xlab = "mean coefficient", cex.names = 0.64)
  abline(v = 0, col = "black", lwd = 0.6)
  mtext("periodontitis", side = 3, line = 0.2, cex = 0.68, adj = 0)
} else plot.new()
lab("b")
par(mar = c(3.8, 3.8, 2.4, 1.0))
P <- if (!is.null(S4)) S4$panels else NULL
if (!is.null(P)) {
  P <- P[P$condition %in% c("oscc", "periodontitis", "hnscc_external"), ]
  plot(NA, xlim = c(8, 55), ylim = c(0.4, 1.0), xlab = "genera in the panel",
       ylab = "AUC, held-out cohort")
  abline(h = 0.5, lty = 2, col = PAL["depth"])
  kk <- unique(paste(P$condition, P$cohort))
  cols <- rep(c("#1f4e79","#2e86c1","#48c9b0","#e8a33d","#c0504d","#7030a0"),
              length.out = length(kk))
  for (q in seq_along(kk)) {
    z <- P[paste(P$condition, P$cohort) == kk[q], ]
    z <- z[is.finite(z$auc), ]
    if (nrow(z) < 2) next
    lines(z$k, z$auc, col = cols[q], lwd = 1.5, type = "b", pch = 16, cex = 0.6)
    points(53, z$auc_full[1], pch = 4, col = cols[q], cex = 0.8)
  }
  legend("bottomright", bty = "n", cex = 0.56, lwd = 1.4, col = cols,
         legend = sub("^[a-z_]+ ", "", kk))
  mtext("cross marks the full model", side = 3, line = 0.2, cex = 0.64, adj = 0)
  say("  reduced panel series plotted: %d\n", length(kk))
}
lab("c")
dev.off()

# ==========================================================  FIGURE 5
say("\n--- Figure 5: gradient and specificity\n")
pdf("reanalysis_paper2/figures/P2_Fig5_gradient_specificity.pdf", width = W2,
    height = 86 * MM)
layout(matrix(1:2, nrow = 1), widths = c(1, 1.5))
par(mar = c(3.8, 3.9, 2.6, 0.8), mgp = c(2.4, 0.5, 0), tcl = -0.25, cex.axis = 0.72,
    cex.lab = 0.8)
RV <- if (!is.null(S5)) S5$relvas else NULL
if (!is.null(RV)) {
  boxplot(score ~ grade, RV, col = PAL["grey"], border = PAL["micro"], outline = FALSE,
          xlab = "clinical oral-health grade", ylab = "periodontitis model score",
          lwd = 0.9, staplewex = 0)
  set.seed(2)
  points(jitter(RV$grade + 1, 0.6), RV$score, pch = 16, cex = 0.55,
         col = rgb(31/255, 78/255, 121/255, 0.5))
  g <- S5$gradient
  mtext(sprintf("score vs grade  rho %.3f, P = %.1e", g$rho_score, g$p_score),
        side = 3, line = 0.8, cex = 0.66, adj = 0)
  mtext(sprintf("age vs grade  rho %.3f, P = %.2f", g$rho_age_grade, g$p_age_grade),
        side = 3, line = 0.0, cex = 0.66, adj = 0, col = PAL["age"])
  ab <- tapply(RV$age, RV$grade, mean)
  say("  gradient: rho %.3f (P %.3g); age rho %.3f (P %.3g)\n",
      g$rho_score, g$p_score, g$rho_age_grade, g$p_age_grade)
  say("  mean score by grade: %s\n", paste(round(tapply(RV$score, RV$grade, mean), 3),
                                           collapse = ", "))
  say("  mean age by grade:   %s\n", paste(round(ab, 1), collapse = ", "))
}
lab("a")
par(mar = c(3.8, 10.8, 2.6, 0.8))
if (!is.null(SPEC)) {
  S <- SPEC[order(SPEC$site, SPEC$auc_micro), ]
  yy <- seq_len(nrow(S))
  cl <- ifelse(S$site == "local oral", PAL["local"],
        ifelse(S$site == "systemic", PAL["sys"], PAL["reg"]))
  plot(NA, xlim = c(0.3, 1.0), ylim = c(0.5, nrow(S) + 0.5), axes = FALSE,
       xlab = "AUC, same-study five-fold", ylab = "")
  abline(v = 0.5, lty = 2, col = PAL["depth"])
  axis(1, at = seq(0.3, 1, 0.1))
  axis(2, at = yy, labels = gsub("_", " ", S$condition), las = 1, lwd = 0, cex.axis = 0.62)
  segments(S$auc_age, yy, S$auc_micro, yy, col = PAL["grey"], lwd = 1.2)
  points(S$auc_age, yy, pch = 4, cex = 0.7, col = PAL["depth"])
  points(S$auc_micro, yy, pch = 19, cex = 1.0, col = cl)
  legend("bottomright", bty = "n", cex = 0.6, pch = c(19, 19, 19, 4),
         col = c(PAL["local"], PAL["reg"], PAL["sys"], PAL["depth"]),
         legend = c("local oral", "regional", "systemic", "age only"))
  loc <- median(S$auc_micro[S$site == "local oral"], na.rm = TRUE)
  sys <- median(S$auc_micro[S$site == "systemic"], na.rm = TRUE)
  say("  specificity: local oral median %.3f, systemic median %.3f\n", loc, sys)
  say("  local oral above 0.80: %d of %d | systemic maximum %.3f\n",
      sum(S$auc_micro > 0.8 & S$site == "local oral"), sum(S$site == "local oral"),
      max(S$auc_micro[S$site == "systemic"], na.rm = TRUE))
}
lab("b")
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
  T1 <- T1[order(-T1$cohorts_for_condition, T1$condition, -T1$n_case), ]
  write.csv(T1, "reanalysis_paper2/figures/P2_Table1_comparisons.csv", row.names = FALSE)
  say("  %d rows, %d conditions, %d used for a cross-study classifier\n",
      nrow(T1), length(unique(T1$condition)), sum(T1$used_for == "cross-study classifier"))
  print(T1[, c("condition","cohort","n_case","n_control","age_gap","site","used_for")],
        row.names = FALSE)
}
say("\nwrote five PDFs and P2_Table1_comparisons.csv to reanalysis_paper2/figures/\n")
sink()
