# --------------------------------------------------------------------------
# PAPER 2: Figure 5, final version
#
# Panel a  the RELVAS21 severity gradient, unchanged.
# Panel b  the full specificity panel, 22 conditions.
#
# Two changes from the step 5b draft.
#
# 1. The two JAPAN_10651 comparisons are drawn as open symbols with a heavier
#    ring. They fall below the 10,000-read rarefaction target that was fixed in
#    step 2, before the specificity panel existed, so they are reported from
#    unrarefied counts. They are marked, not removed: sequencing depth was
#    excluded as an explanation by the step 5c ladder, and the step 5e audit
#    showed that the group-blocked deposit structure they share with 22 of the
#    other 26 comparisons does not manufacture signal.
#
# 2. The rarefied value is no longer drawn as a second point. The step 5b
#    comparison put the mean absolute difference at 0.043 across the twenty
#    conditions where both exist, which is noise at these sample sizes, and two
#    points per row invited the reader to compare them one by one.
#
# Writes: reanalysis_paper2/figures/P2_Fig5_gradient_specificity.pdf
#         reanalysis_paper2/results/p2_fig5_final_values.txt
# --------------------------------------------------------------------------
sink("reanalysis_paper2/results/p2_fig5_final_values.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
MM <- 1 / 25.4; W2 <- 183 * MM
PAL <- c(micro = "#1f4e79", age = "#c0504d", depth = "#7f7f7f", grey = "#d9d9d9",
         local = "#1f4e79", sys = "#c0504d", reg = "#e8a33d")
BELOW <- c("chronic_tonsillitis", "iga_nephropathy")   # below the 10,000-read target

S <- read.delim("reanalysis_paper2/results/p2_step5b_specificity_all.tsv",
                stringsAsFactors = FALSE)
S5 <- if (file.exists("reanalysis_paper2/results/p2_step5.rds"))
  readRDS("reanalysis_paper2/results/p2_step5.rds") else NULL
AU <- if (file.exists("reanalysis_paper2/results/p2_step5e_batch_audit.tsv"))
  read.delim("reanalysis_paper2/results/p2_step5e_batch_audit.tsv",
             stringsAsFactors = FALSE) else NULL
say("conditions: %d | below the rarefaction target: %s\n", nrow(S),
    paste(intersect(BELOW, S$condition), collapse = ", "))

S <- S[order(factor(S$site, levels = c("systemic", "regional", "local oral")),
             S$auc_micro), ]
yy <- seq_len(nrow(S))
cl <- ifelse(S$site == "local oral", PAL["local"],
      ifelse(S$site == "systemic", PAL["sys"], PAL["reg"]))
bel <- S$condition %in% BELOW

pdf("reanalysis_paper2/figures/P2_Fig5_gradient_specificity.pdf",
    width = W2, height = 95 * MM)
layout(matrix(1:2, nrow = 1), widths = c(1, 1.55))

# ------------------------------------------------------------------ panel a
par(mar = c(3.8, 3.9, 3.0, 0.8), mgp = c(2.4, 0.5, 0), tcl = -0.25,
    cex.axis = 0.72, cex.lab = 0.8)
if (!is.null(S5) && !is.null(S5$relvas)) {
  RV <- S5$relvas; g <- S5$gradient
  boxplot(score ~ grade, RV, col = PAL["grey"], border = PAL["micro"],
          outline = FALSE, xlab = "clinical oral-health grade",
          ylab = "periodontitis model score", lwd = 0.9, staplewex = 0)
  set.seed(2)
  points(jitter(RV$grade + 1, 0.6), RV$score, pch = 16, cex = 0.55,
         col = rgb(31/255, 78/255, 121/255, 0.5))
  mtext(sprintf("score vs grade  rho %.3f, P = %.1e", g$rho_score, g$p_score),
        side = 3, line = 1.1, cex = 0.66, adj = 0)
  mtext(sprintf("age vs grade  rho %.3f, P = %.2f", g$rho_age_grade, g$p_age_grade),
        side = 3, line = 0.3, cex = 0.66, adj = 0, col = PAL["age"])
  mtext(sprintf("n = %d, model trained on two unrelated clinical cohorts",
                nrow(RV)), side = 3, line = -0.5, cex = 0.6, adj = 0,
        col = PAL["depth"])
  say("panel a: n = %d, rho %.3f (P %.2e), age rho %.3f (P %.3f)\n",
      nrow(RV), g$rho_score, g$p_score, g$rho_age_grade, g$p_age_grade)
} else {
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  text(0.5, 0.5, "p2_step5.rds not found", cex = 0.7, col = PAL["depth"])
  say("panel a: SKIPPED, p2_step5.rds not found\n")
}
mtext("a", side = 3, line = 1.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)

# ------------------------------------------------------------------ panel b
par(mar = c(3.8, 11.2, 3.0, 0.8))
plot(NA, xlim = c(0.3, 1.0), ylim = c(0.5, nrow(S) + 0.5), axes = FALSE,
     xlab = "AUC, same-study five-fold cross-validation", ylab = "")
abline(v = 0.5, lty = 2, col = PAL["depth"])
abline(v = 0.8, lty = 3, col = PAL["grey"])
axis(1, at = seq(0.3, 1, 0.1))
lab <- gsub("_", " ", S$condition)
lab[bel] <- paste0(lab[bel], " *")
axis(2, at = yy, labels = lab, las = 1, lwd = 0, cex.axis = 0.6)
segments(S$auc_age, yy, S$auc_micro, yy, col = PAL["grey"], lwd = 1.1)
points(S$auc_age, yy, pch = 4, cex = 0.7, col = PAL["depth"])
points(S$auc_micro[!bel], yy[!bel], pch = 19, cex = 1.0, col = cl[!bel])
points(S$auc_micro[bel], yy[bel], pch = 21, cex = 1.1, lwd = 1.8,
       col = cl[bel], bg = "white")
legend("bottomright", bty = "n", cex = 0.56,
       pch = c(19, 19, 19, 21, 4),
       pt.lwd = c(1, 1, 1, 1.8, 1),
       col = c(PAL["local"], PAL["reg"], PAL["sys"], PAL["depth"], PAL["depth"]),
       legend = c("local oral", "regional", "systemic",
                  "* below rarefaction target", "age only"))
mtext("b", side = 3, line = 1.8, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
dev.off()

# ------------------------------------------------------------------- values
say("\npanel b, plotted order:\n\n")
say("  %-28s %-11s %7s %7s %7s %s\n", "condition", "site", "microb", "age",
    "depth", "deposit")
for (i in rev(yy)) {
  fl <- if (!is.null(AU)) {
    z <- AU$flag[AU$comparison == S$condition[i]]
    if (!length(z)) "" else if (all(z == "interleaved")) "interleaved" else "blocked"
  } else ""
  say("  %-28s %-11s %7.3f %7.3f %7.3f %s%s\n", S$condition[i], S$site[i],
      S$auc_micro[i], S$auc_age[i], S$auc_depth[i], fl,
      if (bel[i]) "  * below rarefaction target" else "")
}
ev <- S[!S$condition %in% BELOW, ]
say("\nconditions evaluable at the pre-specified depth: %d\n", nrow(ev))
say("  local oral  median %.3f | above 0.80: %d of %d\n",
    median(ev$auc_micro[ev$site == "local oral"]),
    sum(ev$auc_micro[ev$site == "local oral"] > 0.8), sum(ev$site == "local oral"))
sy <- ev[ev$site == "systemic", ]
say("  systemic    median %.3f | maximum %.3f (%s)\n", median(sy$auc_micro),
    max(sy$auc_micro), sy$condition[which.max(sy$auc_micro)])
bl <- S[S$condition %in% BELOW, ]
say("\nbelow the pre-specified depth, reported separately:\n")
for (i in seq_len(nrow(bl)))
  say("  %-24s %s  microbiome %.3f, age %.3f, depth %.3f\n", bl$condition[i],
      bl$site[i], bl$auc_micro[i], bl$auc_age[i], bl$auc_depth[i])
say("\nwrote P2_Fig5_gradient_specificity.pdf\n")
sink()
