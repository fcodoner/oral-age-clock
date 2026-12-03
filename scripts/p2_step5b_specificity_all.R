# --------------------------------------------------------------------------
# PAPER 2, STEP 5b: the specificity panel without the rarefaction filter,
#                   and Figure 5 redrawn with the complete condition set
#
# Why. Step 5 rarefied to 10,000 reads, which silently removed JAPAN_10651
# (median depth 6,574 to 8,261 reads). Both of its conditions fell out:
# chronic tonsillitis went from 19 cases and 31 controls to 5 and 2, and IgA
# nephropathy from 42 and 31 to 8 and 2. IgA nephropathy is a useful systemic
# negative control and should not be lost to a depth threshold.
#
# This reruns the panel on unrarefied counts, which recovers both, and prints
# the rarefied and unrarefied results side by side so the effect of the choice
# is visible rather than assumed. Step 2 already showed the two agree closely
# for the main conditions.
#
# Figure 5 is redrawn with the unrarefied panel as the primary marker and the
# rarefied value shown beside it where one exists.
#
# Writes: reanalysis_paper2/results/p2_step5b_specificity_all.txt
#         reanalysis_paper2/results/p2_step5b_specificity_all.tsv
#         reanalysis_paper2/figures/P2_Fig5_gradient_specificity.pdf  (replaced)
# --------------------------------------------------------------------------
suppressMessages({library(glmnet)})
dir.create("reanalysis_paper2/figures", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis_paper2/results/p2_step5b_specificity_all.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
set.seed(1)
MM <- 1 / 25.4; W2 <- 183 * MM
PAL <- c(micro = "#1f4e79", age = "#c0504d", depth = "#7f7f7f", grey = "#d9d9d9",
         local = "#1f4e79", sys = "#c0504d", reg = "#e8a33d")
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
SITE <- c(
  aphthous_stomatitis = "local oral", edentulous = "local oral",
  oral_disease_unspecified = "local oral", oral_verrucous_hyperplasia = "local oral",
  positive_periodontal_index = "local oral", precancerous_lesion = "local oral",
  oral_lichen_planus = "local oral", periodontitis = "local oral",
  oscc = "local oral", hnscc = "local oral",
  oral_health_global_grade_1 = "local oral", oral_health_global_grade_2 = "local oral",
  oral_health_global_grade_3 = "local oral", oral_submucous_fibrosis = "local oral",
  chronic_tonsillitis = "regional",
  crohn_gi_arm_cd = "systemic", crohn_gi_arm_gi = "systemic",
  crohn_gi_arm_rcd = "systemic", gerd = "systemic", hiv = "systemic",
  iga_nephropathy = "systemic", pcos_patient_arm = "systemic",
  type_2_diabetes = "systemic", ulcerative_colitis = "systemic",
  sjogren_s_syndrome = "systemic")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
AUC <- function(s, y) {
  ok <- is.finite(s) & !is.na(y); s <- s[ok]; y <- y[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 2 || n0 < 2) return(NA_real_)
  (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
sfold <- function(y, k = 5) {
  f <- integer(length(y))
  for (lv in unique(y)) { i <- which(y == lv); f[i] <- rep(1:k, length.out = length(i)) }
  f
}

G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
say("unrarefied matrix: %d samples (no depth threshold beyond the 3,000 bacterial\n", nrow(G))
say("read floor already applied during processing)\n\n")

fs <- sort(list.files("reanalysis_paper2/data", pattern = "^cc_.*\\.tsv$", full.names = TRUE))
say("  %-30s %-11s %5s %5s | %7s %7s %7s\n", "condition", "site", "case", "ctrl",
    "microb", "age", "depth")
ROWS <- list()
for (f in fs) {
  tag <- sub("^cc_", "", sub("\\.tsv$", "", basename(f)))
  d <- read.delim(f, stringsAsFactors = FALSE)
  d <- d[d$run_accession %in% rownames(G), , drop = FALSE]
  if (!nrow(d)) next
  d$y <- as.integer(d$arm == "case"); d$age <- suppressWarnings(as.numeric(d$age))
  d$depth <- rowSums(G[d$run_accession, , drop = FALSE])
  site <- if (tag %in% names(SITE)) SITE[[tag]] else "unclassified"
  am <- aa <- ad <- rep(NA_real_, 5); k <- sfold(d$y)
  for (q in 1:5) {
    tr <- k != q; te <- k == q
    if (sum(d$y[tr] == 1) < 5 || sum(d$y[tr] == 0) < 5 ||
        sum(d$y[te] == 1) < 2 || sum(d$y[te] == 0) < 2) next
    Mt <- G[d$run_accession[tr], , drop = FALSE]
    Kq <- setdiff(colnames(Mt)[colMeans(Mt > 0) > 0.10], CT)
    if (length(Kq) < 10) next
    X <- clr(G[d$run_accession, Kq, drop = FALSE])
    cvq <- cv.glmnet(X[tr, , drop = FALSE], d$y[tr], family = "binomial", alpha = 0.5,
                     foldid = sfold(d$y[tr]), standardize = TRUE)
    am[q] <- AUC(as.numeric(predict(cvq, X[te, , drop = FALSE], s = "lambda.min")), d$y[te])
    if (sum(tr & is.finite(d$age)) > 10) {
      gq <- suppressWarnings(glm(y ~ age, binomial, data = d[tr & is.finite(d$age), ]))
      aa[q] <- AUC(predict(gq, d[te, ]), d$y[te])
    }
    gd <- suppressWarnings(glm(y ~ log(depth), binomial, data = d[tr, ]))
    ad[q] <- AUC(predict(gd, d[te, ]), d$y[te])
  }
  if (sum(is.finite(am)) < 3) {
    say("  %-30s %-11s %5d %5d | too few usable folds\n", tag, site,
        sum(d$y == 1), sum(d$y == 0)); next }
  say("  %-30s %-11s %5d %5d | %7.3f %7.3f %7.3f\n", tag, site, sum(d$y == 1),
      sum(d$y == 0), mean(am, na.rm = TRUE), mean(aa, na.rm = TRUE), mean(ad, na.rm = TRUE))
  ROWS[[length(ROWS) + 1]] <- data.frame(condition = tag, site = site,
    n_cohorts = length(unique(d$cohort_id)), n_case = sum(d$y == 1), n_ctrl = sum(d$y == 0),
    auc_micro = mean(am, na.rm = TRUE), auc_age = mean(aa, na.rm = TRUE),
    auc_depth = mean(ad, na.rm = TRUE), folds = sum(is.finite(am)),
    stringsAsFactors = FALSE)
}
S <- do.call(rbind, ROWS); rownames(S) <- NULL

old <- if (file.exists("reanalysis_paper2/results/p2_step5_specificity.tsv"))
  read.delim("reanalysis_paper2/results/p2_step5_specificity.tsv", stringsAsFactors = FALSE) else NULL
if (!is.null(old)) {
  S$auc_micro_rarefied <- old$auc_micro[match(S$condition, old$condition)]
  S$n_case_rarefied    <- old$n_case[match(S$condition, old$condition)]
  say("\n  rarefied against unrarefied, where both exist:\n\n")
  cm <- S[is.finite(S$auc_micro_rarefied), ]
  print(data.frame(condition = cm$condition, site = cm$site,
                   unrarefied = round(cm$auc_micro, 3),
                   rarefied = round(cm$auc_micro_rarefied, 3),
                   difference = round(cm$auc_micro - cm$auc_micro_rarefied, 3)),
        row.names = FALSE)
  say("\n  mean absolute difference %.3f over %d conditions\n",
      mean(abs(cm$auc_micro - cm$auc_micro_rarefied), na.rm = TRUE), nrow(cm))
  say("  recovered by dropping the rarefaction filter: %s\n",
      paste(setdiff(S$condition, old$condition), collapse = ", "))
}
write.table(S, "reanalysis_paper2/results/p2_step5b_specificity_all.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)
say("\n  medians by site, unrarefied:\n")
for (st in unique(S$site)) {
  z <- S[S$site == st, ]
  say("    %-12s %2d conditions | microbiome %.3f | age %.3f | depth %.3f\n", st, nrow(z),
      median(z$auc_micro, na.rm = TRUE), median(z$auc_age, na.rm = TRUE),
      median(z$auc_depth, na.rm = TRUE))
}
sy <- S[S$site == "systemic" & is.finite(S$auc_micro), ]
say("\n  local oral above 0.80: %d of %d\n",
    sum(S$auc_micro > 0.8 & S$site == "local oral"), sum(S$site == "local oral"))
if (nrow(sy)) {
  j <- which.max(sy$auc_micro)
  say("  systemic maximum %.3f (%s), its own age benchmark %.3f\n",
      sy$auc_micro[j], sy$condition[j], sy$auc_age[j])
  say("  systemic conditions exceeding 0.80: %d of %d\n",
      sum(sy$auc_micro > 0.8), nrow(sy))
}

# ---------------------------------------------------------------- Figure 5
S5 <- if (file.exists("reanalysis_paper2/results/p2_step5.rds"))
  readRDS("reanalysis_paper2/results/p2_step5.rds") else NULL
pdf("reanalysis_paper2/figures/P2_Fig5_gradient_specificity.pdf", width = W2,
    height = 92 * MM)
layout(matrix(1:2, nrow = 1), widths = c(1, 1.55))
par(mar = c(3.8, 3.9, 2.8, 0.8), mgp = c(2.4, 0.5, 0), tcl = -0.25, cex.axis = 0.72,
    cex.lab = 0.8)
if (!is.null(S5) && !is.null(S5$relvas)) {
  RV <- S5$relvas; g <- S5$gradient
  boxplot(score ~ grade, RV, col = PAL["grey"], border = PAL["micro"], outline = FALSE,
          xlab = "clinical oral-health grade", ylab = "periodontitis model score",
          lwd = 0.9, staplewex = 0)
  set.seed(2)
  points(jitter(RV$grade + 1, 0.6), RV$score, pch = 16, cex = 0.55,
         col = rgb(31/255, 78/255, 121/255, 0.5))
  mtext(sprintf("score vs grade  rho %.3f, P = %.1e", g$rho_score, g$p_score),
        side = 3, line = 1.1, cex = 0.66, adj = 0)
  mtext(sprintf("age vs grade  rho %.3f, P = %.2f", g$rho_age_grade, g$p_age_grade),
        side = 3, line = 0.3, cex = 0.66, adj = 0, col = PAL["age"])
  mtext(sprintf("n = %d, model trained on two unrelated clinical cohorts", nrow(RV)),
        side = 3, line = -0.5, cex = 0.6, adj = 0, col = PAL["depth"])
} else {
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  text(0.5, 0.5, "p2_step5.rds not found", cex = 0.7, col = PAL["depth"])
}
mtext("a", side = 3, line = 1.6, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
par(mar = c(3.8, 11.2, 2.8, 0.8))
Sp <- S[order(factor(S$site, levels = c("systemic","regional","local oral")),
              S$auc_micro), ]
yy <- seq_len(nrow(Sp))
cl <- ifelse(Sp$site == "local oral", PAL["local"],
      ifelse(Sp$site == "systemic", PAL["sys"], PAL["reg"]))
plot(NA, xlim = c(0.3, 1.0), ylim = c(0.5, nrow(Sp) + 0.5), axes = FALSE,
     xlab = "AUC, same-study five-fold", ylab = "")
abline(v = 0.5, lty = 2, col = PAL["depth"])
abline(v = 0.8, lty = 3, col = PAL["grey"])
axis(1, at = seq(0.3, 1, 0.1))
axis(2, at = yy, labels = gsub("_", " ", Sp$condition), las = 1, lwd = 0, cex.axis = 0.6)
segments(Sp$auc_age, yy, Sp$auc_micro, yy, col = PAL["grey"], lwd = 1.1)
points(Sp$auc_age, yy, pch = 4, cex = 0.7, col = PAL["depth"])
if ("auc_micro_rarefied" %in% names(Sp))
  points(Sp$auc_micro_rarefied, yy, pch = 1, cex = 0.7, col = cl)
points(Sp$auc_micro, yy, pch = 19, cex = 1.0, col = cl)
legend("bottomright", bty = "n", cex = 0.58, pch = c(19, 19, 19, 1, 4),
       col = c(PAL["local"], PAL["reg"], PAL["sys"], PAL["depth"], PAL["depth"]),
       legend = c("local oral", "regional", "systemic", "rarefied", "age only"))
mtext("b", side = 3, line = 1.6, at = par("usr")[1], cex = 0.95, font = 2, adj = 0)
dev.off()
say("\nredrew reanalysis_paper2/figures/P2_Fig5_gradient_specificity.pdf with %d conditions\n",
    nrow(Sp))
say("wrote p2_step5b_specificity_all.txt and .tsv\n")
sink()
