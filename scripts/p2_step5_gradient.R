# --------------------------------------------------------------------------
# PAPER 2, STEP 5: the oral-health gradient, and the specificity panel
#
# PART A  Does a periodontitis model trained on two Iberian clinical cohorts
#   order an unseen cohort by clinical severity? RELVAS21_EU carries graded
#   oral-health assessments: grade 0 (controls), 1, 2 and 3. A model trained on
#   SPAIN_74796 and PORTUGAL_74247 only is applied to it, and the score is
#   tested against grade. Three things are reported together:
#     - the score-grade correlation and the grade 0 vs grade 3 separation
#     - the AGE-grade correlation, because if age tracks grade then so will
#       anything age-associated
#     - an age-only model's score against grade, as the benchmark
#   Step 1 showed grade 3 is the YOUNGEST group (39.9 years against 42.5 for
#   grade 0), so age cannot produce an increasing gradient here. That makes this
#   the cleanest severity test in the corpus, and it is worth stating that the
#   design rules out age rather than adjusting for it.
#
# PART B  The specificity panel. Fourteen conditions exist in a single cohort
#   with both arms. Each gets a within-cohort five-fold classification with the
#   same age-only and depth-only benchmarks. The structural claim paper 2 needs
#   is that LOCAL oral disease is detectable in saliva while SYSTEMIC disease is
#   not. If diabetes, GERD, HIV, IgA nephropathy, Crohn disease and PCOS all sit
#   near chance in the same corpus, with the same pipeline and the same model,
#   then the OSCC and periodontitis results are not an artefact of the method.
#   If some systemic condition classifies well, that claim fails and the paper
#   has to say so.
#
# Conditions are labelled local or systemic BEFORE the results are seen; the
# labels are in the SITE list below and any condition not listed is reported as
# unclassified rather than quietly assigned.
#
# Writes: reanalysis_paper2/results/p2_step5_gradient.txt
#         reanalysis_paper2/results/p2_step5_gradient.tsv
#         reanalysis_paper2/results/p2_step5_specificity.tsv
#         reanalysis_paper2/results/p2_step5.rds
# --------------------------------------------------------------------------
suppressMessages({library(glmnet); library(vegan)})
dir.create("reanalysis_paper2/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis_paper2/results/p2_step5_gradient.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
set.seed(1)

DEPTH <- 10000
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
# declared before any result is seen
SITE <- c(
  aphthous_stomatitis = "local oral", edentulous = "local oral",
  oral_disease_unspecified = "local oral", oral_verrucous_hyperplasia = "local oral",
  positive_periodontal_index = "local oral", precancerous_lesion = "local oral",
  oral_lichen_planus = "local oral", periodontitis = "local oral",
  oscc = "local oral", hnscc = "local oral",
  oral_health_global_grade_1 = "local oral", oral_health_global_grade_2 = "local oral",
  oral_health_global_grade_3 = "local oral",
  chronic_tonsillitis = "regional",
  crohn_gi_arm_cd = "systemic", crohn_gi_arm_gi = "systemic",
  crohn_gi_arm_rcd = "systemic", gerd = "systemic", hiv = "systemic",
  iga_nephropathy = "systemic", pcos_patient_arm = "systemic",
  type_2_diabetes = "systemic", ulcerative_colitis = "systemic",
  sjogren_s_syndrome = "systemic", oral_submucous_fibrosis = "local oral")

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
dep <- rowSums(G); keepd <- dep >= DEPTH
GR <- matrix(NA_real_, nrow(G), ncol(G), dimnames = dimnames(G))
GR[keepd, ] <- suppressWarnings(rrarefy(G[keepd, , drop = FALSE], DEPTH))
sm <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE)
au <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE)
D <- merge(sm, au[, c("run_accession","status","condition")], by = "run_accession")
D <- D[D$run_accession %in% rownames(G) & !is.na(GR[D$run_accession, 1]), ]
D$age <- suppressWarnings(as.numeric(D$age))
say("rarefied to %s reads: %d samples usable\n", format(DEPTH, big.mark = ","), nrow(D))

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART A  oral-health gradient: periodontitis model applied to RELVAS21_EU\n\n")
R <- D[D$cohort_id == "RELVAS21_EU", , drop = FALSE]
R$grade <- NA_integer_
R$grade[R$status %in% c("healthy","healthy_B")] <- 0L
for (g in 1:3) R$grade[!is.na(R$condition) &
  R$condition == sprintf("oral health Global_Grade_%d", g)] <- g
R <- R[!is.na(R$grade), , drop = FALSE]
say("  RELVAS21_EU graded samples: %d\n", nrow(R))
print(table(grade = R$grade))
say("\n  age by grade (step 1 showed grade 3 is the youngest, which rules out age):\n")
ab <- aggregate(age ~ grade, R, function(v) c(n = length(v), mean = round(mean(v), 1),
                                              sd = round(sd(v), 1)))
print(data.frame(grade = ab$grade, n = ab$age[, "n"], mean_age = ab$age[, "mean"],
                 sd_age = ab$age[, "sd"]), row.names = FALSE)
ra <- suppressWarnings(cor.test(R$age, R$grade, method = "spearman"))
say("  age against grade: rho %.3f, P %.3g  <- should NOT be positive and significant\n",
    ra$estimate, ra$p.value)

pc <- read.delim("reanalysis_paper2/data/cc_periodontitis.tsv", stringsAsFactors = FALSE)
pc <- pc[pc$run_accession %in% rownames(G) & !is.na(GR[pc$run_accession, 1]), ]
pc$y <- as.integer(pc$arm == "case"); pc$age <- suppressWarnings(as.numeric(pc$age))
say("\n  training set: %d periodontitis cases, %d controls, cohorts %s\n",
    sum(pc$y == 1), sum(pc$y == 0), paste(unique(pc$cohort_id), collapse = " + "))

Mtr <- GR[pc$run_accession, , drop = FALSE]
K <- setdiff(colnames(Mtr)[colMeans(Mtr > 0) > 0.10], CT)
Xtr <- clr(GR[pc$run_accession, K, drop = FALSE])
Xte <- clr(GR[R$run_accession,  K, drop = FALSE])
cv <- cv.glmnet(Xtr, pc$y, family = "binomial", alpha = 0.5,
                foldid = sfold(pc$y), standardize = TRUE)
R$score <- as.numeric(predict(cv, Xte, s = "lambda.min"))
ga <- suppressWarnings(glm(y ~ age, binomial, data = pc[is.finite(pc$age), ]))
R$score_age <- as.numeric(predict(ga, R))
say("  model: %d genera, %d selected\n\n", length(K),
    sum(as.matrix(coef(cv, s = "lambda.min"))[-1, 1] != 0))

sb <- aggregate(score ~ grade, R, function(v) c(mean = round(mean(v), 3),
                                                median = round(median(v), 3)))
say("  microbiome score by grade:\n")
print(data.frame(grade = sb$grade, mean = sb$score[, "mean"],
                 median = sb$score[, "median"]), row.names = FALSE)
rs <- suppressWarnings(cor.test(R$score, R$grade, method = "spearman"))
rsa <- suppressWarnings(cor.test(R$score_age, R$grade, method = "spearman"))
kw <- kruskal.test(score ~ factor(grade), R)
say("\n  score against grade  rho %.3f, P %.3g   (Kruskal-Wallis P %.3g)\n",
    rs$estimate, rs$p.value, kw$p.value)
say("  age-only score against grade  rho %.3f, P %.3g   <- the benchmark\n",
    rsa$estimate, rsa$p.value)
a_any <- AUC(R$score, as.integer(R$grade > 0))
a_g3  <- AUC(R$score[R$grade %in% c(0, 3)], as.integer(R$grade[R$grade %in% c(0, 3)] == 3))
b_any <- AUC(R$score_age, as.integer(R$grade > 0))
b_g3  <- AUC(R$score_age[R$grade %in% c(0, 3)],
             as.integer(R$grade[R$grade %in% c(0, 3)] == 3))
say("\n  grade 0 vs any disease   microbiome %.3f | age %.3f\n", a_any, b_any)
say("  grade 0 vs grade 3       microbiome %.3f | age %.3f\n", a_g3, b_g3)
GRD <- data.frame(rho_score = rs$estimate, p_score = rs$p.value,
                  rho_age = rsa$estimate, p_age = rsa$p.value,
                  rho_age_grade = ra$estimate, p_age_grade = ra$p.value,
                  auc_any = a_any, auc_any_age = b_any, auc_g3 = a_g3, auc_g3_age = b_g3,
                  n = nrow(R), row.names = NULL)
write.table(cbind(GRD), "reanalysis_paper2/results/p2_step5_gradient.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
say("\n  The claim is only safe if the score-grade correlation is clearly positive\n")
say("  AND the age-grade correlation is not. Both are printed above.\n")

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("PART B  specificity panel: within-cohort five-fold, every single-cohort condition\n")
say("        local oral versus systemic, labelled before the results were seen\n\n")
fs <- list.files("reanalysis_paper2/data", pattern = "^cc_.*\\.tsv$", full.names = TRUE)
say("  %d case-control files found\n\n", length(fs))
say("  %-30s %-11s %5s %5s | %7s %7s %7s\n", "condition", "site", "case", "ctrl",
    "microb", "age", "depth")
SROWS <- list()
for (f in sort(fs)) {
  tag <- sub("^cc_", "", sub("\\.tsv$", "", basename(f)))
  d <- read.delim(f, stringsAsFactors = FALSE)
  d <- d[d$run_accession %in% rownames(G) & !is.na(GR[d$run_accession, 1]), ]
  if (!nrow(d)) next
  d$y <- as.integer(d$arm == "case"); d$age <- suppressWarnings(as.numeric(d$age))
  d$depth <- rowSums(G[d$run_accession, , drop = FALSE])
  site <- if (tag %in% names(SITE)) SITE[[tag]] else "unclassified"
  ncoh <- length(unique(d$cohort_id))
  am <- aa <- ad <- rep(NA_real_, 5)
  k <- sfold(d$y)
  for (q in 1:5) {
    tr <- k != q; te <- k == q
    if (sum(d$y[tr] == 1) < 5 || sum(d$y[tr] == 0) < 5 ||
        sum(d$y[te] == 1) < 2 || sum(d$y[te] == 0) < 2) next
    Mt <- GR[d$run_accession[tr], , drop = FALSE]
    Kq <- setdiff(colnames(Mt)[colMeans(Mt > 0) > 0.10], CT)
    if (length(Kq) < 10) next
    X <- clr(GR[d$run_accession, Kq, drop = FALSE])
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
  say("  %-30s %-11s %5d %5d | %7.3f %7.3f %7.3f\n", tag, site,
      sum(d$y == 1), sum(d$y == 0), mean(am, na.rm = TRUE), mean(aa, na.rm = TRUE),
      mean(ad, na.rm = TRUE))
  SROWS[[length(SROWS) + 1]] <- data.frame(condition = tag, site = site,
    n_cohorts = ncoh, n_case = sum(d$y == 1), n_ctrl = sum(d$y == 0),
    auc_micro = mean(am, na.rm = TRUE), auc_age = mean(aa, na.rm = TRUE),
    auc_depth = mean(ad, na.rm = TRUE), folds = sum(is.finite(am)),
    stringsAsFactors = FALSE)
}
if (length(SROWS)) {
  S <- do.call(rbind, SROWS); rownames(S) <- NULL
  write.table(S, "reanalysis_paper2/results/p2_step5_specificity.tsv", sep = "\t",
              row.names = FALSE, quote = FALSE)
  say("\n  medians by site, which is the structural claim:\n")
  for (st in unique(S$site)) {
    z <- S[S$site == st, ]
    say("    %-12s %2d conditions | microbiome %.3f | age %.3f | depth %.3f\n",
        st, nrow(z), median(z$auc_micro, na.rm = TRUE), median(z$auc_age, na.rm = TRUE),
        median(z$auc_depth, na.rm = TRUE))
  }
  say("\n  Note these are WITHIN-cohort figures and so are optimistic by construction:\n")
  say("  paper 1 showed exactly that. They are comparable to each other, which is all\n")
  say("  the specificity claim requires, and must not be compared with the\n")
  say("  cross-cohort AUCs from steps 2 to 4.\n")
  loc <- median(S$auc_micro[S$site == "local oral"], na.rm = TRUE)
  sys <- median(S$auc_micro[S$site == "systemic"], na.rm = TRUE)
  say("\n  local oral %.3f against systemic %.3f, difference %+.3f\n", loc, sys, loc - sys)
  say("  If systemic conditions sit near 0.5 while local oral disease does not, the\n")
  say("  specificity claim holds. If a systemic condition classifies well, say so.\n")
}
saveRDS(list(gradient = GRD, relvas = R[, c("run_accession","grade","age","score","score_age")],
             specificity = if (length(SROWS)) do.call(rbind, SROWS) else NULL),
        "reanalysis_paper2/results/p2_step5.rds")
say("\nwrote p2_step5_gradient.txt, p2_step5_gradient.tsv, p2_step5_specificity.tsv, p2_step5.rds\n")
sink()
