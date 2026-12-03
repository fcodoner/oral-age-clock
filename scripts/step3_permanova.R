# --------------------------------------------------------------------------
# Step 3: variance decomposition on the verified-healthy corpus
#
# Runs on every verified-healthy sample, not only the fold-eligible ones:
# fold eligibility exists for the age model, the PERMANOVA wants all cohorts.
#
# Feature sets are rederived on each corpus. The 10% prevalence filter and the
# contaminant list were originally computed on the old 4,426-sample pool and
# cannot be carried over.
#
# Writes: reanalysis/results/permanova_<mode>.rds
#         reanalysis/results/step3_summary.txt
# Reads : features/genus_counts.rds, reanalysis/data/analysis_set_*.tsv
# --------------------------------------------------------------------------
suppressMessages({library(vegan)})
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/step3_summary.txt", split = TRUE)
cat("vegan", as.character(packageVersion("vegan")), "\n")

CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")

stopifnot(file.exists("features/genus_counts.rds"))
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
cat("genus matrix:", nrow(G), "samples x", ncol(G), "genera\n")

MODES <- c("triad_excluded_A", "triad_all_A", "triad_excluded_AB", "triad_all_AB")
R <- list()

for (mode in MODES) {
  f <- sprintf("reanalysis/data/analysis_set_%s.tsv", mode)
  if (!file.exists(f)) { cat("\n--- skip, not found:", f, "\n"); next }
  sm <- read.delim(f, stringsAsFactors = FALSE)

  keep <- intersect(sm$run_accession, rownames(G))
  if (length(keep) < 50) { cat("\n--- skip", mode, ": only", length(keep), "samples in the matrix\n"); next }
  sm <- sm[match(keep, sm$run_accession), , drop = FALSE]
  M  <- G[keep, , drop = FALSE]

  # --- feature sets rederived on THIS pool
  prev  <- colMeans(M > 0)
  K_all <- colnames(M)[prev > 0.10]          # contaminants retained: PERMANOVA set
  K_mod <- setdiff(K_all, CT)                # contaminants removed: modelling set
  cat(sprintf("\n=========================================================\n%s\n", mode))
  cat(sprintf("  %d samples, %d cohorts\n", nrow(M), length(unique(sm$cohort_id))))
  cat(sprintf("  genera at >10%% prevalence: %d  (%d after removing %d contaminant genera)\n",
              length(K_all), length(K_mod), length(intersect(K_all, CT))))
  cat(sprintf("  samples per cohort: min %d, median %d, max %d\n",
              min(table(sm$cohort_id)), median(table(sm$cohort_id)), max(table(sm$cohort_id))))

  # --- Bray-Curtis on relative abundances of the retained genera
  A  <- M[, K_all, drop = FALSE]
  RA <- A / pmax(rowSums(A), 1)
  D  <- vegdist(RA, method = "bray")

  # --- terms: keep only those present and non-constant, drop incomplete rows
  sm$cohort <- factor(sm$cohort_id)
  sm$age    <- suppressWarnings(as.numeric(sm$age))
  cand <- c("age", "sex", "region", "route")
  use  <- cand[sapply(cand, function(v)
            v %in% names(sm) && length(unique(na.omit(sm[[v]]))) > 1)]
  dropped <- setdiff(cand, use)
  if (length(dropped)) cat("  constant or absent, dropped:", paste(dropped, collapse = ", "), "\n")

  ok <- stats::complete.cases(sm[, c(use, "cohort"), drop = FALSE])
  if (sum(!ok)) {
    cat(sprintf("  %d of %d rows dropped for missing covariates\n", sum(!ok), nrow(sm)))
    sm <- sm[ok, , drop = FALSE]
    RA <- RA[ok, , drop = FALSE]
    D  <- vegdist(RA, method = "bray")
  }
  cat("  terms:", paste(c(use, "cohort"), collapse = " + "), "\n")

  # --- sequential decomposition in both orders; order matters and both are reported
  f_study <- as.formula(paste("D ~ cohort +", paste(use, collapse = " + ")))
  f_age   <- as.formula(paste("D ~", paste(use, collapse = " + "), "+ cohort"))
  a_study <- adonis2(f_study, data = sm, permutations = 999, by = "terms")
  a_age   <- adonis2(f_age,   data = sm, permutations = 999, by = "terms")

  pct <- function(a) {
    v <- a$R2; names(v) <- rownames(a)
    v <- v[!names(v) %in% c("Residual", "Total")]
    round(100 * v, 3)
  }
  cat("\n  study-entered-first, % of variance:\n");  print(pct(a_study))
  cat("  age-entered-first,   % of variance:\n");    print(pct(a_age))
  cat(sprintf("  total explained: %.2f%% (study first) / %.2f%% (age first)\n",
              sum(pct(a_study)), sum(pct(a_age))))

  # --- dispersion homogeneity, the PERMANOVA assumption
  bd <- betadisper(D, sm$cohort)
  pt <- permutest(bd, permutations = 999)
  cat(sprintf("\n  betadisper F = %.3f, p = %.4f\n",
              pt$tab[1, "F"], pt$tab[1, "Pr(>F)"]))
  cat(sprintf("  mean distance-to-centroid range across cohorts: %.3f to %.3f\n",
              min(tapply(bd$distances, sm$cohort, mean)),
              max(tapply(bd$distances, sm$cohort, mean))))

  R[[mode]] <- list(n = nrow(sm), cohorts = nlevels(droplevels(sm$cohort)),
                    K_all = K_all, K_mod = K_mod,
                    adonis_study_first = a_study, adonis_age_first = a_age,
                    betadisper = pt,
                    dispersion_by_cohort = tapply(bd$distances, sm$cohort, mean))
  saveRDS(R[[mode]], sprintf("reanalysis/results/permanova_%s.rds", mode))
}

cat("\n=========================================================\n")
cat("comparison with the superseded analysis (4,426 samples, 45 cohorts):\n")
cat("  study-first: age 0.14  sex 0.05  region 6.15  route 1.70  cohort 27.69  total 35.54\n")
cat("  age-first:   age 0.84  sex 2.30  region 5.71  route 2.15  cohort 24.73\n")
cat("\nwrote reanalysis/results/permanova_*.rds and step3_summary.txt\n")
sink()
