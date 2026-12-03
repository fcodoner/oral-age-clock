# --------------------------------------------------------------------------
# PAPER 2, STEP 4: proper intervals, marker panel, reduced panel
#
# PART A  Nested bootstrap for the matched estimates.
#   Step 3 reported brackets on the matched rows that were the spread across 200
#   random matchings. That measures how much the answer depends on which pairs
#   were drawn, not sampling uncertainty in the participants, and it is too
#   narrow to be a confidence interval: LEE17_CN's matched bracket
#   [0.715, 0.751] was narrower than its unmatched bootstrap interval
#   [0.666, 0.791], which is the wrong way round. Here each draw resamples
#   participants with replacement FIRST, then matches within that resample,
#   then computes the AUC, so both sources of variation propagate. These are
#   the intervals to publish.
#
# PART B  Marker extraction. For every leave-one-cohort-out fold, the non-zero
#   elastic-net coefficients are recorded. Genera selected in every fold, with a
#   consistent sign, are the candidate markers; the direction matters as much as
#   the frequency, because a genus selected in all folds with inconsistent sign
#   is fitting fold-specific structure.
#
# PART C  Reduced panel. For each fold, the top k genera are chosen from the
#   model trained on THAT fold's training cohorts only, a new model is fitted on
#   those k genera alone, and the held-out cohort is predicted. Panel selection
#   therefore never sees the held-out cohort. This is the question that decides
#   whether a targeted qPCR assay of a few dozen taxa could replace sequencing.
#
# Writes: reanalysis_paper2/results/p2_step4_panels.txt
#         reanalysis_paper2/results/p2_step4_markers.tsv
#         reanalysis_paper2/results/p2_step4_panel_auc.tsv
#         reanalysis_paper2/results/p2_step4.rds
# Runtime: several minutes; the nested bootstrap is the slow part.
# --------------------------------------------------------------------------
suppressMessages({library(glmnet); library(vegan)})
dir.create("reanalysis_paper2/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis_paper2/results/p2_step4_panels.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
set.seed(1)

DEPTH <- 10000; NBOOT <- 1000; TOL <- 5
PANELS <- c(10, 20, 30, 50)
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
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
match_once <- function(age, y, tol) {
  i1 <- which(y == 1); ci <- i1[sample.int(length(i1))]
  oi <- which(y == 0); used <- logical(length(oi)); keep <- integer(0)
  for (a in ci) {
    cand <- which(!used & is.finite(age[oi]) & abs(age[oi] - age[a]) <= tol)
    if (!length(cand)) next
    p <- cand[sample.int(length(cand), 1)]
    used[p] <- TRUE; keep <- c(keep, a, oi[p])
  }
  keep
}

G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
dep <- rowSums(G); keepd <- dep >= DEPTH
GR <- matrix(NA_real_, nrow(G), ncol(G), dimnames = dimnames(G))
GR[keepd, ] <- suppressWarnings(rrarefy(G[keepd, , drop = FALSE], DEPTH))
say("rarefied to %s reads: %d of %d samples retained\n\n",
    format(DEPTH, big.mark = ","), sum(keepd), nrow(G))

load_cc <- function(tag) {
  f <- sprintf("reanalysis_paper2/data/cc_%s.tsv", tag)
  if (!file.exists(f)) return(NULL)
  d <- read.delim(f, stringsAsFactors = FALSE)
  d <- d[d$run_accession %in% rownames(G), , drop = FALSE]
  d$y <- as.integer(d$arm == "case")
  d$age <- suppressWarnings(as.numeric(d$age))
  d
}

# one fold: full model, its coefficients, and reduced-panel refits
run_fold <- function(d, tr, te) {
  r <- d$run_accession; ok <- !is.na(GR[r, 1]); tr <- tr & ok; te <- te & ok
  if (sum(d$y[tr] == 1) < 5 || sum(d$y[tr] == 0) < 5 ||
      sum(d$y[te] == 1) < 3 || sum(d$y[te] == 0) < 3) return(NULL)
  Mtr <- GR[r[tr], , drop = FALSE]
  K <- setdiff(colnames(Mtr)[colMeans(Mtr > 0) > 0.10], CT)
  if (length(K) < 10) return(NULL)
  X <- clr(GR[r, K, drop = FALSE])
  cv <- cv.glmnet(X[tr, , drop = FALSE], d$y[tr], family = "binomial", alpha = 0.5,
                  foldid = sfold(d$y[tr]), standardize = TRUE)
  cf <- as.matrix(coef(cv, s = "lambda.min"))
  cf <- cf[rownames(cf) != "(Intercept)", 1]
  cf <- cf[cf != 0]
  sc <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
  ga <- suppressWarnings(glm(y ~ age, binomial, data = d[tr & is.finite(d$age), ]))
  sa <- as.numeric(predict(ga, d[te, ]))

  # reduced panels, selected from THIS fold's training model only
  pa <- list()
  ord <- names(sort(abs(cf), decreasing = TRUE))
  for (k in PANELS) {
    if (length(ord) < k) { pa[[as.character(k)]] <- NA_real_; next }
    sel <- ord[seq_len(k)]
    cv2 <- cv.glmnet(X[tr, sel, drop = FALSE], d$y[tr], family = "binomial", alpha = 0.5,
                     foldid = sfold(d$y[tr]), standardize = TRUE)
    pa[[as.character(k)]] <- AUC(as.numeric(predict(cv2, X[te, sel, drop = FALSE],
                                                    s = "lambda.min")), d$y[te])
  }
  list(y = d$y[te], age = d$age[te], micro = sc, ageonly = sa,
       coefs = cf, n_genera = length(K), panels = unlist(pa),
       auc_full = AUC(sc, d$y[te]))
}

# nested bootstrap: resample participants, THEN match, THEN score
nested <- function(z, tol = TOL, B = NBOOT) {
  i1 <- which(z$y == 1); i0 <- which(z$y == 0)
  if (length(i1) < 4 || length(i0) < 4) return(NULL)
  vm <- va <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    idx <- c(i1[sample.int(length(i1), length(i1), replace = TRUE)],
             i0[sample.int(length(i0), length(i0), replace = TRUE)])
    yy <- z$y[idx]; aa <- z$age[idx]
    k <- match_once(aa, yy, tol)
    if (length(k) < 10) next
    vm[b] <- AUC(z$micro[idx][k], yy[k])
    va[b] <- AUC(z$ageonly[idx][k], yy[k])
  }
  if (sum(is.finite(vm)) < 100) return(NULL)
  c(micro = mean(vm, na.rm = TRUE),
    micro_lo = unname(quantile(vm, .025, na.rm = TRUE)),
    micro_hi = unname(quantile(vm, .975, na.rm = TRUE)),
    age = mean(va, na.rm = TRUE),
    age_lo = unname(quantile(va, .025, na.rm = TRUE)),
    age_hi = unname(quantile(va, .975, na.rm = TRUE)),
    draws = sum(is.finite(vm)))
}

FOLDS <- list(); AROWS <- list(); PROWS <- list()
do_condition <- function(tag, label, markers = TRUE) {
  d <- load_cc(tag); if (is.null(d)) { say("  missing cc_%s.tsv\n", tag); return(invisible()) }
  cohs <- sort(unique(d$cohort_id))
  say("=========================================================\n%s\n\n", label)
  for (f in cohs) {
    z <- run_fold(d, d$cohort_id != f, d$cohort_id == f)
    if (is.null(z)) { say("  %-18s skipped\n", f); next }
    FOLDS[[paste(tag, f, sep = "|")]] <<- z
    nb <- nested(z)
    say("  %-18s n %3d/%3d | unmatched %.3f | %d genera selected\n",
        f, sum(z$y == 1), sum(z$y == 0), z$auc_full, length(z$coefs))
    if (is.null(nb)) say("    nested bootstrap: too few matchable draws\n") else {
      say("    matched, nested bootstrap  microbiome %.3f [%.3f, %.3f] | age %.3f [%.3f, %.3f]\n",
          nb["micro"], nb["micro_lo"], nb["micro_hi"], nb["age"], nb["age_lo"], nb["age_hi"])
      AROWS[[length(AROWS) + 1]] <<- data.frame(condition = tag, cohort = f,
        n_case = sum(z$y == 1), n_ctrl = sum(z$y == 0), auc_unmatched = z$auc_full,
        auc_matched = nb["micro"], lo = nb["micro_lo"], hi = nb["micro_hi"],
        age_matched = nb["age"], age_lo = nb["age_lo"], age_hi = nb["age_hi"],
        draws = nb["draws"], stringsAsFactors = FALSE)
    }
    if (!is.null(z$panels)) {
      say("    reduced panel  %s\n", paste(sprintf("k=%s %.3f", names(z$panels), z$panels),
                                           collapse = "  "))
      PROWS[[length(PROWS) + 1]] <<- data.frame(condition = tag, cohort = f,
        k = as.integer(names(z$panels)), auc = as.numeric(z$panels),
        auc_full = z$auc_full, n_genera_full = z$n_genera, stringsAsFactors = FALSE)
    }
  }
  if (markers) {
    ks <- grep(paste0("^", tag, "\\|"), names(FOLDS), value = TRUE)
    if (length(ks) >= 2) {
      all_g <- unique(unlist(lapply(ks, function(k) names(FOLDS[[k]]$coefs))))
      M <- do.call(rbind, lapply(all_g, function(g) {
        v <- vapply(ks, function(k) { cc <- FOLDS[[k]]$coefs
          if (g %in% names(cc)) cc[[g]] else NA_real_ }, numeric(1))
        data.frame(genus = g, folds_selected = sum(is.finite(v)), n_folds = length(ks),
                   mean_coef = mean(v, na.rm = TRUE),
                   same_sign = all(sign(v[is.finite(v)]) == sign(v[is.finite(v)])[1]),
                   stringsAsFactors = FALSE) }))
      M$condition <- tag
      M <- M[order(-M$folds_selected, -abs(M$mean_coef)), ]
      core <- M[M$folds_selected == M$n_folds & M$same_sign, ]
      say("\n  selected in ALL %d folds with a consistent sign: %d genera\n",
          length(ks), nrow(core))
      if (nrow(core)) print(data.frame(genus = core$genus,
        direction = ifelse(core$mean_coef > 0, "enriched in cases", "depleted in cases"),
        mean_coef = round(core$mean_coef, 4)), row.names = FALSE)
      write.table(M, sprintf("reanalysis_paper2/results/p2_step4_markers_%s.tsv", tag),
                  sep = "\t", row.names = FALSE, quote = FALSE)
      assign(paste0("MARK_", tag), M, envir = globalenv())
    }
  }
  cat("\n")
}

do_condition("oscc",               "OSCC: four cohorts")
do_condition("periodontitis",      "Periodontitis: two cohorts")
do_condition("oral_lichen_planus", "Oral lichen planus: three cohorts (no transfer; intervals only)",
             markers = FALSE)

# --------------------------------------------------------------------------
say("=========================================================\n")
say("EXTERNAL VALIDATION: OSCC-trained, tested on SOUTHKORE_13236 (HNSCC)\n\n")
o <- load_cc("oscc"); h <- load_cc("hnscc")
if (!is.null(o) && !is.null(h)) {
  cmb <- rbind(o[, c("run_accession","cohort_id","arm","age","y")],
               h[, c("run_accession","cohort_id","arm","age","y")])
  z <- run_fold(cmb, cmb$cohort_id != "SOUTHKORE_13236", cmb$cohort_id == "SOUTHKORE_13236")
  if (!is.null(z)) {
    FOLDS[["hnscc_external"]] <- z
    nb <- nested(z)
    say("  n %d/%d | unmatched %.3f | %d genera selected\n",
        sum(z$y == 1), sum(z$y == 0), z$auc_full, length(z$coefs))
    if (!is.null(nb))
      say("    matched, nested bootstrap  microbiome %.3f [%.3f, %.3f] | age %.3f [%.3f, %.3f]\n",
          nb["micro"], nb["micro_lo"], nb["micro_hi"], nb["age"], nb["age_lo"], nb["age_hi"])
    say("    reduced panel  %s\n", paste(sprintf("k=%s %.3f", names(z$panels), z$panels),
                                         collapse = "  "))
    if (!is.null(nb)) AROWS[[length(AROWS) + 1]] <- data.frame(condition = "hnscc_external",
      cohort = "SOUTHKORE_13236", n_case = sum(z$y == 1), n_ctrl = sum(z$y == 0),
      auc_unmatched = z$auc_full, auc_matched = nb["micro"], lo = nb["micro_lo"],
      hi = nb["micro_hi"], age_matched = nb["age"], age_lo = nb["age_lo"],
      age_hi = nb["age_hi"], draws = nb["draws"], stringsAsFactors = FALSE)
    PROWS[[length(PROWS) + 1]] <- data.frame(condition = "hnscc_external",
      cohort = "SOUTHKORE_13236", k = as.integer(names(z$panels)),
      auc = as.numeric(z$panels), auc_full = z$auc_full, n_genera_full = z$n_genera,
      stringsAsFactors = FALSE)
  }
}

# --------------------------------------------------------------------------
say("\n=========================================================\n")
say("SUMMARY\n\n")
if (length(AROWS)) {
  A <- do.call(rbind, AROWS); rownames(A) <- NULL
  write.table(A, "reanalysis_paper2/results/p2_step4_matched_nested.tsv", sep = "\t",
              row.names = FALSE, quote = FALSE)
  say("  matched at +-%d years, intervals from a nested bootstrap of %d draws:\n\n", TOL, NBOOT)
  print(data.frame(condition = A$condition, cohort = A$cohort,
                   unmatched = round(A$auc_unmatched, 3),
                   matched = sprintf("%.3f [%.3f, %.3f]", A$auc_matched, A$lo, A$hi),
                   age = sprintf("%.3f [%.3f, %.3f]", A$age_matched, A$age_lo, A$age_hi),
                   verdict = ifelse(A$lo > A$age_hi, "microbiome interval above age interval",
                             ifelse(A$auc_matched > A$age_matched, "higher, intervals overlap",
                                    "not above age"))), row.names = FALSE)
  say("\n  Compare these widths with step 3's brackets. Wider is correct: step 3\n")
  say("  varied only the matching, these vary the participants as well.\n")
}
if (length(PROWS)) {
  P <- do.call(rbind, PROWS); rownames(P) <- NULL
  write.table(P, "reanalysis_paper2/results/p2_step4_panel_auc.tsv", sep = "\t",
              row.names = FALSE, quote = FALSE)
  say("\n  reduced panel, AUC by number of genera (full model in the last column):\n\n")
  W <- reshape(P[, c("condition","cohort","k","auc")], idvar = c("condition","cohort"),
               timevar = "k", direction = "wide")
  W$full <- P$auc_full[match(paste(W$condition, W$cohort),
                             paste(P$condition, P$cohort))]
  names(W) <- sub("^auc\\.", "k=", names(W))
  print(W, row.names = FALSE, digits = 3)
  say("\n  If a panel of 20 to 30 genera matches the full model, a targeted qPCR\n")
  say("  assay is viable and sequencing is not required for the assay itself.\n")
}
saveRDS(list(folds = FOLDS, matched = if (length(AROWS)) do.call(rbind, AROWS) else NULL,
             panels = if (length(PROWS)) do.call(rbind, PROWS) else NULL),
        "reanalysis_paper2/results/p2_step4.rds")
say("\nwrote p2_step4_panels.txt, p2_step4_matched_nested.tsv, p2_step4_panel_auc.tsv,\n")
say("      p2_step4_markers_*.tsv and p2_step4.rds\n")
sink()
