# --------------------------------------------------------------------------
# Paper 1, revision round 30: make the undocumented assembly step immaterial.
#
# WHERE THIS LEAVES US, HONESTLY.
#
# Three tests have failed to establish why 91 runs left the corpus at
# analysis-set assembly, and two of the three were badly designed by me.
#
#   The age-pairing test passed 91 of 91, which proved nothing: USA_48040 has
#   15 distinct ages across 56 runs, so a same-age partner exists by
#   construction and the gate could barely fail.
#
#   The distinct-age screen flagged 26 of 31 cohorts, which also proved
#   nothing: ZHU20_CN_2 spans ages 23 to 28, so six distinct ages across 20
#   runs is integer arithmetic, not duplication.
#
#   The genus-profile test was the right instrument and it came back negative.
#   Pooled, the removed runs match retained runs at a median of 0.898 against
#   a retained-to-retained background of 0.888. Only USA_48040 separates:
#   removed 0.944 against a background of 0.899, with 27 of 34 matching on age
#   and an accession alternation at distance 1. For the other 57 runs across
#   three cohorts there is no signal, and even USA_48040's 0.972 maximum falls
#   well short of the 0.9995 the independence audit saw for runs that really
#   were the same library deposited twice.
#
# So: no script in the repository writes that analysis set, and the data do not
# tell us what the rule was. I am not going to run a fourth test. The way to
# close this is to make it not matter.
#
# WHAT THIS DOES. It runs the complete published pipeline on the 1,186-run
# graded-evidence corpus, which is every sample with usable health evidence
# before the undocumented step, and compares the headline against the
# published 993. If the dissociation holds there, the step is demonstrably
# immaterial to every claim in the paper, and the Methods can say so with
# numbers instead of apologising for a gap. If it does not hold, the paper
# cannot be submitted on the 993 and the 1,186 becomes primary.
#
# Two variants, because the 91 extra runs have no participant grouping:
#   GRADED_RAW   all 1,186, each extra run entering as its own participant
#   GRADED_DEDUP the same with the known operations applied, namely dropping
#                the re-deposited deposit and merging the cross-region pair
# The raw variant is conservative against the paper: if those 91 contain
# duplicate participants, random five-fold benefits from them more than
# leave-one-cohort-out does, so the gap it reports is if anything inflated.
# Both are reported.
#
# GATE K. Restricting this script's own pipeline to the published 993 must
# reproduce 12.505, 9.847, 0.3165 and 0.3186. Without that, a difference
# between corpora cannot be told apart from a difference in my code.
#
# PRE-STATED READINGS, fixed before the run.
#
#   If on the 1,186 the per-sample gap stays positive and of similar size, and
#   the between-design difference in within-cohort correlation stays inside
#   the 0.06 bound the paper reports, the undocumented step changes nothing.
#   The Methods state the step, state that the rule is not recorded, and give
#   these numbers as the sensitivity bound that makes it immaterial. This is
#   the outcome I expect and expectation is not evidence.
#
#   If the gap shrinks materially or the correlation difference moves outside
#   that bound, the 91 were load-bearing. The paper then reports the 1,186 as
#   its primary corpus and every number in it is recomputed, or it is not
#   submitted. No softening of the existing text would be honest in that case.
#
#   If the pipeline cannot run on the 1,186 at all, because too few studies
#   clear the fold criteria, that is reported as the reason the comparison
#   could not be made rather than left out.
#
# Expect 10 to 25 minutes. Writes:
#   reanalysis/results/revision30_summary.txt
#   reanalysis/results/r30_graded_corpus.csv
# --------------------------------------------------------------------------

suppressPackageStartupMessages(library(glmnet))
t0 <- Sys.time()
sink("reanalysis/results/revision30_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

N_MIN <- 20; SPAN_MIN <- 20
CT <- c("Variovorax", "Acinetobacter", "Stenotrophomonas", "Pseudomonas", "Ralstonia",
        "Sphingomonas", "Bradyrhizobium", "Methylobacterium", "Delftia", "Comamonas",
        "Burkholderia", "Cutibacterium", "Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
pool_z <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(r = NA_real_, lo = NA_real_, hi = NA_real_))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); zz <- sum(w2 * z) / sum(w2); se <- sqrt(1 / sum(w2))
  c(r = tanh(zz), lo = tanh(zz - 1.96 * se), hi = tanh(zz + 1.96 * se))
}

G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
R24 <- readRDS("reanalysis/results/r24_corpus.rds")
d993 <- R24$CORP[[R24$PRIMARY]]
aud <- read.delim("reanalysis/data/inclusion_audit.tsv", stringsAsFactors = FALSE,
                  check.names = FALSE)
sm  <- read.delim("features/sample_metadata.tsv", stringsAsFactors = FALSE,
                  check.names = FALSE)
say("round 30  graded-evidence sensitivity corpus\nstarted %s\n\n", format(t0))

feat <- function(runs_fit, runs_apply) {
  s <- G[runs_fit, , drop = FALSE]
  K <- setdiff(colnames(s)[colMeans(s > 0) > 0.10], CT)
  list(fit = clr(G[runs_fit, K, drop = FALSE]),
       app = clr(G[runs_apply, K, drop = FALSE]), K = K)
}
eligible <- function(d) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  names(sp)[sp >= SPAN_MIN & nn[names(sp)] >= N_MIN]
}
loco <- function(d) {
  EV <- eligible(d); if (!length(EV)) stop("no eligible folds")
  Zc <- feat(d$run, d$run)$fit; out <- data.frame()
  for (f in EV) {
    te <- which(d$cohort == f); tr <- which(d$cohort != f)
    cv <- cv.glmnet(Zc[tr, , drop = FALSE], d$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, Zc[te, , drop = FALSE], s = "lambda.min"))
    out <- rbind(out, data.frame(cohort = f, n = length(te),
      mae = mean(abs(p - d$age[te])),
      r = suppressWarnings(stats::cor(p, d$age[te])),
      null_mae = mean(abs(mean(d$age[tr]) - d$age[te])), stringsAsFactors = FALSE))
  }
  list(per = out, EV = EV, mae_s = weighted.mean(out$mae, out$n),
       mae_c = mean(out$mae), null_s = weighted.mean(out$null_mae, out$n))
}
randcv <- function(d) {
  EV <- eligible(d); dd <- d[d$cohort %in% EV, , drop = FALSE]
  Zc <- feat(d$run, d$run)$fit[d$cohort %in% EV, , drop = FALSE]
  ids <- unique(dd$grp); kv <- FF(length(ids))[match(dd$grp, ids)]
  p <- rep(NA_real_, nrow(dd))
  for (i in 1:5) {
    te <- which(kv == i); tr <- which(kv != i)
    if (!length(te) || !length(tr)) next
    cv <- cv.glmnet(Zc[tr, , drop = FALSE], dd$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p[te] <- as.numeric(predict(cv, Zc[te, , drop = FALSE], s = "lambda.min"))
  }
  per <- do.call(rbind, lapply(EV, function(c0) {
    i <- which(dd$cohort == c0)
    data.frame(cohort = c0, n = length(i), mae = mean(abs(p[i] - dd$age[i])),
               r = suppressWarnings(stats::cor(p[i], dd$age[i])),
               stringsAsFactors = FALSE)
  }))
  list(per = per, mae_s = weighted.mean(per$mae, per$n), mae_c = mean(per$mae))
}
loco_matched <- function(d) {
  EV <- eligible(d); dd <- d[d$cohort %in% EV, , drop = FALSE]
  Z <- feat(d$run, d$run)$fit[d$cohort %in% EV, , drop = FALSE]
  do.call(rbind, lapply(EV, function(f) {
    te <- which(dd$cohort == f); tr <- which(dd$cohort != f)
    cv <- cv.glmnet(Z[tr, , drop = FALSE], dd$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, Z[te, , drop = FALSE], s = "lambda.min"))
    data.frame(cohort = f, n = length(te), mae = mean(abs(p - dd$age[te])),
               stringsAsFactors = FALSE)
  }))
}

# ---- build the graded-evidence corpus ------------------------------------
say("building the graded-evidence corpus\n")
ag <- suppressWarnings(as.numeric(sm$age))[match(aud$run_accession, sm$run_accession)]
keep <- aud$status %in% c("healthy", "healthy_B") &
        aud$run_accession %in% rownames(G) & is.finite(ag) & ag > 0
GR <- data.frame(run = aud$run_accession[keep], cohort = aud$cohort_id[keep],
                 age = ag[keep], stringsAsFactors = FALSE)
GR <- GR[!duplicated(GR$run), , drop = FALSE]
say("  status healthy or healthy_B with a profile and a positive age: %d\n", nrow(GR))
say("  of which in the published 993: %d\n", sum(GR$run %in% d993$run))
say("  extra runs not in the 993: %d\n", sum(!(GR$run %in% d993$run)))
if (nrow(GR) != 1186)
  say("  NOTE: expected 1,186 and got %d; the comparison still runs but say so\n",
      nrow(GR))

# participant grouping: inherit it where the audit established it, and give
# every run the audit never grouped its own identity
FULL <- R24$CORP$FULL
GR$grp <- FULL$grp[match(GR$run, FULL$run)]
miss <- is.na(GR$grp)
GR$grp[miss] <- paste0("ungrouped_", GR$run[miss])
say("  runs inheriting a participant group from the audit: %d\n", sum(!miss))
say("  runs entering as their own participant: %d\n", sum(miss))

mk <- function(kind) {
  d <- GR
  if (kind == "GRADED_RAW") return(d)
  d <- d[d$cohort != "WOLF17_EU", , drop = FALSE]
  d$cohort[d$cohort %in% c("RELVAS21_EU", "SPAIN_74796")] <- "RELVAS_SPAIN"
  d <- d[!duplicated(d$grp), , drop = FALSE]
  d
}

# ---- Gate K: the pipeline on the published 993 ---------------------------
say("\n=========================================================\n")
say("GATE K, this script's pipeline on the published 993\n\n")
Lg <- loco(d993); Rg <- randcv(d993)
PL <- pool_z(Lg$per$r, Lg$per$n); PR <- pool_z(Rg$per$r, Rg$per$n)
chk <- c(abs(Lg$mae_s - 12.505) < 0.02, abs(Rg$mae_s - 9.847) < 0.02,
         abs(PL[["r"]] - 0.3165) < 0.01, abs(PR[["r"]] - 0.3186) < 0.01)
say("  loco MAE    here %.3f   published 12.505  %s\n", Lg$mae_s,
    if (chk[1]) "ok" else "MISMATCH")
say("  random MAE  here %.3f   published  9.847  %s\n", Rg$mae_s,
    if (chk[2]) "ok" else "MISMATCH")
say("  loco r      here %.4f  published 0.3165  %s\n", PL[["r"]],
    if (chk[3]) "ok" else "MISMATCH")
say("  random r    here %.4f  published 0.3186  %s\n", PR[["r"]],
    if (chk[4]) "ok" else "MISMATCH")
gateK <- all(chk)
say("\n  GATE K: %s\n", if (gateK) "PASS" else
    "FAIL, resolve before reading anything below")

# ---- the two graded variants --------------------------------------------
ROW <- data.frame()
addrow <- function(nm, d) {
  if (!nrow(d)) return(invisible(NULL))
  EV <- tryCatch(eligible(d), error = function(e) character(0))
  say("\n%s: %d runs, %d cohorts, %d eligible folds\n",
      nm, nrow(d), length(unique(d$cohort)), length(EV))
  if (length(EV) < 3) { say("  too few eligible folds; not comparable\n");
    return(invisible(NULL)) }
  L <- loco(d); R <- randcv(d); M <- loco_matched(d)
  PLx <- pool_z(L$per$r, L$per$n); PRx <- pool_z(R$per$r, R$per$n)
  mm <- merge(M[, c("cohort", "n", "mae")], R$per[, c("cohort", "mae")],
              by = "cohort", suffixes = c("_loco", "_rand"))
  pw <- suppressWarnings(stats::wilcox.test(mm$mae_loco, mm$mae_rand,
                                            paired = TRUE))$p.value
  say("  loco MAE sample %.3f  study %.3f  null %.3f\n", L$mae_s, L$mae_c, L$null_s)
  say("  random   sample %.3f  study %.3f\n", R$mae_s, R$mae_c)
  say("  gap      sample %.3f  study %.3f  matched %.3f (paired P %.4f)\n",
      L$mae_s - R$mae_s, L$mae_c - R$mae_c,
      weighted.mean(mm$mae_loco, mm$n) - R$mae_s, pw)
  say("  pooled r loco %.4f [%.3f, %.3f]  random %.4f [%.3f, %.3f]  difference %.4f\n",
      PLx[["r"]], PLx[["lo"]], PLx[["hi"]], PRx[["r"]], PRx[["lo"]], PRx[["hi"]],
      PLx[["r"]] - PRx[["r"]])
  ROW <<- rbind(ROW, data.frame(corpus = nm, runs = nrow(d),
    cohorts = length(unique(d$cohort)), folds = length(EV),
    mae_loco = L$mae_s, mae_rand = R$mae_s, null_mae = L$null_s,
    gap_sample = L$mae_s - R$mae_s, gap_study = L$mae_c - R$mae_c,
    gap_matched = weighted.mean(mm$mae_loco, mm$n) - R$mae_s, paired_P = pw,
    r_loco = PLx[["r"]], r_rand = PRx[["r"]],
    r_difference = PLx[["r"]] - PRx[["r"]], stringsAsFactors = FALSE))
}
say("\n=========================================================\n")
say("THE GRADED-EVIDENCE CORPUS\n")
addrow("PUBLISHED_993", d993)
addrow("GRADED_RAW", mk("GRADED_RAW"))
addrow("GRADED_DEDUP", mk("GRADED_DEDUP"))
write.csv(ROW, "reanalysis/results/r30_graded_corpus.csv", row.names = FALSE)
say("\n")
print(ROW[, c("corpus", "runs", "folds", "mae_loco", "mae_rand", "gap_sample",
              "gap_matched", "r_loco", "r_rand", "r_difference")],
      row.names = FALSE, digits = 4)

# ---- verdict -------------------------------------------------------------
say("\n=========================================================\n")
say("WHAT THE TEXT MUST SAY\n\n")
if (!gateK) {
  say("  Gate K failed. Nothing below is interpretable.\n")
} else {
  gr <- ROW[ROW$corpus != "PUBLISHED_993", , drop = FALSE]
  if (!nrow(gr)) {
    say("  The graded corpus could not be evaluated. Report that the sensitivity\n")
    say("  comparison could not be made, and why.\n")
  } else {
    okgap <- all(gr$gap_sample > 1.5)
    okr   <- all(abs(gr$r_difference) < 0.06)
    say("  graded variants with a per-sample gap above 1.5 years: %d of %d\n",
        sum(gr$gap_sample > 1.5), nrow(gr))
    say("  graded variants whose correlation difference stays inside 0.06: %d of %d\n",
        sum(abs(gr$r_difference) < 0.06), nrow(gr))
    if (okgap && okr) {
      say("\n  THE UNDOCUMENTED STEP IS IMMATERIAL. Methods state that 91 runs were\n")
      say("  removed at analysis-set assembly, that no script in the repository\n")
      say("  records the rule, and that the whole analysis repeated on the full\n")
      say("  graded-evidence corpus gives a gap of %.3f to %.3f years and a\n",
          min(gr$gap_sample), max(gr$gap_sample))
      say("  correlation difference of %.4f to %.4f, so no claim depends on it.\n",
          min(gr$r_difference), max(gr$r_difference))
      say("  That is a stronger position than the paper has now, because it\n")
      say("  replaces a silent step with a tested one.\n")
    } else {
      say("\n  THE 91 WERE LOAD-BEARING. The paper cannot be submitted on the 993\n")
      say("  while a step it cannot document changes the result. Either the rule\n")
      say("  is reconstructed, or the graded-evidence corpus becomes primary and\n")
      say("  every number in the manuscript is recomputed on it.\n")
    }
  }
}
say("\nelapsed %.1f minutes\nwrote revision30_summary.txt and r30_graded_corpus.csv\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
