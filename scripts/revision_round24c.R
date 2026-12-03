# --------------------------------------------------------------------------
# Paper 1, revision round 24c: round 24b corrected.
#
# WHY THIS EXISTS. Round 24b applied a one-sided binomial test to the
# leave-one-cohort-out sign concordance. Every earlier round of this project
# used binom.test(a, b, 0.5), which is two-sided, and that is the rule the
# published result was selected under. The one-sided version is more
# permissive: it returned nine genera on the full corpus where the paper
# reports six, and the three extra ones are exactly those the paper describes
# as having concordance short of significance.
#
# A one-sided test is arguably the better test for a directional hypothesis,
# and this script reports what it gives, but the two-sided rule is the one
# that was fixed before the result was seen, so it stays primary. Loosening
# a threshold after seeing that it admits more of our own candidates is the
# error this paper exists to complain about.
#
# Gate C: on the full corpus the two-sided rule must return exactly the six
# genera the manuscript names. If it does not, the implementation differs
# from the original in some other way as well and nothing here is usable.
#
# WHY THIS EXISTS. Round 24a moves the primary corpus off the full set of
# runs. The genus meta-analysis has to move with it, for the same reason:
# repeated samples from one participant enter a study's slope twice and
# shrink its standard error as though they were two people. The reviewer also
# asks for three things the published version does not have: study-level
# estimates reported with their heterogeneity, sensitivity to the
# compositional choices, and some handle on sex as a confounder.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Gate B, provenance. Run on the FULL corpus this script must reproduce the
#   published result: 11 genera at a false discovery rate below 5%, with
#   Alloprevotella concordant in 22 of 23 studies, and exactly six genera
#   clearing both steps. If it does not, stop.
#
#   The headline claim is the calibrated procedure-level value, not any
#   individual genus. If the permutation P on the primary corpus exceeds
#   0.05, the taxonomic claim fails and the manuscript says the procedure
#   yields no more concordant genera than chance.
#
#   Membership of the six. Genera that drop out when participants are
#   deduplicated were never candidates, and the manuscript reports the
#   intersection, not the union. If fewer than four survive, the sentence
#   about a reproducible signature is withdrawn rather than rewritten.
#
#   Compositional sensitivity. A candidate must keep its sign and an interval
#   excluding zero under a pseudocount of 1.0 and under prevalence floors of
#   5% and 20%. Any that does not is reported as unstable in the text, not
#   quietly dropped.
#
#   Sex. Studies recording sex for at least 80% of their samples contribute a
#   sex-adjusted slope. This is a sensitivity analysis on a subset, never the
#   primary estimate, because the subset is not the corpus.
#
# This is the slow one, mostly the 500 permutations in Part 4. Expect 40 to
# 90 minutes on the MacBook. Writes:
#   reanalysis/results/revision24b_summary.txt
#   reanalysis/results/r24_genus_primary.csv
#   reanalysis/results/r24_genus_sensitivity.csv
#   reanalysis/results/r24_genus_bystudy.csv
# --------------------------------------------------------------------------

t0 <- Sys.time()
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision24c_summary.txt", split = TRUE)
say <- function(...) cat(sprintf(...))

NPERM    <- 500
N_META   <- 15
SPAN_META <- 15
CT <- c("Variovorax", "Acinetobacter", "Stenotrophomonas", "Pseudomonas", "Ralstonia",
        "Sphingomonas", "Bradyrhizobium", "Methylobacterium", "Delftia", "Comamonas",
        "Burkholderia", "Cutibacterium", "Escherichia")

clr_pc <- function(M, pc) { L <- log(M + pc); L - rowMeans(L) }

dl_pool <- function(b, se) {
  ok <- is.finite(b) & is.finite(se) & se > 0
  b <- b[ok]; se <- se[ok]; k <- length(b)
  if (k < 3) return(c(est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_,
                      p = NA_real_, i2 = NA_real_, k = k))
  v <- se^2; w <- 1 / v; sw <- sum(w); bf <- sum(w * b) / sw
  Q <- sum(w * (b - bf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2); est <- sum(w2 * b) / sum(w2); s2 <- sqrt(1 / sum(w2))
  i2 <- if (Q > k - 1) 100 * (Q - (k - 1)) / Q else 0
  c(est = est, se = s2, lo = est - 1.96 * s2, hi = est + 1.96 * s2,
    p = 2 * stats::pnorm(-abs(est / s2)), i2 = i2, k = k)
}

prep_pass <- function(d, pc = 0.5, prev = 0.10) {
  sp <- tapply(d$age, d$cohort, function(v) diff(range(v)))
  nn <- table(d$cohort)
  ST <- names(sp)[sp >= SPAN_META & nn[names(sp)] >= N_META]
  d <- d[d$cohort %in% ST, , drop = FALSE]
  s <- G[d$run, , drop = FALSE]
  K <- setdiff(colnames(s)[colMeans(s > 0) > prev], CT)
  list(ST = ST, K = K, X = clr_pc(G[d$run, K, drop = FALSE], pc))
}

say("round 24c  genus result, two-sided concordance as prespecified\n")
say("started %s\n\n", format(t0))

RD <- "reanalysis/results/r24_corpus.rds"
if (!file.exists(RD)) stop("run revision_round24a.R first: this round reads ", RD)
R24 <- readRDS(RD)
if (!isTRUE(R24$gateA))
  say("WARNING: round 24a's provenance gate failed. Treat everything here as diagnosis.\n\n")
G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
CU <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
PRIMARY <- R24$PRIMARY
say("primary corpus from round 24a: %s\n", PRIMARY)

# --------------------------------------------------------------- machinery
# One pass of the published procedure: per-study slopes, random-effects
# pooling, false discovery rate selection, then leave-one-cohort-out sign
# concordance on whatever that selection returned.
#
# pre is an optional precomputed feature block from prep_pass(). Permuting
# ages within a study leaves that study's sample count and age span exactly
# as they were, so the eligible studies and the features are identical across
# permutations and are computed once rather than 500 times.
one_pass <- function(d, pc = 0.5, prev = 0.10, ages = NULL, pre = NULL) {
  if (!is.null(ages)) d$age <- ages
  if (is.null(pre)) {
    sp <- tapply(d$age, d$cohort, function(v) diff(range(v)))
    nn <- table(d$cohort)
    ST <- names(sp)[sp >= SPAN_META & nn[names(sp)] >= N_META]
    d <- d[d$cohort %in% ST, , drop = FALSE]
    s <- G[d$run, , drop = FALSE]
    K <- setdiff(colnames(s)[colMeans(s > 0) > prev], CT)
    X <- clr_pc(G[d$run, K, drop = FALSE], pc)
  } else {
    ST <- pre$ST; K <- pre$K; X <- pre$X
    d <- d[d$cohort %in% ST, , drop = FALSE]
  }
  B <- SE <- matrix(NA_real_, length(ST), length(K), dimnames = list(ST, K))
  for (c0 in ST) {
    i <- which(d$cohort == c0)
    if (length(i) < 4) next
    a <- d$age[i]
    for (j in seq_along(K)) {
      x <- X[i, j]
      if (stats::sd(x) == 0) next
      xs <- (x - mean(x)) / stats::sd(x)
      fit <- stats::.lm.fit(cbind(1, a), xs)
      res <- xs - cbind(1, a) %*% fit$coefficients
      dfr <- length(a) - 2
      if (dfr < 1) next
      s2 <- sum(res^2) / dfr
      vx <- sum((a - mean(a))^2)
      if (vx <= 0) next
      B[c0, j] <- fit$coefficients[2]; SE[c0, j] <- sqrt(s2 / vx)
    }
  }
  PO <- t(vapply(seq_along(K), function(j) dl_pool(B[, j], SE[, j]), numeric(7)))
  rownames(PO) <- K
  q <- stats::p.adjust(PO[, "p"], method = "BH")
  sel <- K[is.finite(q) & q < 0.05]
  conc <- setNames(rep(NA_integer_, length(sel)), sel)
  kk   <- setNames(rep(NA_integer_, length(sel)), sel)
  pb   <- setNames(rep(NA_real_, length(sel)), sel)
  for (gnm in sel) {
    j <- match(gnm, K)
    ok <- which(is.finite(B[, j]) & is.finite(SE[, j]))
    if (length(ok) < 3) next
    agree <- vapply(ok, function(z) {
      o <- setdiff(ok, z)
      sign(dl_pool(B[o, j], SE[o, j])[["est"]]) == sign(B[z, j])
    }, logical(1))
    conc[gnm] <- sum(agree); kk[gnm] <- length(ok)
    pb[gnm] <- stats::binom.test(sum(agree), length(ok), 0.5)$p.value
  }
  pass <- names(pb)[is.finite(pb) & pb < 0.05]
  list(ST = ST, K = K, B = B, SE = SE, pooled = PO, q = q, sel = sel,
       conc = conc, k = kk, pbinom = pb, pass = pass)
}

# ------------------------------------------------------------------ PART 1
say("\n=========================================================\n")
say("PART 1  provenance on the full corpus\n\n")
FULLD <- R24$CORP$FULL
P0 <- one_pass(FULLD)
say("  studies contributing an estimate: %d\n", length(P0$ST))
say("  genera below a 5%% false discovery rate: %d\n", length(P0$sel))
allo <- if ("Alloprevotella" %in% names(P0$conc))
  sprintf("%d of %d", P0$conc[["Alloprevotella"]], P0$k[["Alloprevotella"]]) else "absent"
say("  Alloprevotella concordance: %s\n", allo)
PUB6 <- c("Alloprevotella", "Peptococcus", "Bacteroidetes_[G-5]", "Porphyromonas",
          "Slackia", "Peptostreptococcus")
gateB <- length(P0$sel) == 11 && identical(allo, "22 of 23")
gateC <- setequal(P0$pass, PUB6)
say("  GATE B: %s\n", if (gateB) "PASS" else "FAIL, investigate before using anything below")
say("  genera clearing both steps on the full corpus: %d (%s)\n",
    length(P0$pass), paste(P0$pass, collapse = ", "))
say("  GATE C, these are the published six: %s\n", if (gateC) "PASS" else
    sprintf("FAIL; extra {%s}, missing {%s}", paste(setdiff(P0$pass, PUB6), collapse = ", "),
            paste(setdiff(PUB6, P0$pass), collapse = ", ")))
say("\n  concordance of every selected genus on the full corpus:\n")
CC <- data.frame(genus = P0$sel, concordant = P0$conc[P0$sel], of = P0$k[P0$sel],
                 p_two_sided = P0$pbinom[P0$sel], stringsAsFactors = FALSE)
CC <- CC[order(-CC$concordant), ]
print(CC, row.names = FALSE, digits = 3)

# ------------------------------------------------------------------ PART 2
say("\n=========================================================\n")
say("PART 2  the same procedure on the primary corpus\n\n")
dP <- R24$CORP[[PRIMARY]]
P1 <- one_pass(dP)
say("  studies contributing an estimate: %d (full corpus had %d)\n",
    length(P1$ST), length(P0$ST))
say("  genera below a 5%% false discovery rate: %d\n", length(P1$sel))
say("  genera clearing both steps: %d (%s)\n",
    length(P1$pass), paste(P1$pass, collapse = ", "))
say("\n  kept from the published six: %s\n",
    paste(intersect(P0$pass, P1$pass), collapse = ", "))
say("  lost: %s\n", paste(setdiff(P0$pass, P1$pass), collapse = ", "))
say("  newly appearing: %s\n", paste(setdiff(P1$pass, P0$pass), collapse = ", "))

PR <- data.frame(genus = P1$sel,
                 estimate = P1$pooled[P1$sel, "est"], lo = P1$pooled[P1$sel, "lo"],
                 hi = P1$pooled[P1$sel, "hi"], i2 = P1$pooled[P1$sel, "i2"],
                 studies = P1$pooled[P1$sel, "k"], q = P1$q[match(P1$sel, P1$K)],
                 concordant = P1$conc[P1$sel], of = P1$k[P1$sel],
                 p_binomial = P1$pbinom[P1$sel], stringsAsFactors = FALSE)
PR <- PR[order(PR$p_binomial, PR$q), ]
print(PR, row.names = FALSE, digits = 3)
write.csv(PR, "reanalysis/results/r24c_genus_primary.csv", row.names = FALSE)

BY <- do.call(rbind, lapply(P1$sel, function(gnm) {
  j <- match(gnm, P1$K); ok <- which(is.finite(P1$B[, j]))
  data.frame(genus = gnm, cohort = P1$ST[ok], slope = P1$B[ok, j], se = P1$SE[ok, j],
             stringsAsFactors = FALSE)
}))
write.csv(BY, "reanalysis/results/r24c_genus_bystudy.csv", row.names = FALSE)
say("\n  per-study estimates written for %d genera across %d studies\n",
    length(P1$sel), length(P1$ST))

# ------------------------------------------------------------------ PART 3
say("\n=========================================================\n")
say("PART 3  compositional and prevalence sensitivity\n\n")
SENS <- list(`pseudocount 1.0` = list(pc = 1.0, prev = 0.10),
             `prevalence 5%`   = list(pc = 0.5, prev = 0.05),
             `prevalence 20%`  = list(pc = 0.5, prev = 0.20))
SS <- data.frame(genus = P1$pass, stringsAsFactors = FALSE)
for (nm in names(SENS)) {
  PS <- one_pass(dP, pc = SENS[[nm]]$pc, prev = SENS[[nm]]$prev)
  SS[[nm]] <- vapply(P1$pass, function(gnm) {
    j <- match(gnm, PS$K)
    if (is.na(j)) return("absent")
    po <- PS$pooled[j, ]
    same <- sign(po[["est"]]) == sign(P1$pooled[gnm, "est"])
    excl <- is.finite(po[["lo"]]) && (po[["lo"]] > 0 || po[["hi"]] < 0)
    if (same && excl) "stable" else if (same) "same sign, interval includes zero" else "sign flips"
  }, character(1))
  say("  %-16s genera below 5%% FDR: %3d   clearing both steps: %2d\n",
      nm, length(PS$sel), length(PS$pass))
}
print(SS, row.names = FALSE)
write.csv(SS, "reanalysis/results/r24c_genus_sensitivity.csv", row.names = FALSE)
say("\n  candidates stable under all three: %s\n",
    paste(SS$genus[apply(SS[, names(SENS), drop = FALSE], 1,
                         function(v) all(v == "stable"))], collapse = ", "))

say("\n  disclosed for completeness, not used: under a one-sided binomial the\n")
# For p = 0.5 the binomial is symmetric, so the one-sided P for a count above
# half the studies is exactly half the two-sided P.
one_sided <- names(P1$pbinom)[is.finite(P1$pbinom) & P1$pbinom / 2 < 0.05 &
                                P1$conc[names(P1$pbinom)] > P1$k[names(P1$pbinom)] / 2]
say("  same corpus yields %d genera rather than %d. The two-sided rule is kept\n",
    length(one_sided), length(P1$pass))
say("  because it is the one the published result was selected under.\n")

# ------------------------------------------------------------------ PART 4
say("\n=========================================================\n")
say("PART 4  calibration of the whole procedure, %d permutations\n\n", NPERM)
obs <- length(P1$pass)
set.seed(1)
PRE <- prep_pass(dP)
cnt <- integer(NPERM)
for (b in seq_len(NPERM)) {
  a2 <- dP$age
  for (c0 in unique(dP$cohort)) {
    i <- which(dP$cohort == c0)
    a2[i] <- a2[i][sample.int(length(i))]
  }
  cnt[b] <- length(one_pass(dP, ages = a2, pre = PRE)$pass)
  if (b %% 50 == 0)
    say("    %d of %d, running mean %.2f, elapsed %.1f min\n", b, NPERM, mean(cnt[1:b]),
        as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
pperm <- (sum(cnt >= obs) + 1) / (NPERM + 1)
say("\n  observed %d genera clear both steps\n", obs)
say("  null: mean %.2f, 95th percentile %.0f, maximum %d\n",
    mean(cnt), stats::quantile(cnt, 0.95), max(cnt))
say("  permutation P = %.4f\n", pperm)
say("  verdict: %s\n", if (pperm < 0.05)
  "the procedure yields more concordant genera than chance; the claim stands at procedure level" else
  "not distinguishable from chance; the taxonomic claim must be withdrawn")

# ------------------------------------------------------------------ PART 5
say("\n=========================================================\n")
say("PART 5  sex as a confounder, where it is recorded\n\n")
sexcol <- grep("^sex$|gender", names(CU), ignore.case = TRUE, value = TRUE)
if (!length(sexcol)) {
  say("  no sex column in the curation table; this part cannot run.\n")
} else {
  sv <- tolower(trimws(as.character(CU[[sexcol[1]]])))
  sv[!(sv %in% c("male", "female", "m", "f"))] <- NA
  sv <- ifelse(sv %in% c("male", "m"), "male", ifelse(sv %in% c("female", "f"), "female", NA))
  dS <- dP; dS$sex <- sv[match(dS$run, CU$run_accession)]
  cov <- tapply(!is.na(dS$sex), dS$cohort, mean)
  use <- names(cov)[cov >= 0.80]
  dS <- dS[dS$cohort %in% use & !is.na(dS$sex), , drop = FALSE]
  sp <- tapply(dS$age, dS$cohort, function(v) diff(range(v))); nn <- table(dS$cohort)
  ST <- names(sp)[sp >= SPAN_META & nn[names(sp)] >= N_META]
  dS <- dS[dS$cohort %in% ST, , drop = FALSE]
  say("  studies recording sex for at least 80%% of samples and still eligible: %d\n", length(ST))
  say("  samples: %d\n", nrow(dS))
  if (length(ST) >= 3) {
    s <- G[dS$run, , drop = FALSE]
    K <- setdiff(colnames(s)[colMeans(s > 0) > 0.10], CT)
    X <- clr_pc(G[dS$run, K, drop = FALSE], 0.5)
    out <- do.call(rbind, lapply(intersect(P1$pass, K), function(gnm) {
      j <- match(gnm, K)
      bb <- ss <- bb2 <- ss2 <- rep(NA_real_, length(ST))
      for (z in seq_along(ST)) {
        i <- which(dS$cohort == ST[z]); x <- X[i, j]
        if (stats::sd(x) == 0 || length(unique(dS$sex[i])) < 2) next
        xs <- (x - mean(x)) / stats::sd(x)
        f1 <- summary(stats::lm(xs ~ dS$age[i]))$coefficients
        f2 <- summary(stats::lm(xs ~ dS$age[i] + factor(dS$sex[i])))$coefficients
        bb[z] <- f1[2, 1]; ss[z] <- f1[2, 2]; bb2[z] <- f2[2, 1]; ss2[z] <- f2[2, 2]
      }
      p1 <- dl_pool(bb, ss); p2 <- dl_pool(bb2, ss2)
      data.frame(genus = gnm, unadjusted = p1[["est"]], unadj_lo = p1[["lo"]],
                 unadj_hi = p1[["hi"]], sex_adjusted = p2[["est"]],
                 adj_lo = p2[["lo"]], adj_hi = p2[["hi"]], studies = p2[["k"]],
                 stringsAsFactors = FALSE)
    }))
    print(out, row.names = FALSE, digits = 3)
    say("\n  largest shift on adjustment: %.4f SD per year\n",
        max(abs(out$sex_adjusted - out$unadjusted), na.rm = TRUE))
  } else {
    say("  too few eligible studies for a pooled sex-adjusted estimate.\n")
  }
}

say("\nelapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
say("wrote revision24c_summary.txt, r24c_genus_primary.csv,\n")
say("      r24c_genus_sensitivity.csv, r24c_genus_bystudy.csv\n")
sink()
