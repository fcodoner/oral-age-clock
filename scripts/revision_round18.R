# --------------------------------------------------------------------------
# Paper 1, revision round 18: finishing the independence audit properly,
# and replacing round 17's sampled cross-region figure with an exact one.
#
# WHY THIS EXISTS. Round 17's age test asked whether matched samples had
# IDENTICAL ages. That is the signature of the same runs re-deposited, and it
# correctly caught KUMPITSCH20_EU / WOLF17_EU at 10 of 10. But a cohort
# re-sampled or re-deposited a year later shows up as a CONSTANT OFFSET, not
# as identity, and the rule passed ZHU20_CN ~ ZHU20_CN_2 as "no exclusion"
# while six of its eight best matches differed by exactly one year. The rule
# was too narrow. Part 1 generalises it and puts a null distribution under it,
# because with ages confined to 23-28 a shared offset can arise by chance and
# a count alone cannot distinguish the two.
#
# KUMPITSCH20_EU / WOLF17_EU is retained as a POSITIVE CONTROL: the
# generalised test must confirm it, or the test is wrong.
#
# PART 1. For every study pair with at least five best matches above
# r = 0.90: the modal age difference, its share of matches, a permutation P
# against random pairing of the same two age distributions, whether the
# accession mapping is one-to-one, whether it preserves accession order, and
# whether the two studies used the same amplicon region. Those last three
# separate a re-deposit of the same sequencing runs from the same people
# sequenced twice, which call for different corrections.
#
# PART 2. The same question inside each study. Round 17's accession listing
# showed ZHU20_CN pairs offset by about 60 whose best cross-study match was
# the same sample, which is what technical replicates counted as separate
# participants would look like. If that is what they are, the paper's sample
# count is wrong and not only its independence claim.
#
# PART 3. Provenance for every flagged study: study accession, BioProject,
# submission and centre, read from the harvest metadata, so each statistical
# flag can be stated in the paper as a documented fact rather than an
# inference from a correlation.
#
# PART 4. What the implied corrections do to the headline numbers. Reuses
# round 16's loco_run verbatim, and will not report any corrected arm unless
# the as-published arm reproduces 13.415 first.
#
# PART 5. Cross-region variant sharing computed EXACTLY. Round 17 sampled the
# first 3,000 shared variants, but table() sorts by name, so that was the
# lexicographically first 3,000 rather than a random draw. The conclusion
# goes into the Supplementary Methods and should not rest on a biased sample.
#
# PRE-STATED READINGS, fixed before this runs.
#
#   Part 1, a pair is a confirmed duplicate signature when all three hold:
#     at least 5 matched pairs, the modal age difference covers at least 80
#     per cent of them, and permutation P < 0.01. Then:
#       - same amplicon region, one-to-one, order-preserving accessions
#         -> the same runs deposited twice. Drop the smaller deposit.
#       - any other combination -> shared participants across two genuine
#         deposits. Merge the two into one cohort for leave-one-cohort-out,
#         which is the correct treatment, and report it.
#     Not confirmed -> similar populations. Reported as similarity, with no
#     exclusion and no claim of overlap.
#
#   Part 2, a within-study pair at r > 0.95 with an identical age is reported
#   as a probable replicate. If any study has three or more, the sample count
#   for that study is restated in the paper with the replicates named.
#
#   Part 4, against the published 13.415 and 0.3256:
#     - MAE moves by less than 0.3 years and pooled r by less than 0.02
#       -> published figures stand; the overlap is reported as a limitation
#       with its measured effect, as round 16 concluded for WOLF17_EU alone.
#     - either moves by more -> the corrected arm becomes primary and the
#       abstract changes.
#   This threshold is the one round 16 already committed to, reused unchanged
#   so the decision cannot drift with the result.
#
# Writes: reanalysis/results/revision18_summary.txt
#         reanalysis/results/revision18.rds
# Runtime: 5 to 12 minutes, almost all of it Part 4.
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
sink("reanalysis/results/revision18_summary.txt", split = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }
suppressMessages({library(glmnet)})

N_MIN <- 20; SPAN_MIN <- 20
CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
FF  <- function(n) rep(1:5, length.out = n)
acc_num <- function(x) suppressWarnings(as.numeric(gsub("[^0-9]", "", x)))

pool_z <- function(r, n) {
  ok <- is.finite(r) & n > 3; r <- r[ok]; n <- n[ok]; k <- length(r)
  if (k < 3) return(c(r = NA_real_, se = NA_real_))
  z <- atanh(pmin(pmax(r, -0.999), 0.999)); v <- 1 / (n - 3)
  w <- 1 / v; sw <- sum(w); zf <- sum(w * z) / sw
  Q <- sum(w * (z - zf)^2); cc <- sw - sum(w^2) / sw
  t2 <- if (cc > 0) max(0, (Q - (k - 1)) / cc) else 0
  w2 <- 1 / (v + t2)
  c(r = tanh(sum(w2 * z) / sum(w2)), se = sqrt(1 / sum(w2)))
}

G  <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
CU <- read.delim("reanalysis/data/analysis_set_triad_excluded_AB.tsv", stringsAsFactors = FALSE)
D  <- data.frame(run = CU$run_accession, age = suppressWarnings(as.numeric(CU$age)),
                 cohort = CU$cohort_id, stringsAsFactors = FALSE)
D  <- D[!is.na(D$age) & D$age > 0 & D$run %in% rownames(G), , drop = FALSE]
D  <- D[!duplicated(D$run), , drop = FALSE]
sub <- G[D$run, , drop = FALSE]
K <- setdiff(colnames(sub)[colMeans(sub > 0) > 0.10], CT)
Z <- clr(sub[, K, drop = FALSE])
CO <- suppressWarnings(cor(t(Z))); diag(CO) <- NA
say("curated corpus %d samples, %d cohorts, %d genera\n\n",
    nrow(D), length(unique(D$cohort)), length(K))

# amplicon region per study, from the per-study seqtab filenames
sq <- list.files("final", pattern = "_seqtab\\.rds$", full.names = FALSE)
if (!length(sq)) sq <- list.files("processed", pattern = "_seqtab\\.rds$", full.names = FALSE)
REG <- character(0)
if (length(sq)) {
  bb <- sub("_seqtab\\.rds$", "", sq)
  pp <- strsplit(bb, "__", fixed = TRUE)
  st <- vapply(pp, function(v) v[1], character(1))
  rg <- vapply(pp, function(v) if (length(v) > 2) v[3] else NA_character_, character(1))
  REG <- tapply(rg, st, function(v) paste(sort(unique(v[!is.na(v)])), collapse = "/"))
}
region_of <- function(s) {
  if (!length(REG)) return(NA_character_)
  i <- match(s, names(REG))
  if (is.na(i)) NA_character_ else as.character(REG[i])
}

# ------------------------------------------------------------------ PART 1
say("=========================================================\n")
say("PART 1  generalised duplicate-signature test, with a null\n\n")

idx9 <- which(CO > 0.90, arr.ind = TRUE)
idx9 <- idx9[idx9[, 1] < idx9[, 2], , drop = FALSE]
p9 <- character(0)
for (q in seq_len(nrow(idx9))) {
  ca <- D$cohort[idx9[q, 1]]; cb <- D$cohort[idx9[q, 2]]
  if (ca != cb) p9 <- c(p9, paste(sort(c(ca, cb)), collapse = "||"))
}
t9 <- sort(table(p9), decreasing = TRUE)
t9 <- t9[as.integer(t9) >= 5]
say("  study pairs with at least 5 sample pairs above r = 0.90: %d\n\n", length(t9))

max_conc <- function(d) {
  d <- d[is.finite(d)]
  if (!length(d)) return(0L)
  ud <- unique(d)
  max(vapply(ud, function(v) sum(d == v), integer(1)))
}
mode_diff <- function(d) {
  d <- d[is.finite(d)]
  if (!length(d)) return(NA_real_)
  ud <- unique(d)
  ud[which.max(vapply(ud, function(v) sum(d == v), integer(1)))]
}
perm_p <- function(ages_matched, ages_pool, obs, B = 2000) {
  k <- length(ages_matched); na <- length(ages_pool)
  if (k < 3 || na < 2) return(NA_real_)
  hit <- 0L
  for (i in seq_len(B)) {
    pa <- ages_pool[sample.int(na, k, replace = TRUE)]
    if (max_conc(ages_matched - pa) >= obs) hit <- hit + 1L
  }
  (hit + 1) / (B + 1)
}

FL <- data.frame()
for (nm in names(t9)) {
  ss <- strsplit(nm, "||", fixed = TRUE)[[1]]
  if (length(ss) < 2) next
  ia <- which(D$cohort == ss[1]); ib <- which(D$cohort == ss[2])
  if (!length(ia) || !length(ib)) next
  M <- CO[ia, ib, drop = FALSE]
  pa <- integer(0); pb <- integer(0)
  for (w in seq_len(ncol(M))) {
    col <- M[, w]
    if (!any(is.finite(col))) next
    b <- which.max(col)
    if (!length(b)) next
    if (!is.finite(col[b]) || col[b] < 0.90) next
    pa <- c(pa, ia[b]); pb <- c(pb, ib[w])
  }
  k <- length(pb)
  if (k < 5) next
  dif <- D$age[pb] - D$age[pa]
  obs <- max_conc(dif); md <- mode_diff(dif)
  pv  <- perm_p(D$age[pb], D$age[ia], obs)
  one2one <- length(unique(pa)) == length(pa)
  mono <- NA
  if (k >= 3) {
    xa <- acc_num(D$run[pa]); xb <- acc_num(D$run[pb])
    if (all(is.finite(c(xa, xb))) && length(unique(xa)) > 1 && length(unique(xb)) > 1) {
      sp <- suppressWarnings(cor(xa, xb, method = "spearman"))
      mono <- is.finite(sp) && sp > 0.95
    }
  }
  ra <- region_of(ss[1]); rb <- region_of(ss[2])
  same_reg <- !is.na(ra) && !is.na(rb) && identical(ra, rb)
  confirmed <- k >= 5 && (obs / k) >= 0.80 && is.finite(pv) && pv < 0.01
  action <- if (!confirmed) "none" else
    if (same_reg && one2one && isTRUE(mono)) "drop" else "merge"
  say("  --- %s ~ %s ---\n", ss[1], ss[2])
  say("      regions %s and %s%s | n curated %d and %d\n",
      ifelse(is.na(ra), "?", ra), ifelse(is.na(rb), "?", rb),
      if (same_reg) "  (same region)" else "  (different regions)",
      length(ia), length(ib))
  say("      matched pairs above 0.90 : %d\n", k)
  say("      modal age difference     : %+.0f y, in %d of %d (%.0f%%)\n",
      md, obs, k, 100 * obs / k)
  say("      permutation P            : %.4f  (vs random pairing of the same ages)\n", pv)
  say("      accession mapping        : %s, %s\n",
      if (one2one) "one-to-one" else "many-to-one",
      if (is.na(mono)) "order untestable" else if (mono) "order-preserving" else "order not preserved")
  say("      VERDICT: %s\n\n", switch(action,
    drop  = "the same sequencing runs deposited twice; drop the smaller deposit",
    merge = "shared participants across two deposits; merge into one cohort for LOCO",
    "similar populations only; no exclusion, no overlap claimed"))
  FL <- rbind(FL, data.frame(a = ss[1], b = ss[2], na = length(ia), nb = length(ib),
    region_a = ifelse(is.na(ra), NA_character_, ra), region_b = ifelse(is.na(rb), NA_character_, rb),
    k = k, mode_diff = md, at_mode = obs, p = pv, one2one = one2one,
    monotone = mono, confirmed = confirmed, action = action, stringsAsFactors = FALSE))
}
if (nrow(FL)) {
  say("  summary\n")
  print(FL[, c("a","b","k","mode_diff","at_mode","p","one2one","monotone","action")],
        row.names = FALSE)
  pc <- FL$action[(FL$a == "KUMPITSCH20_EU" & FL$b == "WOLF17_EU") |
                  (FL$a == "WOLF17_EU" & FL$b == "KUMPITSCH20_EU")]
  pc <- if (length(pc)) as.character(pc[1]) else NA_character_
  say("\n  POSITIVE CONTROL, KUMPITSCH20_EU / WOLF17_EU: %s\n",
      if (is.na(pc)) "pair absent from this run, which it should not be" else
      if (identical(pc, "drop")) "confirmed as a re-deposit, as round 16 found. The test behaves." else
      sprintf("returned '%s', NOT 'drop'. The generalised test disagrees with round 16 and must be fixed before anything here is used.", pc))
} else say("  no pair reached five matched sample pairs\n")

# ------------------------------------------------------------------ PART 2
say("\n=========================================================\n")
say("PART 2  probable technical replicates inside each study\n\n")
RP <- data.frame()
for (c0 in sort(unique(D$cohort))) {
  ii <- which(D$cohort == c0)
  if (length(ii) < 10) next
  M <- CO[ii, ii, drop = FALSE]
  seen <- character(0); lo <- integer(0); hi <- integer(0); rv <- numeric(0)
  for (w in seq_along(ii)) {
    col <- M[, w]
    if (!any(is.finite(col))) next
    b <- which.max(col)
    if (!length(b)) next
    if (!is.finite(col[b]) || col[b] < 0.95) next
    key <- paste(min(b, w), max(b, w), sep = "|")   # each pair counted once
    if (key %in% seen) next
    seen <- c(seen, key); lo <- c(lo, min(b, w)); hi <- c(hi, max(b, w)); rv <- c(rv, col[b])
  }
  np <- length(seen)
  if (np == 0) next
  nsame <- 0; det <- character(0); offs <- numeric(0)
  for (q in seq_len(np)) {
    ia2 <- ii[lo[q]]; ib2 <- ii[hi[q]]
    if (isTRUE(all.equal(D$age[ia2], D$age[ib2]))) nsame <- nsame + 1
    offs <- c(offs, acc_num(D$run[ib2]) - acc_num(D$run[ia2]))
    if (length(det) < 8)
      det <- c(det, sprintf("%s~%s r=%.3f ages %.0f/%.0f", D$run[ia2], D$run[ib2],
                            rv[q], D$age[ia2], D$age[ib2]))
  }
  ofin <- offs[is.finite(offs)]
  co <- if (length(ofin) >= 3 && length(unique(ofin)) == 1)
    sprintf("constant accession offset %+.0f", ofin[1]) else "offsets vary"
  say("  %-20s n=%4d  pairs r>0.95: %2d, of which identical age: %2d  | %s\n",
      c0, length(ii), np, nsame, co)
  if (nsame >= 3) for (s in det) say("        %s\n", s)
  RP <- rbind(RP, data.frame(cohort = c0, n = length(ii), pairs = np, same_age = nsame,
                             constant_offset = (co != "offsets vary"), stringsAsFactors = FALSE))
}
if (!nrow(RP)) say("  no study has a within-study pair above r = 0.95\n")
flagged_rep <- if (nrow(RP)) RP$cohort[RP$same_age >= 3] else character(0)
say("\n  studies whose sample count must be restated: %s\n",
    if (!length(flagged_rep)) "none" else paste(flagged_rep, collapse = ", "))

# ------------------------------------------------------------------ PART 3
say("\n=========================================================\n")
say("PART 3  provenance of the flagged studies\n\n")
want <- unique(c(if (nrow(FL)) c(FL$a, FL$b) else character(0), flagged_rep))
say("  studies to document: %s\n\n", if (!length(want)) "none" else paste(want, collapse = ", "))
if (length(want)) {
  tsv <- list.files(".", pattern = "\\.tsv$", recursive = TRUE, full.names = TRUE)
  tsv <- tsv[!grepl("/\\.git/", tsv)]
  sz <- file.info(tsv)$size
  tsv <- tsv[is.finite(sz) & sz < 5e7]
  runcols <- c("run_accession","run","Run","run_id")
  provcols <- c("study_accession","study","bioproject","BioProject","project",
                "submission","submission_accession","center_name","centre_name",
                "center","experiment_accession","sample_accession","secondary_study_accession")
  used <- 0
  for (f in tsv) {
    h <- try(read.delim(f, nrows = 1, stringsAsFactors = FALSE, check.names = FALSE), silent = TRUE)
    if (inherits(h, "try-error")) next
    rc <- intersect(runcols, names(h)); pc2 <- intersect(provcols, names(h))
    if (!length(rc) || !length(pc2)) next
    TT <- try(read.delim(f, stringsAsFactors = FALSE, check.names = FALSE), silent = TRUE)
    if (inherits(TT, "try-error")) next
    cid <- intersect(c("cohort_id","cohort","study_label","group"), names(TT))
    if (!length(cid)) next
    sel <- TT[[cid[1]]] %in% want
    if (!any(sel)) next
    used <- used + 1
    say("  from %s  (columns: %s)\n", f, paste(pc2, collapse = ", "))
    for (c0 in want) {
      rows <- TT[TT[[cid[1]]] == c0, , drop = FALSE]
      if (!nrow(rows)) next
      bits <- character(0)
      for (p in pc2) {
        v <- unique(as.character(rows[[p]])); v <- v[!is.na(v) & nzchar(v)]
        if (!length(v)) next
        bits <- c(bits, sprintf("%s=%s", p, paste(utils::head(v, 3), collapse = "|")))
      }
      say("    %-20s n=%4d  %s\n", c0, nrow(rows), paste(bits, collapse = "  "))
    }
    say("\n")
    if (used >= 3) break
  }
  if (!used) say("  no metadata file carried both a run column and provenance columns\n")
  say("  accession ranges in the curated corpus\n")
  for (c0 in want) {
    rr <- D$run[D$cohort == c0]
    if (!length(rr)) next
    say("    %-20s %s .. %s  (n=%d)\n", c0, min(rr), max(rr), length(rr))
  }
}

# ------------------------------------------------------------------ PART 4
say("\n=========================================================\n")
say("PART 4  effect of the implied corrections on the headline numbers\n\n")
loco_run <- function(d) {
  ag <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  EV <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
  X <- clr(G[d$run, setdiff(colnames(G)[colMeans(G[d$run, ] > 0) > 0.10], CT), drop = FALSE])
  r <- mae <- n <- setNames(rep(NA_real_, length(EV)), EV)
  for (f in EV) {
    te <- which(d$cohort == f); tr <- which(d$cohort != f)
    cv <- cv.glmnet(X[tr, , drop = FALSE], d$age[tr], alpha = 0.5,
                    foldid = FF(length(tr)), standardize = TRUE)
    p <- as.numeric(predict(cv, X[te, , drop = FALSE], s = "lambda.min"))
    r[f] <- suppressWarnings(cor(p, d$age[te])); mae[f] <- mean(abs(p - d$age[te])); n[f] <- length(te)
  }
  ok <- is.finite(r) & n > 3
  list(r = r, mae = mae, n = n, EV = EV, pooled = as.numeric(pool_z(r, n)["r"]),
       mae_sample = weighted.mean(mae[ok], n[ok]), mae_study = mean(mae[ok]), folds = sum(ok))
}

arms <- list("as published" = D)
Ddrop <- D
if (nrow(FL)) {
  for (q in which(FL$action == "drop")) {
    smaller <- if (FL$na[q] <= FL$nb[q]) FL$a[q] else FL$b[q]
    Ddrop <- Ddrop[Ddrop$cohort != smaller, , drop = FALSE]
  }
}
if (nrow(Ddrop) < nrow(D)) arms[["confirmed re-deposits dropped"]] <- Ddrop
Dmerge <- Ddrop
if (nrow(FL)) {
  for (q in which(FL$action == "merge")) {
    big <- if (FL$na[q] >= FL$nb[q]) FL$a[q] else FL$b[q]
    sml <- if (FL$na[q] >= FL$nb[q]) FL$b[q] else FL$a[q]
    Dmerge$cohort[Dmerge$cohort == sml] <- big
  }
}
if (!identical(Dmerge$cohort, Ddrop$cohort))
  arms[["re-deposits dropped and shared cohorts merged"]] <- Dmerge

OUT <- list(); gate_ok <- FALSE
for (lab in names(arms)) {
  d <- arms[[lab]]
  L <- loco_run(d); OUT[[lab]] <- L
  say("  %-44s samples %4d  cohorts %2d  folds %2d  MAE %6.3f / %6.3f  pooled r %.4f\n",
      lab, nrow(d), length(unique(d$cohort)), L$folds, L$mae_sample, L$mae_study, L$pooled)
  if (lab == "as published") {
    gate_ok <- abs(L$mae_sample - 13.415) < 0.02 && abs(L$pooled - 0.3256) < 0.01
    say("\n  REPRODUCTION GATE: published 13.415 / 0.3256, this run %.3f / %.4f -> %s\n\n",
        L$mae_sample, L$pooled, if (gate_ok) "PASS" else "FAIL")
    if (!gate_ok) {
      say("  The as-published arm does not reproduce. Nothing below is reportable\n")
      say("  until that is explained, so the remaining arms are printed for\n")
      say("  diagnosis only and must not go into the manuscript.\n\n")
    }
  }
}
if (length(OUT) > 1) {
  base <- OUT[["as published"]]
  say("\n  shift from published, per arm\n")
  for (lab in setdiff(names(OUT), "as published")) {
    dm <- OUT[[lab]]$mae_sample - base$mae_sample
    dr <- OUT[[lab]]$pooled - base$pooled
    say("    %-44s MAE %+.3f y   pooled r %+.4f  -> %s\n", lab, dm, dr,
        if (abs(dm) > 0.3 || abs(dr) > 0.02)
          "MATERIAL: this arm becomes primary and the abstract changes" else
          "immaterial: published figures stand, overlap reported as a limitation")
  }
  fin <- names(OUT)[length(OUT)]
  say("\n  per-fold comparison, published against %s\n", fin)
  ev <- intersect(base$EV, OUT[[fin]]$EV)
  P <- data.frame(study = ev, n = as.integer(base$n[ev]),
                  r_pub = round(base$r[ev], 3), r_fin = round(OUT[[fin]]$r[ev], 3),
                  mae_pub = round(base$mae[ev], 2), mae_fin = round(OUT[[fin]]$mae[ev], 2),
                  stringsAsFactors = FALSE)
  P$dr <- round(P$r_fin - P$r_pub, 3)
  print(P[order(-P$n), ], row.names = FALSE)

  # the LOCO-against-random gap on the final corpus, so the paper quotes it there
  say("\n  LOCO against random five-fold, on the %s corpus\n", fin)
  d <- arms[[fin]]
  ag <- tapply(d$age, d$cohort, function(v) diff(range(v))); nn <- table(d$cohort)
  EV <- names(ag)[ag >= SPAN_MIN & nn[names(ag)] >= N_MIN]
  inf <- which(d$cohort %in% EV)
  dd <- d[inf, , drop = FALSE]
  XX <- clr(G[dd$run, setdiff(colnames(G)[colMeans(G[dd$run, ] > 0) > 0.10], CT), drop = FALSE])
  kf <- FF(nrow(dd)); pr <- numeric(nrow(dd))
  for (i in 1:5) {
    te <- kf == i
    cv <- cv.glmnet(XX[!te, , drop = FALSE], dd$age[!te], alpha = 0.5,
                    foldid = FF(sum(!te)), standardize = TRUE)
    pr[te] <- as.numeric(predict(cv, XX[te, , drop = FALSE], s = "lambda.min"))
  }
  Rm <- setNames(vapply(EV, function(c0) { i <- dd$cohort == c0; mean(abs(pr[i] - dd$age[i])) }, numeric(1)), EV)
  Rr <- setNames(vapply(EV, function(c0) { i <- dd$cohort == c0; suppressWarnings(cor(pr[i], dd$age[i])) }, numeric(1)), EV)
  Rn <- setNames(vapply(EV, function(c0) sum(dd$cohort == c0), numeric(1)), EV)
  rs <- weighted.mean(Rm, Rn)
  say("    LOCO   MAE %6.3f  pooled r %.4f\n", OUT[[fin]]$mae_sample, OUT[[fin]]$pooled)
  say("    random MAE %6.3f  pooled r %.4f\n", rs, as.numeric(pool_z(Rr, Rn)["r"]))
  say("    gap %+.3f years (published corpus: +3.759)\n", OUT[[fin]]$mae_sample - rs)
}

# ------------------------------------------------------------------ PART 5
say("\n=========================================================\n")
say("PART 5  cross-region variant sharing, computed exactly\n\n")
fs <- list.files("final", pattern = "_seqtab\\.rds$", full.names = TRUE)
if (!length(fs)) fs <- list.files("processed", pattern = "_seqtab\\.rds$", full.names = TRUE)
say("  seqtab files: %d\n", length(fs))
sv <- list(); sreg <- character(0); sstu <- character(0)
for (f in fs) {
  obj <- try(readRDS(f), silent = TRUE)
  if (inherits(obj, "try-error") || !is.matrix(obj)) next
  b <- sub("_seqtab\\.rds$", "", basename(f)); p <- strsplit(b, "__", fixed = TRUE)[[1]]
  sv[[length(sv) + 1]] <- colnames(obj)
  sstu <- c(sstu, p[1])
  sreg <- c(sreg, if (length(p) > 2) p[3] else NA_character_)
}
if (!length(sv)) say("  no readable seqtab; Part 5 cannot run\n") else {
  nv <- vapply(sv, length, integer(1))
  SQ  <- unlist(sv, use.names = FALSE)
  RGV <- rep(sreg, nv)
  STV <- rep(sstu, nv)
  nd <- length(unique(SQ))
  say("  distinct variants: %d\n", nd)
  ur <- unique(data.frame(s = SQ, r = RGV, stringsAsFactors = FALSE))
  cross_reg <- length(unique(ur$s[duplicated(ur$s)]))
  us <- unique(data.frame(s = SQ, t = STV, stringsAsFactors = FALSE))
  multi_stu <- length(unique(us$s[duplicated(us$s)]))
  say("  variants in two or more STUDIES : %d (%.2f%% of distinct)\n",
      multi_stu, 100 * multi_stu / nd)
  say("  variants in two or more REGIONS : %d (%.4f%% of distinct)\n",
      cross_reg, 100 * cross_reg / nd)
  say("  of the %d variants shared across studies, %d (%.2f%%) cross a region\n",
      multi_stu, cross_reg, if (multi_stu > 0) 100 * cross_reg / multi_stu else 0)
  say("\n  within-region sharing, for contrast\n")
  for (rg in sort(unique(sreg[!is.na(sreg)]))) {
    ss <- unique(ur$s[ur$r == rg])
    sm <- us[us$s %in% ss, , drop = FALSE]
    sh <- length(unique(sm$s[duplicated(sm$s)]))
    say("    %-6s %d studies, %d variants, %d (%.1f%%) in more than one study of that region\n",
        rg, length(unique(sstu[!is.na(sreg) & sreg == rg])), length(ss), sh,
        if (length(ss) > 0) 100 * sh / length(ss) else 0)
  }
  say("\n  VERDICT: %s\n", if (100 * cross_reg / nd < 5)
    "under 5 per cent of variants cross a region boundary; the structural argument holds exactly, and replaces the evaluation-cohort comparison in the Supplementary Methods" else
    "substantial cross-region sharing; the structural argument fails and the resolution choice stays evaluation-informed")
}

saveRDS(list(pairs = FL, replicates = if (exists("RP")) RP else NULL,
             arms = OUT, gate = gate_ok),
        "reanalysis/results/revision18.rds")
say("\nelapsed %.1f minutes\nwrote revision18_summary.txt and revision18.rds\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")))
sink()
