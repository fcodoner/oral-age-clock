# --------------------------------------------------------------------------
# Paper 1: Supplementary Figure S1, the repeated-sampling evidence.
#
# This replaces the per-study table with the figure, and writes the numbers
# behind every panel so the figure is auditable from the deposit.
#
# PANEL A. The identical-age rate among sample pairs, by correlation band,
# expressed as percentage points above each study's OWN chance baseline. The
# baseline differs enormously between studies (0.3% where nearly every age is
# distinct, 20% where ages are clustered), so a raw rate is not comparable
# across studies and the difference from baseline is. Every study is drawn in
# grey; the three where repeated sampling was established are coloured, and
# the one that passed the age test but failed the archive test is dashed.
# This is the panel that settled the question: a flat line near zero is what
# a study of distinct participants looks like, and a step is what repeated
# sampling looks like.
#
# PANEL B. The archive evidence, which is what distinguishes repeated
# sampling from a strong age gradient. Accession separation of the flagged
# pairs, against the median separation of all pairs in that study. The
# structure takes two forms and both count: SOUTHKORE_13236's repeats sit
# adjacent in the archive, while ZHU20_CN's sit at one repeated offset of
# +11 and ZHU20_CN_2's at +56 to +64, which is a second deposit of the same
# people rather than samples submitted side by side. An earlier version of
# this panel plotted the full gap distribution and appeared to contradict
# itself, because proximity holds only for the first of the three.
#
# PANEL C. What it costs: runs against participant groups.
#
# Writes: reanalysis/results/FigS1_repeated_sampling.pdf
#         reanalysis/results/FigS1_panelA_bands.csv
#         reanalysis/results/FigS1_panelB_gaps.csv
#         reanalysis/results/TableS8_overlap_audit.csv
# Runtime: about a minute. No model is fitted.
# --------------------------------------------------------------------------
dir.create("reanalysis/results", showWarnings = FALSE, recursive = TRUE)
t0 <- Sys.time(); set.seed(1)
say <- function(...) { cat(sprintf(...)); flush.console() }

CT <- c("Variovorax","Acinetobacter","Stenotrophomonas","Pseudomonas","Ralstonia",
        "Sphingomonas","Bradyrhizobium","Methylobacterium","Delftia","Comamonas",
        "Burkholderia","Cutibacterium","Escherichia")
clr <- function(M) { L <- log(M + 0.5); L - rowMeans(L) }
alpha_col <- function(cc, a) {
  v <- col2rgb(cc)
  rgb(v[1, 1], v[2, 1], v[3, 1], alpha = round(255 * a), maxColorValue = 255)
}
acc_num <- function(x) suppressWarnings(as.numeric(gsub("[^0-9]", "", x)))

AT <- "reanalysis/results/archive_tests.csv"
if (!file.exists(AT))
  stop("run revision_round23.R first: this figure reads ", AT,
       " so that its annotations and the manuscript cannot disagree")
TESTS <- read.csv(AT, stringsAsFactors = FALSE)
GROUPED    <- TESTS$cohort[TESTS$grouped %in% c(TRUE, "TRUE")]
UNRESOLVED <- setdiff(TESTS$cohort[TESTS$age_ok %in% c(TRUE, "TRUE")], GROUPED)
CUTS <- setNames(TESTS$cut, TESTS$cohort)
cat(sprintf("grouped: %s | unresolved: %s\n",
    paste(GROUPED, collapse = ", "),
    if (length(UNRESOLVED)) paste(UNRESOLVED, collapse = ", ") else "none"))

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
say("corpus %d runs, %d cohorts\n", nrow(D), length(unique(D$cohort)))

# ---------------------------------------------------- panel A, band profiles
EDGES <- c(0.70, 0.80, 0.85, 0.90, 0.95, 1.001)
LAB   <- c("<0.80", "0.80-0.85", "0.85-0.90", "0.90-0.95", ">0.95")
MID   <- seq_along(LAB)
A <- data.frame()
for (c0 in sort(unique(D$cohort))) {
  ii <- which(D$cohort == c0); n <- length(ii)
  if (n < 8) next
  M <- CO[ii, ii, drop = FALSE]
  ap <- which(!is.na(M), arr.ind = TRUE); ap <- ap[ap[, 1] < ap[, 2], , drop = FALSE]
  if (nrow(ap) < 20) next
  rr <- M[cbind(ap[, 1], ap[, 2])]
  same <- D$age[ii[ap[, 1]]] == D$age[ii[ap[, 2]]]
  ta <- table(D$age[ii])
  pch0 <- sum(ta * (ta - 1) / 2) / (n * (n - 1) / 2)
  for (b in seq_along(LAB)) {
    s <- which(rr >= EDGES[b] & rr < EDGES[b + 1])
    if (length(s) < 3) next
    A <- rbind(A, data.frame(cohort = c0, n = n, band = LAB[b], x = MID[b],
                             pairs = length(s), rate = mean(same[s]),
                             chance = pch0, excess = 100 * (mean(same[s]) - pch0),
                             stringsAsFactors = FALSE))
  }
}
if (!nrow(A)) stop("panel A is empty: no study produced 20 or more usable pairs")
write.csv(A, "reanalysis/results/FigS1_panelA_bands.csv", row.names = FALSE)
say("panel A: %d study-band points across %d studies\n", nrow(A), length(unique(A$cohort)))

# ------------------------------------- panel B, accession structure of flagged pairs
HL <- c(GROUPED, UNRESOLVED)
B <- data.frame(); BSTAT <- data.frame()
for (c0 in HL) {
  ii <- which(D$cohort == c0)
  if (!length(ii)) next
  M <- CO[ii, ii, drop = FALSE]
  ap <- which(!is.na(M), arr.ind = TRUE); ap <- ap[ap[, 1] < ap[, 2], , drop = FALSE]
  rr <- M[cbind(ap[, 1], ap[, 2])]
  sep <- abs(acc_num(D$run[ii[ap[, 1]]]) - acc_num(D$run[ii[ap[, 2]]]))
  same <- D$age[ii[ap[, 1]]] == D$age[ii[ap[, 2]]]
  thr <- if (c0 %in% names(CUTS)) CUTS[[c0]] else 0.90
  fl <- which(rr > thr & same)
  if (!length(fl)) next
  v <- sep[fl]; v <- v[is.finite(v)]
  B <- rbind(B, data.frame(cohort = c0, separation = v, stringsAsFactors = FALSE))
  # modal separation and its share
  uv <- unique(v); cn <- vapply(uv, function(z) sum(v == z), integer(1))
  modal <- uv[which.max(cn)]; share <- max(cn) / length(v)
  # proximity against random pairs of the same study
  gf <- sep[is.finite(sep)]; prox <- NA_real_
  if (length(gf) >= 20) {
    nd <- min(length(v), length(gf)); og <- median(v); hit <- 0L
    for (q in seq_len(2000)) if (median(gf[sample.int(length(gf), nd)]) <= og) hit <- hit + 1L
    prox <- (hit + 1) / 2001
  }
  BSTAT <- rbind(BSTAT, data.frame(cohort = c0, flagged = length(v), modal = modal,
    at_modal = max(cn), share = share, prox_p = prox,
    median_all = median(gf, na.rm = TRUE), stringsAsFactors = FALSE))
}
if (!nrow(B)) stop("panel B is empty: none of the highlighted studies is in the corpus")
write.csv(B, "reanalysis/results/FigS1_panelB_separation.csv", row.names = FALSE)
write.csv(BSTAT, "reanalysis/results/FigS1_panelB_stats.csv", row.names = FALSE)
print(BSTAT, row.names = FALSE)

# ---------------------------------------------------- panel C, runs vs groups
g <- seq_len(nrow(D))
for (c0 in GROUPED) {
  ii <- which(D$cohort == c0)
  M <- CO[ii, ii, drop = FALSE]
  ap <- which(!is.na(M), arr.ind = TRUE); ap <- ap[ap[, 1] < ap[, 2], , drop = FALSE]
  rr <- M[cbind(ap[, 1], ap[, 2])]
  same <- D$age[ii[ap[, 1]]] == D$age[ii[ap[, 2]]]
  sel <- which(rr > CUTS[[c0]] & same)
  for (q in sel) {
    x <- ii[ap[q, 1]]; y <- ii[ap[q, 2]]
    if (g[x] != g[y]) g[g == g[y]] <- g[x]
  }
}
D$grp <- match(g, unique(g))
CC <- data.frame()
for (c0 in GROUPED) {
  ii <- which(D$cohort == c0)
  CC <- rbind(CC, data.frame(label = c0, runs = length(ii),
                             groups = length(unique(D$grp[ii])), stringsAsFactors = FALSE))
}
CORPUS <- c(runs = nrow(D), groups = length(unique(D$grp)))
print(CC, row.names = FALSE)

# ---------------------------------------------------- table S8 source
S8 <- data.frame()
idx <- which(CO > 0.90, arr.ind = TRUE); idx <- idx[idx[, 1] < idx[, 2], , drop = FALSE]
pr <- character(0)
for (q in seq_len(nrow(idx))) {
  ca <- D$cohort[idx[q, 1]]; cb <- D$cohort[idx[q, 2]]
  if (ca != cb) pr <- c(pr, paste(sort(c(ca, cb)), collapse = "||"))
}
tb <- sort(table(pr), decreasing = TRUE); tb <- tb[as.integer(tb) >= 5]
for (nm in names(tb)) {
  ss <- strsplit(nm, "||", fixed = TRUE)[[1]]
  ia <- which(D$cohort == ss[1]); ib <- which(D$cohort == ss[2])
  M <- CO[ia, ib, drop = FALSE]
  pa <- integer(0); pb <- integer(0)
  for (w in seq_len(ncol(M))) {
    col <- M[, w]
    if (!any(is.finite(col))) next
    b <- which.max(col)
    if (!is.finite(col[b]) || col[b] < 0.90) next
    pa <- c(pa, ia[b]); pb <- c(pb, ib[w])
  }
  if (length(pb) < 5) next
  dif <- D$age[pb] - D$age[pa]
  ud <- unique(dif[is.finite(dif)])
  cn <- vapply(ud, function(v) sum(dif == v, na.rm = TRUE), integer(1))
  S8 <- rbind(S8, data.frame(study_a = ss[1], study_b = ss[2],
    n_a = length(ia), n_b = length(ib), matched_pairs = length(pb),
    modal_age_difference = ud[which.max(cn)], pairs_at_mode = max(cn),
    one_to_one = length(unique(pa)) == length(pa),
    max_correlation = round(max(M, na.rm = TRUE), 4), stringsAsFactors = FALSE))
}
write.csv(S8, "reanalysis/results/TableS8_overlap_audit.csv", row.names = FALSE)
say("table S8: %d cross-study pairs with 5 or more matched samples\n", nrow(S8))

# ---------------------------------------------------- the figure
PAL  <- c("#C0392B", "#1F77B4", "#2E8B57", "#B8860B", "#008B8B")
COL  <- setNames(PAL[seq_along(GROUPED)], GROUPED)
UCOL <- "#7D3C98"
pdf("reanalysis/results/FigS1_repeated_sampling.pdf", width = 7.4, height = 9.6,
    useDingbats = FALSE)
layout(matrix(1:3, ncol = 1), heights = c(1.20, 1.00, 0.80))

# -- panel A
par(mar = c(4.6, 5.2, 3.0, 9.4), xpd = FALSE)
yl <- range(c(A$excess, 0), na.rm = TRUE); yl <- c(min(-8, yl[1] - 3), max(yl[2] + 6, 20))
plot(NA, xlim = c(0.85, 5.15), ylim = yl, axes = FALSE, xlab = "", ylab = "")
abline(h = 0, col = "grey55", lwd = 1.3)
psz <- function(k) 0.42 + 0.30 * sqrt(pmin(k, 60)) / sqrt(10)
seg_draw <- function(s, col, lwd, lty) {
  for (i in seq_len(nrow(s) - 1))
    if (s$x[i + 1] - s$x[i] == 1)                      # never span an absent band
      segments(s$x[i], s$excess[i], s$x[i + 1], s$excess[i + 1], col = col, lwd = lwd, lty = lty)
}
for (c0 in setdiff(unique(A$cohort), c(GROUPED, UNRESOLVED))) {
  s <- A[A$cohort == c0, ]; s <- s[order(s$x), ]
  seg_draw(s, "grey80", 1.1, 1)
  points(s$x, s$excess, col = "grey72", pch = 16, cex = psz(s$pairs) * 0.80)
}
lab_y <- c(); lab_t <- c(); lab_c <- c()
for (c0 in c(GROUPED, UNRESOLVED)) {
  s <- A[A$cohort == c0, ]; if (!nrow(s)) next
  s <- s[order(s$x), ]
  cc <- if (c0 %in% names(COL)) COL[[c0]] else UCOL
  seg_draw(s, cc, 2.6, if (c0 == UNRESOLVED) 2 else 1)
  points(s$x, s$excess, col = cc, pch = 21, bg = "white", cex = psz(s$pairs), lwd = 2.0)
  lab_y <- c(lab_y, s$excess[nrow(s)])
  lab_t <- c(lab_t, if (c0 %in% UNRESOLVED) paste0(c0, " (unresolved)") else c0)
  lab_c <- c(lab_c, cc)
}
# stagger labels so none overlap
o <- order(-lab_y); lab_y <- lab_y[o]; lab_t <- lab_t[o]; lab_c <- lab_c[o]
minsep <- diff(yl) * 0.072
for (i in seq_along(lab_y)[-1])
  if (lab_y[i - 1] - lab_y[i] < minsep) lab_y[i] <- lab_y[i - 1] - minsep
par(xpd = NA)
for (i in seq_along(lab_y))
  text(5.28, lab_y[i], lab_t[i], col = lab_c[i],
       cex = if (grepl("unresolved", lab_t[i])) 0.68 else 0.76, font = 2, adj = 0)
par(xpd = FALSE)
axis(1, at = MID, labels = LAB, cex.axis = 0.80, tck = -0.018, mgp = c(3, 0.6, 0))
axis(2, las = 1, cex.axis = 0.85, tck = -0.018, mgp = c(3, 0.65, 0))
mtext("Pairwise profile correlation", side = 1, line = 2.5, cex = 0.86)
mtext("Identical-age rate, percentage points", side = 2, line = 3.3, cex = 0.78)
mtext("above that study's chance baseline", side = 2, line = 2.3, cex = 0.78)
mtext("a", side = 3, line = 1.6, adj = -0.10, cex = 1.25, font = 2, xpd = NA)
mtext("Repeated sampling shows as a step at high correlation; point area scales with pairs",
      side = 3, line = 0.5, adj = 0, cex = 0.82)

# -- panel B
par(mar = c(5.4, 5.2, 3.0, 9.4))
HLp <- HL[HL %in% B$cohort]
ymax <- max(100, quantile(B$separation, 0.97, na.rm = TRUE))
plot(NA, xlim = c(0.5, length(HLp) + 0.5), ylim = c(-ymax * 0.06, ymax * 1.10),
     axes = FALSE, xlab = "", ylab = "")
abline(h = 0, col = "grey88")
for (i in seq_along(HLp)) {
  c0 <- HLp[i]
  cc <- if (c0 %in% names(COL)) COL[[c0]] else UCOL
  v <- B$separation[B$cohort == c0]
  st <- BSTAT[BSTAT$cohort == c0, ]
  vclip <- pmin(v, ymax)
  points(jitter(rep(i, length(vclip)), amount = 0.13), vclip,
         pch = 16, cex = 0.95, col = alpha_col(cc, 0.60))
  if (nrow(st)) {
    segments(i - 0.32, st$median_all, i + 0.32, st$median_all,
             col = "grey55", lwd = 1.6, lty = 2)
    segments(i - 0.26, st$modal, i + 0.26, st$modal, col = cc, lwd = 2.6)
    pv <- TESTS$modal_p[TESTS$cohort == c0]
    text(i, ymax * 1.06, sprintf("modal %+d in %d of %d\nP = %s", as.integer(st$modal),
         st$at_modal, st$flagged,
         if (length(pv) && is.finite(pv[1])) format(pv[1], digits = 2) else "n/a"),
         cex = 0.62, col = cc, font = 2)
  }
  nover <- sum(v > ymax)
  if (nover) text(i, ymax * 0.985, sprintf("%d above axis", nover), cex = 0.58, col = cc)
}
axis(2, las = 1, cex.axis = 0.85, tck = -0.018, mgp = c(3, 0.65, 0))
axis(1, at = seq_along(HLp), labels = rep("", length(HLp)), tck = -0.018)
text(seq_along(HLp), par("usr")[3] - diff(par("usr")[3:4]) * 0.085,
     gsub("_", "\n", HLp), cex = 0.72, xpd = NA)
mtext("Accession separation", side = 2, line = 3.3, cex = 0.78)
mtext("of flagged pairs", side = 2, line = 2.3, cex = 0.78)
mtext("b", side = 3, line = 1.6, adj = -0.10, cex = 1.25, font = 2, xpd = NA)
mtext("Repeated samples carry archive structure: adjacency, or one repeated offset",
      side = 3, line = 0.5, adj = 0, cex = 0.78)
par(xpd = NA)
legend(length(HLp) + 0.62, par("usr")[4],
       legend = c("flagged pair", "modal separation", "median, all pairs"),
       pch = c(16, NA, NA), lty = c(NA, 1, 2), lwd = c(NA, 2.6, 1.6),
       col = c("grey55", "grey30", "grey55"), pt.cex = 0.85, bty = "n",
       cex = 0.72, y.intersp = 1.5, seg.len = 1.4)
par(xpd = FALSE)

# -- panel C
par(mar = c(4.4, 9.6, 3.0, 9.4))
yy <- rev(seq_len(nrow(CC)))
xmax <- max(CC$runs) * 1.22
plot(NA, xlim = c(0, xmax), ylim = c(0.4, nrow(CC) + 0.6), axes = FALSE, xlab = "", ylab = "")
for (i in seq_len(nrow(CC))) {
  y <- yy[i]
  rect(0, y - 0.29, CC$runs[i], y + 0.03, col = "grey84", border = NA)
  cc <- if (CC$label[i] %in% names(COL)) COL[[CC$label[i]]] else "grey40"
  rect(0, y - 0.29, CC$groups[i], y + 0.03, col = cc, border = NA)
  text(CC$runs[i] + xmax * 0.015, y - 0.13,
       sprintf("%d runs -> %d participants", CC$runs[i], CC$groups[i]),
       cex = 0.74, adj = 0, xpd = NA)
}
axis(1, cex.axis = 0.85, tck = -0.025, mgp = c(3, 0.6, 0))
text(rep(-xmax * 0.02, nrow(CC)), yy - 0.13, gsub("_", " ", CC$label),
     adj = 1, cex = 0.78, xpd = NA)
mtext("Number of runs", side = 1, line = 2.4, cex = 0.86)
mtext("c", side = 3, line = 1.6, adj = -0.14, cex = 1.25, font = 2, xpd = NA)
mtext("Grey, deposited runs; colour, distinct participants",
      side = 3, line = 0.5, adj = 0, cex = 0.82)
# This footer used to read "Whole corpus: 1095 runs from 1003 participants",
# which reads as a contradiction of the paper's primary corpus of 993. The
# 1,003 is correct for what this figure shows, within-study repeated sampling
# alone; the further step to 993 drops one re-deposited deposit and merges one
# cohort shared across amplicon regions, neither of which is repeated sampling
# and neither of which appears in these panels. Naming the quantity fixes it.
mtext(sprintf("Within-study repeated sampling only: %d deposited runs resolve to %d participants",
      CORPUS[["runs"]], CORPUS[["groups"]]), side = 1, line = 3.6, adj = 0, cex = 0.78)
dev.off()

say("\nwrote reanalysis/results/FigS1_repeated_sampling.pdf\n")
say("wrote FigS1_panelA_bands.csv, FigS1_panelB_gaps.csv, TableS8_overlap_audit.csv\n")
say("elapsed %.1f minutes\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))
