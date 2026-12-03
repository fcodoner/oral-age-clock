# --------------------------------------------------------------------------
# PAPER 2, STEP 5e: accession-order batch audit across every comparison
#
# JAPAN_10651 deposits its three groups in three perfectly contiguous accession
# blocks: 19 tonsillitis cases, then 42 IgA nephropathy cases, then 31 shared
# controls, across DRR261405 to DRR261498. Three runs where random ordering
# predicts about sixty. That is the footprint of a group-wise workflow, and it
# means no within-study result from that cohort can exclude batch structure.
#
# The question this raises is not about one cohort. Every number in the
# specificity panel is same-study cross-validation, so every one of them is
# exposed to the same problem. This audits all of them.
#
# Method. Sequence archives assign run accessions in submission order within a
# project. Sort each comparison's samples by accession, read off the case and
# control labels as a binary sequence, and apply the Wald-Wolfowitz runs test:
# too few runs means the labels cluster in the deposit rather than interleave.
# Exact P by permutation for every comparison, since several are small.
#
# What a flag does and does not mean. Clustering shows the groups were
# SUBMITTED separately. A laboratory can submit group by group having processed
# samples together, so this is a risk marker, not proof of a batch effect. The
# converse is stronger: interleaved accessions make a group-wise batch unlikely.
#
# Cross-study results are not audited here because they are immune by design.
# A batch structure particular to one cohort cannot help classify a different
# cohort, which is what leave-one-cohort-out evaluation requires.
#
# Writes: reanalysis_paper2/results/p2_step5e_batch_audit.txt
#         reanalysis_paper2/results/p2_step5e_batch_audit.tsv
# --------------------------------------------------------------------------
sink("reanalysis_paper2/results/p2_step5e_batch_audit.txt", split = TRUE)
say <- function(...) { cat(sprintf(...)); flush.console() }
set.seed(1); NPERM <- 20000

# Observed number of runs in a binary label sequence.
nruns <- function(g) length(rle(as.character(g))$lengths)

# Wald-Wolfowitz, exact by permutation. One-sided: fewer runs than expected.
runs_test <- function(g) {
  n <- length(g); n1 <- sum(g == 1); n0 <- n - n1
  if (n1 < 2 || n0 < 2) return(list(R = NA, E = NA, p = NA, z = NA))
  R <- nruns(g)
  E <- 1 + 2 * n1 * n0 / n
  V <- 2 * n1 * n0 * (2 * n1 * n0 - n) / (n^2 * (n - 1))
  z <- if (V > 0) (R - E) / sqrt(V) else NA_real_
  nul <- vapply(seq_len(NPERM), function(i) nruns(g[sample.int(n)]), numeric(1))
  list(R = R, E = E, z = z, p = (1 + sum(nul <= R)) / (1 + NPERM))
}

G <- readRDS("features/genus_counts.rds"); rownames(G) <- unname(rownames(G))
fs <- sort(list.files("reanalysis_paper2/data", pattern = "^cc_.*\\.tsv$",
                      full.names = TRUE))
say("auditing %d comparison files, %d permutations each\n\n", length(fs), NPERM)
say("  %-28s %-16s %5s %5s %6s %7s %7s %9s  %s\n", "comparison", "cohort",
    "case", "ctrl", "runs", "expect", "z", "P", "flag")

ROWS <- list()
for (f in fs) {
  tag <- sub("^cc_", "", sub("\\.tsv$", "", basename(f)))
  d <- read.delim(f, stringsAsFactors = FALSE)
  d <- d[d$run_accession %in% rownames(G), , drop = FALSE]
  if (!nrow(d)) next
  d$y <- as.integer(d$arm == "case")
  # Audit each cohort separately: accession order is only meaningful inside a
  # single deposit, and a multi-cohort condition pools several archives.
  for (ck in sort(unique(d$cohort_id))) {
    z <- d[d$cohort_id == ck, , drop = FALSE]
    z <- z[order(z$run_accession), , drop = FALSE]
    if (sum(z$y == 1) < 2 || sum(z$y == 0) < 2) next
    rt <- runs_test(z$y)
    fl <- if (is.na(rt$p)) "" else if (rt$p < 0.001) "CLUSTERED" else
          if (rt$p < 0.05) "clustered" else "interleaved"
    say("  %-28s %-16s %5d %5d %6d %7.1f %7.2f %9.5f  %s\n", tag, ck,
        sum(z$y == 1), sum(z$y == 0), rt$R, rt$E, rt$z, rt$p, fl)
    ROWS[[length(ROWS) + 1]] <- data.frame(comparison = tag, cohort = ck,
      n_case = sum(z$y == 1), n_ctrl = sum(z$y == 0), runs_observed = rt$R,
      runs_expected = round(rt$E, 2), z = round(rt$z, 3), p = rt$p, flag = fl,
      first_accession = z$run_accession[1],
      last_accession = z$run_accession[nrow(z)], stringsAsFactors = FALSE)
  }
}
A <- do.call(rbind, ROWS); rownames(A) <- NULL
write.table(A, "reanalysis_paper2/results/p2_step5e_batch_audit.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)

say("\n\nsummary\n\n")
say("  comparisons audited              %d across %d cohorts\n",
    nrow(A), length(unique(A$cohort)))
say("  accessions interleaved (P >= .05) %d\n", sum(A$flag == "interleaved"))
say("  clustered (P < .05)               %d\n", sum(A$flag == "clustered"))
say("  strongly clustered (P < .001)     %d\n", sum(A$flag == "CLUSTERED"))
cl <- A[A$flag != "interleaved", ]
if (nrow(cl)) {
  say("\n  cohorts whose deposits are group-blocked, so their WITHIN-STUDY results\n")
  say("  cannot exclude batch structure:\n\n")
  for (ck in sort(unique(cl$cohort)))
    say("    %-16s  %s\n", ck,
        paste(cl$comparison[cl$cohort == ck], collapse = ", "))
}
ok <- A[A$flag == "interleaved", ]
if (nrow(ok)) {
  say("\n  cohorts whose deposits interleave, where a group-wise batch is unlikely:\n\n")
  for (ck in sort(unique(ok$cohort)))
    say("    %-16s  %s\n", ck, paste(ok$comparison[ok$cohort == ck], collapse = ", "))
}
say("\n  Reading this. A flag marks a deposit whose groups were submitted\n")
say("  separately. Laboratories do this routinely without a batch effect, so a\n")
say("  flag is a risk marker rather than a finding, and an interleaved deposit is\n")
say("  the stronger of the two results because it makes a group-wise batch\n")
say("  unlikely. Cross-study leave-one-cohort-out results are unaffected either\n")
say("  way: a batch structure particular to one cohort cannot transfer to another.\n")
say("\nwrote p2_step5e_batch_audit.txt and p2_step5e_batch_audit.tsv\n")
sink()
