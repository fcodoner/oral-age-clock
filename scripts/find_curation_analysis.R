# --------------------------------------------------------------------------
# Locate the script that produced the curation comparison figures, so Major 6
# can be redone on the same statistic rather than on a reimplementation.
#
# The paper reports: mean absolute pooled correlation with age of 0.0528 in
# the curated corpus against 0.0417 in precision-matched subsamples, across
# 110 genera estimable in both, a ratio of 1.27, with a paired Wilcoxon P of
# 0.0021 and a sign test over 47 genera giving P = 9.8e-5.
#
# My reimplementation gave 0.0594 for both corpora, so it is computing a
# different quantity. Rather than guess at the difference, this finds the
# original. Prints only; writes nothing; changes nothing.
#
# Run from the project root:   Rscript find_curation_analysis.R
# Then send me the whole output, plus any script it names.
# --------------------------------------------------------------------------
say <- function(...) cat(sprintf(...))

say("working directory: %s\n\n", getwd())

pats <- c("0\\.0528", "0\\.0417", "0\\.0021", "9\\.8e-05", "9\\.8e-5",
          "110 genera", "precision.match", "matched subsample", "47 genera")
exts <- c("\\.R$", "\\.r$", "\\.txt$", "\\.log$", "\\.md$", "\\.tsv$", "\\.csv$")

files <- list.files(".", recursive = TRUE, full.names = TRUE, all.files = FALSE)
files <- files[grepl(paste(exts, collapse="|"), files)]
files <- files[!grepl("/\\.git/|renv/library", files)]
say("searchable files found: %d\n\n", length(files))

say("=========================================================\n")
say("FILES CONTAINING ANY OF THE PUBLISHED FIGURES\n\n")
hits <- list()
for (f in files) {
  sz <- file.info(f)$size
  if (is.na(sz) || sz > 20e6) next
  txt <- try(readLines(f, warn = FALSE), silent = TRUE)
  if (inherits(txt, "try-error")) next
  which_p <- pats[vapply(pats, function(p) any(grepl(p, txt)), logical(1))]
  if (length(which_p)) {
    hits[[f]] <- which_p
    say("  %-58s  %s\n", f, paste(which_p, collapse = ", "))
  }
}
if (!length(hits)) say("  none\n")

say("\n=========================================================\n")
say("MATCHING LINES, WITH CONTEXT\n")
for (f in names(hits)) {
  txt <- readLines(f, warn = FALSE)
  idx <- which(grepl(paste(pats, collapse="|"), txt))
  say("\n--- %s ---\n", f)
  for (i in utils::head(idx, 12)) {
    for (j in max(1, i-1):min(length(txt), i+1))
      say("  %5d | %s\n", j, substr(txt[j], 1, 150))
    say("\n")
  }
}

say("\n=========================================================\n")
say("ALL R SCRIPTS IN THE PROJECT, BY SIZE\n\n")
rs <- files[grepl("\\.R$|\\.r$", files)]
if (length(rs)) {
  inf <- file.info(rs)
  o <- order(-inf$size)
  for (q in o) say("  %8.0f bytes  %s\n", inf$size[q], rs[q])
}

say("\n=========================================================\n")
say("SCRIPTS MENTIONING CURATION COMPARISON MACHINERY\n\n")
for (f in rs) {
  txt <- try(readLines(f, warn = FALSE), silent = TRUE)
  if (inherits(txt, "try-error")) next
  k <- grepl("pool_dl|uncurated|precision|matched|subsampl|curation", txt, ignore.case = TRUE)
  if (sum(k) > 0) {
    say("  %-52s %3d matching lines\n", f, sum(k))
    for (i in utils::head(which(k), 6)) say("        %4d | %s\n", i, substr(txt[i], 1, 130))
    say("\n")
  }
}
say("done\n")
