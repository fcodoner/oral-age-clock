# oral-age-clock

Analysis code and derived results for two studies of the salivary microbiome
built on a single curated corpus assembled from public 16S rRNA deposits.

**Paper 1.** Cross-study validation of salivary microbiome age models.
Submitted to *npj Biofilms and Microbiomes*.

**Paper 2.** Cross-study transfer of salivary case-control classifiers.
In preparation.

Cite the archived release rather than this branch. Each paper's Code
availability statement gives the version DOI that matches it.

## Versions

| Tag | What it is |
|---|---|
| v1.0.0 | Original submission: analysis code and derived data |
| v1.0.1 | Second-round revision analyses |
| v1.0.2 | Second-round revision, extended |
| v1.0.3 | **The submitted version of paper 1.** Adds revision rounds 5 to 30, the paper 2 analysis steps, the current figures and the round 26 to 30 result tables |

## Layout

| Folder | Contents |
|---|---|
| `scripts/` | Every analysis script: harvesting and curation, DADA2 processing, taxonomy, the modelling and validation rounds (`revision_round*.R`), the figure builders, and the paper 2 steps (`p2_step*.R`) |
| `figures/` | The five main figures and Supplementary Figure S1 of the submitted paper |
| `results/` | Result tables and objects. Two generations, see below |
| `features/` | Genus-level count and relative-abundance tables, and the sample metadata the models read |
| `metadata/` | Curation tables: the analysis set, the per-sample inclusion audit, cohort summaries and the partition |
| `env/` | `sessionInfo.txt` and the external tool versions |

## Two generations of results, and which is which

`results/` deliberately holds both.

Files named `reported_values.rds`, `matched_comparison.rds`, `permanova.rds`,
`revision_round1` to `revision_round4` and the `supp_*` and `S6` to `S8`
tables are from the earlier rounds, up to v1.0.2. They are kept because they
are what those versions reported.

Files named `r26_` to `r30_`, `Table1_corpus.csv`, `grade_counts.csv`,
`sample_region_layout.csv`, `figure_values.txt`, the `FigS1_panel*` tables,
the `revision29*` and `revision30` summaries and the audit reports are the
current generation and are what the submitted paper reports. In particular:

- `r29a_selection_aware.csv` the selection-aware permutation null, in which
  the false-discovery-rate selection is re-run inside each of 2,000
  permutations, and the family-wise maximum concordance
- `r29b_model_class.csv` and `r29b_per_study.csv` the model-class benchmark
  across elastic net, random forest and gradient boosting
- `r29c_range_restriction.csv` the two-level cluster bootstrap for the
  Thorndike case II range-restriction comparison
- `r30_graded_corpus.csv` the graded-evidence corpus sensitivity analysis
- `TableS8_overlap_audit.csv` the independence audit that merges deposits
  sharing participants and resolves repeated sampling within deposits
- `Supplementary_Data_S1_analysed_accessions.txt` and `...S1b...` the
  accession lists for the analysed and curated corpora

`features/`, `env/` and the older `metadata/` tables are unchanged since
v1.0.2 because the upstream processing did not change; only the modelling and
validation downstream of them did.

## Figure numbering

Figures 3 and 4 were renumbered before submission so that figures are cited in
numerical order, as the journal requires. **Figure 3 is the validation panel
set** (permutation null, amplicon-region transfer, curation ratio) and
**Figure 4 is the genus signature**. The figure script writes them under
descriptive names, so `Fig3_validation.pdf` and `Fig4_signature.pdf` here
correspond to Figures 3 and 4 of the paper.

## What is not here, and where it is

**Sequencing reads.** None of the raw or processed reads are in this
repository and they are not deposited by us, because they are already public.
Every run analysed is listed by accession in `results/`, and in the paper's
Supplementary Data S1, S1b and S1c, so either corpus can be reconstructed
exactly from ENA or SRA. Re-depositing other people's reads would duplicate
the archives without adding anything.

**Restricted data.** One cohort assembled during the project, referred to in
the scripts as TRIAD, is human-subject data gathered under a separate ethics
approval and is not published here. It is excluded from the analysis set the
paper uses, which is why the file is named `analysis_set_triad_excluded_AB.tsv`.
No TRIAD sample contributes to any reported result.

**Manuscript drafts and review correspondence.** Deliberately not published.

## One step is missing, and we say so

The script that assembled the final analysis table from the inclusion audit is
not in this repository. It was not recovered. As a result the rule by which 91
graded samples were removed at that point cannot be reconstructed from the
code. The paper reports this openly, lists all 91 accessions in Supplementary
Data S1c, and bounds the effect of restoring them with the sensitivity
analysis in `results/r30_graded_corpus.csv` rather than claiming a rule it
cannot evidence. `results/assembly_rule_report.txt` and
`results/assembly_hypothesis_report.txt` record the three attempts to recover
it and why each failed.

Everything downstream of that table is reproducible from what is here.

## Reproducing the analysis

1. Download the accessions in `results/Supplementary_Data_S1b_full_corpus_accessions.txt`
   from ENA or SRA.
2. Run `scripts/plan_dada2.py`, `scripts/run_dada2.R`,
   `scripts/assign_taxonomy.R` and `scripts/build_genus.R`.
3. Or skip steps 1 and 2 and start from `features/`, which holds the genus
   tables those steps produce.
4. The submitted paper's values come from `scripts/revision_round29a.R`,
   `revision_round29b.R`, `revision_round29c.R` and `revision_round30.R`,
   and the figures from `scripts/make_figures_v3.R`.

Fold assignment and seeds are fixed, so no reported value depends on a random
draw. Where a verdict changed between seeds, the paper says so.

## Licence

MIT. See `LICENSE`. `CITATION.cff` carries the machine-readable citation.
