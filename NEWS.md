# seny 0.99.2

Fixes and additions from the first run on an independent real dataset (about
300 comparisons).

## Bug fixes

* One comparison can no longer stop a run. An error in any layer makes that
  comparison Invalid, with the message in its `reason` and the new `error`
  column; the other comparisons are assessed as usual.
* `assessAll()` no longer crashes when a cluster has no pseudobulk in one
  group (the variance inflation factor of a constant condition was `NaN`). Such
  a comparison is Invalid ("no pseudobulk in one group"), and its power and
  confounding metrics are `NA` instead of numbers for a one-group design.
* `assessAll()` no longer crashes when a covariate is constant across one
  comparison's pseudobulks (a covariate fine for the dataset can have one level
  in a small cluster). It is left out of that comparison's design and named in
  `covariates_dropped` and the reason.
* Column names that are not syntactic R names, such as `batch-adj` or
  `sex 2`, now work as `sample`, `group`, `annotations`, `covariates` and
  `screen`. `pbSetup()` converted `colData` with `check.names = TRUE`, so such a
  name was rewritten and reported as "columns not found in colData", and the
  DESeq2 design formula could not parse it. Results equal those for the same
  column under a plain name (#1).
* An `NA` in the `sample`, `group`, `covariates` or `screen` column is now an
  error from `pbSetup()` naming the column and the samples affected. It used to
  crash the run (`NA` group) or make every comparison Invalid with an internal
  design error (`NA` covariate). An `NA` annotation still just leaves the cell
  out (#1).
* Numeric covariates keep their type. They were coerced to character, so each
  distinct value became a factor level: the standardised mean difference was
  always 0 and the design had one dummy per value instead of one slope.
* A missing `assayName` is an error listing the available assays. It used to
  fall back to the first assay silently, which could run on the wrong matrix.
* Under edgeR and DESeq2 the standard error of the log2 fold change now uses the
  comparison's full design, `sqrt([(X'WX)^-1]_cond,cond)`, so a covariate
  collinear with the condition inflates it (by about the square root of the
  variance inflation factor) as it does in the user's fit; edgeR's residual
  degrees of freedom are `n - p`. Comparisons without covariates are unchanged.
  The two-group form overstated power for confounded designs. A design column
  with no weight for a gene (no expected counts in every sample of one
  covariate level) drops out of that gene's SE, the limit the user's fit
  reaches, instead of making it `NA`.
* An Invalid comparison (design not estimable, or fewer than `minSamples`
  samples in a group) has no power metrics, and its reason no longer calls it
  underpowered or short of testable genes.
* A variance fit that fails is reported as an error (Invalid) instead of
  leaving the comparison without a power estimate, which could be called
  Adequate.

## New features

* `screen` (in `assessAll()` and `pbSetup()`): columns checked for confounding
  like `covariates` but left out of the design and the power. A covariate
  nested in the condition for some clusters is then reported as confounded
  ("screened, not adjusted") instead of making the comparison not estimable.
* Pooled contrast sides: a contrast can be `list(A = , B = )` with several
  `group` levels per side and an optional `label`, so e.g. every cancer type
  against healthy controls shares a run with single-level contrasts.
* The confounding reason names each covariate past a threshold, says whether it
  is adjusted or screened, and shows a categorical covariate's levels per group
  (e.g. "chemistry (Cramer V 0.55; VIF 1.3; HF: v2 2, v3 0 | BC: v2 1, v3 4)").
  The per-covariate metrics are in `attr(attr(res, "layers")$design, "covariates")`.
* `BPPARAM` now also runs the per-comparison variance fits in parallel
  (`estimateVariance(BPPARAM = )`), not only the annotation levels.

## Reporting

* The underpowered reason gives the effect size at which the comparison would
  be adequate and the per-gene alpha behind the call, with the `pi1` it comes
  from (e.g. "pi1 0.13% from 13 BH discoveries").
* New columns: `lfc_adequate` (the absolute log2 fold change at which the
  expected recall reaches the Adequate threshold), `pi1_rule`,
  `n_discoveries`, `covariates_dropped`, `same_cells_as` and `error`.
* `updateSensitivity()` re-runs the sensitivity, composition and call from a
  stored `assessAll()` result at a new target effect, `pi1`, power, FDR or
  thresholds, without refitting. The per-gene table now keeps the p-values and
  log2 fold changes this needs.
* A significant subtype shift too small for the composition flag at the
  comparison's power is reported in the reason (informational, flag
  `subtype_shift`).
* A cluster with exactly the cells of a coarser one is marked (`same_cells_as`,
  flag `same_cells`).
* `plotAdequacy()` gains `fill = "lfc_adequate"` and `horizontal`; the legend
  key of a call no comparison has is no longer drawn blank.
* `reportSeny()` says when no comparison is Adequate, draws the effect size
  each comparison needs and the distribution of the per-gene alpha, lists the
  unflagged subtype shifts, and defaults to 30 cards (`maxCards`) to keep the
  file small.

## Other

* The unused `pairing` argument of `pbSetup()` is removed.
* The vignette installs from GitHub until Bioconductor acceptance, covers
  covariates (including screening sex for sex-specific groups) and what to do
  when nothing is adequate, and notes that cluster shares assume unsorted
  cells.

# seny 0.99.1

* Bug fix: with `aggregation = "mean"`, the expression filter
  (`edgeR::filterByExpr`) was applied to the per-cell means, whose values sit
  far below its count thresholds, so only the most highly expressed genes were
  tested and comparisons were called Underpowered for too few testable genes.
  Mean pseudobulks are now filtered on their sums (mean x cells per sample), the
  same genes as `aggregation = "sum"`.
* Bug fix: with `aggregation = "mean"`, the log-CPM prior count (1) was added
  on the scale of per-cell means, which shrank every log fold change several-fold
  while power was computed at the full target effect, so power was overstated.
  The prior count is now one count per sample on the summed scale
  (1 / mean cells per sample). Sum aggregation is unchanged.

# seny 0.99.0

First Bioconductor submission.

* Per-comparison adequacy calls (Adequate / Underpowered / Caution / Invalid)
  for pseudobulk differential expression, each with its reason: design and
  confounding (layer 1), pseudobulk quality and cell imbalance (layer 2), and
  variance structure and power at a target effect (layer 4), with edgeR, DESeq2
  and voom.
* The composition layer: subtype shifts within a cluster, the expected number of
  DEGs they produce on their own, and attribution of the cluster's DEGs.
* Count matrices beyond one sparse matrix (a `DelayedMatrix`, HDF5-backed) are
  checked and summed a block of cells at a time.
* Plots: the traffic-light matrix (`plotAdequacy()`), the comparison card
  (`plotComparison()`) and the `plotX()` family.
* The cell-level theta fit, which only feeds the depth / cell / donor variance
  attribution, is off by default (`thetaReps = 0`); the calls do not use it. Use
  `thetaReps = 3` for the attribution (20 donors per draw).
* `reportSeny()` writes a self-contained HTML report (an R Markdown template,
  editable via `rmarkdown::draft()`): summary, matrices, a sortable table of
  every comparison, composition and per-comparison cards.
