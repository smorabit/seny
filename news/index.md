# Changelog

## seny 0.99.1

- Bug fix: with `aggregation = "mean"`, the expression filter
  ([`edgeR::filterByExpr`](https://rdrr.io/pkg/edgeR/man/filterByExpr.html))
  was applied to the per-cell means, whose values sit far below its
  count thresholds, so only the most highly expressed genes were tested
  and comparisons were called Underpowered for too few testable genes.
  Mean pseudobulks are now filtered on their sums (mean x cells per
  sample), the same genes as `aggregation = "sum"`.
- Bug fix: with `aggregation = "mean"`, the log-CPM prior count (1) was
  added on the scale of per-cell means, which shrank every log fold
  change several-fold while power was computed at the full target
  effect, so power was overstated. The prior count is now one count per
  sample on the summed scale (1 / mean cells per sample). Sum
  aggregation is unchanged.

## seny 0.99.0

First Bioconductor submission.

- Per-comparison adequacy calls (Adequate / Underpowered / Caution /
  Invalid) for pseudobulk differential expression, each with its reason:
  design and confounding (layer 1), pseudobulk quality and cell
  imbalance (layer 2), and variance structure and power at a target
  effect (layer 4), with edgeR, DESeq2 and voom.
- The composition layer: subtype shifts within a cluster, the expected
  number of DEGs they produce on their own, and attribution of the
  cluster’s DEGs.
- Count matrices beyond one sparse matrix (a `DelayedMatrix`,
  HDF5-backed) are checked and summed a block of cells at a time.
- Plots: the traffic-light matrix
  ([`plotAdequacy()`](https://smorabit.github.io/seny/reference/plotAdequacy.md)),
  the comparison card
  ([`plotComparison()`](https://smorabit.github.io/seny/reference/plotComparison.md))
  and the `plotX()` family.
- The cell-level theta fit, which only feeds the depth / cell / donor
  variance attribution, is off by default (`thetaReps = 0`); the calls
  do not use it. Use `thetaReps = 3` for the attribution (20 donors per
  draw).
- [`reportSeny()`](https://smorabit.github.io/seny/reference/reportSeny.md)
  writes a self-contained HTML report (an R Markdown template, editable
  via
  [`rmarkdown::draft()`](https://pkgs.rstudio.com/rmarkdown/reference/draft.html)):
  summary, matrices, a sortable table of every comparison, composition
  and per-comparison cards.
