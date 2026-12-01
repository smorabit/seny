#' Layer 2: pseudobulk quality
#'
#' For every comparison, summarises the pseudobulks the test will run on: the
#' cells contributed per sample and their inequality, whether cell counts or
#' library sizes track the condition (which breaks the equal-variance
#' assumption), and how many genes are testable. Specifically, per comparison:
#' cells per sample (`min_cells`, `median_cells`, `gini_cells`, and
#' `frac_below_min`, the fraction of the cluster's samples dropped for having
#' fewer than `minCells` cells); group imbalance (`cells_ratio`, the smaller
#' group median over the larger, and `cells_cond_cor`, the correlation of
#' log cells with condition); `libsize_cond_cor` (correlation of log library
#' size with condition); and testable genes (`n_testable` passing
#' [edgeR::filterByExpr] under the comparison's design, on summed counts for both
#' aggregations, and `frac_testable`).
#' The testable-gene count is the denominator for the sensitivity fraction in
#' [estimateSensitivity()]. Outlier-sample detection is part of layer 3, not
#' here.
#'
#' @param x A [S4Vectors::SimpleList] from [pbSetup()].
#' @return A `data.frame`, one row per comparison, with `min_cells`,
#'   `median_cells`, `gini_cells`, `frac_below_min`, `cells_ratio`,
#'   `cells_cond_cor`, `libsize_cond_cor`, `n_testable` and `frac_testable`.
#' @examples
#' sce <- readRDS(system.file("extdata", "example_sce.rds", package = "seny"))
#' x <- pbSetup(sce, sample = "donor", group = "condition",
#'              annotations = "cell_type", thetaReps = 0)
#' assessPseudobulk(x)[, c("comparison", "cells_cond_cor", "n_testable")]
#' @export
#' @importFrom edgeR DGEList filterByExpr
assessPseudobulk <- function(x) {
    errors <- character(0)
    out <- do.call(rbind, lapply(x, function(se) {
        cmp <- enumerate_comparisons(se)
        do.call(rbind, lapply(seq_len(nrow(cmp)), function(i) {
            tryCatch(pseudobulk_row(se, cmp[i, ]), error = function(e) {
                errors[cmp$comparison[i]] <<- conditionMessage(e)
                empty_pseudobulk_row(cmp$comparison[i])
            })
        }))
    }))
    attr(out, 'errors') <- errors
    out
}

#' Pseudobulk metrics with nothing to measure
#' @noRd
empty_pseudobulk_row <- function(key, n_testable = NA_integer_) {
    data.frame(comparison = key, min_cells = NA_integer_, median_cells = NA_real_,
               gini_cells = NA_real_, frac_below_min = NA_real_,
               cells_ratio = NA_real_, cells_cond_cor = NA_real_,
               libsize_cond_cor = NA_real_, n_testable = n_testable,
               frac_testable = NA_real_, stringsAsFactors = FALSE)
}

#' Pseudobulk quality metrics for one comparison
#' @noRd
pseudobulk_row <- function(se, cmp) {
    md <- S4Vectors::metadata(se)
    d <- comparison_data(se, cmp$cluster, cmp$A, cmp$B)
    if (is.null(d) || length(d$group) < 2) return(empty_pseudobulk_row(cmp$comparison, 0L))
    cond <- as.integer(d$group == 'B')
    # one group can lose every sample to minCells; the ratio is then undefined
    cells_ratio <- if (length(unique(cond)) < 2) NA_real_ else {
        med_a <- stats::median(d$nCells[cond == 0])
        med_b <- stats::median(d$nCells[cond == 1])
        if (max(med_a, med_b) > 0) min(med_a, med_b) / max(med_a, med_b) else 0
    }

    # fraction of this cluster's samples (both groups, pre-filter) below minCells
    cc <- md$cell_counts
    sides <- contrast_sides(md, cmp$A, cmp$B)
    below <- cc[cc$cluster == cmp$cluster & cc$group %in% c(sides$A, sides$B), ]
    frac_below_min <- if (nrow(below)) mean(below$nCells < md$minCells) else NA_real_

    bd <- build_design(d$group, d$covariates)
    n_testable <- if (!bd$estimable) {
        NA_integer_
    } else {
        sum(testable_genes(d$counts, d$nCells, bd$design, md$aggregation))
    }

    data.frame(comparison = cmp$comparison, min_cells = min(d$nCells),
               median_cells = stats::median(d$nCells), gini_cells = gini(d$nCells),
               frac_below_min = frac_below_min, cells_ratio = cells_ratio,
               cells_cond_cor = point_biserial(log(d$nCells), cond),
               libsize_cond_cor = point_biserial(log(colSums(d$counts)), cond),
               n_testable = n_testable,
               frac_testable = if (is.na(n_testable)) NA_real_ else n_testable / nrow(d$counts),
               stringsAsFactors = FALSE)
}

#' Correlation of a numeric vector with a 0/1 condition, NA when undefined
#' @noRd
point_biserial <- function(v, cond) {
    if (length(unique(cond)) < 2 || stats::sd(v) == 0) return(NA_real_)
    suppressWarnings(stats::cor(v, cond))
}
