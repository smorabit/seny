#---------------------------------------------------------#
# Comparison enumeration and per-comparison subsetting (internal)
#
# A comparison is one (annotation level, cluster, contrast) triple. The layer
# functions iterate these, subsetting the pseudobulk SummarizedExperiment to the
# cluster's samples in the two contrast groups.
#---------------------------------------------------------#

#' Enumerate the comparisons in one annotation-level SummarizedExperiment
#' @return data.frame(annotation, cluster, A, B, comparison)
#' @noRd
enumerate_comparisons <- function(se) {
    md <- S4Vectors::metadata(se)
    # include clusters that lost every pseudobulk to minCells, so they are called
    # Invalid rather than silently dropped
    clusters <- unique(c(as.character(SummarizedExperiment::colData(se)$cluster),
                         as.character(md$cell_counts$cluster)))
    rows <- list()
    for (cl in clusters) for (ct in md$contrasts) {
        label <- contrast_label(ct)
        rows[[length(rows) + 1]] <- data.frame(
            annotation = md$annotation, cluster = cl, A = label[['A']], B = label[['B']],
            comparison = paste0(md$annotation, ':', cl, ':', label[['B']], '_vs_', label[['A']]),
            stringsAsFactors = FALSE)
    }
    do.call(rbind, rows)
}

#' A contrast's side labels (contrasts stored by seny < 0.99.2 are c(A, B))
#' @noRd
contrast_label <- function(ct) {
    if (is.list(ct)) ct$label else c(A = ct[[1]], B = ct[[2]])
}

#' The group levels on each side of the contrast labelled A and B
#' @noRd
contrast_sides <- function(md, A, B) {
    for (ct in md$contrasts) {
        label <- contrast_label(ct)
        if (label[['A']] == A && label[['B']] == B) {
            return(if (is.list(ct)) ct[c('A', 'B')] else list(A = A, B = B))
        }
    }
    list(A = A, B = B)
}

#' Pull the pseudobulk data for one comparison
#' @return a list with counts, group (factor A/B), covariates, dropped (the
#'   covariates constant across the comparison's pseudobulks, left out of its
#'   design), nCells, theta and samples, or NULL if the cluster/contrast is absent
#' @noRd
comparison_data <- function(se, cluster, A, B) {
    md <- S4Vectors::metadata(se)
    cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
    sides <- contrast_sides(md, A, B)
    sel <- cd$cluster == cluster & cd$group %in% c(sides$A, sides$B)
    if (sum(sel) == 0) return(NULL)
    counts <- as.matrix(SummarizedExperiment::assay(se, 'counts')[, sel, drop = FALSE])
    grp <- factor(ifelse(cd$group[sel] %in% sides$B, 'B', 'A'), levels = c('A', 'B'))
    covs <- comparison_covariates(cd[sel, , drop = FALSE], md$covariates)
    # screened-only columns: checked for confounding, never in the design (a
    # constant one cannot be confounded, so it is just left out)
    screened <- comparison_covariates(cd[sel, , drop = FALSE], md$screen)
    list(counts = counts, group = grp, covariates = covs$covariates, dropped = covs$dropped,
         screen = screened$covariates, nCells = cd$nCells[sel], theta = md$theta[[cluster]],
         samples = rownames(cd)[sel])
}

#' The covariates usable in one comparison: factors lose their unused levels, and
#' a covariate with one level or no variance across the comparison's pseudobulks
#' is dropped (a covariate fine for the dataset can be constant in a small
#' cluster, and model.matrix cannot build a contrast for it)
#' @noRd
comparison_covariates <- function(cd, covariates) {
    if (!length(covariates)) return(list(covariates = NULL, dropped = character(0)))
    covs <- cd[, covariates, drop = FALSE]
    for (cov in covariates) if (is.factor(covs[[cov]])) covs[[cov]] <- droplevels(covs[[cov]])
    varies <- vapply(covs, function(v) length(unique(v[!is.na(v)])) >= 2, logical(1))
    list(covariates = if (any(varies)) covs[, varies, drop = FALSE] else NULL,
         dropped = covariates[!varies])
}
