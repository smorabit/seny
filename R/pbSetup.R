#' Set up pseudobulk comparisons from a single-cell dataset
#'
#' Aggregates a single-cell dataset to pseudobulk once per annotation level and
#' returns the object the rest of the package operates on: a named
#' [S4Vectors::SimpleList] holding one pseudobulk [SummarizedExperiment] per
#' annotation set. Each pseudobulk is a gene-by-(sample x cluster) matrix with
#' per-pseudobulk metadata in `colData`, and the comparison definitions, column
#' names and per-cluster cell-level overdispersion (`theta`) in `metadata()`.
#'
#' Cell-level `theta` (within-donor cell-to-cell overdispersion, needed by
#' [estimateVariance()]) is estimated here, while the cells are in hand, so the
#' later steps never need the single-cell object again.
#'
#' Column names are used as given, including ones that are not syntactic R
#' names (`"batch-adj"`, `"sex 2"`). The `sample`, `group`, `covariates` and
#' `screen` columns must have no `NA`: it is an error naming the column and the
#' samples affected. A cell with an `NA` annotation is left out of that level.
#'
#' @param sce A [SingleCellExperiment::SingleCellExperiment] or
#'   [SummarizedExperiment] with a raw-count assay (non-negative integers). The
#'   assay may be a base or sparse matrix, or an out-of-memory matrix such as a
#'   `DelayedMatrix` or an HDF5-backed matrix (for atlases beyond one sparse
#'   matrix's 2^31 nonzeros): it is then checked and summed a block of cells at
#'   a time (`options(seny.block_cells = ...)`, default 1e5).
#' @param sample Character scalar; `colData` column giving the biological sample
#'   (donor) each cell belongs to.
#' @param group Character scalar; `colData` column giving the condition compared.
#' @param annotations Character vector of `colData` columns, each a clustering
#'   (annotation level) to pseudobulk, e.g. `c("cell_type_broad")`.
#' @param covariates Character vector of `colData` columns to carry as candidate
#'   confounders. Default none. Each keeps its type: a numeric column (age, a QC
#'   metric) is screened by its standardised mean difference and enters the
#'   design as one slope; a character or factor column is screened by Cramer's V
#'   and enters as dummies. A covariate must be constant within a pseudobulk
#'   (sample x cluster), as donor-level variables are.
#' @param screen Character vector of `colData` columns screened for confounding
#'   with the condition like `covariates`, but left out of the fitted design and
#'   the power: for a variable you want to know about but do not plan to adjust
#'   for (e.g. site, when site is nested in disease for some clusters). A
#'   confounded screened column gives a Caution worded "screened, not adjusted".
#'   Default none.
#' @param contrasts Optional list of contrasts, each B vs A: `c(A, B)`, two
#'   levels of `group`, or `list(A = , B = )` with one or more levels per side,
#'   which pools the levels of a side (e.g. every cancer type against healthy
#'   controls), optionally with `label = c(A = , B = )` naming the sides in the
#'   results (default: the levels joined by "+"). Default `NULL`: all
#'   non-reference levels versus the first level.
#' @param minCells Integer; pseudobulks with fewer contributing cells are
#'   dropped. Default 10.
#' @param aggregation Either `"sum"` (counts, for the negative-binomial model) or
#'   `"mean"` (reserved for the limma path). Default `"sum"`.
#' @param assayName Name of the raw-count assay in `sce`. Default `"counts"`.
#' @param thetaCells,thetaDonors,thetaReps Subsample size (cells per donor,
#'   donors) and number of draws for the cell-level `theta` ensemble. The
#'   default of 20 donors per draw gives the same variance shares and regime
#'   as 50, about 5 times faster (each draw's Cox-Reid-adjusted fit grows
#'   steeply with the number of donors).
#'   The default `thetaReps = 0` skips the theta fit, the slowest step (about
#'   45 s per cluster with 3 reps): the adequacy call is the same either way,
#'   since power uses the total pseudobulk dispersion, but the depth/cell/donor
#'   variance decomposition from [estimateVariance()] (shares, regime,
#'   [plotVariance()], [plotRegime()]) needs theta. Use `thetaReps = 3` to get
#'   it, i.e. to see whether more donors or more cells would help.
#' @param BPPARAM A `BiocParallelParam` object. [pbSetup()] runs the annotation
#'   levels (aggregation and the theta fit) in parallel; [assessAll()] also
#'   passes it to [estimateVariance()], which runs the per-comparison fits in
#'   parallel. Default [BiocParallel::SerialParam()].
#'
#' @return A named [S4Vectors::SimpleList] of [SummarizedExperiment], one per
#'   annotation level.
#' @examples
#' sce <- readRDS(system.file("extdata", "example_sce.rds", package = "seny"))
#' x <- pbSetup(sce, sample = "donor", group = "condition",
#'              annotations = "cell_type", thetaReps = 0)
#' x
#' names(x)
#' @export
#' @importFrom SummarizedExperiment SummarizedExperiment assay assayNames colData
#' @importFrom S4Vectors SimpleList metadata metadata<-
pbSetup <- function(sce, sample, group, annotations, covariates = character(0),
                    screen = character(0), contrasts = NULL, minCells = 10,
                    aggregation = c('sum', 'mean'), assayName = 'counts',
                    thetaCells = 50, thetaDonors = 20, thetaReps = 0,
                    BPPARAM = BiocParallel::SerialParam()) {
    aggregation <- match.arg(aggregation)
    if (length(thetaReps) != 1 || is.na(thetaReps) || thetaReps < 0 || thetaReps != round(thetaReps)) {
        stop('thetaReps must be a non-negative integer (0 skips the theta fit)')
    }
    cd <- as.data.frame(SummarizedExperiment::colData(sce), optional = TRUE)
    need <- c(sample, group, annotations, covariates, screen)
    miss <- setdiff(need, colnames(cd))
    if (length(miss)) stop('columns not found in colData: ', paste(miss, collapse = ', '))
    # NA in an annotation drops the cell on purpose; anywhere else it would break
    # the design downstream, so stop here and name the column
    has_na <- Filter(function(col) anyNA(cd[[col]]), c(sample, group, covariates, screen))
    if (length(has_na)) {
        detail <- vapply(has_na, function(col) {
            na_samples <- unique(as.character(cd[[sample]][is.na(cd[[col]])]))
            paste0(col, ' (', sum(is.na(cd[[col]])), ' cells in ', length(na_samples), ' sample(s): ',
                   paste(utils::head(na_samples, 5), collapse = ', '),
                   if (length(na_samples) > 5) ', ...' else '', ')')
        }, character(1))
        stop('NA values in colData column(s): ', paste(detail, collapse = '; '),
             '. Remove these cells or give the NAs a level of their own before running seny.')
    }
    both <- intersect(covariates, screen)
    if (length(both)) stop('a column is either adjusted (covariates) or screened only (screen): ',
                           paste(both, collapse = ', '))

    if (!assayName %in% SummarizedExperiment::assayNames(sce)) {
        stop('assay "', assayName, '" not found; available: ',
             paste(SummarizedExperiment::assayNames(sce), collapse = ', '))
    }
    counts <- SummarizedExperiment::assay(sce, assayName)
    check_counts(counts)

    group_vec <- as.character(cd[[group]])
    contrasts <- resolve_contrasts(group_vec, contrasts)

    sets <- BiocParallel::bplapply(annotations, function(ann) {
        build_annotation_set(counts, cd, sample, group, ann, covariates, screen, contrasts,
                             minCells, aggregation, thetaCells, thetaDonors, thetaReps)
    }, BPPARAM = BPPARAM)
    names(sets) <- annotations
    out <- S4Vectors::SimpleList(sets)
    if (length(annotations) >= 2) {
        S4Vectors::metadata(out)$hierarchy <- infer_hierarchy(cd, sample, annotations)
    }
    out
}

#' Parent-child map between annotation levels, from the cells
#'
#' For every pair of annotation levels, the coarser one (fewer clusters) is the
#' parent when its clusters nest the finer ones: each child goes to the parent
#' holding most of its cells, and the pair is kept when at least 80% of the
#' cells sit in their child's majority parent. Returns the child-to-parent map
#' (with each child's purity) and the per-sample cell counts of every
#' parent-child cell set, which give the children's shares within a parent.
#' @noRd
infer_hierarchy <- function(cd, sample, annotations, min_purity = 0.8) {
    n_cl <- vapply(annotations, function(a) length(unique(stats::na.omit(cd[[a]]))), numeric(1))
    maps <- list(); cells <- list()
    for (pa in annotations) for (ch in annotations) {
        if (n_cl[[pa]] >= n_cl[[ch]]) next
        ok <- !is.na(cd[[pa]]) & !is.na(cd[[ch]])
        tab <- table(as.character(cd[[ch]][ok]), as.character(cd[[pa]][ok]))
        if (sum(apply(tab, 1, max)) / sum(tab) < min_purity) next
        maps[[length(maps) + 1]] <- data.frame(
            parent_annotation = pa, child_annotation = ch, child = rownames(tab),
            parent = colnames(tab)[max.col(tab, ties.method = 'first')],
            purity = apply(tab, 1, max) / rowSums(tab), n_cells = as.numeric(rowSums(tab)),
            stringsAsFactors = FALSE)
        jt <- as.data.frame(table(sample = as.character(cd[[sample]][ok]),
                                  parent = as.character(cd[[pa]][ok]),
                                  child = as.character(cd[[ch]][ok])),
                            stringsAsFactors = FALSE)
        jt <- jt[jt$Freq > 0, ]
        cells[[length(cells) + 1]] <- data.frame(parent_annotation = pa, child_annotation = ch,
            jt[, c('sample', 'parent', 'child')], nCells = jt$Freq, stringsAsFactors = FALSE)
    }
    if (length(maps) == 0) return(NULL)
    list(map = do.call(rbind, maps), cells = do.call(rbind, cells))
}

#' Contrasts as list(A = levels, B = levels, label = c(A = , B = )); default:
#' every non-reference level versus the first level
#'
#' A contrast is `c(A, B)`, two levels of `group`, or `list(A = , B = )` with
#' one or more levels per side (pooled), optionally with `label = c(A = , B = )`
#' naming the sides (default: the levels joined by "+").
#' @noRd
resolve_contrasts <- function(group_vec, contrasts) {
    lv <- levels(factor(group_vec))
    if (is.null(contrasts)) {
        if (length(lv) < 2) stop('group has fewer than two levels; nothing to compare')
        contrasts <- lapply(lv[-1], function(b) c(lv[1], b))
    }
    lapply(contrasts, function(ct) {
        if (is.list(ct)) {
            if (!all(c('A', 'B') %in% names(ct))) stop('a pooled contrast is list(A = <levels>, B = <levels>)')
            sides <- list(A = as.character(ct$A), B = as.character(ct$B))
            label <- if (is.null(ct$label)) {
                c(A = paste(sides$A, collapse = '+'), B = paste(sides$B, collapse = '+'))
            } else {
                stats::setNames(as.character(ct$label), c('A', 'B'))
            }
        } else {
            if (length(ct) != 2) stop('a contrast is c(A, B), two levels of group, or list(A = , B = )')
            sides <- list(A = as.character(ct[1]), B = as.character(ct[2]))
            label <- c(A = sides$A, B = sides$B)
        }
        missing <- setdiff(c(sides$A, sides$B), lv)
        if (length(missing)) stop('contrast levels not found in group: ', paste(missing, collapse = ', '))
        if (length(intersect(sides$A, sides$B))) stop('a level cannot be on both sides of a contrast')
        if (label[['A']] == label[['B']]) stop('the two sides of a contrast need different labels')
        list(A = sides$A, B = sides$B, label = label)
    })
}

#' Aggregate one annotation level and attach per-cluster theta
#' @noRd
build_annotation_set <- function(counts, cd, sample, group, ann, covariates, screen,
                                 contrasts, minCells, aggregation, thetaCells,
                                 thetaDonors, thetaReps) {
    cluster <- as.character(cd[[ann]])
    keep_cell <- !is.na(cluster)
    counts <- counts[, keep_cell]
    cd <- cd[keep_cell, , drop = FALSE]
    cluster <- cluster[keep_cell]

    pbid <- interaction(cd[[sample]], cluster, drop = TRUE, sep = '__')
    pb <- pb_sum(counts, pbid)
    ncells <- as.integer(table(pbid)[colnames(pb)])
    # per-cluster gene totals over all its cells, before minCells: the per-cell
    # expression of each cluster that the composition layer mixes
    pb_cluster <- unname(vapply(split(cluster, pbid), function(x) x[1], character(1))[colnames(pb)])
    totals <- cluster_totals(pb, ncells, pb_cluster, cd, pbid, group)
    # mean aggregation (non-integer) pairs with the limma path; sum stays integer
    if (aggregation == 'mean') pb <- sweep(pb, 2, ncells, '/')

    # per-pseudobulk metadata: sample, cluster, group, covariates (constant within pb)
    first_of <- function(col) unname(vapply(split(cd[[col]], pbid),
        function(x) as.character(x[1]), character(1))[colnames(pb)])
    meta <- data.frame(sample = first_of(sample), cluster = first_of(ann),
                       group = first_of(group), nCells = ncells,
                       row.names = colnames(pb), stringsAsFactors = FALSE)
    # covariates keep their own type, so a numeric one stays numeric (one slope in
    # the design, screened by SMD) rather than one dummy per distinct value
    first_cell <- match(colnames(pb), as.character(pbid))
    for (cov in c(covariates, screen)) meta[[cov]] <- cd[[cov]][first_cell]

    # pre-filter per-sample cell counts, so layer 2 can report the fraction of
    # samples dropped for falling below minCells (the drop happens next)
    cell_counts <- meta[, c('sample', 'cluster', 'group', 'nCells')]

    keep_pb <- meta$nCells >= minCells
    pb <- pb[, keep_pb, drop = FALSE]
    meta <- meta[keep_pb, , drop = FALSE]

    # per-cluster cell-level theta, from the cells of this annotation level.
    # thetaReps = 0 skips it: the call does not use theta, only the decomposition
    thetas <- NULL
    if (thetaReps > 0) {
        thetas <- lapply(unique(meta$cluster), function(cl) {
            sel <- cluster == cl
            estimate_cell_theta(counts[, sel], cd[[sample]][sel], n_rep = thetaReps,
                                max_cells = thetaCells, max_donors = thetaDonors)
        })
        names(thetas) <- unique(meta$cluster)
    }

    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(counts = pb),
        colData = S4Vectors::DataFrame(meta, check.names = FALSE))
    S4Vectors::metadata(se) <- list(sample = sample, group = group,
        covariates = covariates, screen = screen, contrasts = contrasts, minCells = minCells,
        aggregation = aggregation, theta = thetas, annotation = ann,
        cell_counts = cell_counts, cluster_totals = totals)
    se
}

#' Gene totals and cell numbers per cluster, overall and per group, from the
#' (sum) pseudobulks before any minCells filter
#' @noRd
cluster_totals <- function(pb, ncells, pb_cluster, cd, pbid, group) {
    pb_group <- unname(vapply(split(as.character(cd[[group]]), pbid),
                              function(x) x[1], character(1))[colnames(pb)])
    sum_by <- function(sel) {
        f <- factor(pb_cluster[sel])
        ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                                    dims = c(length(f), nlevels(f)),
                                    dimnames = list(NULL, levels(f)))
        list(counts = as.matrix(pb[, sel, drop = FALSE] %*% ind),
             cells = stats::setNames(as.numeric(tapply(ncells[sel], f, sum)), levels(f)))
    }
    by_group <- lapply(stats::setNames(nm = unique(pb_group)), function(g) sum_by(pb_group == g))
    c(sum_by(rep(TRUE, length(pb_cluster))), list(by_group = by_group))
}
