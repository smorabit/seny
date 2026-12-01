#' Composition: cluster shares, subtype shifts and composition-driven DE
#'
#' A broad cluster can hold subtypes whose shares shift between the groups.
#' Pseudobulk DE on the broad cluster then reports the subtypes' marker genes as
#' differentially expressed although no gene changes within any subtype. This
#' step measures that risk for every comparison, in four parts:
#'
#' 1. **Cluster share** (every annotation level, reported only): the cluster's
#'    share of each sample's cells, A vs B, tested with `speckle::propeller`
#'    (arcsin-square-root proportions, limma). A cluster whose share shifts is
#'    not a problem for DE within it, so this never changes the call. The
#'    shares are of all the sample's cells, so they assume unsorted cells: with
#'    sorted fractions loaded in fixed proportions they reflect the loading.
#' 2. **Subtype shift within the cluster** (needs a finer annotation nested in
#'    this one, see [pbSetup()]): propeller on the children's shares of the
#'    parent's cells, over the comparison's samples.
#' 3. **Composition-sensitive genes** (prospective): per gene, the log2 fold
#'    change the observed subtype shift alone would produce in the parent's
#'    library-size-normalised pseudobulk,
#'    `log2[(sum_k pB_k c_gk / sum_k pB_k L_k) / (sum_k pA_k c_gk / sum_k pA_k L_k)]`,
#'    with `p` the donor-averaged child shares, `c_gk` the per-cell mean count of
#'    gene g in child k and `L_k` the child's per-cell library size. Each gene's
#'    power to be called DE at that shift-only change (layer 4, at the
#'    comparison's per-gene alpha) is `comp_power`; their sum, `exp_comp_deg`, is
#'    the number of DEGs the shift alone is expected to produce, and
#'    `frac_comp_expected` its share of the testable genes. [callComparisons()]
#'    flags the comparison **Caution** when a child's shift is significant and
#'    `frac_comp_expected` reaches `thresholds$compFrac`. Genes whose shift-only
#'    change exceeds their own MDE (`sensitive`, counted in `n_comp_sensitive`)
#'    are reported too, but many genes each at modest power add up to many
#'    artefacts without any of them clearing the MDE, so that count understates
#'    the risk (E6).
#' 4. **Attribution of the observed parent DEGs** (retrospective, reported
#'    only): each gene the method's own test calls DE in the parent at `fdr` is
#'    labelled *composition-driven* (DE in no child comparison, and the
#'    shift-only change has the same sign and explains at least
#'    `thresholds$compExplained` of the observed change), *within-child DE* (DE
#'    in at least one child), *mixed* (both) or *unresolved* (neither, or no
#'    child comparison could be fitted).
#'
#' Clusters without a finer annotation nested in them get
#' `composition = "not assessed"`; parts 2-4 need two annotation levels.
#'
#' @param x A [S4Vectors::SimpleList] from [pbSetup()].
#' @param variance The list returned by [estimateVariance()].
#' @param sensitivity The table returned by [estimateSensitivity()] (its
#'   per-gene `alpha` sets the MDE).
#' @param power Target power for the MDE. Default 0.8.
#' @param fdr FDR at which parent and child genes count as DE for the
#'   attribution. Default 0.05.
#' @param reference Where the per-cell child expression `c_gk` comes from:
#'   `"reference"` (the contrast's reference group A only; default, which avoids
#'   attributing real within-child DE in B to composition) or `"pooled"` (all
#'   samples of the contrast's groups).
#' @param thresholds A list from [defaultThresholds()]; uses `compExplained`.
#' @return A list with `summary` (a `data.frame`, one row per comparison: the
#'   cluster share `share_A`, `share_B`, `share_fdr`; the `composition` status;
#'   the most shifted child `comp_child` with `comp_share_A`, `comp_share_B` and
#'   `comp_min_fdr`; `exp_comp_deg`, `frac_comp_expected`; `n_comp_sensitive`,
#'   `frac_comp_sensitive`; `n_parent_deg`,
#'   `n_comp_driven`, `frac_comp_driven`; `same_cells_as`, the coarser
#'   cluster whose cells this one repeats when it is that cluster's only
#'   subtype, else `NA`), `genes` (per gene and comparison:
#'   `lfc_comp`, `comp_power`, `mde`, `sensitive`, the observed `logfc`, `padj`, `parent_de`,
#'   `child_de` and the attribution `label`) and `proportions` (per sample and
#'   child, the child's share of the parent).
#' @examples
#' sce <- readRDS(system.file("extdata", "example_sce.rds", package = "seny"))
#' x <- pbSetup(sce, sample = "donor", group = "condition",
#'              annotations = c("cell_type", "cell_type_fine"), thetaReps = 0)
#' variance <- estimateVariance(x)
#' sens <- estimateSensitivity(variance, targetLFC = 1)
#' comp <- assessComposition(x, variance, sens)
#' comp$summary[, c("comparison", "composition", "comp_child", "exp_comp_deg")]
#' @export
assessComposition <- function(x, variance, sensitivity, power = 0.8, fdr = 0.05,
                              reference = c('reference', 'pooled'),
                              thresholds = defaultThresholds()) {
    reference <- match.arg(reference)
    th <- utils::modifyList(defaultThresholds(), thresholds)
    hier <- S4Vectors::metadata(x)$hierarchy
    sens <- as.data.frame(sensitivity)
    alpha_of <- stats::setNames(sens$alpha, sens$comparison)
    rows <- list(); genes <- list(); props <- list(); errors <- character(0)
    same <- same_cell_sets(hier)

    for (se in as.list(x)) {
        md <- S4Vectors::metadata(se)
        ann <- md$annotation
        cmp <- enumerate_comparisons(se)
        child_ann <- immediate_child(hier, ann)
        share_cache <- list()
        for (i in seq_len(nrow(cmp))) {
            key <- cmp$comparison[i]; cl <- cmp$cluster[i]; A <- cmp$A[i]; B <- cmp$B[i]
            ck <- paste(A, B)
            sides <- contrast_sides(md, A, B)
            if (is.null(share_cache[[ck]])) share_cache[[ck]] <- cluster_share(md$cell_counts, sides)
            sh <- share_cache[[ck]]
            row <- empty_composition_row(key)
            hit <- same$annotation == ann & same$cluster == cl
            if (any(hit)) row$same_cells_as <- same$same_cells_as[hit][1]
            if (!is.null(sh) && cl %in% sh$cluster) {
                j <- match(cl, sh$cluster)
                row$share_A <- sh$share_A[j]; row$share_B <- sh$share_B[j]; row$share_fdr <- sh$fdr[j]
            }
            fit <- variance$pergene[[key]]
            if (is.null(child_ann)) {
                rows[[key]] <- row; next
            }
            if (is.null(fit)) {
                row$composition <- 'no fit'; rows[[key]] <- row; next
            }
            res <- tryCatch(
                parent_composition(se, x[[child_ann]], hier, ann, child_ann, cl, A, B, sides,
                                   key, fit, alpha_of[[key]], variance$pergene, power,
                                   fdr, reference, th),
                error = function(e) {
                    errors[key] <<- conditionMessage(e)
                    list(status = 'error')
                })
            row$composition <- res$status
            if (!is.null(res$summary)) row[names(res$summary)] <- res$summary
            rows[[key]] <- row
            genes[[key]] <- res$genes
            props[[key]] <- res$proportions
        }
    }
    summary <- do.call(rbind, rows)
    attr(summary, 'errors') <- errors
    list(summary = summary, genes = do.call(rbind, genes), proportions = do.call(rbind, props))
}

#' Clusters that hold exactly the cells of a coarser cluster (the parent's only
#' child, with all of its cells): their comparisons repeat the parent's. Each is
#' named after its closest such parent, as `annotation:cluster`
#' @noRd
same_cell_sets <- function(hier) {
    none <- data.frame(annotation = character(0), cluster = character(0),
                       same_cells_as = character(0), stringsAsFactors = FALSE)
    if (is.null(hier)) return(none)
    m <- hier$map
    pair <- paste(m$parent_annotation, m$child_annotation, m$parent)
    n_child <- table(pair)
    # the parent's only child, and the child wholly inside it: the same cells
    m <- m[as.integer(n_child[pair]) == 1 & m$purity == 1, , drop = FALSE]
    if (nrow(m) == 0) return(none)
    # the closest parent level is the finer one (more clusters)
    n_cl <- tapply(hier$map$child, hier$map$child_annotation, function(z) length(unique(z)))
    depth <- ifelse(m$parent_annotation %in% names(n_cl), n_cl[m$parent_annotation], 0)
    m <- m[order(-depth), , drop = FALSE]
    m <- m[!duplicated(paste(m$child_annotation, m$child)), , drop = FALSE]
    data.frame(annotation = m$child_annotation, cluster = m$child,
               same_cells_as = paste0(m$parent_annotation, ':', m$parent), stringsAsFactors = FALSE)
}

#' Composition row with nothing assessed yet
#' @noRd
empty_composition_row <- function(key) {
    data.frame(comparison = key, share_A = NA_real_, share_B = NA_real_, share_fdr = NA_real_,
               composition = 'not assessed', comp_child = NA_character_,
               comp_share_A = NA_real_, comp_share_B = NA_real_, comp_min_fdr = NA_real_,
               exp_comp_deg = NA_real_, frac_comp_expected = NA_real_,
               n_comp_sensitive = NA_integer_, frac_comp_sensitive = NA_real_,
               n_parent_deg = NA_integer_, n_comp_driven = NA_integer_,
               frac_comp_driven = NA_real_, same_cells_as = NA_character_, stringsAsFactors = FALSE)
}

#' The finest annotation level directly nested in `ann` (fewest clusters among
#' its children), or NULL
#' @noRd
immediate_child <- function(hier, ann) {
    if (is.null(hier)) return(NULL)
    m <- hier$map[hier$map$parent_annotation == ann, ]
    if (nrow(m) == 0) return(NULL)
    n_child <- tapply(m$child, m$child_annotation, function(z) length(unique(z)))
    names(n_child)[which.min(n_child)]
}

#' propeller on a count matrix (clusters x samples) for group B vs A; NULL when
#' it cannot be tested (fewer than two clusters or three samples, or a group
#' without samples)
#' @noRd
propeller_test <- function(counts, grp) {
    if (nrow(counts) < 2 || ncol(counts) < 3 || length(unique(grp)) < 2) return(NULL)
    prop <- sweep(counts, 2, colSums(counts), '/')
    prop_list <- list(Counts = counts, TransformedProps = asin(sqrt(prop)), Proportions = prop)
    design <- stats::model.matrix(~ 0 + factor(grp, levels = c('A', 'B')))
    out <- tryCatch(suppressMessages(suppressWarnings(speckle::propeller.ttest(
        prop_list, design, contrasts = c(-1, 1), robust = TRUE, trend = FALSE, sort = FALSE))),
        error = function(e) NULL)
    if (is.null(out)) return(NULL)
    data.frame(cluster = rownames(counts),
               share_A = rowMeans(prop[, grp == 'A', drop = FALSE]),
               share_B = rowMeans(prop[, grp == 'B', drop = FALSE]),
               fdr = out$FDR, stringsAsFactors = FALSE)
}

#' Every cluster's share of each sample's cells, A vs B (part 1)
#' @noRd
cluster_share <- function(cell_counts, sides) {
    cc <- cell_counts[cell_counts$group %in% c(sides$A, sides$B), ]
    if (nrow(cc) == 0) return(NULL)
    m <- stats::xtabs(nCells ~ cluster + sample, data = cc)
    m <- matrix(m, nrow(m), dimnames = dimnames(m))
    s_grp <- tapply(cc$group, cc$sample, function(z) z[1])[colnames(m)]
    propeller_test(m, ifelse(s_grp %in% sides$B, 'B', 'A'))
}

#' Parts 2-4 for one parent comparison
#' @noRd
parent_composition <- function(se, child_se, hier, ann, child_ann, cl, A, B, sides, key, fit,
                               alpha, pergene, power, fdr, reference, th) {
    cd <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
    sel <- cd$cluster == cl & cd$group %in% c(sides$A, sides$B)
    s_grp <- stats::setNames(ifelse(cd$group[sel] %in% sides$B, 'B', 'A'), cd$sample[sel])
    hc <- hier$cells[hier$cells$parent_annotation == ann & hier$cells$child_annotation == child_ann &
                     hier$cells$parent == cl & hier$cells$sample %in% names(s_grp), ]
    if (length(unique(hc$child)) < 2) return(list(status = 'single child'))

    m <- stats::xtabs(nCells ~ child + sample, data = hc)
    m <- matrix(m, nrow(m), dimnames = dimnames(m))
    grp <- unname(s_grp[colnames(m)])
    shift <- propeller_test(m, grp)
    prop <- sweep(m, 2, colSums(m), '/')
    p_a <- rowMeans(prop[, grp == 'A', drop = FALSE])
    p_b <- rowMeans(prop[, grp == 'B', drop = FALSE])
    proportions <- data.frame(comparison = key, sample = rep(colnames(m), each = nrow(m)),
                              group = rep(ifelse(grp == 'B', B, A), each = nrow(m)),
                              child = rep(rownames(m), ncol(m)), nCells = as.vector(m),
                              share = as.vector(prop), stringsAsFactors = FALSE)

    g <- fit$genes
    pred <- shift_only_change(child_se, rownames(m), g, sides$A, reference, p_a, p_b, fit, alpha, power)
    att <- attribute_degs(g, fit, pred$lfc_comp, child_ann, rownames(m), A, B, pergene, fdr, th)

    top <- if (is.null(shift)) NULL else shift[which.min(shift$fdr), ]
    n_deg <- sum(att$parent_de)
    n_comp <- sum(att$label == 'composition-driven', na.rm = TRUE)
    summary <- list(
        comp_child = if (is.null(top)) NA_character_ else top$cluster,
        comp_share_A = if (is.null(top)) NA_real_ else top$share_A,
        comp_share_B = if (is.null(top)) NA_real_ else top$share_B,
        comp_min_fdr = if (is.null(top)) NA_real_ else top$fdr,
        exp_comp_deg = sum(pred$comp_power, na.rm = TRUE),
        frac_comp_expected = mean(pred$comp_power, na.rm = TRUE),
        n_comp_sensitive = sum(pred$sensitive), frac_comp_sensitive = mean(pred$sensitive),
        n_parent_deg = n_deg, n_comp_driven = n_comp,
        frac_comp_driven = if (n_deg > 0) n_comp / n_deg else NA_real_)
    genes <- data.frame(comparison = key, gene = g, pred, att, stringsAsFactors = FALSE)
    list(status = 'assessed', summary = summary, genes = genes, proportions = proportions)
}

#' Part 3: the shift-only log2 fold change per gene, the power to call DE at it,
#' and whether it clears the gene's MDE
#' @noRd
shift_only_change <- function(child_se, children, g, A, reference, p_a, p_b, fit, alpha, power) {
    expr <- child_expression(S4Vectors::metadata(child_se)$cluster_totals, children, g, A, reference)
    mix <- function(p) as.vector(expr$c %*% p[colnames(expr$c)]) / sum(p[colnames(expr$c)] * expr$L)
    lfc_comp <- log2(mix(p_b)) - log2(mix(p_a))
    lfc_comp[!is.finite(lfc_comp)] <- NA
    no_alpha <- rep(NA_real_, length(g))
    mde <- if (is.na(alpha)) no_alpha else mde_from_se(fit$se_log2, fit$df, alpha, power)
    comp_power <- if (is.na(alpha)) no_alpha
                  else power_from_se(fit$se_log2, fit$df, abs(ifelse(is.na(lfc_comp), 0, lfc_comp)), alpha)
    data.frame(lfc_comp = lfc_comp, comp_power = comp_power, mde = mde,
               sensitive = !is.na(lfc_comp) & !is.na(mde) & abs(lfc_comp) > mde)
}

#' Part 4: attribution of the parent's own DEGs (the method's test at `fdr`)
#' against the shift-only change and the child comparisons
#' @noRd
attribute_degs <- function(g, fit, lfc_comp, child_ann, children, A, B, pergene, fdr, th) {
    logfc <- if (is.null(fit$logfc)) rep(NA_real_, length(g)) else unname(fit$logfc[g])
    padj <- if (is.null(fit$pvalue)) rep(NA_real_, length(g)) else stats::p.adjust(unname(fit$pvalue[g]), 'BH')
    parent_de <- !is.na(padj) & padj < fdr
    child_keys <- paste0(child_ann, ':', children, ':', B, '_vs_', A)
    child_fits <- Filter(function(f) !is.null(f) && !is.null(f$pvalue), pergene[child_keys])
    child_de <- rep(FALSE, length(g))
    for (f in child_fits) {
        hit <- (stats::p.adjust(f$pvalue, 'BH') < fdr)[g]
        child_de <- child_de | (!is.na(hit) & hit)
    }
    explained <- !is.na(lfc_comp) & !is.na(logfc) & sign(lfc_comp) == sign(logfc) &
                 abs(lfc_comp) >= th$compExplained * abs(logfc)
    label <- if (length(child_fits) == 0) rep('unresolved', length(g))
             else ifelse(child_de & explained, 'mixed',
                  ifelse(child_de, 'within-child DE',
                  ifelse(explained, 'composition-driven', 'unresolved')))
    label[!parent_de] <- NA_character_
    data.frame(logfc = logfc, padj = padj, parent_de = parent_de, child_de = child_de, label = label,
               stringsAsFactors = FALSE)
}

#' Gene totals and cell numbers summed over several groups, for the children
#' (NULL without groups)
#' @noRd
pool_group_totals <- function(groups, children) {
    if (!length(groups)) return(NULL)
    counts <- 0; cells <- stats::setNames(rep(0, length(children)), children)
    for (g in groups) {
        cur_children <- intersect(children, colnames(g$counts))
        cur_counts <- matrix(0, nrow(g$counts), length(children),
                             dimnames = list(rownames(g$counts), children))
        cur_counts[, cur_children] <- g$counts[, cur_children, drop = FALSE]
        counts <- counts + cur_counts
        cur_cells <- g$cells[cur_children]
        cells[cur_children] <- cells[cur_children] + ifelse(is.na(cur_cells), 0, cur_cells)
    }
    list(counts = counts, cells = cells)
}

#' Per-cell mean count of each gene in each child (`c`, genes x children) and the
#' children's per-cell library sizes (`L`), pooled or from the reference group
#' (pooled for a child without reference-group cells)
#' @noRd
child_expression <- function(totals, children, genes, A, reference) {
    children <- intersect(children, colnames(totals$counts))
    cnt <- totals$counts[, children, drop = FALSE]
    cells <- totals$cells[children]
    # the reference side can pool several group levels
    ref <- pool_group_totals(totals$by_group[intersect(A, names(totals$by_group))], children)
    if (reference == 'reference' && !is.null(ref)) {
        ref_cells <- ref$cells[children]
        has <- children[!is.na(ref_cells) & ref_cells > 0]
        cnt[, has] <- ref$counts[, has, drop = FALSE]
        cells[has] <- ref$cells[has]
    }
    per_cell <- sweep(cnt, 2, cells, '/')
    list(c = per_cell[genes, , drop = FALSE], L = colSums(per_cell))
}
