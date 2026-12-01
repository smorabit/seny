# regressions from the first run on an independent dataset (seny 0.99.1): crashes on
# empty groups and on covariates constant within a comparison, numeric
# covariates coerced to character, a silent assay fallback, and the reporting
# additions that came with the fixes

robust_sce <- function() {
    sce <- sim_sce(n_per_group = 6, n_genes = 200, cells_per = 40, subtype_shift = 0.3, seed = 3)
    donors <- unique(as.data.frame(SummarizedExperiment::colData(sce))[, c('donor', 'condition')])
    set.seed(4)
    age <- stats::setNames(round(stats::runif(nrow(donors), 30, 50)) +
                           ifelse(donors$condition == 'B', 30, 0), donors$donor)
    sce$age <- unname(age[sce$donor])
    # varies across the dataset, constant within cell type B
    donor_num <- as.integer(sub('d', '', sce$donor))
    sce$chem <- ifelse(sce$cell_type == 'B', 'v2', ifelse(donor_num %% 2 == 0, 'v2', 'v3'))
    # T2 cells only in condition A: an empty group at the fine level
    sce[, !(sce$cell_type_fine == 'T2' & sce$condition == 'B')]
}

test_that('vif_cov is NA, not a crash, when the condition is constant', {
    expect_true(is.na(vif_cov(c(1, 1, 1, 1), c('a', 'b', 'a', 'b'))))
    expect_true(is.na(vif_cov(c(1, 1, 1, 1), c(1, 2, 3, 4))))
})

test_that('a missing assay is an error naming the available ones', {
    sce <- sim_sce(n_per_group = 3, n_genes = 50, cells_per = 20)
    expect_error(pbSetup(sce, sample = 'donor', group = 'condition', annotations = 'cell_type',
                         assayName = 'cnts'), 'assay "cnts" not found; available: counts')
})

test_that('numeric covariates stay numeric and are screened by SMD', {
    sce <- robust_sce()
    x <- pbSetup(sce, sample = 'donor', group = 'condition', annotations = 'cell_type',
                 covariates = c('age', 'chem'))
    expect_type(SummarizedExperiment::colData(x[[1]])$age, 'double')
    des <- assessDesign(x)
    expect_true(all(des$max_smd > 2))
    # one slope for age: intercept, age, (chem), group
    d <- comparison_data(x[[1]], 'T', 'A', 'B')
    expect_equal(ncol(build_design(d$group, d$covariates)$design), 4L)
})

test_that('empty groups and constant covariates do not stop the run', {
    sce <- robust_sce()
    res <- assessAll(sce, sample = 'donor', group = 'condition',
                     annotations = c('cell_type', 'cell_type_fine'), covariates = c('age', 'chem'))
    expect_equal(nrow(res), 5L)

    t2 <- res[res$cluster == 'T2', ]
    expect_equal(as.character(t2$call), 'Invalid')
    expect_true(is.na(t2$expected_recall) && is.na(t2$max_vif))
    expect_match(t2$reason, 'no pseudobulk in one group')
    expect_false(grepl('underpowered', t2$reason))

    b <- res[res$annotation == 'cell_type' & res$cluster == 'B', ]
    expect_equal(b$covariates_dropped, 'chem')
    expect_match(b$reason, 'chem constant across these pseudobulks, not adjusted for')
    expect_match(b$flags, 'covariate_dropped')
    expect_false(is.na(b$expected_recall))
})

test_that('an error in one comparison makes it Invalid and keeps the rest', {
    sce <- sim_sce(n_per_group = 5, n_genes = 150, cells_per = 30, seed = 5)
    original <- design_row
    local_mocked_bindings(design_row = function(se, row) {
        if (row$cluster == 'B') stop('boom')
        original(se, row)
    })
    res <- assessAll(sce, sample = 'donor', group = 'condition', annotations = 'cell_type')
    bad <- res[res$cluster == 'B', ]
    expect_equal(as.character(bad$call), 'Invalid')
    expect_match(bad$reason, 'error: design: boom')
    expect_equal(bad$error, 'design: boom')
    expect_match(bad$flags, 'error')
    good <- res[res$cluster == 'T', ]
    expect_true(is.na(good$error))
    expect_false(as.character(good$call) == 'Invalid')
})

test_that('the NB SE equals the two-group form without covariates and grows with a collinear one', {
    set.seed(6)
    n <- 12
    group <- factor(rep(c('A', 'B'), each = n / 2), levels = c('A', 'B'))
    mu <- matrix(stats::rgamma(50 * n, 5, 0.05), 50, n)
    phi <- stats::runif(50, 0.05, 0.3)
    two <- nb_se(mu, phi, group)
    full <- nb_se(mu, phi, group, stats::model.matrix(~ group), 2)
    expect_equal(two, full)

    unrelated <- rep(c(0, 1), n / 2)
    collinear <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0)
    se_unrel <- nb_se(mu, phi, group, stats::model.matrix(~ unrelated + group), 3)
    se_col <- nb_se(mu, phi, group, stats::model.matrix(~ collinear + group), 3)
    r2 <- summary(stats::lm(as.integer(group == 'B') ~ collinear))$r.squared
    expect_equal(stats::median(se_col / two), sqrt(1 / (1 - r2)), tolerance = 0.1)
    expect_equal(stats::median(se_unrel / two), 1, tolerance = 0.1)
})

test_that('a design column with no weight drops out of the NB SE instead of making it NA', {
    set.seed(8)
    n <- 12
    group <- factor(rep(c('A', 'B'), 6), levels = c('A', 'B'))
    chem <- rep(c('v2', 'v3'), each = 6)
    mu <- matrix(stats::rgamma(20 * n, 5, 0.05), 20, n)
    mu[1:5, chem == 'v3'] <- 0
    phi <- rep(0.2, 20)
    se <- nb_se(mu, phi, group, stats::model.matrix(~ chem + group), 3)
    expect_false(anyNA(se))
    v2 <- chem == 'v2'
    expect_equal(se[1:5], nb_se(mu[1:5, v2], phi[1:5], group[v2]))
})

test_that('the underpowered reason gives the alpha, pi1 and the adequate effect size', {
    sce <- sim_sce(n_per_group = 4, n_genes = 200, cells_per = 30, phi_donor = 0.2, seed = 7)
    res <- assessAll(sce, sample = 'donor', group = 'condition', annotations = 'cell_type')
    up <- res[grepl('underpowered', res$flags), ]
    expect_gt(nrow(up), 0)
    expect_true(all(grepl('per-gene alpha [0-9.e-]+, pi1 [0-9.e-]+% from [0-9]+ BH discoveries', up$reason)))
    expect_true(all(grepl('adequate from log2FC|not adequate at any effect size', up$reason)))
    fixed <- updateSensitivity(res, pi1 = 0.05)
    expect_true(all(grepl('fixed pi1 0.05', fixed$reason[grepl('underpowered', fixed$flags)])))
})

test_that('updateSensitivity reproduces the run and re-calls at a new target', {
    sce <- readRDS(system.file('extdata', 'example_sce.rds', package = 'seny'))
    res <- assessAll(sce, sample = 'donor', group = 'condition',
                     annotations = c('cell_type', 'cell_type_fine'), targetLFC = 1)
    same <- updateSensitivity(res)
    expect_equal(same$expected_recall, res$expected_recall)
    expect_identical(as.character(same$call), as.character(res$call))
    expect_identical(same$reason, res$reason)

    big <- updateSensitivity(res, targetLFC = 2)
    ok <- !is.na(res$expected_recall)
    expect_true(all(big$expected_recall[ok] >= res$expected_recall[ok]))
    expect_equal(attr(big, 'settings')$targetLFC, 2)

    # at lfc_adequate the expected recall is the Adequate threshold
    k <- which(is.finite(res$lfc_adequate))[1]
    at <- updateSensitivity(res, targetLFC = res$lfc_adequate[k])
    expect_equal(at$expected_recall[k], defaultThresholds()$sensitivity, tolerance = 1e-3)
})

test_that('a cluster with exactly its parent\'s cells is marked, not re-called', {
    sce <- readRDS(system.file('extdata', 'example_sce.rds', package = 'seny'))
    res <- assessAll(sce, sample = 'donor', group = 'condition',
                     annotations = c('cell_type', 'cell_type_fine'))
    hier <- attr(res, 'pb')@metadata$hierarchy
    singles <- same_cell_sets(hier)
    for (i in seq_len(nrow(singles))) {
        row <- res[res$annotation == singles$annotation[i] & res$cluster == singles$cluster[i], ]
        expect_equal(row$same_cells_as, singles$same_cells_as[i])
        expect_match(row$reason, paste('same cells as', singles$same_cells_as[i]), fixed = TRUE)
    }
    split_parents <- unique(hier$map$parent[duplicated(paste(hier$map$parent_annotation, hier$map$parent))])
    expect_false(any(paste('cell_type_fine', split_parents) %in% paste(singles$annotation, singles$cluster)))
})

test_that('plotAdequacy draws effect-size and horizontal matrices', {
    sce <- readRDS(system.file('extdata', 'example_sce.rds', package = 'seny'))
    res <- assessAll(sce, sample = 'donor', group = 'condition', annotations = 'cell_type')
    p <- plotAdequacy(res, fill = 'lfc_adequate', horizontal = TRUE)[[1]]
    expect_s3_class(p, 'ggplot')
    built <- ggplot2::ggplot_build(p)
    expect_equal(built$layout$panel_params[[1]]$x$get_labels(), sort(unique(res$cluster)))
    expect_error(plotAdequacy(res[, setdiff(colnames(res), 'lfc_adequate')], fill = 'lfc_adequate'),
                 'lfc_adequate')
})
