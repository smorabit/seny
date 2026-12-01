# screened-only covariates, per-covariate confounding reasons, pooled contrast
# sides and parallel variance fits

test_that('a screened column is checked for confounding but stays out of the design', {
    sce <- sim_sce(n_per_group = 8, n_genes = 200, cells_per = 40, batch = 'nested', seed = 11)
    adjusted <- assessAll(sce, sample = 'donor', group = 'condition', annotations = 'cell_type',
                          covariates = 'batch')
    screened <- assessAll(sce, sample = 'donor', group = 'condition', annotations = 'cell_type',
                          screen = 'batch')
    plain <- assessAll(sce, sample = 'donor', group = 'condition', annotations = 'cell_type')

    # nested batch: adjusting makes the design non-estimable; screening keeps it
    # estimable and flags it, with the power of the design without batch
    expect_true(all(as.character(adjusted$call) == 'Invalid'))
    expect_true(all(screened$estimable))
    expect_true(all(as.character(screened$call) == 'Caution'))
    expect_true(all(grepl('confounded: batch \\(screened, not adjusted; Cramer V', screened$reason)))
    expect_equal(screened$expected_recall, plain$expected_recall)
    expect_equal(attr(screened, 'settings')$screen, 'batch')
    expect_error(pbSetup(sce, sample = 'donor', group = 'condition', annotations = 'cell_type',
                         covariates = 'batch', screen = 'batch'), 'either adjusted')
})

test_that('the confounding reason names the covariate and shows its levels per group', {
    sce <- sim_sce(n_per_group = 8, n_genes = 200, cells_per = 40, batch = 'partial', seed = 12)
    res <- assessAll(sce, sample = 'donor', group = 'condition', annotations = 'cell_type',
                     covariates = 'batch')
    conf <- res[grepl('confounded', res$flags), ]
    expect_gt(nrow(conf), 0)
    expect_true(all(grepl('confounded: batch \\(Cramer V [0-9.]+; VIF [0-9.]+; A: b1 [0-9]+, b2 [0-9]+ \\| B: b1',
                          conf$reason)))
    m <- attr(attr(res, 'layers')$design, 'covariates')
    expect_true(all(c('comparison', 'covariate', 'role', 'vif', 'cramerV', 'smd', 'table') %in% colnames(m)))
    expect_true(all(m$role == 'adjusted'))
})

test_that('a pooled contrast side equals merging its levels into one group', {
    sce <- sim_sce(n_per_group = 9, n_genes = 200, cells_per = 40, seed = 13)
    # split condition B donors into three sub-levels
    donor_num <- as.integer(sub('d', '', sce$donor))
    sce$condition3 <- ifelse(sce$condition == 'A', 'A', paste0('B', donor_num %% 3))
    pooled <- assessAll(sce, sample = 'donor', group = 'condition3', annotations = 'cell_type',
                        contrasts = list(list(A = 'A', B = c('B0', 'B1', 'B2'), label = c(A = 'A', B = 'B'))))
    merged <- assessAll(sce, sample = 'donor', group = 'condition', annotations = 'cell_type')
    expect_identical(pooled$comparison, merged$comparison)
    expect_equal(pooled$expected_recall, merged$expected_recall)
    expect_equal(pooled$nB, merged$nB)
    expect_identical(as.character(pooled$call), as.character(merged$call))

    # default labels join the levels; plain and pooled contrasts mix
    both <- assessAll(sce, sample = 'donor', group = 'condition3', annotations = 'cell_type',
                      contrasts = list(c('A', 'B1'), list(A = 'A', B = c('B0', 'B2'))))
    expect_setequal(unique(both$B), c('B1', 'B0+B2'))
    expect_s3_class(plotComparison(both, both$comparison[both$B == 'B0+B2'][1]), 'ggplot')
    expect_error(pbSetup(sce, sample = 'donor', group = 'condition3', annotations = 'cell_type',
                         contrasts = list(list(A = 'A', B = c('B0', 'Bx')))), 'not found in group: Bx')
    expect_error(pbSetup(sce, sample = 'donor', group = 'condition3', annotations = 'cell_type',
                         contrasts = list(list(A = c('A', 'B0'), B = 'B0'))), 'both sides')
})

test_that('a pooled reference side pools the reference expression for composition', {
    sce <- readRDS(system.file('extdata', 'example_sce.rds', package = 'seny'))
    donors <- unique(as.character(sce$donor[sce$condition == 'A']))
    sce$condition3 <- ifelse(sce$condition == 'B', 'B',
                             ifelse(sce$donor %in% donors[seq(1, length(donors), 2)], 'A1', 'A2'))
    pooled <- assessAll(sce, sample = 'donor', group = 'condition3',
                        annotations = c('cell_type', 'cell_type_fine'),
                        contrasts = list(list(A = c('A1', 'A2'), B = 'B', label = c(A = 'A', B = 'B'))))
    merged <- assessAll(sce, sample = 'donor', group = 'condition',
                        annotations = c('cell_type', 'cell_type_fine'))
    expect_equal(pooled$exp_comp_deg, merged$exp_comp_deg)
    expect_identical(pooled$composition, merged$composition)
})

test_that('parallel variance fits equal the serial ones', {
    skip_on_os('windows')
    sce <- readRDS(system.file('extdata', 'example_sce.rds', package = 'seny'))
    serial <- assessAll(sce, sample = 'donor', group = 'condition',
                        annotations = c('cell_type', 'cell_type_fine'))
    parallel <- assessAll(sce, sample = 'donor', group = 'condition',
                          annotations = c('cell_type', 'cell_type_fine'),
                          BPPARAM = BiocParallel::MulticoreParam(2))
    expect_identical(parallel$comparison, serial$comparison)
    expect_equal(parallel$expected_recall, serial$expected_recall)
    expect_identical(parallel$reason, serial$reason)
})
