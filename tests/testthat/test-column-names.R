# colData column names that are not syntactic R names (a '-' or a space) work
# everywhere a column name is passed, and give the same results as plain names

test_that('pbSetup keeps non-syntactic column names verbatim', {
    sce <- sim_sce(n_per_group = 6, n_genes = 150, cells_per = 30, seed = 21)
    sce$`batch-adj` <- sce$batch
    x <- pbSetup(sce, sample = 'donor', group = 'condition', annotations = 'cell_type',
                 covariates = 'batch-adj')
    expect_true('batch-adj' %in% colnames(SummarizedExperiment::colData(x[[1]])))
})

test_that('non-syntactic covariate names match plain names for every method', {
    sce <- sim_sce(n_per_group = 6, n_genes = 150, cells_per = 30, batch = 'partial', seed = 22)
    sce$sex <- rep(c('F', 'M'), length.out = ncol(sce))
    sce$`batch-adj` <- sce$batch
    sce$`sex 2` <- sce$sex
    for (cur_method in c('edgeR', 'deseq2', 'voom')) {
        odd <- suppressWarnings(assessAll(sce, sample = 'donor', group = 'condition',
                                          annotations = 'cell_type', covariates = c('batch-adj', 'sex 2'),
                                          method = cur_method))
        plain <- suppressWarnings(assessAll(sce, sample = 'donor', group = 'condition',
                                            annotations = 'cell_type', covariates = c('batch', 'sex'),
                                            method = cur_method))
        expect_false(any(grepl('error', odd$reason)), label = cur_method)
        expect_equal(as.character(odd$call), as.character(plain$call), label = cur_method)
        expect_equal(odd$expected_recall, plain$expected_recall, label = cur_method)
    }
})

test_that('non-syntactic names work for sample, group, screen, annotations and composition', {
    sce <- sim_sce(n_per_group = 6, n_genes = 150, cells_per = 30, batch = 'partial',
                   subtype_shift = 0.3, seed = 23)
    sce$`batch-adj` <- sce$batch
    sce$`cell type` <- sce$cell_type
    sce$`cell type-fine` <- sce$cell_type_fine
    sce$`donor id` <- sce$donor
    sce$`condition-x` <- sce$condition
    odd <- assessAll(sce, sample = 'donor id', group = 'condition-x',
                     annotations = c('cell type', 'cell type-fine'), screen = 'batch-adj')
    plain <- assessAll(sce, sample = 'donor', group = 'condition',
                       annotations = c('cell_type', 'cell_type_fine'), screen = 'batch')
    # the names sort differently, so match rows on cluster within annotation level
    key <- function(res, broad) paste(res$annotation == broad, res$cluster)
    odd <- odd[order(key(odd, 'cell type')), ]
    plain <- plain[order(key(plain, 'cell_type')), ]
    expect_equal(as.character(odd$call), as.character(plain$call))
    odd_reason <- gsub('batch-adj', 'batch', gsub('cell type', 'cell_type', odd$reason))
    expect_equal(odd_reason, plain$reason)
})

test_that('an NA in the sample, group or a covariate column is a clear error', {
    sce <- sim_sce(n_per_group = 6, n_genes = 150, cells_per = 30, seed = 24)
    s1 <- sce
    s1$batch[s1$donor == 'd1'] <- NA
    expect_error(pbSetup(s1, sample = 'donor', group = 'condition', annotations = 'cell_type',
                         covariates = 'batch'), 'NA values in colData column\\(s\\): batch \\([0-9]+ cells in 1 sample\\(s\\): d1\\)')
    s2 <- sce
    s2$condition[s2$donor == 'd2'] <- NA
    expect_error(assessAll(s2, sample = 'donor', group = 'condition', annotations = 'cell_type'),
                 'NA values in colData column\\(s\\): condition')
    # an NA annotation still just drops the cell
    s3 <- sce
    s3$cell_type[1:5] <- NA
    expect_no_error(pbSetup(s3, sample = 'donor', group = 'condition', annotations = 'cell_type'))
})
