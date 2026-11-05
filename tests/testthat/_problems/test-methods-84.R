# Extracted from test-methods.R:84

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "seny", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
sce <- sim_sce(n_per_group = 8, n_genes = 300, cells_per = 50, seed = 7)
ap <- lapply(c('sum', 'mean'), function(agg) {
        x <- pbSetup(sce, sample = 'donor', group = 'condition', annotations = 'cell_type',
                     aggregation = agg)
        assessPseudobulk(x)$n_testable
    })
expect_identical(ap[[1]], ap[[2]])
x <- pbSetup(sce, sample = 'donor', group = 'condition', annotations = 'cell_type',
                 aggregation = 'mean')
v <- estimateVariance(x, 'voom')
expect_identical(length(v$pergene[[1]]$genes), as.integer(ap[[2]][1]))
xs <- pbSetup(sce, sample = 'donor', group = 'condition', annotations = 'cell_type')
vs <- estimateVariance(xs, 'voom')
g <- v$pergene[[1]]$genes
ratio <- stats::median(abs(v$pergene[[1]]$logfc[g])) / stats::median(abs(vs$pergene[[1]]$logfc[g]))
expect_gt(ratio, 0.8)
expect_lt(ratio, 1.25)
