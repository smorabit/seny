#' Layer 1: design validity and confounding
#'
#' For every comparison, measures whether the two-group contrast is estimable
#' (full design rank with residual degrees of freedom) and how strongly the
#' condition is confounded with each candidate covariate: the variance inflation
#' factor, bias-corrected Cramer's V for categorical covariates, and the
#' standardised mean difference for numeric ones. A rank-deficient or fully
#' nested design is flagged non-estimable, which downstream becomes an Invalid
#' call.
#'
#' @param x A [S4Vectors::SimpleList] from [pbSetup()].
#' Covariates given as `screen` in [pbSetup()] are measured the same way but
#' stay out of the design, so they never affect estimability or power. The
#' per-covariate metrics (role, VIF, Cramer's V, SMD and, for a categorical
#' covariate, its levels per group) are attached as `attr(, "covariates")`.
#'
#' A covariate constant across a comparison's pseudobulks (fine for the dataset,
#' but one level within a small cluster) is left out of that comparison's design
#' and listed in `covariates_dropped`. A comparison with no pseudobulk in one
#' group is not estimable and has no confounding metrics. An error in one
#' comparison makes that comparison non-estimable and is kept in
#' `attr(, "errors")`, so one bad comparison never stops the run.
#'
#' @return A `data.frame`, one row per comparison, with design and confounding
#'   metrics (`estimable`, `resid_df`, `nA`, `nB`, `max_vif`, `max_cramerV`,
#'   `max_smd`, `covariates_dropped`).
#' @examples
#' sce <- readRDS(system.file("extdata", "example_sce.rds", package = "seny"))
#' x <- pbSetup(sce, sample = "donor", group = "condition",
#'              annotations = "cell_type", thetaReps = 0)
#' assessDesign(x)
#' @export
assessDesign <- function(x) {
    errors <- character(0)
    covs <- list()
    out <- do.call(rbind, lapply(x, function(se) {
        cmp <- enumerate_comparisons(se)
        do.call(rbind, lapply(seq_len(nrow(cmp)), function(i) {
            row <- cmp[i, ]
            tryCatch({
                res <- design_row(se, row)
                covs[[row$comparison]] <<- attr(res, 'covariates')
                attr(res, 'covariates') <- NULL
                res
            }, error = function(e) {
                errors[row$comparison] <<- conditionMessage(e)
                empty_design_row(row, nA = NA_integer_, nB = NA_integer_)
            })
        }))
    }))
    attr(out, 'errors') <- errors
    attr(out, 'covariates') <- do.call(rbind, covs)
    out
}

#' Design and confounding metrics for one comparison; the per-covariate metrics
#' are attached as attr(, "covariates")
#' @noRd
design_row <- function(se, row) {
    d <- comparison_data(se, row$cluster, row$A, row$B)
    if (is.null(d)) return(empty_design_row(row, nA = 0L, nB = 0L))
    nA <- sum(d$group == 'A')
    nB <- sum(d$group == 'B')
    dropped <- paste(d$dropped, collapse = ', ')
    # with a group empty the contrast cannot be estimated and confounding with the
    # condition is undefined
    if (nA == 0 || nB == 0) return(empty_design_row(row, nA = nA, nB = nB, dropped = dropped))
    cond <- as.integer(d$group == 'B')
    bd <- build_design(d$group, d$covariates)
    screened <- d$screen
    all_covs <- c(as.list(d$covariates), as.list(screened))
    roles <- c(rep('adjusted', length(d$covariates)), rep('screened', length(screened)))
    per_cov <- do.call(rbind, lapply(seq_along(all_covs), function(k) {
        cov <- all_covs[[k]]
        numeric_cov <- is.numeric(cov)
        data.frame(comparison = row$comparison, covariate = names(all_covs)[k], role = roles[k],
                   vif = vif_cov(cond, cov),
                   cramerV = if (numeric_cov) NA_real_ else cramers_v(d$group, cov),
                   smd = if (numeric_cov) abs(smd(cov[cond == 0], cov[cond == 1])) else NA_real_,
                   table = if (numeric_cov) NA_character_ else covariate_table(cov, d$group, row$A, row$B),
                   stringsAsFactors = FALSE)
    }))
    out <- cbind(row, nA = nA, nB = nB, estimable = bd$estimable, resid_df = bd$resid_df,
                 max_vif = max_or(per_cov$vif, 1),
                 max_cramerV = max_or(stats::na.omit(per_cov$cramerV), 0),
                 max_smd = max_or(stats::na.omit(per_cov$smd), 0),
                 covariates_dropped = dropped, stringsAsFactors = FALSE)
    attr(out, 'covariates') <- per_cov
    out
}

#' A categorical covariate's levels per group, e.g. "HF: v2 2, v3 0 | BC: v2 1,
#' v3 4"; NA with more than 6 levels
#' @noRd
covariate_table <- function(cov, group, A, B) {
    tab <- table(factor(ifelse(group == 'B', B, A), levels = c(A, B)), droplevels(factor(cov)))
    if (ncol(tab) > 6) return(NA_character_)
    paste(vapply(rownames(tab), function(g) {
        paste0(g, ': ', paste(colnames(tab), tab[g, ], collapse = ', '))
    }, character(1)), collapse = ' | ')
}

#' A non-estimable design row (no confounding metrics)
#' @noRd
empty_design_row <- function(row, nA, nB, dropped = '') {
    cbind(row, nA = nA, nB = nB, estimable = FALSE, resid_df = NA_integer_,
          max_vif = NA_real_, max_cramerV = NA_real_, max_smd = NA_real_,
          covariates_dropped = dropped, stringsAsFactors = FALSE)
}
