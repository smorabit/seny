#' Traffic-light matrix of adequacy calls
#'
#' Renders the comparison table from [callComparisons()] (or [assessAll()]) as a
#' clusters-by-contrasts grid, one plot per annotation set. By default each tile
#' is coloured by the comparison's call (Adequate / Underpowered / Caution /
#' Invalid). When most comparisons share one call, `fill = "lfc_adequate"`
#' colours each tile by the absolute log2 fold change at which it would become
#' adequate instead, which tells the comparisons apart. The call reasons stay in
#' the table; the matrix is the at-a-glance view.
#'
#' @param res The [S4Vectors::DataFrame] returned by [callComparisons()] or
#'   [assessAll()], one row per comparison, with `annotation`, `cluster`, `A`,
#'   `B` and `call` (and `lfc_adequate` for `fill = "lfc_adequate"`).
#' @param fill `"call"` (default) or `"lfc_adequate"`: the absolute log2 fold
#'   change at which the expected recall reaches the Adequate threshold (from
#'   [estimateSensitivity()]), printed in each tile, grey where it is not
#'   defined (an Invalid comparison).
#' @param horizontal Put the clusters on the x axis and the contrasts on the y
#'   axis, which fits a page better with one or two contrasts. Default `FALSE`.
#' @return A named list of `ggplot` objects, one per annotation set (a
#'   single-level input returns a one-element list).
#' @examples
#' sce <- readRDS(system.file("extdata", "example_sce.rds", package = "seny"))
#' res <- assessAll(sce, sample = "donor", group = "condition",
#'                  annotations = "cell_type", targetLFC = 1, thetaReps = 0)
#' plotAdequacy(res)
#' plotAdequacy(res, fill = "lfc_adequate", horizontal = TRUE)
#' @export
#' @importFrom ggplot2 .data
plotAdequacy <- function(res, fill = c('call', 'lfc_adequate'), horizontal = FALSE) {
    fill <- match.arg(fill)
    df <- as.data.frame(res)
    if (fill == 'lfc_adequate' && is.null(df$lfc_adequate)) {
        stop('fill = "lfc_adequate" needs the lfc_adequate column (seny >= 0.99.2); rerun assessAll() ',
             'or updateSensitivity()', call. = FALSE)
    }
    df$contrast <- paste0(df$B, '_vs_', df$A)
    df$call <- factor(as.character(df$call), levels = names(seny_call_colors))

    sets <- split(df, df$annotation)
    out <- lapply(names(sets), function(ann) plot_one_matrix(sets[[ann]], ann, fill, horizontal))
    names(out) <- names(sets)
    out
}

#' One annotation set's tile grid
#' @noRd
plot_one_matrix <- function(d, ann, fill, horizontal) {
    if (fill == 'lfc_adequate') {
        d$lfc_label <- ifelse(is.na(d$lfc_adequate), '',
                       ifelse(is.finite(d$lfc_adequate), sprintf('%.1f', d$lfc_adequate), '>20'))
        d$lfc_fill <- pmin(d$lfc_adequate, 4)
    }
    if (horizontal) {
        d$cluster <- factor(d$cluster, levels = sort(unique(d$cluster)))
        d$contrast <- factor(d$contrast, levels = rev(sort(unique(d$contrast))))
        p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$cluster, y = .data$contrast))
    } else {
        d$cluster <- factor(d$cluster, levels = rev(sort(unique(d$cluster))))
        d$contrast <- factor(d$contrast, levels = sort(unique(d$contrast)))
        p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$contrast, y = .data$cluster))
    }
    if (fill == 'call') {
        # show.legend = TRUE keeps the key of a call no tile has (ggplot2 >= 3.5
        # otherwise draws it empty)
        p <- p +
            ggplot2::geom_tile(ggplot2::aes(fill = .data$call), colour = 'white', linewidth = 0.6,
                               show.legend = TRUE) +
            ggplot2::scale_fill_manual(values = seny_call_colors, limits = names(seny_call_colors),
                                       drop = FALSE, na.value = 'grey90', name = 'Call')
    } else {
        p <- p +
            ggplot2::geom_tile(ggplot2::aes(fill = .data$lfc_fill), colour = 'white', linewidth = 0.6) +
            ggplot2::geom_text(ggplot2::aes(label = .data$lfc_label), size = 3) +
            ggplot2::scale_fill_viridis_c(option = 'mako', direction = -1, limits = c(0, 4),
                                          na.value = 'grey90', name = 'adequate from\n|log2FC|',
                                          labels = function(b) ifelse(b >= 4, '>= 4', format(b)))
    }
    p +
        ggplot2::coord_equal() +
        ggplot2::labs(x = if (horizontal) 'cluster' else 'contrast',
                      y = if (horizontal) 'contrast' else 'cluster', title = ann) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            panel.border = ggplot2::element_rect(linewidth = 1, colour = 'black', fill = NA),
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
            plot.title = ggplot2::element_text(hjust = 0.5))
}
