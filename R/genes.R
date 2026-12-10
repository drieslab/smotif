# associate_genes(): is a cell's expression different when it sits in a motif?
#
# The comparison is always within one cell type. Cells in an A-B-B motif are,
# trivially, A and B cells; set against all other cells of the tissue they
# differ in every A and B marker, which says nothing about the motif. So the
# cells of a type that take part in the motif are compared with the cells of
# the same type that do not.

#' Genes associated with taking part in a motif
#'
#' For a motif class and each cell type in it, compares the cells of that type
#' that take part in at least one instance of the class with the cells of the
#' *same type* that take part in none. One test per (motif class, cell type,
#' gene).
#'
#' @section Test:
#' Welch's two-sample t-test on the expression values as supplied, which
#' should be normalised (log-normalised counts, for example). Group sums and
#' sums of squares are taken on the matrix as it is, so a sparse matrix stays
#' sparse. A gene is tested for a cell type when it is detected (non-zero) in
#' at least `min_expressed` cells of that type, and a comparison is made when
#' both groups have at least `min_cells` cells; a gene with no variance in
#' either group has no test statistic and is left out.
#'
#' p-values are computed on the log scale and reported twice: `log10_p` is
#' exact however small, and `p` is the same number floored at the smallest
#' positive double (`.Machine$double.xmin`, about 2.2e-308) so that it is
#' never 0. `p_adj` is the Benjamini-Hochberg adjustment of `p` across every
#' test in the returned table, not within a motif.
#'
#' @section What the test does not account for:
#' Cells are treated as independent observations. Expression is spatially
#' autocorrelated in real tissue and motif instances cluster, so a gene whose
#' expression varies across the tissue for reasons unrelated to the motif can
#' still come out significant; the test removes cell type as an explanation,
#' not location. With several samples in one graph it does not separate
#' samples either: run it per sample (see [subset_sample()]) and look for
#' effects that repeat.
#'
#' @param instances the result of [motif_instances()]: a table with columns
#'   `motif_id` and `cell_id`. It must hold *every* instance of the classes of
#'   interest, so call `motif_instances(..., max_per_class = Inf)`; a capped
#'   result is refused, because cells of the instances left out would be
#'   counted as not taking part.
#' @param expression normalised expression, genes x cells, as a matrix or a
#'   sparse `Matrix`, with gene names as row names and cell ids as column
#'   names. Cells of `sg` without a column are left out of both groups.
#' @param sg the [SpatialGraph()] the instances came from; supplies each
#'   cell's type.
#' @param min_cells smallest number of cells either group may have (at least
#'   2).
#' @param min_expressed smallest number of cells of the type, over both
#'   groups, in which a gene must be detected.
#' @returns a `data.table`, one row per (motif class, cell type, gene) tested:
#'   `motif_id`, `cell_type`, `gene`, `n_in`, `n_out` (cells of the type in
#'   and not in the motif), `mean_in`, `mean_out`, `diff` (`mean_in -
#'   mean_out`), `t`, `df`, `log10_p`, `p` and `p_adj`, ordered by `log10_p`.
#' @examplesIf requireNamespace("smotifrs", quietly = TRUE)
#' set.seed(1)
#' sg <- build_spatial_graph(cbind(x = runif(300), y = runif(300)),
#'   cell_types = sample(c("T", "B"), 300, TRUE),
#'   sample_id = "s1", method = "knn", k = 3
#' )
#' expr <- Matrix::Matrix(matrix(rpois(20 * 300, 1), nrow = 20), sparse = TRUE)
#' dimnames(expr) <- list(paste0("g", 1:20), sg$nodes$cell_id)
#' inst <- motif_instances(sg, "size3_closed_B-T-T", size = 3L,
#'   max_per_class = Inf)
#' associate_genes(inst, log1p(expr), sg)
#' @export
associate_genes <- function(instances,
                            expression,
                            sg,
                            min_cells = 10L,
                            min_expressed = 10L) {
  if (!is.data.frame(instances) ||
    !all(c("motif_id", "cell_id") %in% names(instances))) {
    stop("`instances` must be a motif_instances() result", call. = FALSE)
  }
  totals <- attr(instances, "totals")
  if (!is.null(totals) && any(totals$n_returned < totals$n_total)) {
    capped <- totals$motif_id[totals$n_returned < totals$n_total]
    stop(
      "`instances` holds only a sample of the instances of ",
      paste(utils::head(capped, 3L), collapse = ", "),
      if (length(capped) > 3L) ", ...",
      ". Cells of the instances left out would be counted as outside the ",
      "motif; call motif_instances(..., max_per_class = Inf).",
      call. = FALSE
    )
  }
  if (!inherits(sg, "SpatialGraph")) {
    stop("`sg` must be a SpatialGraph", call. = FALSE)
  }
  if (!is.matrix(expression) && !inherits(expression, "Matrix")) {
    stop("`expression` must be a matrix or a sparse Matrix", call. = FALSE)
  }
  if (is.null(rownames(expression)) || is.null(colnames(expression))) {
    stop("`expression` must have row names (genes) and column names (cell ids)",
      call. = FALSE
    )
  }
  min_cells <- as.integer(min_cells)
  if (length(min_cells) != 1L || is.na(min_cells) || min_cells < 2L) {
    stop("min_cells must be an integer of at least 2", call. = FALSE)
  }

  cells <- sg$nodes$cell_id[sg$nodes$cell_id %in% colnames(expression)]
  if (!length(cells)) {
    stop("no cell of `sg` has a column in `expression`", call. = FALSE)
  }
  type_of <- sg$nodes$cell_type[match(cells, sg$nodes$cell_id)]

  # (motif class, cell) pairs, one row per participating cell
  part <- unique(data.table::data.table(
    motif_id = as.character(instances$motif_id),
    cell_id = as.character(instances$cell_id)
  ))
  part <- part[part$cell_id %in% cells]
  part$cell_type <- type_of[match(part$cell_id, cells)]

  results <- list()
  for (ct in unique(part$cell_type)) {
    of_type <- cells[type_of == ct]
    x <- expression[, of_type, drop = FALSE]
    genes <- which(Matrix::rowSums(x != 0) >= min_expressed)
    if (!length(genes)) next
    x <- x[genes, , drop = FALSE]
    sum_all <- Matrix::rowSums(x)
    sumsq_all <- Matrix::rowSums(x^2)
    part_ct <- part[part$cell_type == ct]
    for (m in unique(part_ct$motif_id)) {
      inside <- match(part_ct$cell_id[part_ct$motif_id == m], of_type)
      n_in <- length(inside)
      n_out <- length(of_type) - n_in
      if (n_in < min_cells || n_out < min_cells) next
      x_in <- x[, inside, drop = FALSE]
      sum_in <- Matrix::rowSums(x_in)
      sumsq_in <- Matrix::rowSums(x_in^2)
      test <- .welch_from_sums(
        sum_in, sumsq_in, n_in,
        sum_all - sum_in, sumsq_all - sumsq_in, n_out
      )
      tested <- which(!is.na(test$t))
      if (!length(tested)) next
      results[[length(results) + 1L]] <- data.table::data.table(
        motif_id = m,
        cell_type = ct,
        gene = rownames(x)[tested],
        n_in = n_in,
        n_out = n_out,
        mean_in = test$mean_1[tested],
        mean_out = test$mean_2[tested],
        diff = test$mean_1[tested] - test$mean_2[tested],
        t = test$t[tested],
        df = test$df[tested],
        log10_p = test$log_p[tested] / log(10)
      )
    }
  }

  if (!length(results)) {
    return(data.table::data.table(
      motif_id = character(), cell_type = character(), gene = character(),
      n_in = integer(), n_out = integer(), mean_in = numeric(),
      mean_out = numeric(), diff = numeric(), t = numeric(), df = numeric(),
      log10_p = numeric(), p = numeric(), p_adj = numeric()
    ))
  }
  out <- data.table::rbindlist(results)
  p <- pmax(10^out$log10_p, .Machine$double.xmin)
  data.table::set(out, j = "p", value = p)
  data.table::set(out, j = "p_adj", value = stats::p.adjust(p, method = "BH"))
  out[order(out$log10_p)]
}

# Welch's t-test for many variables at once, from each group's sum, sum of
# squares and size. Returns group means, t, the Welch-Satterthwaite degrees of
# freedom and the natural log of the two-sided p-value (computed on the log
# scale, so it does not underflow). t, df and log_p are NA where neither group
# varies.
.welch_from_sums <- function(sum_1, sumsq_1, n_1, sum_2, sumsq_2, n_2) {
  mean_1 <- sum_1 / n_1
  mean_2 <- sum_2 / n_2
  # variance of each group's mean
  se2_1 <- pmax(sumsq_1 - sum_1^2 / n_1, 0) / (n_1 - 1) / n_1
  se2_2 <- pmax(sumsq_2 - sum_2^2 / n_2, 0) / (n_2 - 1) / n_2
  se2 <- se2_1 + se2_2
  defined <- se2 > 0
  t <- rep(NA_real_, length(mean_1))
  df <- rep(NA_real_, length(mean_1))
  t[defined] <- (mean_1[defined] - mean_2[defined]) / sqrt(se2[defined])
  df[defined] <- se2[defined]^2 /
    (se2_1[defined]^2 / (n_1 - 1) + se2_2[defined]^2 / (n_2 - 1))
  list(
    mean_1 = mean_1,
    mean_2 = mean_2,
    t = t,
    df = df,
    log_p = log(2) + stats::pt(-abs(t), df, log.p = TRUE)
  )
}
