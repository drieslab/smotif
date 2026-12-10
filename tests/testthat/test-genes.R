# associate_genes() compares, within one cell type, the cells that take part
# in a motif with those that do not. Its predecessor compared them with every
# other cell of every type, so any cell type marker came out significant for
# every motif containing that type. The first test below is the guard.

skip_if_not_installed("smotifrs")

# A kNN graph with random labels and an expression matrix in which genes
# m_T1..m_T5 and m_B1..m_B5 are strong markers of T and B cells and the other
# genes are noise. Nothing depends on position.
.marker_fixture <- function(n = 1500L, n_noise = 40L, seed = 1L) {
    set.seed(seed)
    sg <- build_spatial_graph(cbind(x = runif(n), y = runif(n)),
        cell_types = sample(c("T", "B", "M"), n, TRUE),
        sample_id = "s1", method = "knn", k = 3L
    )
    ct <- sg$nodes$cell_type
    genes <- c(paste0("m_T", 1:5), paste0("m_B", 1:5), paste0("noise", seq_len(n_noise)))
    lambda <- matrix(0.4, nrow = length(genes), ncol = n, dimnames = list(genes, sg$nodes$cell_id))
    lambda[1:5, ct == "T"] <- 6
    lambda[6:10, ct == "B"] <- 6
    counts <- matrix(stats::rpois(length(lambda), lambda), nrow = nrow(lambda), dimnames = dimnames(lambda))
    list(sg = sg, expr = Matrix::Matrix(log1p(counts), sparse = TRUE))
}

.instances <- function(sg, ids, size = 3L) {
    motif_instances(sg, ids, size = size, max_per_class = Inf)
}

test_that("cell type markers are not hits when labels are random", {
    fx <- .marker_fixture()
    ids <- c("size3_open_T-B-B", "size3_open_B-T-T", "size3_closed_B-B-T", "size3_open_T-B-M")
    res <- associate_genes(.instances(fx$sg, ids), fx$expr, fx$sg)
    expect_gt(nrow(res), 300)
    # no adjusted hits at all, and in particular none of the markers
    expect_equal(sum(res$p_adj < 0.05), 0L)
    markers <- res[grepl("^m_", res$gene), ]
    expect_gt(nrow(markers), 30)
    expect_gt(min(markers$p), 1e-3)
    # the raw p-values behave like null p-values
    expect_gt(mean(res$p < 0.05), 0.02)
    expect_lt(mean(res$p < 0.05), 0.08)

    # the old comparison, for contrast: T cells in the motif against all other
    # cells separates on every T marker
    inst <- .instances(fx$sg, "size3_open_T-B-B")
    t_in <- unique(inst$cell_id[fx$sg$nodes$cell_type[match(inst$cell_id, fx$sg$nodes$cell_id)] == "T"])
    in_col <- colnames(fx$expr) %in% t_in
    old_p <- stats::t.test(fx$expr["m_T1", in_col], fx$expr["m_T1", !in_col])$p.value
    expect_lt(old_p, 1e-50)
})

test_that("a planted within-type effect is found, for the right type only", {
    fx <- .marker_fixture(seed = 2L)
    sg <- fx$sg
    id <- "size3_open_T-B-B"
    inst <- .instances(sg, id)
    type_of <- stats::setNames(sg$nodes$cell_type, sg$nodes$cell_id)
    t_in <- unique(inst$cell_id[type_of[inst$cell_id] == "T"])
    # T cells at the centre of a T-B-B wedge switch on "noise1"
    expr <- as.matrix(fx$expr)
    expr["noise1", t_in] <- expr["noise1", t_in] + 0.8
    expr <- Matrix::Matrix(expr, sparse = TRUE)

    res <- associate_genes(inst, expr, sg)
    expect_setequal(unique(res$cell_type), c("T", "B"))
    top <- res[1, ]
    expect_identical(top$gene, "noise1")
    expect_identical(top$cell_type, "T")
    expect_gt(top$diff, 0.5)
    expect_lt(top$p_adj, 1e-6)
    expect_equal(sum(res$p_adj < 0.05), 1L)
    expect_equal(top$n_in, length(t_in))
    expect_equal(top$n_in + top$n_out, sum(type_of == "T"))
})

test_that("statistics match stats::t.test and the documented columns", {
    fx <- .marker_fixture(n = 600L, seed = 3L)
    id <- "size3_open_B-T-T"
    inst <- .instances(fx$sg, id)
    res <- associate_genes(inst, fx$expr, fx$sg)
    expect_identical(
        names(res),
        c(
            "motif_id", "cell_type", "gene", "n_in", "n_out", "mean_in", "mean_out",
            "diff", "t", "df", "log10_p", "p", "p_adj"
        )
    )
    expect_false(is.unsorted(res$log10_p))
    type_of <- stats::setNames(fx$sg$nodes$cell_type, fx$sg$nodes$cell_id)
    for (i in c(1L, 7L, nrow(res))) {
        row <- res[i, ]
        of_type <- names(type_of)[type_of == row$cell_type]
        inside <- of_type %in% inst$cell_id
        ref <- stats::t.test(fx$expr[row$gene, of_type[inside]], fx$expr[row$gene, of_type[!inside]])
        expect_equal(row$t, unname(ref$statistic))
        expect_equal(row$df, unname(ref$parameter))
        expect_equal(row$p, ref$p.value)
        expect_equal(row$n_in, sum(inside))
    }
    # BH is across the whole table, not per motif
    two <- associate_genes(.instances(fx$sg, c(id, "size3_open_T-B-B")), fx$expr, fx$sg)
    expect_gt(length(unique(two$motif_id)), 1L)
    expect_equal(two$p_adj, stats::p.adjust(two$p, "BH"))
})

test_that("sparse and dense input agree, and sparse input is never densified", {
    fx <- .marker_fixture(n = 600L, seed = 4L)
    inst <- .instances(fx$sg, "size3_open_B-T-T")
    sparse <- associate_genes(inst, fx$expr, fx$sg)
    dense <- associate_genes(inst, as.matrix(fx$expr), fx$sg)
    expect_equal(sparse, dense)
    # a matrix that could not be held dense: 200k genes x 600 cells is 960 MB
    # as doubles; the call has to stay well under that
    big <- Matrix::sparseMatrix(
        i = sample(2e5, 3e4, TRUE), j = sample(600, 3e4, TRUE), x = 1,
        dims = c(2e5, 600),
        dimnames = list(paste0("g", seq_len(2e5)), fx$sg$nodes$cell_id)
    )
    mb_col <- which(colnames(gc()) == "max used") + 1L
    before <- sum(gc(reset = TRUE)[, mb_col])
    res <- associate_genes(inst, big, fx$sg, min_expressed = 5L)
    expect_lt(sum(gc()[, mb_col]) - before, 300)
})

test_that("extreme p-values do not underflow to zero", {
    fx <- .marker_fixture(n = 3000L, seed = 5L)
    inst <- .instances(fx$sg, "size3_open_T-B-B")
    type_of <- stats::setNames(fx$sg$nodes$cell_type, fx$sg$nodes$cell_id)
    t_in <- unique(inst$cell_id[type_of[inst$cell_id] == "T"])
    expr <- as.matrix(fx$expr)
    expr["noise1", ] <- stats::rnorm(ncol(expr), sd = 0.01)
    expr["noise1", t_in] <- expr["noise1", t_in] + 100
    res <- associate_genes(inst, expr, fx$sg)
    top <- res[1, ]
    expect_identical(top$gene, "noise1")
    expect_lt(top$log10_p, -320)
    expect_true(is.finite(top$log10_p))
    expect_identical(top$p, .Machine$double.xmin)
    expect_gt(top$p_adj, 0)
})

test_that("group size and detection thresholds are applied", {
    fx <- .marker_fixture(n = 600L, seed = 6L)
    inst <- .instances(fx$sg, "size3_open_B-T-T")
    res <- associate_genes(inst, fx$expr, fx$sg, min_cells = 20L)
    expect_true(all(res$n_in >= 20 & res$n_out >= 20))
    expect_equal(nrow(associate_genes(inst, fx$expr, fx$sg, min_cells = 1e4L)), 0L)
    expect_named(
        associate_genes(inst, fx$expr, fx$sg, min_cells = 1e4L),
        names(res)
    )
    # a gene detected in 4 T cells is tested only when min_expressed allows
    expr <- as.matrix(fx$expr)
    t_cells <- fx$sg$nodes$cell_id[fx$sg$nodes$cell_type == "T"]
    expr["noise2", ] <- 0
    expr["noise2", t_cells[1:4]] <- 1
    strict <- associate_genes(inst, expr, fx$sg)
    lax <- associate_genes(inst, expr, fx$sg, min_expressed = 4L)
    expect_false("noise2" %in% strict$gene[strict$cell_type == "T"])
    expect_true("noise2" %in% lax$gene[lax$cell_type == "T"])
    expect_error(associate_genes(inst, fx$expr, fx$sg, min_cells = 1L), "at least 2")
})

test_that("a capped instance table is refused", {
    fx <- .marker_fixture(n = 600L, seed = 7L)
    capped <- motif_instances(fx$sg, "size3_open_B-T-T", size = 3L, max_per_class = 20)
    expect_error(
        associate_genes(capped, fx$expr, fx$sg),
        "only a sample of the instances of size3_open_B-T-T"
    )
    expect_error(associate_genes(data.frame(a = 1), fx$expr, fx$sg), "motif_instances")
    expect_error(
        associate_genes(.instances(fx$sg, "size3_open_B-T-T"), unname(as.matrix(fx$expr)), fx$sg),
        "row names"
    )
})
