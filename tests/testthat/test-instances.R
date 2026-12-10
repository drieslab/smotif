test_that("motif_instances maps nodes to cell ids and reports true totals", {
    skip_if_not_installed("smotifrs")
    set.seed(6)
    n <- 2000L
    sg <- build_spatial_graph(cbind(x = runif(n), y = runif(n)),
        cell_types = sample(c("T", "B"), n, TRUE),
        sample_id = "s1", method = "knn", k = 5
    )
    e <- motif_enrichment(sg, size = 3L, n_perm = 9L)
    top <- e[which.max(e$observed), ]
    all_inst <- motif_instances(sg, top$motif_id, size = 3L, max_per_class = Inf)
    expect_identical(names(all_inst), c("motif_id", "instance", "slot", "cell_id"))
    expect_equal(length(unique(all_inst$instance)), top$observed)
    tot <- attr(all_inst, "totals")
    expect_equal(tot$n_total, top$observed)
    expect_equal(tot$n_returned, top$observed)

    capped <- motif_instances(sg, top$motif_id, size = 3L, max_per_class = 500)
    tot <- attr(capped, "totals")
    expect_equal(tot$n_total, top$observed)
    expect_equal(tot$n_returned, 500L)
    # every capped instance is a real instance
    key <- function(d) {
        vapply(split(d$cell_id, d$instance), function(v) paste(sort(v), collapse = " "), "")
    }
    expect_true(all(key(capped) %in% key(all_inst)))

    # the sample covers the tissue: a prefix of the enumeration follows node
    # order, which here is the order of the (sorted) cell ids, not space, so
    # compare the spread over node index instead
    pos <- match(capped$cell_id, sg$nodes$cell_id)
    expect_gt(max(pos), 0.9 * n)
    expect_lt(abs(mean(pos) - n / 2), 0.1 * n)

    # seeded, and R's stream is untouched
    set.seed(1)
    before <- .Random.seed
    again <- motif_instances(sg, top$motif_id, size = 3L, max_per_class = 500)
    expect_identical(.Random.seed, before)
    expect_identical(again, capped)
    other <- motif_instances(sg, top$motif_id, size = 3L, max_per_class = 500, seed = 2L)
    expect_false(identical(other$cell_id, capped$cell_id))
})

test_that("a class with no instances gives an empty table with totals", {
    skip_if_not_installed("smotifrs")
    sg <- build_spatial_graph(cbind(x = runif(40), y = runif(40)),
        cell_types = rep(c("T", "B"), 20), sample_id = "s1", method = "knn", k = 3
    )
    r <- motif_instances(sg, "size3_closed_X-X-X", size = 3L)
    expect_equal(nrow(r), 0L)
    expect_identical(names(r), c("motif_id", "instance", "slot", "cell_id"))
    expect_type(r$cell_id, "character")
    expect_equal(attr(r, "totals")$n_total, 0)
})
