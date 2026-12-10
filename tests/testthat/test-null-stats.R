# smotif and smotifrs each carry R/null_stats.R, because neither can import
# the other. The copies must stay identical: this is what makes "the statistics
# are computed in one place" true across the two packages.

test_that("statistics follow the documented formulas", {
    set.seed(2)
    sim <- matrix(rpois(12 * 100, rep(c(2, 30, 4000), 4)), nrow = 12)
    obs <- sim[, 1] + c(0, 3, -40)
    st <- .null_stats(
        observed = obs, sum_null = rowSums(sim), sumsq_dev = rowSums((sim - obs)^2),
        n_ge = rowSums(sim >= obs), n_le = rowSums(sim <= obs), n_perm = 100L
    )
    expect_equal(st$expected, rowMeans(sim))
    expect_equal(st$sd_null, apply(sim, 1, stats::sd))
    expect_equal(st$z, (obs - rowMeans(sim)) / apply(sim, 1, stats::sd))
    expect_equal(st$fold, obs / rowMeans(sim))
    expect_equal(st$p_enrich, (1 + rowSums(sim >= obs)) / 101)
    expect_equal(
        st$p_adj,
        stats::p.adjust(pmin(1, 2 * pmin(st$p_enrich, st$p_deplete)), "BH")
    )
})

test_that("smotifrs carries the same statistics function", {
    skip_if_not_installed("smotifrs", "0.3.0")
    theirs <- utils::getFromNamespace(".null_stats", "smotifrs")
    expect_identical(deparse(theirs), deparse(.null_stats))
    # and it is what both backends report: sample sd, same conventions
    set.seed(4)
    sg <- build_spatial_graph(cbind(x = runif(200), y = runif(200)),
        cell_types = sample(c("T", "B"), 200, TRUE),
        sample_id = "s1", method = "knn", k = 4
    )
    e <- motif_enrichment(sg, size = 3L, n_perm = 50L, backend = "rust")
    expect_equal(e$z, (e$observed - e$expected) / e$sd_null)
    expect_equal(e$fold, e$observed / e$expected)
})
