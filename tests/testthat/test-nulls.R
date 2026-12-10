# The two backends draw their permutations from different generators, so for a
# given seed their null draws differ; what must agree is the null itself. These
# tests compare the null statistics of the two backends in distribution, and
# each against the closed form where there is one. They also pin the rules for
# what a null does: it is run as asked or it is an error, in both backends.

.null_graph <- function(n = 300, k = 5, types = c("T", "B", "M"), seed = 3) {
    set.seed(seed)
    sg <- build_spatial_graph(
        cbind(x = runif(n), y = runif(n)),
        cell_types = sample(types, n, TRUE, prob = c(0.5, 0.3, 0.2)),
        sample_id = "s1", method = "knn", k = k
    )
    sg$nodes[, region_id := ifelse(x < 0.5, "left", "right")]
    sg
}

# Compare two results class by class. With n draws per backend the Monte Carlo
# error of a mean is sd * sqrt(1 / n) per backend; five combined standard
# errors is the bound used for the mean, and proportionate bounds for the rest.
.expect_same_null <- function(a, b, n_perm, info) {
    m <- merge(as.data.frame(a), as.data.frame(b), by = "motif_id", suffixes = c(".a", ".b"))
    expect_equal(nrow(m), nrow(a), info = info)
    expect_identical(m$observed.a, m$observed.b, info = info)
    se <- sqrt(m$sd_null.a^2 + m$sd_null.b^2) / sqrt(n_perm)
    expect_true(all(abs(m$expected.a - m$expected.b) <= 5 * se + 1e-9), info = info)
    varies <- m$sd_null.a > 0 | m$sd_null.b > 0
    expect_true(all(abs(m$sd_null.a / m$sd_null.b - 1)[varies] < 0.12), info = info)
    expect_true(all(abs(m$z.a - m$z.b)[varies] < 0.25), info = info)
    expect_identical(is.na(m$z.a), is.na(m$z.b), info = info)
    expect_true(all(abs(m$p_enrich.a - m$p_enrich.b) < 0.05), info = info)
    expect_true(all(abs(m$p_deplete.a - m$p_deplete.b) < 0.05), info = info)
}

test_that("the label null agrees across backends at sizes 2 and 3", {
    skip_if_not_installed("smotifrs")
    sg <- .null_graph()
    n_perm <- 4000L
    for (sz in 2:3) {
        a <- motif_enrichment(sg, size = sz, n_perm = n_perm, seed = 1L, backend = "rust")
        b <- motif_enrichment(sg, size = sz, n_perm = n_perm, seed = 1L, backend = "r")
        .expect_same_null(a, b, n_perm, info = paste("size", sz))
        expect_identical(attr(a, "null"), "label")
        expect_identical(attr(b, "null"), "label")
    }
})

test_that("the stratified null agrees across backends, with NA strata", {
    skip_if_not_installed("smotifrs")
    sg <- .null_graph(seed = 5)
    # a fifth of the cells have no stratum
    set.seed(9)
    sg$nodes[sample(.N, 60), region_id := NA]
    n_perm <- 4000L
    for (sz in 2:3) {
        a <- motif_enrichment(sg,
            size = sz, n_perm = n_perm, seed = 2L, backend = "rust",
            null = "stratified"
        )
        b <- motif_enrichment(sg,
            size = sz, n_perm = n_perm, seed = 2L, backend = "r",
            null = "stratified"
        )
        .expect_same_null(a, b, n_perm, info = paste("size", sz))
        expect_identical(attr(a, "null"), "stratified")
        expect_identical(attr(b, "null"), "stratified")
    }
})

test_that("both backends match the closed-form label null for edges", {
    # Under a label permutation an edge is A-A with probability
    # nA (nA - 1) / (n (n - 1)) and A-B with 2 nA nB / (n (n - 1)).
    sg <- .null_graph(seed = 7)
    n <- nrow(sg$nodes)
    n_edges <- nrow(sg$edges)
    size_of <- table(sg$nodes$cell_type)
    n_perm <- 4000L
    for (bk in c("r", "rust")) {
        if (bk == "rust") skip_if_not_installed("smotifrs")
        e <- motif_enrichment(sg, size = 2L, n_perm = n_perm, seed = 3L, backend = bk)
        pair <- do.call(rbind, e$color_tuple)
        na <- as.numeric(size_of[pair[, 1]])
        nb <- as.numeric(size_of[pair[, 2]])
        prob <- ifelse(pair[, 1] == pair[, 2], na * (na - 1), 2 * na * nb) / (n * (n - 1))
        expect_true(
            all(abs(e$expected - n_edges * prob) <= 5 * e$sd_null / sqrt(n_perm)),
            info = bk
        )
    }
})

test_that("a cell with an NA stratum keeps its label in both backends", {
    # Cells 1-6 form a ring and have no stratum; cells 7-12 are isolated and
    # share one. Every instance lies on the ring, so the null cannot vary.
    # (One backend used to shuffle NA cells as a stratum of their own.)
    ids <- sprintf("c%02d", 1:12)
    sg <- SpatialGraph(
        nodes = data.frame(
            cell_id = ids, x = 0, y = 0,
            cell_type = c("A", "B", "A", "B", "B", "A", rep(c("A", "B"), 3)),
            sample_id = "s", region_id = c(rep(NA, 6), rep("r", 6))
        ),
        edges = data.frame(source = ids[1:6], target = ids[c(2:6, 1)], sample_id = "s")
    )
    for (bk in c("r", "rust")) {
        if (bk == "rust") skip_if_not_installed("smotifrs")
        for (sz in 2:3) {
            e <- motif_enrichment(sg,
                size = sz, n_perm = 50L, seed = 1L, backend = bk,
                null = "stratified"
            )
            info <- paste(bk, sz)
            expect_equal(e$expected, e$observed, info = info)
            expect_true(all(e$sd_null == 0), info = info)
            expect_true(all(is.na(e$z)), info = info)
            expect_true(all(e$p_enrich == 1 & e$p_deplete == 1), info = info)
        }
    }
})

test_that("a null that cannot be run as asked is an error, in both backends", {
    sg <- .null_graph(n = 80)
    for (bk in c("r", "rust")) {
        if (bk == "rust") skip_if_not_installed("smotifrs")
        # strata with a null that would ignore them
        expect_error(
            motif_enrichment(sg, size = 3L, backend = bk, strata_column = "region_id"),
            "null = \"label\", which does not use it",
            info = bk
        )
        # stratified without usable strata
        expect_error(
            motif_enrichment(sg,
                size = 3L, backend = bk, null = "stratified", strata_column = "nope"
            ),
            "needs column 'nope'",
            info = bk
        )
        blank <- .null_graph(n = 80)
        blank$nodes[, region_id := NA_character_]
        expect_error(
            motif_enrichment(blank, size = 3L, backend = bk, null = "stratified"),
            "is NA throughout",
            info = bk
        )
    }
    skip_if_not_installed("smotifrs")
    expect_error(
        motif_enrichment(sg,
            size = 3L, backend = "rust", null = "conditional",
            strata_column = "region_id"
        ),
        "null = \"conditional\", which does not use it"
    )
    # the default strata column is region_id
    ok <- motif_enrichment(sg, size = 2L, n_perm = 20L, backend = "rust", null = "stratified")
    expect_identical(attr(ok, "null"), "stratified")
})

test_that("stratifying needs a column that exists", {
    sg <- build_spatial_graph(cbind(x = runif(40), y = runif(40)),
        cell_types = rep(c("T", "B"), 20), sample_id = "s1", method = "knn", k = 3
    )
    expect_error(
        motif_enrichment(sg, size = 3L, backend = "r", null = "stratified"),
        "region_id"
    )
})

test_that("the label null of the pure-R backend is calibrated on random labels", {
    # 30 graphs with labels assigned at random: every class is null, so about
    # 5% of one-sided p-values should fall at or below 0.05
    set.seed(8)
    p <- unlist(lapply(seq_len(30), function(i) {
        sg <- build_spatial_graph(cbind(x = runif(300), y = runif(300)),
            cell_types = sample(c("A", "B", "C"), 300, TRUE),
            sample_id = "s", method = "knn", k = 4
        )
        e <- motif_enrichment(sg, size = 3L, n_perm = 199L, seed = i, backend = "r")
        e$p_enrich[e$observed > 0]
    }))
    expect_gt(length(p), 400)
    expect_gt(mean(p <= 0.05), 0.03)
    expect_lt(mean(p <= 0.05), 0.07)
})

test_that("degenerate statistics are NA, not huge numbers", {
    # one cell type: the null cannot vary
    sg <- build_spatial_graph(cbind(x = runif(30), y = runif(30)),
        cell_types = rep("T", 30), sample_id = "s", method = "knn", k = 3
    )
    for (bk in c("r", "rust")) {
        if (bk == "rust") skip_if_not_installed("smotifrs")
        e <- motif_enrichment(sg, size = 3L, n_perm = 30L, backend = bk)
        expect_true(all(e$sd_null == 0), info = bk)
        expect_true(all(is.na(e$z)), info = bk)
        expect_equal(e$fold, rep(1, nrow(e)), info = bk)
    }
})
