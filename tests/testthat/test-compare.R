# compare_motifs() is a sample-level test: one frequency per class per sample,
# p from permuting which group a sample belongs to. Its predecessor pooled
# instance counts and ran a chi-square on them, which rejected about 30% of
# true nulls. The calibration test below is the guard against that returning.

# Per-sample count tables for `n` samples. Class probabilities vary between
# samples (Dirichlet noise), as they do between real samples; `shift` scales
# the first class in samples flagged by `shifted`.
.fake_samples <- function(n, shifted = rep(FALSE, n), shift = 1, n_class = 15L,
                          total = 20000L) {
    base <- seq(1, 3, length.out = n_class)
    lapply(seq_len(n), function(i) {
        prob <- stats::rgamma(n_class, shape = 40 * base)
        if (shifted[i]) prob[1] <- prob[1] * shift
        data.frame(
            motif_id = sprintf("size3_open_c%02d", seq_len(n_class)),
            observed = as.vector(stats::rmultinom(1, total, prob))
        )
    })
}

test_that("the result has the documented shape", {
    set.seed(1)
    res <- .fake_samples(8)
    grp <- rep(c("ctrl", "case"), each = 4)
    out <- compare_motifs(res, grp)
    expect_s3_class(out, "data.table")
    expect_identical(names(out), c("motif_id", "mean_ctrl", "mean_case", "diff", "p", "p_adj"))
    expect_equal(nrow(out), 15L)
    expect_equal(out$diff, out$mean_case - out$mean_ctrl)
    expect_true(all(out$p > 0 & out$p <= 1))
    expect_true(all(out$p_adj >= out$p))
    expect_false(is.unsorted(out$p_adj))
    expect_identical(attr(out, "groups"), c("ctrl", "case"))
    expect_true(attr(out, "exact"))
    expect_equal(attr(out, "n_relabellings"), choose(8, 4))
})

test_that("frequencies are normalised within each sample", {
    # the second group has ten times as many instances but the same shares
    a <- data.frame(motif_id = c("m1", "m2"), observed = c(30, 70))
    b <- data.frame(motif_id = c("m1", "m2"), observed = c(300, 700))
    out <- compare_motifs(list(a, a, a, b, b, b), rep(c("g1", "g2"), each = 3))
    expect_equal(out$diff, c(0, 0))
    expect_equal(out$p, c(1, 1))
    expect_equal(sort(out$mean_g1), c(0.3, 0.7))
})

test_that("exact p-values match a hand enumeration", {
    # one class, frequencies 1..6 (x 0.01); groups {1,2,3} vs {4,5,6} is the
    # most extreme of the 20 splits together with its mirror image: p = 2/20
    res <- lapply(1:6, function(i) {
        data.frame(motif_id = c("m", "rest"), observed = c(i, 100 - i))
    })
    out <- compare_motifs(res, rep(c("lo", "hi"), each = 3))
    expect_equal(out$p[out$motif_id == "m"], 2 / 20)
    expect_equal(out$diff[out$motif_id == "m"], 0.03)
    # a less extreme split: {1,2,4} vs {3,5,6}, |diff| = 7/300; the splits at
    # least as extreme are the 2 with 9/300 and the 2 with 7/300
    out <- compare_motifs(res[c(1, 2, 4, 3, 5, 6)], rep(c("lo", "hi"), each = 3))
    expect_equal(out$p[out$motif_id == "m"], 4 / 20)
})

test_that("classes absent from a sample count as zero", {
    a <- data.frame(motif_id = c("m1", "m2"), observed = c(50, 50))
    b <- data.frame(motif_id = "m1", observed = 100)
    out <- compare_motifs(list(a, a, a, b, b, b), rep(c("g1", "g2"), each = 3))
    expect_equal(out[out$motif_id == "m2", ]$mean_g2, 0)
    expect_equal(out[out$motif_id == "m2", ]$diff, -0.5)
})

test_that("fewer than three samples in a group is an error, not a fallback", {
    set.seed(2)
    res <- .fake_samples(5)
    expect_error(
        compare_motifs(res, c("a", "a", "b", "b", "b")),
        "each group needs at least 3 samples.*'a' has 2"
    )
    expect_error(compare_motifs(res[1:2], c("a", "b")), "at least 3 samples")
    expect_error(compare_motifs(res, rep("a", 5)), "exactly two groups")
    expect_error(compare_motifs(res, c("a", "a", "b", "b", "c")), "exactly two groups")
    expect_error(compare_motifs(res, c("a", "b")), "one label per element")
    expect_error(compare_motifs(list(data.frame(x = 1)), "a"), "motif_id and observed")
})

test_that("under the null about 5% of tests fall below 0.05", {
    # 150 null datasets of 6 + 6 samples, 15 classes each. Samples differ from
    # one another, but not systematically between groups.
    set.seed(3)
    grp <- rep(c("a", "b"), each = 6)
    p <- unlist(lapply(seq_len(150), function(i) compare_motifs(.fake_samples(12), grp)$p))
    expect_length(p, 150 * 15)
    expect_gt(mean(p < 0.05), 0.035)
    expect_lt(mean(p < 0.05), 0.065)
    # and nothing like the 30% of the pooled chi-square
    expect_lt(mean(p < 0.001), 0.005)
})

test_that("a real difference between groups is found", {
    set.seed(4)
    grp <- rep(c("a", "b"), each = 6)
    hits <- vapply(seq_len(40), function(i) {
        out <- compare_motifs(.fake_samples(12, shifted = grp == "b", shift = 2), grp)
        top <- out[1, ]
        top$motif_id == "size3_open_c01" && top$p_adj < 0.05 && top$diff > 0
    }, logical(1))
    expect_gt(mean(hits), 0.9)
})

test_that("large designs fall back to random relabellings with the +1 rule", {
    set.seed(5)
    res <- .fake_samples(20, shifted = rep(c(FALSE, TRUE), each = 10), shift = 2)
    grp <- rep(c("a", "b"), each = 10)
    before <- .Random.seed
    out <- compare_motifs(res, grp, n_perm = 999L, seed = 7L)
    expect_identical(.Random.seed, before)
    expect_false(attr(out, "exact"))
    expect_equal(attr(out, "n_relabellings"), 999L)
    expect_equal(min(out$p), 1 / 1000)
    expect_identical(out$motif_id[1], "size3_open_c01")
    expect_identical(out, compare_motifs(res, grp, n_perm = 999L, seed = 7L))
    # forcing enumeration off and on agree closely for a small design
    small <- .fake_samples(10)
    g10 <- rep(c("a", "b"), each = 5)
    ex <- compare_motifs(small, g10)
    mc <- compare_motifs(small, g10, n_perm = 20000L, max_exact = 0)
    m <- merge(ex, mc, by = "motif_id")
    expect_lt(max(abs(m$p.x - m$p.y)), 0.02)
})

test_that("motif_enrichment results are accepted and described", {
    set.seed(6)
    one <- function(p_t) {
        sg <- build_spatial_graph(cbind(x = runif(120), y = runif(120)),
            cell_types = sample(c("T", "B"), 120, TRUE, prob = c(p_t, 1 - p_t)),
            sample_id = "s", method = "knn", k = 4
        )
        motif_enrichment(sg, size = 3L, n_perm = 2L, backend = "r")
    }
    res <- c(lapply(rep(0.3, 4), one), lapply(rep(0.7, 4), one))
    out <- compare_motifs(res, rep(c("low_T", "high_T"), each = 4))
    expect_true(all(c("topology", "size", "color_tuple") %in% names(out)))
    ttt <- out[out$motif_id == "size3_open_T-T-T", ]
    expect_gt(ttt$diff, 0)
    expect_equal(ttt$p, 2 / choose(8, 4))
})
