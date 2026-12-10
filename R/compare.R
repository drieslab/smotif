# compare_motifs(): do two groups of samples differ in how often a motif occurs?
#
# The unit of replication is the sample. Motif instances within one sample
# overlap -- a cell sits in many instances, and neighbouring instances share
# edges -- so they are nowhere near independent observations, and a test that
# pools instance counts and treats them as such (a chi-square on the pooled
# table, say) rejects far too often. Here each sample contributes one number
# per motif class, and the only thing permuted is which group a sample is in.

# Fewest samples a group may have. With fewer than three the permutation
# distribution has too few points to say anything, and there is no fallback.
.COMPARE_MIN_SAMPLES <- 3L

# Relabellings evaluated per matrix product, to bound memory at
# (classes x this) doubles.
.COMPARE_CHUNK <- 2000L

#' Compare motif frequencies between two groups of samples
#'
#' Tests, for each motif class, whether its frequency differs between two
#' groups of samples. The sample is the unit of replication: every sample
#' contributes one frequency per class, and the p-value comes from permuting
#' the group labels of the samples.
#'
#' @section Statistic:
#' Within a sample, the frequency of a class is its count divided by the total
#' number of motif instances of that size in the sample, which removes
#' differences in sample size and edge density. The statistic for a class is
#' the difference between the two groups in the mean of that frequency. Its
#' two-sided p-value is the fraction of relabellings of the samples (keeping
#' the group sizes) whose absolute difference is at least the observed one.
#' All relabellings are enumerated when there are at most `max_exact` of them,
#' which gives an exact p-value; otherwise `n_perm` random relabellings are
#' drawn and the "+1" rule is applied. p-values are adjusted across classes by
#' Benjamini-Hochberg.
#'
#' @section Sample sizes:
#' Each group needs at least 3 samples; fewer is an error, because no valid
#' test exists and pooling instances over samples is not one. Note what small
#' groups can deliver: the smallest two-sided p-value attainable is
#' `2 / choose(n, n1)`, which is 0.1 for 3 against 3 and 0.029 for 4 against
#' 4. Significance at 0.05 after adjustment across many classes needs more.
#'
#' @param results list with one element per sample: the [motif_enrichment()]
#'   result of that sample, or any `data.frame` with columns `motif_id` and
#'   `observed` (the count of each class in the sample). All must come from
#'   the same motif size. Classes absent from a sample count as 0 there.
#' @param group vector with one group label per element of `results`; exactly
#'   two distinct labels. The first label to appear is the reference group.
#' @param n_perm number of random relabellings, used only when exact
#'   enumeration is not possible.
#' @param seed integer seed for the random relabellings. The caller's random
#'   number stream is left untouched.
#' @param max_exact enumerate all relabellings when there are at most this
#'   many.
#' @returns a `data.table`, one row per motif class seen in any sample:
#'   `motif_id`, `mean_<group>` for the two groups (mean frequency), `diff`
#'   (second group minus first), `p` and `p_adj`, ordered by `p_adj`.
#'   `topology`, `size` and `color_tuple` are carried along when the inputs
#'   have them. Attributes: `groups`, `n_samples`, `n_relabellings` and
#'   `exact`.
#' @examples
#' # eight samples, the second four with twice as many T cells
#' one_sample <- function(seed, p_t) {
#'   set.seed(seed)
#'   sg <- build_spatial_graph(cbind(x = runif(150), y = runif(150)),
#'     cell_types = sample(c("T", "B"), 150, TRUE, prob = c(p_t, 1 - p_t)),
#'     sample_id = "s", method = "knn", k = 4
#'   )
#'   motif_enrichment(sg, size = 2L, n_perm = 1L, backend = "r")
#' }
#' res <- c(lapply(1:4, one_sample, p_t = 0.3), lapply(5:8, one_sample, p_t = 0.6))
#' compare_motifs(res, group = rep(c("ctrl", "treated"), each = 4))
#' @export
compare_motifs <- function(results,
                           group,
                           n_perm = 10000L,
                           seed = 1L,
                           max_exact = 10000L) {
  if (!is.list(results) || is.data.frame(results) || !length(results)) {
    stop("`results` must be a list with one count table per sample",
      call. = FALSE
    )
  }
  ok <- vapply(results, function(r) {
    is.data.frame(r) && all(c("motif_id", "observed") %in% names(r))
  }, logical(1L))
  if (!all(ok)) {
    stop("every element of `results` needs columns motif_id and observed",
      call. = FALSE
    )
  }
  n <- length(results)
  if (length(group) != n) {
    stop("`group` must have one label per element of `results`",
      call. = FALSE
    )
  }
  if (anyNA(group)) stop("`group` may not contain NA", call. = FALSE)
  group <- as.character(group)
  groups <- unique(group)
  if (length(groups) != 2L) {
    stop(sprintf(
      "compare_motifs() compares exactly two groups; got %d",
      length(groups)
    ), call. = FALSE)
  }
  size_per_group <- c(sum(group == groups[1L]), sum(group == groups[2L]))
  if (any(size_per_group < .COMPARE_MIN_SAMPLES)) {
    stop(sprintf(
      paste0(
        "each group needs at least %d samples for a sample-level test; ",
        "'%s' has %d and '%s' has %d. Instances within a sample are not ",
        "independent, so they cannot stand in for samples."
      ),
      .COMPARE_MIN_SAMPLES, groups[1L], size_per_group[1L],
      groups[2L], size_per_group[2L]
    ), call. = FALSE)
  }
  n_perm <- as.integer(n_perm)
  if (length(n_perm) != 1L || is.na(n_perm) || n_perm < 1L) {
    stop("n_perm must be a positive integer", call. = FALSE)
  }

  # classes x samples matrix of within-sample frequencies
  ids <- unique(unlist(lapply(results, function(r) as.character(r$motif_id))))
  freq <- vapply(results, function(r) {
    if (anyDuplicated(r$motif_id)) {
      stop("motif_id is duplicated within a sample", call. = FALSE)
    }
    total <- sum(r$observed)
    if (!is.finite(total) || total <= 0) {
      stop("a sample has no motif instances", call. = FALSE)
    }
    counts <- numeric(length(ids))
    counts[match(as.character(r$motif_id), ids)] <- r$observed
    counts / total
  }, numeric(length(ids)))
  freq <- matrix(freq, nrow = length(ids))

  # difference in group means as a weighted sum over samples: +1/n2 for a
  # sample in the second group, -1/n1 for one in the first
  n1 <- size_per_group[1L]
  n2 <- size_per_group[2L]
  diff_for <- function(in_first) {
    w <- matrix(1 / n2, nrow = n, ncol = ncol(in_first))
    w[cbind(as.vector(in_first), rep(seq_len(ncol(in_first)), each = n1))] <-
      -1 / n1
    freq %*% w
  }
  observed <- as.vector(diff_for(matrix(which(group == groups[1L]), ncol = 1L)))
  # relabellings that tie with the observed one must count as "at least as
  # extreme"; the slack, tiny against the class's own frequency, absorbs
  # rounding in the matrix product
  threshold <- abs(observed) - 1e-9 * rowMeans(freq)

  n_relabel <- choose(n, n1)
  exact <- n_relabel <= max_exact
  # each column lists the samples placed in the first group
  first_sets <- if (exact) {
    utils::combn(n, n1)
  } else {
    .with_seed(seed, replicate(n_perm, sample.int(n, n1)))
  }
  n_extreme <- numeric(length(ids))
  for (start in seq(1L, ncol(first_sets), by = .COMPARE_CHUNK)) {
    cols <- start:min(start + .COMPARE_CHUNK - 1L, ncol(first_sets))
    d <- diff_for(first_sets[, cols, drop = FALSE])
    n_extreme <- n_extreme + rowSums(abs(d) >= threshold)
  }
  # the enumeration contains the observed labelling; random draws do not, so
  # it is added by the +1 rule
  p <- if (exact) n_extreme / n_relabel else (1 + n_extreme) / (1 + n_perm)

  out <- data.table::data.table(motif_id = ids)
  described <- vapply(results, function(r) {
    all(c("topology", "size", "color_tuple") %in% names(r))
  }, logical(1L))
  if (all(described)) {
    info <- data.table::rbindlist(lapply(results, function(r) {
      data.table::as.data.table(r)[
        , c("motif_id", "topology", "size", "color_tuple"),
        with = FALSE
      ]
    }))
    info <- info[match(ids, info$motif_id)]
    data.table::set(out,
      j = c("topology", "size", "color_tuple"),
      value = list(info$topology, info$size, info$color_tuple)
    )
  }
  data.table::set(out,
    j = paste0("mean_", groups),
    value = list(
      rowMeans(freq[, group == groups[1L], drop = FALSE]),
      rowMeans(freq[, group == groups[2L], drop = FALSE])
    )
  )
  data.table::set(out, j = "diff", value = observed)
  data.table::set(out, j = "p", value = p)
  data.table::set(out, j = "p_adj", value = stats::p.adjust(p, method = "BH"))
  out <- out[order(out$p_adj, out$p, -abs(out$diff))]
  attr(out, "groups") <- groups
  attr(out, "n_samples") <- stats::setNames(size_per_group, groups)
  attr(out, "n_relabellings") <- if (exact) n_relabel else n_perm
  attr(out, "exact") <- exact
  out[]
}
