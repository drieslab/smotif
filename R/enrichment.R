# motif_enrichment(): the enumerate-once / recount-many entry point.
#
# Prefers the Rust backend, which enumerates and tests in one call and never
# ships per-instance data back to R. Without it, a pure-R path covers sizes 2
# and 3 under the label and stratified nulls: canonical forms are hard-coded
# for the three topologies that exist at those sizes, and the permutation
# recount is tabulate() over integer class codes. Size 4 in pure R is not
# offered -- it is one to two orders of magnitude more instances, and the
# honest answer is to install the backend rather than to run something that
# will not finish.

#' Motif enrichment on a spatial graph
#'
#' Enumerates every connected induced subgraph of the requested size and tests
#' each colored motif class against a permutation null. Enumeration happens
#' once; each permutation is a relabel-and-count over the fixed instance set.
#'
#' A null is run exactly as asked, in either backend, or the call is an error:
#' nothing is switched silently.
#'
#' @param sg a [SpatialGraph()].
#' @param size motif size: 2, 3 or 4.
#' @param n_perm number of null draws.
#' @param seed integer seed. The caller's random number stream is left
#'   untouched.
#' @param null which null to test against. `"label"` shuffles labels over all
#'   nodes; `"stratified"` shuffles within `strata_column`; `"conditional"`
#'   holds the observed pairwise edge-type composition fixed, so a size-3 or
#'   size-4 motif that is still enriched is enriched *beyond* what its
#'   constituent pairs explain. See [smotifrs::motif_enrichment_rs()] for the
#'   sampler, its arguments and its diagnostics.
#' @param strata_column name of a column on `sg$nodes` to stratify by, for
#'   `null = "stratified"` only (default `region_id`); supplying it with
#'   another null is an error. A cell whose stratum is `NA` keeps its label in
#'   every draw, and a column that is `NA` throughout is an error.
#' @param anchored_on optional character vector of `cell_id`s; enumeration is
#'   restricted to subgraphs touching at least one of them.
#' @param backend `"auto"` (Rust when smotifrs is installed), `"rust"` or
#'   `"r"`. The pure-R backend covers sizes 2 and 3 under the label and
#'   stratified nulls. It gives the same observed counts as the Rust backend
#'   and a null that agrees in distribution; the two draw different
#'   permutations, so individual numbers differ for the same seed.
#' @param ... arguments for the Rust backend's conditional null (`cond_temp`,
#'   `cond_chains`, `cond_burnin`, `cond_thin`, `cond_tol`). The pure-R
#'   backend takes none.
#' @returns a `data.table`, one row per motif class: `motif_id`, `topology`,
#'   `size`, `color_tuple`, `observed`, `expected` (mean of the null counts),
#'   `sd_null` (their sample standard deviation), `z`, `fold`, `p_enrich`,
#'   `p_deplete` ("+1" permutation p-values) and `p_adj` (Benjamini-Hochberg
#'   across all classes on the two-sided p). `z` is `NA` when the null does not
#'   vary and `fold` is `NA` when the null mean is 0. Attributes: `n_instances`,
#'   `n_perm`, `null`, `backend`.
#' @examples
#' set.seed(1)
#' coords <- cbind(x = runif(60), y = runif(60))
#' sg <- build_spatial_graph(coords,
#'     cell_types = sample(c("T", "B"), 60, TRUE),
#'     sample_id = "s1", method = "knn", k = 4
#' )
#' motif_enrichment(sg, size = 3L, n_perm = 99L)
#' @export
motif_enrichment <- function(sg,
                             size = 3L,
                             n_perm = 1000L,
                             seed = 1L,
                             null = c("label", "stratified", "conditional"),
                             strata_column = NULL,
                             anchored_on = NULL,
                             backend = c("auto", "rust", "r"),
                             ...) {
  if (!inherits(sg, "SpatialGraph")) {
    stop("`sg` must be a SpatialGraph", call. = FALSE)
  }
  null <- match.arg(null)
  backend <- match.arg(backend)
  size <- as.integer(size)
  if (length(size) != 1L || is.na(size) || !size %in% 2:4) {
    stop("size must be 2, 3 or 4", call. = FALSE)
  }
  n_perm <- as.integer(n_perm)
  if (length(n_perm) != 1L || is.na(n_perm) || n_perm < 1L) {
    stop("n_perm must be a positive integer", call. = FALSE)
  }

  have_rs <- requireNamespace("smotifrs", quietly = TRUE)
  use_rust <- switch(backend,
    auto = have_rs,
    rust = TRUE,
    r = FALSE
  )
  if (backend == "rust" && !have_rs) {
    stop("backend = \"rust\" needs the smotifrs package", call. = FALSE)
  }
  if (!use_rust && size == 4L) {
    stop(
      "size 4 needs the smotifrs backend: it is one to two orders of ",
      "magnitude more instances than size 3, and the pure-R path would not ",
      "finish on a real dataset. Install smotifrs, or use size 2 or 3.",
      call. = FALSE
    )
  }
  if (!use_rust && null == "conditional") {
    stop(
      "the conditional null is implemented in the smotifrs backend only",
      call. = FALSE
    )
  }
  if (!use_rust && ...length()) {
    stop(
      "the pure-R backend takes no further arguments; got: ",
      paste(...names(), collapse = ", "),
      call. = FALSE
    )
  }

  nodes <- sg$nodes
  ids <- as.character(nodes$cell_id)
  from <- match(as.character(sg$edges$source), ids)
  to <- match(as.character(sg$edges$target), ids)
  ct <- factor(as.character(nodes$cell_type))
  strata <- .strata_for_null(nodes, null, strata_column)

  anchors <- NULL
  if (!is.null(anchored_on)) {
    anchors <- match(as.character(anchored_on), ids)
    if (anyNA(anchors)) {
      stop("anchored_on contains cell_ids not present in sg$nodes",
        call. = FALSE
      )
    }
  }

  if (use_rust) {
    out <- smotifrs::motif_enrichment_rs(
      from = from, to = to, cell_type = ct, n_nodes = length(ids),
      size = size, n_perm = n_perm, seed = seed, null = null,
      strata = strata, anchored_on = anchors, ...
    )
    attr(out, "backend") <- "rust"
    return(out)
  }
  .motif_enrichment_r(
    from = from, to = to, ct = ct, n_nodes = length(ids), size = size,
    n_perm = n_perm, seed = as.integer(seed), null = null, strata = strata,
    anchors = anchors
  )
}

# The strata the requested null uses: a factor for "stratified" (NA kept as
# NA, such a cell keeps its label), NULL otherwise. A null that would ignore a
# supplied strata_column is an error rather than a silent change of null.
.strata_for_null <- function(nodes, null, strata_column) {
  if (null != "stratified") {
    if (!is.null(strata_column)) {
      stop(sprintf(
        paste0(
          "strata_column = \"%s\" was supplied with null = \"%s\", which ",
          "does not use it. Use null = \"stratified\" to permute within ",
          "strata, or drop strata_column."
        ),
        strata_column, null
      ), call. = FALSE)
    }
    return(NULL)
  }
  scol <- strata_column %||% "region_id"
  if (!scol %in% names(nodes)) {
    stop(sprintf(
      "null = \"stratified\" needs column '%s' on sg$nodes", scol
    ), call. = FALSE)
  }
  strata <- factor(as.character(nodes[[scol]]))
  if (all(is.na(strata))) {
    stop(sprintf(
      "null = \"stratified\" needs strata, but column '%s' is NA throughout",
      scol
    ), call. = FALSE)
  }
  strata
}


# --- pure-R path, sizes 2 and 3 ------------------------------------------
#
# Class codes are integers throughout. At size 3 there are exactly two
# topologies and their canonical forms are simple enough to write down:
#   open   (wedge)   -> the centre is distinguished; ends are interchangeable
#   closed (triangle)-> all three positions interchangeable, so sort
# This mirrors what the Rust path derives from the automorphism group; the
# cross-backend test pins them together.

# One number per unordered node pair, for vectorized edge lookups.
.edge_key <- function(a, b, n) {
  pmin.int(a, b) * (n + 1) + pmax.int(a, b)
}

# An undirected edge list without self-loops or duplicates.
.simple_edges <- function(from, to, n) {
  lo <- pmin.int(from, to)
  hi <- pmax.int(from, to)
  keep <- lo != hi & !duplicated(.edge_key(lo, hi, n))
  list(a = lo[keep], b = hi[keep])
}

# Every connected induced 3-node subgraph of a simple graph: triangles as a
# 3 x n matrix of node indices, wedges as centre / end / end vectors.
#
# Each node's neighbours are paired with each other, all nodes at once. A pair
# that is itself an edge closes a triangle, otherwise it is a wedge centred on
# that node. The edge test is a single hashed lookup over all pairs, so the
# cost is linear in the number of pairs rather than (nodes x edges).
.enum_size3 <- function(edges, n) {
  centre <- c(edges$a, edges$b)
  nb <- c(edges$b, edges$a)
  o <- order(centre, nb)
  centre <- centre[o]
  nb <- nb[o]
  deg <- tabulate(centre, nbins = n)
  # pair the i-th neighbour of a node with each of its later neighbours
  n_later <- deg[centre] - sequence(deg)
  first <- rep.int(seq_along(centre), n_later)
  second <- first + sequence(n_later)
  cen <- centre[first]
  e1 <- nb[first]
  e2 <- nb[second]
  closed <- .edge_key(e1, e2, n) %in% .edge_key(edges$a, edges$b, n)
  # a triangle turns up once per corner; keep the copy centred on its
  # lowest-numbered node (neighbours are sorted, so e1 < e2)
  tri <- closed & cen < e1
  list(
    tri = rbind(cen[tri], e1[tri], e2[tri]),
    w_center = cen[!closed],
    w_e1 = e1[!closed],
    w_e2 = e2[!closed]
  )
}

.motif_enrichment_r <- function(from, to, ct, n_nodes, size, n_perm, seed,
                                null, strata, anchors) {
  K <- nlevels(ct)
  codes <- as.integer(ct)
  edges <- .simple_edges(from, to, n_nodes)

  if (size == 2L) {
    inst <- edges
    if (!is.null(anchors)) {
      keep <- inst$a %in% anchors | inst$b %in% anchors
      inst <- list(a = inst$a[keep], b = inst$b[keep])
    }
    nbins <- K * K
    tally <- function(cc) {
      lo <- pmin.int(cc[inst$a], cc[inst$b])
      hi <- pmax.int(cc[inst$a], cc[inst$b])
      tabulate((lo - 1L) * K + hi, nbins = nbins)
    }
    n_inst <- length(inst$a)
  } else {
    inst <- .enum_size3(edges, n_nodes)
    if (!is.null(anchors)) {
      kt <- inst$tri[1L, ] %in% anchors | inst$tri[2L, ] %in% anchors |
        inst$tri[3L, ] %in% anchors
      inst$tri <- inst$tri[, kt, drop = FALSE]
      kw <- inst$w_center %in% anchors | inst$w_e1 %in% anchors |
        inst$w_e2 %in% anchors
      inst$w_center <- inst$w_center[kw]
      inst$w_e1 <- inst$w_e1[kw]
      inst$w_e2 <- inst$w_e2[kw]
    }
    # closed block first, then open; both use a K^3 address space
    blk <- K * K * K
    nbins <- 2L * blk
    tri <- inst$tri
    tally <- function(cc) {
      out <- integer(nbins)
      if (ncol(tri)) {
        c1 <- cc[tri[1L, ]]
        c2 <- cc[tri[2L, ]]
        c3 <- cc[tri[3L, ]]
        lo <- pmin.int(c1, c2, c3)
        hi <- pmax.int(c1, c2, c3)
        md <- c1 + c2 + c3 - lo - hi
        out <- out + tabulate(
          (lo - 1L) * K * K + (md - 1L) * K + hi,
          nbins = nbins
        )
      }
      if (length(inst$w_center)) {
        cc_c <- cc[inst$w_center]
        a <- pmin.int(cc[inst$w_e1], cc[inst$w_e2])
        b <- pmax.int(cc[inst$w_e1], cc[inst$w_e2])
        out <- out + tabulate(
          blk + (cc_c - 1L) * K * K + (a - 1L) * K + b,
          nbins = nbins
        )
      }
      out
    }
    n_inst <- ncol(tri) + length(inst$w_center)
  }

  obs <- tally(codes)
  # split() leaves out cells whose stratum is NA, so they are never permuted
  grp <- if (is.null(strata)) NULL else split(seq_len(n_nodes), strata)
  sim <- .with_seed(seed, {
    sim <- matrix(0L, nrow = length(obs), ncol = n_perm)
    for (i in seq_len(n_perm)) {
      cc <- if (is.null(grp)) {
        codes[sample.int(n_nodes)]
      } else {
        z <- codes
        for (g in grp) if (length(g) > 1L) z[g] <- codes[sample(g)]
        z
      }
      sim[, i] <- tally(cc)
    }
    sim
  })

  keep <- which(obs > 0L | rowSums(sim) > 0L)
  obs <- as.numeric(obs[keep])
  sim <- sim[keep, , drop = FALSE]
  lv <- levels(ct)

  if (size == 2L) {
    lo <- ((keep - 1L) %/% K) + 1L
    hi <- keep - (lo - 1L) * K
    topo <- rep("edge", length(keep))
    cols <- cbind(lv[lo], lv[hi])
  } else {
    is_open <- keep > blk
    idx <- ifelse(is_open, keep - blk, keep) - 1L
    i1 <- idx %/% (K * K) + 1L
    i2 <- (idx %% (K * K)) %/% K + 1L
    i3 <- idx %% K + 1L
    topo <- ifelse(is_open, "open", "closed")
    cols <- cbind(lv[i1], lv[i2], lv[i3])
  }

  out <- data.table::data.table(
    motif_id = paste0(
      "size", size, "_", topo, "_",
      apply(cols, 1L, paste, collapse = "-")
    ),
    topology = topo,
    size = size,
    color_tuple = split(cols, row(cols)),
    observed = obs
  )
  names(out$color_tuple) <- NULL
  st <- .null_stats(
    observed = obs,
    sum_null = rowSums(sim),
    sumsq_dev = rowSums((sim - obs)^2),
    n_ge = rowSums(sim >= obs),
    n_le = rowSums(sim <= obs),
    n_perm = n_perm
  )
  data.table::set(out, j = names(st), value = st)
  data.table::setcolorder(out, c(
    "motif_id", "topology", "size", "color_tuple", "observed", "expected",
    "sd_null", "z", "fold", "p_enrich", "p_deplete", "p_adj"
  ))
  data.table::setorderv(out, c("p_adj", "z"), order = c(1L, -1L), na.last = TRUE)
  # double, not integer: instance counts pass 2^31 at size 4 on a
  # million-cell graph, and the Rust path returns a double too
  attr(out, "n_instances") <- as.numeric(n_inst)
  attr(out, "n_perm") <- n_perm
  attr(out, "null") <- null
  attr(out, "backend") <- "r"
  out[]
}


#' Cells making up occurrences of selected motif classes
#'
#' Pick the motifs worth looking at from [motif_enrichment()] first, then ask
#' where they are. Instances are returned for named classes only -- at size 4
#' the full instance set is tens of millions of rows on a real dataset, which
#' is why it is never returned by default.
#'
#' @param sg a [SpatialGraph()].
#' @param motif_ids character vector of `motif_id` values.
#' @param size motif size the ids came from.
#' @param max_per_class cap on the instances returned for each class, applied
#'   to every class separately; `Inf` for no cap. A class with more instances
#'   than the cap is represented by a uniform random sample of them, so a map
#'   of the result shows the motif wherever it occurs rather than where the
#'   enumeration happened to start.
#' @param seed integer seed for that sample. The caller's random number stream
#'   is left untouched.
#' @returns a `data.table` with `motif_id`, `instance`, `slot` (structural
#'   position within the motif) and `cell_id`, in long form. The attribute
#'   `"totals"` is a `data.table` with one row per requested class:
#'   `motif_id`, `n_total` (the true number of instances in the graph) and
#'   `n_returned`.
#' @examplesIf requireNamespace("smotifrs", quietly = TRUE)
#' set.seed(1)
#' sg <- build_spatial_graph(cbind(x = runif(50), y = runif(50)),
#'     cell_types = sample(c("T", "B"), 50, TRUE),
#'     sample_id = "s1", method = "knn", k = 4
#' )
#' e <- motif_enrichment(sg, size = 3L, n_perm = 49L)
#' inst <- motif_instances(sg, e$motif_id[1], size = 3L)
#' inst
#' attr(inst, "totals")
#' @export
motif_instances <- function(sg, motif_ids, size = 3L, max_per_class = 5000,
                            seed = 1L) {
  if (!inherits(sg, "SpatialGraph")) {
    stop("`sg` must be a SpatialGraph", call. = FALSE)
  }
  if (!requireNamespace("smotifrs", quietly = TRUE)) {
    stop(
      "motif_instances() needs the smotifrs backend; install it to use it",
      call. = FALSE
    )
  }
  ids <- as.character(sg$nodes$cell_id)
  rs <- smotifrs::motif_instances_rs(
    from = match(as.character(sg$edges$source), ids),
    to = match(as.character(sg$edges$target), ids),
    cell_type = factor(as.character(sg$nodes$cell_type)),
    motif_ids = motif_ids,
    n_nodes = length(ids),
    size = size,
    max_per_class = max_per_class,
    seed = seed
  )
  out <- data.table::data.table(
    motif_id = rs$motif_id,
    instance = rs$instance,
    slot = rs$slot,
    cell_id = ids[rs$node]
  )
  attr(out, "totals") <- attr(rs, "totals")
  out
}


#' Motif enrichment straight from a disk-backed edge store
#'
#' Runs enrichment against a GiottoDisk `parquetEdgeStore` without building the
#' graph in R. Useful when the network is large enough that materializing an
#' igraph is itself the expensive step.
#'
#' Node ids are already integers in that format, so no string hashing happens
#' on either side. Cell type labels are supplied aligned to the store's
#' sidecar order, which [smotifrs::edge_store_nodes()] returns.
#'
#' @param nodes_path,edges_path paths to the store's `nodes/` and `edges/`
#'   parquet files.
#' @param cell_type labels, one per node, in sidecar `int_id` order.
#' @param size,n_perm,seed passed through to the backend.
#' @param null `"label"` or `"conditional"`.
#' @param ... arguments for the backend's conditional null, see
#'   [smotifrs::motif_enrichment_edge_store()].
#' @returns a `data.table` in the same shape as [motif_enrichment()].
#' @export
motif_enrichment_store <- function(nodes_path,
                                   edges_path,
                                   cell_type,
                                   size = 3L,
                                   n_perm = 1000L,
                                   seed = 1L,
                                   null = c("label", "conditional"),
                                   ...) {
  if (!requireNamespace("smotifrs", quietly = TRUE)) {
    stop(
      "reading a disk-backed edge store needs the smotifrs backend",
      call. = FALSE
    )
  }
  smotifrs::motif_enrichment_edge_store(
    nodes_path = nodes_path, edges_path = edges_path,
    cell_type = cell_type, size = size, n_perm = n_perm,
    seed = seed, null = match.arg(null), ...
  )
}


#' Motif enrichment over a stream of edges
#'
#' Runs enrichment against edges pulled from an Arrow stream, so whatever
#' produced the stream decides the edge set -- a pending subset on a
#' disk-backed store is honoured without the store's files being read here.
#' The network's nodes are the stream's endpoints.
#'
#' Labels travel beside the stream as a lookup keyed by integer node id.
#' Mapping cell IDs to those integers is the caller's business; the lookup may
#' cover nodes the stream never reaches, but every endpoint needs a label.
#'
#' @param edges anything [nanoarrow::as_nanoarrow_array_stream()] accepts, with
#'   integer `from_id` and `to_id` columns. Read once.
#' @param int_ids integer node ids keying the label lookup, without duplicates.
#' @param cell_type labels, one per entry of `int_ids`.
#' @param size,n_perm,seed passed through to the backend.
#' @param null `"label"` or `"conditional"`.
#' @param ... arguments for the backend's conditional null, see
#'   [smotifrs::motif_enrichment_stream()].
#' @returns a `data.table` in the same shape as [motif_enrichment()].
#' @export
motif_enrichment_stream <- function(edges,
                                    int_ids,
                                    cell_type,
                                    size = 3L,
                                    n_perm = 1000L,
                                    seed = 1L,
                                    null = c("label", "conditional"),
                                    ...) {
  if (!requireNamespace("smotifrs", quietly = TRUE)) {
    stop("reading a stream of edges needs the smotifrs backend", call. = FALSE)
  }
  smotifrs::motif_enrichment_stream(
    edges = edges, int_ids = int_ids,
    cell_type = cell_type, size = size, n_perm = n_perm,
    seed = seed, null = match.arg(null), ...
  )
}


#' Node ids of a disk-backed edge store, in sidecar order
#'
#' The order [motif_enrichment_store()] expects `cell_type` in.
#'
#' @param nodes_path path to the store's `nodes/` parquet.
#' @returns a `data.table` with `node_id` and `int_id`.
#' @export
store_node_order <- function(nodes_path) {
  if (!requireNamespace("smotifrs", quietly = TRUE)) {
    stop("needs the smotifrs backend", call. = FALSE)
  }
  smotifrs::edge_store_nodes(nodes_path)
}
