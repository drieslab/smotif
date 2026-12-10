# Small synthetic SpatialGraph fixture.
# Layout:
#   region "r1": cells a,b,c,d at the corners of a unit square
#   region "r2": cells e,f,g,h offset by (10,10), same square shape
# Each region is fully connected internally; one cross-region edge (d <-> e)
# lets us verify that subset_region drops cross-region edges.
fixture_small <- function() {
  nodes <- data.frame(
    cell_id   = c("a","b","c","d","e","f","g","h"),
    x         = c(0, 1, 0, 1, 10, 11, 10, 11),
    y         = c(0, 0, 1, 1, 10, 10, 11, 11),
    cell_type = c("T","B","T","B","T","B","T","B"),
    sample_id = c(rep("s1", 4), rep("s2", 4)),
    region_id = c(rep("r1", 4), rep("r2", 4)),
    stringsAsFactors = FALSE
  )
  edges <- data.frame(
    source   = c("a","a","a","b","b","c","e","e","e","f","f","g","d"),
    target   = c("b","c","d","c","d","d","f","g","h","g","h","h","e"),
    distance = c(1, 1, sqrt(2), sqrt(2), 1, 1,
                 1, 1, sqrt(2), sqrt(2), 1, 1, sqrt(200)),
    sample_id = c(rep("s1", 6), rep("s2", 6), "s1"),
    stringsAsFactors = FALSE
  )
  list(nodes = nodes, edges = edges)
}

# Random scattered cells in the unit square, useful for kNN/Delaunay/radius
# tests. Seeded so failures are reproducible.
fixture_random <- function(N = 50L, seed = 1L) {
  set.seed(seed)
  data.frame(
    cell_id   = paste0("c", seq_len(N)),
    x         = runif(N),
    y         = runif(N),
    cell_type = sample(c("T","B","M"), N, replace = TRUE),
    sample_id = "s1",
    stringsAsFactors = FALSE
  )
}
