# smotif 0.3.0

Review fixes. `motif_enrichment()` under `null = "label"` and
`null = "stratified"` gives the same observed counts, expected counts and
p-values as 0.2.0 for the same seed, in both backends. Needs
smotifrs >= 0.3.0 for the Rust backend.

## Removed

- The older enumeration API: `find_motifs()`, `test_motif_enrichment()`
  (and its `geometric_jitter` null), the `Motifs` class with its `print` and
  `plot` methods, and the igraph-based canonical forms. Its size-4 classes
  merged distinct colourings of paths and cycles. Use `motif_enrichment()`
  and `motif_instances()`.

## Rebuilt

- `compare_motifs()` is now a sample-level permutation test. Input is one
  count table per sample (a `motif_enrichment()` result) and a group label
  per sample; the statistic is the difference between two groups in mean
  within-sample frequency; p comes from relabelling the samples (exact
  enumeration when feasible). A group with fewer than 3 samples is an error.
  The previous version ran a chi-square on pooled instance counts, which
  rejected about 30% of true nulls, and ignored its `method` and `design`
  arguments.
- `associate_genes()` now compares, per cell type, the cells in a motif with
  cells of the same type outside it (Welch t-test on sparse sums, p on the
  log scale, BH across all tests). Input is a `motif_instances()` result.
  The previous version compared against all other cells of all types, so
  every cell type marker was a hit. Module scores, orbit-level tests and
  per-sample pooling are gone.

## Nulls

- A null is run as asked or the call is an error. `strata_column` with
  `null = "label"` used to run the stratified null silently and with
  `null = "conditional"` the two backends disagreed; both are now errors, as
  is a stratified null whose strata column is `NA` throughout.
- A cell whose stratum is `NA` keeps its label, in both backends.
- Arguments in `...` are refused by the pure-R backend instead of ignored.
- See the smotifrs NEWS for the conditional null (`cond_chains`,
  `cond_burnin`, `cond_thin`, `cond_tol`, `cond_drift`).

## Statistics

- One function computes mean, sd, z, fold, p-values and BH for both
  backends; `sd_null` is the sample standard deviation in both.
- `z` is `NA` when the null does not vary and `fold` is `NA` when the null
  mean is 0, instead of very large numbers.

## Other fixes

- `motif_instances()`: above `max_per_class` the instances returned are a
  uniform random sample (new argument `seed`) rather than the first ones in
  node order; true counts are in the new `"totals"` attribute.
- `build_spatial_graph()` builds edges within each sample; it used to ignore
  `sample_id` and could join cells of different samples.
- Seeded functions no longer change the caller's random number stream.
- The pure-R backend at size 3 enumerates with one hashed lookup instead of
  one per node (50,000 cells: 189 s to under 1 s for 20 permutations) and no
  longer goes through igraph.
- Suggests trimmed to what the package uses.

# smotif 0.2.0

- `motif_enrichment_stream()`: enrichment over an Arrow stream of edges, with
  labels passed as a lookup keyed by integer node id. The network's nodes are
  the stream's endpoints. Needs smotifrs >= 0.2.0.

# smotif 0.1.0

Initial version: `SpatialGraph` with parquet round-trip,
`build_spatial_graph()`, motif enumeration and enrichment testing.
