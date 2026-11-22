# Per-enhancer centrality statistics

Supplies the per-enhancer centrality table and the GSEA tables behind
ExtFig6d.

Run in this order, from inside this folder:

1. `build_enhancer_stats.R` — for every enhancer in the filtered GRN
   (adjpvalue, dev_ratio, per-stratum |estimate| p90), computes two
   centrality axes — `triplet_pairs` (unique (TF, promoter) pairs bridged
   via the enhancer) and `cum_abs_estimate_total` (cumulative |estimate|
   over all edges touching it, in + out) — plus per-enhancer annotations and
   the first Pareto front on the two axes. Control panel `positive_only =
   FALSE` (the `all_edges` analysis, used by the figures); `TRUE` keeps
   activating edges only. Reads the lasso network and `dataset.rds` via
   `primary_data_folder`. Writes
   `[primary_data_folder]/10_enhancer_centrality/all_edges/all_enhancers_stats.csv`.
2. `copy_enhancer_stats.R` — performs no computation; copies
   `all_enhancers_stats.csv` into `Fig6/data/` so the panel scripts read one
   documented location.
3. `build_centrality_gsea.R` — GSEA of the two centrality rankings against
   the expressed-enhancer and mediating-enhancer sets (the
   `mediating_TRUE` x `triplet_pairs` run is skipped, since non-mediating
   enhancers have `triplet_pairs = 0` by definition, and BH covers the 3
   remaining runs). Also writes the running enrichment-score curves
   (subsampled to ~4000 points per panel) and the hit positions for the
   rug. Reads and writes `Fig6/data/`.

Columns used downstream: `enhancer`; `triplet_pairs`; `cum_abs_estimate_total`;
and the `is_expressed` (the enhancer has a tCRE measurement) / `is_mediating`
(on >= 1 complete TF -> enhancer -> promoter path) / `n_regulating_TFs` /
`n_regulated_genes` / `n_regulated_promoters` annotations.

Cross-check (published network): 53,236 enhancers in the `all_edges`
analysis, of which 9,452 expressed and 11,310 mediating. GSEA: all three
meaningful runs have p < 1e-50 (NES 1.04, 1.57 and 2.29).
