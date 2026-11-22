# Enhancer-promoter epigenomic feature enrichment (collapsed)

Regenerates the promoter-collapsed odds-ratio/p-value enrichment table used
by ExtFig7a.

* `build_ep_enrichment_data.R` — tests whether epigenomic features of an
  enhancer and of the promoter(s) it regulates in the GRN co-occur more or
  less often than expected, separately in each cell type (iPSC, NSC, Neuron),
  with both sides taken from the same cell type. Enhancer features: chromatin
  state Active / Primed / Repressed, super-enhancer, CpG island, TATA box.
  Promoter features: chromatin state Active / Bivalent, super-enhancer, CpG
  island, TATA box. Repeated over all enhancer-promoter edges, edges from
  transcribed enhancers and edges from non-transcribed enhancers, giving a
  3 x 3 (stratum x cell type) lattice of 6 x 5 tests, FDR-corrected within
  each panel.

Reads the filtered network `lasso_network_filtered.rds` (via
`primary_data_folder`) and the peak feature table
`all_aCRE.TSS.access.markalone_cuttag.tsv.gz` (via `raw_data_folder` — see
`../config.R`).

Writes `ExtFig7/data/ep_enrichment_collapsed.csv` (270 rows = 3 strata x 3
cell types x 6 x 5).

Cross-check (current network): 49,107 enhancer-promoter pairs (31,178
enhancers, 16,318 promoters); transcribed stratum 12,546 pairs (5,865
enhancers), non-transcribed stratum 36,561 pairs (25,313 enhancers).
