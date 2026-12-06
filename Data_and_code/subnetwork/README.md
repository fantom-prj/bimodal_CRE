# Enhancer-centred subnetwork

Regenerates the data behind ExtFig7c.

* `build_subnetwork_data.R` — for each enhancer in its control panel
  (currently the TEAD4-regulated enhancer chr17_29042324_29043352), extracts
  its neighbourhood in the filtered GRN: the TFs regulating it and the genes
  whose promoters it regulates (genes with an official symbol only). The
  enhancer's accessibility and transcription are modelled as separate
  measurements, so one edge is kept per link and measurement. Each
  TF-enhancer and enhancer-gene link is flagged when it is absent from the
  network built without enhancer transcription (filtered with the same
  thresholds). Also computes activity along pseudotime (20 equal-size bins of
  metacells, min-max per node): TF expression, enhancer accessibility and
  transcription, and promoter transcription (accessibility where the promoter
  has no transcription measurement).

Reads, via `../config.R`: `lasso_network_filtered.rds`,
`lasso_network_with_randomization_no_enhancer_tCRE.rds` and `dataset.rds`
(`primary_data_folder`), and the peak feature table
`all_aCRE.TSS.access.markalone_cuttag.tsv.gz` (`raw_data_folder`).

Writes `ExtFig7/data/subnetwork_edges.csv`, `subnetwork_nodes.csv` and
`subnetwork_activity.csv`.

Cross-check (current network): TEAD4_chr17 has 2 TFs (POU5F1, TEAD4), 8
target genes (RAB34, RPL23A, TLCD1, TRAF4, ERAL1, MYO18A, NUFIP2, TAOK1) and
3 links found only with enhancer transcription.
