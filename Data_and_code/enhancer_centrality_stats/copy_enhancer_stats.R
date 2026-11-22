#### Regeneration script: per-enhancer centrality statistics (provenance) ####
#
# Supplies the per-enhancer centrality table read by build_centrality_gsea.R
# (ExtFig6d).
#
# This script performs no computation. Its input is produced in
# primary_data_folder by build_enhancer_stats.R (positive_only = FALSE, i.e.
# the `all_edges` analysis; per-stratum |estimate| p90 filter applied). Run
# that first; this script copies the file into Fig6/data/ so the downstream
# scripts read one documented location.
#
# `all_enhancers_stats.csv` columns used downstream:
#   enhancer                 peak id
#   triplet_pairs            centrality axis 1: unique (TF, promoter) pairs
#                            bridged via this enhancer
#   cum_abs_estimate_total   centrality axis 2: cumulative |estimate| over all
#                            edges touching the enhancer (in + out)
#   is_expressed, is_mediating, n_regulating_TFs, n_regulated_genes,
#   n_regulated_promoters    per-enhancer annotations
# 53,236 enhancers in the all_edges analysis.
#
# Output (into Fig6/data/):
#   all_enhancers_stats.csv

rm(list = ls())

# ── CONTROL PANEL ─────────────────────────────────────────────────────────────
source('../config.R')  # defines primary_data_folder

analysis <- 'all_edges'   # 'all_edges' or 'positive_only'; the panels use all_edges

centrality_folder <- file.path(primary_data_folder, '10_enhancer_centrality')
stats_file        <- file.path(centrality_folder, analysis, 'all_enhancers_stats.csv')

out_folder <- '../../Fig6/data'
# ──────────────────────────────────────────────────────────────────────────────

dir.create(out_folder, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(stats_file)) stop('Missing input: ', stats_file)
file.copy(stats_file, file.path(out_folder, basename(stats_file)), overwrite = TRUE)
message('Copied: ', basename(stats_file))

stats <- read.csv(file.path(out_folder, 'all_enhancers_stats.csv'),
                  stringsAsFactors = FALSE)
message('Enhancers in ', analysis, ': ', format(nrow(stats), big.mark = ','))
message('  expressed: ', sum(stats$is_expressed),
        '  mediating: ', sum(stats$is_mediating))
message('Done.')
