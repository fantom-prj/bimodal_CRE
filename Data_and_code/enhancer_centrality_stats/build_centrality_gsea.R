#### Regeneration script: GSEA of enhancer centrality (ExtFig6d) ####
#
# Tests whether expressed (transcribed) enhancers and mediating enhancers
# (enhancers that are themselves TF targets) sit at the top of the two
# network-centrality rankings of all enhancers:
#   triplet_pairs           unique (TF, promoter) pairs bridged via the enhancer
#   cum_abs_estimate_total  cumulative |estimate| over all edges touching it
# 2 gene sets (expressed_TRUE, mediating_TRUE) x 2 rankings, for the
# `all_edges` analysis.
#
# Notes:
#   * mediating_TRUE x triplet_pairs is SKIPPED: non-mediating enhancers have
#     triplet_pairs = 0 by definition, so the test is trivially determined by
#     set membership (and fgsea takes ~10 min on the degenerate ranking). Its
#     row carries NES/pval/fdr = NA and meaningful = FALSE; BH is applied to
#     the 3 meaningful runs only.
#   * The published enrichment curves are NOT fgsea::plotEnrichment() output --
#     the running enrichment score is computed directly (a +1/n_hit step
#     at each set member, -1/(n_total - n_hit) elsewhere) and drawn in base
#     graphics. That running-sum vector is not a summary statistic, so it is
#     written out here, per gene set x axis, alongside the hit positions used
#     for the rug.
#   * set.seed(42) before the fgsea runs, for reproducibility of the
#     permutation-based null distribution.
#
# Input: Fig6/data/all_enhancers_stats.csv, placed there by
# copy_enhancer_stats.R (which documents its provenance).
#
# Outputs (into Fig6/data/):
#   gsea_results.csv              analysis, axis, gene_set, set_size, NES,
#                                 pval, meaningful, fdr
#   gsea_running_curves.csv       axis, gene_set, rank, es  (subsampled to
#                                 keep the file small -- see curve_points)
#   gsea_hit_positions.csv        axis, gene_set, rank  (rug positions)

rm(list = ls())
library(fgsea)

# ── CONTROL PANEL ─────────────────────────────────────────────────────────────
data_folder <- '../../Fig6/data'
out_folder  <- '../../Fig6/data'

analysis <- 'all_edges'

# Running-curve output is subsampled to this many points per panel; the curves
# are ~52k steps long and plot identically at this resolution. Hit positions
# (the rug) are written in full.
curve_points <- 4000
# ──────────────────────────────────────────────────────────────────────────────

dir.create(out_folder, showWarnings = FALSE, recursive = TRUE)

stats <- read.csv(file.path(data_folder, 'all_enhancers_stats.csv'),
                  stringsAsFactors = FALSE)
message('Enhancers: ', nrow(stats))

gene_sets <- list(
  expressed_TRUE = stats$enhancer[stats$is_expressed == TRUE],
  mediating_TRUE = stats$enhancer[stats$is_mediating == TRUE]
)
axes <- list(
  triplet_pairs          = setNames(stats$triplet_pairs,          stats$enhancer),
  cum_abs_estimate_total = setNames(stats$cum_abs_estimate_total, stats$enhancer)
)

set.seed(42)
all_res <- list()
for (axis_name in names(axes)) {
  ranked <- sort(axes[[axis_name]], decreasing = TRUE)
  for (gs_name in names(gene_sets)) {
    gs <- gene_sets[[gs_name]]
    is_trivial <- (axis_name == 'triplet_pairs' && gs_name == 'mediating_TRUE')
    message('  axis=', axis_name, ' set=', gs_name, ' (n=', length(gs), ')',
            if (is_trivial) ' [SKIPPED - trivial]' else '')

    if (length(gs) == 0 || is_trivial) {
      all_res[[paste(axis_name, gs_name, sep = '__')]] <- data.frame(
        analysis = analysis, axis = axis_name, gene_set = gs_name,
        set_size = length(gs), NES = NA_real_, pval = NA_real_,
        stringsAsFactors = FALSE)
      next
    }
    res <- fgsea(pathways = setNames(list(gs), gs_name), stats = ranked,
                 minSize = 1, maxSize = Inf, nPermSimple = 10000)
    all_res[[paste(axis_name, gs_name, sep = '__')]] <- data.frame(
      analysis = analysis, axis = axis_name, gene_set = gs_name,
      set_size = length(gs), NES = res$NES, pval = res$pval,
      stringsAsFactors = FALSE)
  }
}
gsea_df <- do.call(rbind, all_res)

gsea_df$meaningful <- !(gsea_df$axis == 'triplet_pairs' &
                          gsea_df$gene_set == 'mediating_TRUE') &
                      !is.na(gsea_df$pval)
gsea_df$fdr <- NA_real_
gsea_df$fdr[gsea_df$meaningful] <- p.adjust(gsea_df$pval[gsea_df$meaningful],
                                            method = 'BH')
gsea_df <- gsea_df[order(!gsea_df$meaningful, gsea_df$fdr, gsea_df$pval), ]

write.csv(gsea_df, file.path(out_folder, 'gsea_results.csv'), row.names = FALSE)
message('  Saved: gsea_results.csv (', nrow(gsea_df), ' runs)')

# Running enrichment score per (axis, gene set): a walk down the ranked
# enhancer list that steps up at each gene-set member and down otherwise,
# vectorised via cumsum(); the published curves plot this trajectory rather
# than a single enrichment-score summary.
curve_list <- list(); hit_list <- list()
for (axis_name in names(axes)) {
  ranked <- sort(axes[[axis_name]], decreasing = TRUE)
  for (gs_name in names(gene_sets)) {
    gs      <- gene_sets[[gs_name]]
    n_total <- length(ranked)
    in_set  <- names(ranked) %in% gs
    hits    <- which(in_set)
    n_hit   <- length(hits)
    if (n_hit == 0) next

    step_up   <- 1 / n_hit
    step_down <- 1 / (n_total - n_hit)
    es_vec    <- cumsum(ifelse(in_set, step_up, -step_down))

    keep <- unique(c(1L,
                     round(seq(1, n_total, length.out = min(curve_points, n_total))),
                     n_total))
    curve_list[[paste(axis_name, gs_name)]] <- data.frame(
      axis = axis_name, gene_set = gs_name, rank = keep, es = es_vec[keep])
    hit_list[[paste(axis_name, gs_name)]] <- data.frame(
      axis = axis_name, gene_set = gs_name, rank = hits)
  }
}
write.csv(do.call(rbind, curve_list), row.names = FALSE,
          file.path(out_folder, 'gsea_running_curves.csv'))
write.csv(do.call(rbind, hit_list), row.names = FALSE,
          file.path(out_folder, 'gsea_hit_positions.csv'))
message('  Saved: gsea_running_curves.csv, gsea_hit_positions.csv')
