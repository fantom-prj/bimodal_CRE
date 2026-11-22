#### Regeneration script: enhancer-promoter epigenomic feature enrichment ####
#
# Feeds: ExtFig7/scFig_ex7.R (panel a)
#
# Tests whether epigenomic features of an enhancer and of the promoter(s) it
# regulates in the GRN co-occur more or less often than expected, separately
# in each cell type (iPSC, NSC, Neuron). Within a cell type, enhancer and
# promoter features are taken from that same cell type:
#   enhancer features: chromatin state Active / Primed / Repressed,
#                      super-enhancer (SE), CpG island (CGI), TATA box
#   promoter features: chromatin state Active / Bivalent, SE, CGI, TATA box
# CGI and TATA box are sequence features, identical across cell types. The
# chromatin states are per-cell-type calls (one state per peak and cell type);
# a peak whose call in a cell type is a different state (e.g. a promoter
# called an active enhancer in that cell type) counts as 'No' for the tested
# state.
#
# Promoter-collapsed test: each promoter is one observation. Its enhancer
# feature is 'Yes' when every enhancer linking to it carries the feature; its
# promoter feature is its own call. The resulting 2x2 table is tested with a
# chi-squared test and summarised by its odds ratio. A combination where
# either feature takes a single value across the promoters cannot be tested
# and is reported with NA odds ratio and p-value.
#
# Repeated over 3 strata of enhancer-promoter edges: all edges, edges from
# transcribed enhancers, and edges from non-transcribed enhancers (the tCRE
# column of the peak feature table). FDR (BH) is applied within each
# cell type x stratum panel (30 tests).
#
# Reads (see ../config.R to set these paths):
#   [primary_data_folder]/5_lasso_models/lasso_network_filtered.rds
#   [raw_data_folder]/all_aCRE.TSS.access.markalone_cuttag.tsv.gz
#     (peak feature table: chromatin states and SE per cell type, CGI, TATA
#      box, tCRE)
#
# Writes: ../../ExtFig7/data/ep_enrichment_collapsed.csv
#   columns: cell_type, stratum, enhancer_feature, promoter_feature,
#            n_promoters, odds_ratio, pvalue, adjpvalue

rm(list = ls())

# ── CONTROL PANEL ─────────────────────────────────────────────────────────────
source('../config.R')  # defines primary_data_folder, raw_data_folder

network_file              <- file.path(primary_data_folder, '5_lasso_models/lasso_network_filtered.rds')
peak_characteristics_file <- file.path(raw_data_folder, 'all_aCRE.TSS.access.markalone_cuttag.tsv.gz')
out_dir                   <- '../../ExtFig7/data'

cell_types          <- c('iPSC', 'NSC', 'Neuron')
enhancer_features   <- c('Active', 'Primed', 'Repressed', 'SE', 'CGI', 'TATA_box')
promoter_features   <- c('Active', 'Bivalent', 'SE', 'CGI', 'TATA_box')
cell_type_invariant <- c('CGI', 'TATA_box')
# ──────────────────────────────────────────────────────────────────────────────

# column of the peak feature table holding a feature in a cell type
feature_column <- function(feature, cell_type) {
  if (feature %in% cell_type_invariant) feature else paste0(cell_type, '.', feature)
}

message('Loading network...')
n  <- readRDS(network_file)
ep <- unique(n[n$link_type == 'Enhancer_promoter', c('source', 'target')])
message('  Enhancer-promoter pairs: ', nrow(ep))

message('Loading peak feature table...')
# tab-separated, with spaces inside some fields
peak_data <- read.table(peak_characteristics_file, header = TRUE, sep = '\t',
                        quote = '', comment.char = '', stringsAsFactors = FALSE)
peak_data$peakID <- gsub('-', '_', peak_data$peakID)
stopifnot(all(c(ep$source, ep$target) %in% peak_data$peakID))
feature_cols <- unique(c(outer(c(enhancer_features, promoter_features), cell_types,
                               Vectorize(feature_column))))
stopifnot(all(feature_cols %in% colnames(peak_data)))

transcribed <- tolower(peak_data$tCRE[match(ep$source, peak_data$peakID)]) == 'yes'
strata <- list(
  all             = ep,
  transcribed     = ep[transcribed, ],
  non_transcribed = ep[!transcribed, ]
)
for (s in names(strata))
  message('  ', s, ': ', nrow(strata[[s]]), ' pairs, ',
          length(unique(strata[[s]]$source)), ' enhancers, ',
          length(unique(strata[[s]]$target)), ' promoters')

test_pair <- function(enh_yes, prom_yes) {
  if (length(unique(enh_yes)) < 2 || length(unique(prom_yes)) < 2)
    return(c(odds_ratio = NA_real_, pvalue = NA_real_))
  tab <- table(factor(enh_yes, c(FALSE, TRUE)), factor(prom_yes, c(FALSE, TRUE)))
  c(odds_ratio = tab[2, 2] * tab[1, 1] / (tab[2, 1] * tab[1, 2]),
    pvalue     = suppressWarnings(chisq.test(tab)$p.value))
}

message('Running enrichment tests...')
res <- list()
for (s in names(strata)) {
  cur <- strata[[s]]
  for (ct in cell_types) {
    panel <- list()
    for (fe in enhancer_features) {
      enh_yes  <- peak_data[[feature_column(fe, ct)]][match(cur$source, peak_data$peakID)] == 'Yes'
      # promoter-collapsed: 'Yes' when every enhancer of the promoter has the feature
      enh_coll <- tapply(enh_yes, cur$target, all)
      for (fp in promoter_features) {
        prom_yes <- peak_data[[feature_column(fp, ct)]][match(names(enh_coll), peak_data$peakID)] == 'Yes'
        r <- test_pair(enh_coll, prom_yes)
        panel[[length(panel) + 1]] <- data.frame(
          cell_type = ct, stratum = s,
          enhancer_feature = fe, promoter_feature = fp,
          n_promoters = length(enh_coll),
          odds_ratio = r[['odds_ratio']], pvalue = r[['pvalue']],
          stringsAsFactors = FALSE)
      }
    }
    panel <- do.call(rbind, panel)
    panel$adjpvalue <- p.adjust(panel$pvalue, method = 'fdr')
    res[[length(res) + 1]] <- panel
  }
}
res <- do.call(rbind, res)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(res, row.names = FALSE, file.path(out_dir, 'ep_enrichment_collapsed.csv'))
message('Saved: ', file.path(out_dir, 'ep_enrichment_collapsed.csv'), ' (', nrow(res), ' rows)')
