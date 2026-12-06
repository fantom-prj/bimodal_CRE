#### Regeneration script: enhancer-centred subnetwork ####
#
# Feeds: ExtFig7/scFig_ex7.R (panel c)
#
# Extracts, for each enhancer listed in the control panel, its neighbourhood
# in the filtered GRN: the TFs regulating it and the genes whose promoters it
# regulates. Each edge is flagged by whether it also exists in the network
# built without enhancer transcription (lasso_network_with_randomization_
# no_enhancer_tCRE.rds, filtered with the same thresholds), i.e. whether the
# link is only found when enhancer transcription is measured.
#
# The network fits the enhancer's accessibility and transcription as separate
# measurements, so a TF -> enhancer or enhancer -> gene link can be carried by
# either or both; one edge is kept per link and measurement (for a gene with
# several promoters, the strongest |estimate|). The flag is set per link
# (TF-enhancer or enhancer-gene pair): TRUE when the pair is absent from the
# network without enhancer transcription.
#
# Activity along differentiation: metacells (in pseudotime order) are split
# into n_bins equal-size bins; for each node the mean normalised value per
# bin is rescaled to 0-1. TFs: RNA expression. Enhancer: accessibility and
# transcription. Genes: transcription at the promoter carrying the strongest
# edge (accessibility when the promoter has no transcription measurement).
# Each bin is labelled with its majority stage (iPSC / NSC / Neuron).
#
# Reads (see ../config.R):
#   [primary_data_folder]/5_lasso_models/lasso_network_filtered.rds
#   [primary_data_folder]/5_lasso_models/lasso_network_with_randomization_no_enhancer_tCRE.rds
#   [primary_data_folder]/4_preparing_dataset/dataset.rds
#   [raw_data_folder]/all_aCRE.TSS.access.markalone_cuttag.tsv.gz
#   ../network_loading/network_thresholds.txt
#
# Writes (into ExtFig7/data/):
#   subnetwork_edges.csv     subnetwork, from, to, edge_type, measurement,
#                            sign, estimate, only_with_enhancer_tCRE
#   subnetwork_nodes.csv     subnetwork, node, node_type, label, promoter,
#                            distance_kb, plus the enhancer's per-stage state,
#                            SE, accessibility and transcription calls
#   subnetwork_activity.csv  subnetwork, node, track, bin, stage, value

rm(list = ls())

# ── CONTROL PANEL ─────────────────────────────────────────────────────────────
source('../config.R')  # defines primary_data_folder, raw_data_folder

network_file   <- file.path(primary_data_folder, '5_lasso_models/lasso_network_filtered.rds')
no_tcre_file   <- file.path(primary_data_folder, '5_lasso_models/lasso_network_with_randomization_no_enhancer_tCRE.rds')
dataset_file   <- file.path(primary_data_folder, '4_preparing_dataset/dataset.rds')
peak_file      <- file.path(raw_data_folder, 'all_aCRE.TSS.access.markalone_cuttag.tsv.gz')
thresholds_file <- '../network_loading/network_thresholds.txt'
out_dir        <- '../../ExtFig7/data'

# enhancer(s) to extract, named by subnetwork
subnetworks <- c(
  TEAD4_chr17 = 'chr17_29042324_29043352'
)
# keep only target genes with an official symbol (drops unannotated
# promoters and FANTOM6 ONTG / bare Ensembl identifiers)
known_genes_only <- TRUE
n_bins <- 20
# ──────────────────────────────────────────────────────────────────────────────

source('../network_loading/load_and_filter_network.R')
thresholds <- read_thresholds(thresholds_file)

message('Loading networks...')
net     <- readRDS(network_file)
net_no  <- filter_network(readRDS(no_tcre_file), thresholds)
dataset <- readRDS(dataset_file)
peaks   <- read.table(peak_file, header = TRUE, sep = '\t', quote = '',
                      comment.char = '', stringsAsFactors = FALSE)
peaks$peakID <- gsub('-', '_', peaks$peakID)

# majority stage per pseudotime bin, from the metacell names
stage_of <- function(metacell) {
  ifelse(grepl('^iPS_', metacell), 'iPSC',
         ifelse(grepl('^neuron_(immature|mature)', metacell), 'Neuron', 'NSC'))
}
bin_id     <- cut(seq_len(ncol(dataset)), n_bins, labels = FALSE)
bin_stage  <- tapply(stage_of(colnames(dataset)), bin_id,
                     function(s) names(which.max(table(s))))

binned_activity <- function(row) {
  v <- tapply(dataset[row, ], bin_id, mean)
  if (diff(range(v)) == 0) return(rep(0, n_bins))
  (v - min(v)) / diff(range(v))
}

peak_mid <- function(id) {
  x <- as.numeric(strsplit(id, '_')[[1]][2:3]); mean(x)
}

measurement_label <- c(aCRE = 'accessibility', tCRE = 'transcription')

# one edge per enhancer measurement, keeping the strongest |estimate|
edge_rows <- function(x, sn, from, to, edge_type, mt_col, only) {
  do.call(rbind, lapply(split(x, x[[mt_col]]), function(y) {
    best <- y[which.max(abs(y$estimate)), ]
    data.frame(subnetwork = sn, from = from, to = to, edge_type = edge_type,
               measurement = measurement_label[[best[[mt_col]]]],
               sign = ifelse(best$estimate > 0, 'positive', 'negative'),
               estimate = best$estimate, only_with_enhancer_tCRE = only)
  }))
}

edges <- list(); nodes <- list(); activity <- list()

for (sn in names(subnetworks)) {
  enh <- subnetworks[[sn]]
  message(sn, ': ', enh)

  # ── TF -> enhancer ──
  tf_in    <- net[net$link_type == 'TF_peak' & net$target == enh, ]
  tf_in_no <- net_no[net_no$link_type == 'TF_peak' & net_no$target == enh, ]
  for (tf in unique(tf_in$source)) {
    x <- tf_in[tf_in$source == tf, ]
    edges[[length(edges) + 1]] <- edge_rows(x, sn, tf, enh, 'TF_enhancer',
                                            'target_measurement_type',
                                            !(tf %in% tf_in_no$source))
    nodes[[length(nodes) + 1]] <- data.frame(
      subnetwork = sn, node = tf, node_type = 'TF', label = tf,
      promoter = NA, distance_kb = NA)
    activity[[length(activity) + 1]] <- data.frame(
      subnetwork = sn, node = tf, track = 'expression', bin = seq_len(n_bins),
      stage = bin_stage, value = binned_activity(paste0(tf, '_Expression')))
  }

  # ── enhancer -> gene ──
  ep    <- net[net$link_type == 'Enhancer_promoter' & net$source == enh, ]
  if (known_genes_only)
    ep <- ep[!is.na(ep$target_gene) & !grepl('^(ONTG|ENSG)', ep$target_gene), ]
  ep_no <- net_no[net_no$link_type == 'Enhancer_promoter' & net_no$source == enh, ]
  # with known_genes_only = FALSE, unannotated promoters are kept as their own node, named by peak
  ep$gene    <- ifelse(is.na(ep$target_gene), ep$target, ep$target_gene)
  ep_no$gene <- ifelse(is.na(ep_no$target_gene), ep_no$target, ep_no$target_gene)
  for (g in unique(ep$gene)) {
    x <- ep[ep$gene == g, ]
    best <- x[which.max(abs(x$estimate)), ]
    edges[[length(edges) + 1]] <- edge_rows(x, sn, enh, g, 'enhancer_gene',
                                            'source_measurement_type',
                                            !(g %in% ep_no$gene))
    nodes[[length(nodes) + 1]] <- data.frame(
      subnetwork = sn, node = g, node_type = 'gene',
      label = ifelse(is.na(best$target_gene), 'unannotated', g),
      promoter = best$target,
      distance_kb = round((peak_mid(best$target) - peak_mid(enh)) / 1000))
    row   <- paste0(best$target, '_tCRE')
    track <- 'transcription'
    if (!(row %in% rownames(dataset))) { row <- paste0(best$target, '_aCRE'); track <- 'accessibility' }
    activity[[length(activity) + 1]] <- data.frame(
      subnetwork = sn, node = g, track = track, bin = seq_len(n_bins),
      stage = bin_stage, value = binned_activity(row))
  }

  # ── the enhancer itself ──
  p <- peaks[peaks$peakID == enh, ]
  nodes[[length(nodes) + 1]] <- data.frame(
    subnetwork = sn, node = enh, node_type = 'enhancer',
    label = sub('^(chr[^_]+)_([0-9]+)_.*$', '\\1:\\2', enh),
    promoter = NA, distance_kb = 0)
  for (tr in c('accessibility', 'transcription')) {
    row <- paste0(enh, ifelse(tr == 'accessibility', '_aCRE', '_tCRE'))
    activity[[length(activity) + 1]] <- data.frame(
      subnetwork = sn, node = enh, track = tr, bin = seq_len(n_bins),
      stage = bin_stage, value = binned_activity(row))
  }
  annot <- data.frame(subnetwork = sn, enhancer = enh)
  for (ct in c('iPSC', 'NSC', 'Neuron')) {
    annot[[paste0(ct, '_state')]]       <- p[[paste0(ct, '_CT')]]
    annot[[paste0(ct, '_SE')]]          <- p[[paste0(ct, '.SE')]]
    annot[[paste0(ct, '_accessible')]]  <- p[[paste0(ct, '_a')]]
    annot[[paste0(ct, '_transcribed')]] <- p[[paste0(ct, '_t')]]
  }
  nodes[[length(nodes)]] <- cbind(nodes[[length(nodes)]], annot[, -(1:2)])
}

edges    <- do.call(rbind, edges)
nodes    <- do.call(dplyr::bind_rows, nodes)
activity <- do.call(rbind, activity)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(edges,    file.path(out_dir, 'subnetwork_edges.csv'),    row.names = FALSE)
write.csv(nodes,    file.path(out_dir, 'subnetwork_nodes.csv'),    row.names = FALSE)
write.csv(activity, file.path(out_dir, 'subnetwork_activity.csv'), row.names = FALSE)
for (sn in names(subnetworks))
  message('  ', sn, ': ', length(unique(edges$from[edges$subnetwork == sn & edges$edge_type == 'TF_enhancer'])), ' TFs, ',
          length(unique(edges$to[edges$subnetwork == sn & edges$edge_type == 'enhancer_gene'])), ' genes, ',
          nrow(unique(edges[edges$subnetwork == sn & edges$only_with_enhancer_tCRE, c('from', 'to')])),
          ' links only with enhancer tCRE')
message('Saved subnetwork_{edges,nodes,activity}.csv')
