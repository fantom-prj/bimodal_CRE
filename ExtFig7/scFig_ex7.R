primary_folder <- '[primary_folder]'
path_extfig7_data <- paste0(primary_folder, 'ExtFig7/data/')
path_extfig7       <- paste0(primary_folder, 'ExtFig7/out/')
path_code          <- paste0(primary_folder, 'Data_and_code/')

library(ggplot2)
library(dplyr)
library(ggraph)
library(igraph)
library(patchwork)
library(ggforce)


#=====================
theme1=theme(  panel.background = element_rect(fill = "white", color = "white", linewidth = 0.25, linetype = "solid"),
               panel.grid.major = element_line(linewidth = 0.25, linetype = 'solid', color = "grey90"), 
               axis.text.x = element_text(color ="black"),
               axis.text.y = element_text(color ="black"),
               plot.title = element_text(hjust = 0.5,  color ="black", margin = margin(0.1,0.1,0.1,0.1, "cm")),
               plot.subtitle = element_text(color="black", hjust=0.5),
               text = element_text(size=6),
               strip.text = element_text(size=6),
               legend.background = element_rect(fill="white", color="black", size=0.25),
               legend.title = element_text(hjust=0.5),
               legend.text = element_text(lineheight = 0.6, margin = margin(l = 1, unit = "pt")),
               legend.key.size = unit(0.2, 'cm'),
               legend.margin = margin(0.02,0.02,0.02,0.02, "cm"),
               axis.line = element_line(linewidth = 0.25, colour = "black"),
               axis.ticks = element_line(linewidth = 0.25,colour = "black"),
               strip.background =element_rect(fill="grey90"),
               strip.text.x = element_text(margin = margin(0.02,0.02,0.02,0.02, "cm")),
               strip.text.y = element_text(margin = margin(0.02,0.02,0.02,0.02, "cm")),
               legend.key = element_blank(),
               legend.position = "right",
               legend.box.margin = margin(t=-10, r=0, b=0, l=-10),
               plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"))

#===============================================================================
# fig ex7a
significance_threshold <- 0.05
res_collapsed <- read.csv(paste0(path_extfig7_data, 'ep_enrichment_collapsed.csv'),
                          stringsAsFactors = FALSE)
# The enhancer TATA-box column is tested in every panel but never significant,
# so it is not drawn; FDR is still computed over all 30 tests per panel.
res_collapsed <- res_collapsed[res_collapsed$enhancer_feature != 'TATA_box', ]

feature_display <- c(Active = 'Active', Primed = 'Primed', Repressed = 'Repressed',
                     Bivalent = 'Bivalent', SE = 'SE', CGI = 'CGI', TATA_box = 'TATA box')
stratum_display <- c(all = 'All enhancers', transcribed = 'Transcribed enhancers',
                     non_transcribed = 'Non-transcribed enhancers')

min_pval <- min(res_collapsed$adjpvalue[res_collapsed$adjpvalue > 0], na.rm = TRUE)

res_plot <- res_collapsed %>%
  mutate(
    adjpvalue   = ifelse(adjpvalue == 0, min_pval / 2, adjpvalue),
    log10p      = -log10(adjpvalue),
    significant = adjpvalue <= significance_threshold & !is.na(adjpvalue),
    odds_ratio  = ifelse(!significant, NA_real_, odds_ratio),
    log10p      = ifelse(!significant, NA_real_, log10p),
    enhancer    = factor(feature_display[enhancer_feature],
                         levels = feature_display[c('Active', 'Primed', 'Repressed', 'SE', 'CGI')]),
    promoter    = factor(feature_display[promoter_feature],
                         levels = rev(feature_display[c('Active', 'Bivalent', 'SE', 'CGI', 'TATA_box')])),
    stratum     = factor(stratum_display[stratum], levels = stratum_display),
    cell_type   = factor(cell_type, levels = c('iPSC', 'NSC', 'Neuron'))
  )

ext_f7a <- ggplot(res_plot, aes(x = enhancer, y = promoter)) +
  # non-significant cells: a small grey dot, so every tested pair is visible
  geom_point(data = dplyr::filter(res_plot, !significant),
             shape = 16, size = 0.5, colour = 'grey60') +
  geom_point(data = dplyr::filter(res_plot, significant),
             aes(size = log10p, fill = odds_ratio, colour = significant),
             shape = 21, stroke = 0.5) +
  geom_text(aes(label = ifelse(significant, round(odds_ratio, 2), '')),
            size = 1.6, colour = 'black', fontface = 'bold',
            nudge_y = 0.35, vjust = 0) +
  scale_fill_gradient2(name = 'Odds ratio',
                       low = 'blue', mid = 'white', high = 'red',
                       midpoint = 1, na.value = 'grey92') +
  scale_colour_manual(name = 'Significant',
                      values = c('FALSE' = 'grey80', 'TRUE' = 'black'),
                      guide  = 'none') +
  scale_size_continuous(name = '-log10(adj. p)', range = c(1, 5)) +
  facet_grid(stratum ~ cell_type) +
  theme1 +
  theme(
    axis.text.x      = element_text(angle = 25, hjust = 1, vjust = 1),
    panel.grid.major = element_line(colour = 'grey92'),
    legend.key.size  = unit(0.25, 'cm')
  ) +
  labs(x = 'Enhancer feature', y = 'Promoter feature', title="Enrichment of chromatin feature between connected enhancer-promoter")

pdf(paste0(path_extfig7,"ext_f7a.ep_enrichment_collapsed2.pdf"), width = 6.3, height = 5.6)
print(ext_f7a)
dev.off()

#==========================
# fig ex7b

d <- readRDS(paste0(path_extfig7_data, 'tf_umap_dominance.rds'))

layout_all        <- d$layout_all
edge_direct       <- d$edge_direct
edge_indirect     <- d$edge_indirect
edge_combined     <- d$edge_combined
node_names        <- d$node_names
umap_fixed        <- d$umap_fixed
num_label_per_cat <- d$num_label_per_cat
dom_colours       <- d$dom_colours

# Labels: top num_label_per_cat TFs per dominance category by combined PageRank
tfs_to_label_all <- unlist(lapply(
  c('Direct-dominant', 'Indirect-dominant', 'Mixed'),
  function(cat) {
    idx <- which(layout_all$dominance == cat)
    if (length(idx) == 0) return(character(0))
    idx_top <- idx[order(layout_all$pr[idx], decreasing = TRUE)[
      seq_len(min(num_label_per_cat, length(idx)))]]
    node_names[idx_top]
  }
))


make_dom_panel <- function(layout, edge_df_panel, tfs_label, title_str) {
  edge_lims <- if (nrow(edge_df_panel) > 0)
    c(quantile(edge_df_panel$value, 0.1), quantile(edge_df_panel$value, 0.9))
  else c(0, 1)
  g_panel <- igraph::graph_from_data_frame(edge_df_panel,
                                           vertices = data.frame(name = node_names))
  lay <- ggraph::create_layout(g_panel, layout = umap_fixed[node_names, ])
  lay$pr        <- layout$pr
  lay$dominance <- layout$dominance
  ggraph(graph = lay) +
    geom_edge_diagonal(aes(width = value), color = 'grey75', alpha = 0.4) +
    scale_edge_width_continuous(range = c(0.01, 0.3), limits = edge_lims, guide = 'none') +
    geom_node_point(aes(size = pr, colour = dominance), alpha = 0.85) +
    geom_node_text(aes(label = name, filter = name %in% tfs_label),
                   size = 1.8, repel = TRUE) +
    scale_size_continuous(name = 'Reverse\nPageRank', range = c(0.5, 3)) +
    scale_colour_manual(name = 'Dominance category', values = dom_colours, drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(size = 2.5))) +
    theme_graph(background = 'white',  base_size = 6, base_family="Helvetica") +
    theme(legend.text  = element_text(size = 5),
          legend.title = element_text(size = 6),
          plot.title   = element_text(size = 7, face="plain"),
          plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm")) +
    labs(title = title_str)
}

p_panel_direct   <- make_dom_panel(layout_all, edge_direct,   tfs_to_label_all,
                                   'Direct edges only\n(TF -> promoter(TF))')
p_panel_indirect <- make_dom_panel(layout_all, edge_indirect, tfs_to_label_all,
                                   'Indirect edges only\n(TF -> enhancer -> promoter(TF))')
p_panel_combined <- make_dom_panel(layout_all, edge_combined, tfs_to_label_all,
                                   'Combined edges\n(stronger of direct/indirect per pair)')

ext_f7b <- (p_panel_direct | p_panel_indirect | p_panel_combined) +
  plot_layout(guides = 'collect') &
  theme(legend.position = 'bottom', legend.box = 'vertical')

pdf(paste0(path_extfig7,"ext_f7b.tf_umap_dominance2.pdf"), width = 7.2, height = 3.5)
print(ext_f7b)
dev.off()

#==========================
# fig ex7c
# Enhancer-centred subnetwork (TEAD4, chr17:29.04 Mb): regulating TFs (left),
# the enhancer (centre) and its target genes ordered by genomic position
# (right). The enhancer's accessibility (ATAC) and transcription (TSS) are
# modelled separately, and each edge attaches to the half that carries it.
# Edge colour is the sign of the coefficient, width its |estimate|; a yellow
# halo marks a TF-enhancer or enhancer-gene link absent from the network
# built without enhancer transcription. Strips show activity along
# pseudotime (20 metacell bins, min-max per row).

sn_edges    <- read.csv(paste0(path_extfig7_data, 'subnetwork_edges.csv'),    stringsAsFactors = FALSE)
sn_nodes    <- read.csv(paste0(path_extfig7_data, 'subnetwork_nodes.csv'),    stringsAsFactors = FALSE)
sn_activity <- read.csv(paste0(path_extfig7_data, 'subnetwork_activity.csv'), stringsAsFactors = FALSE)

sign_cols   <- c(positive = '#B2182B', negative = '#2166AC')
stage_cols  <- c(iPSC = '#66C2A5', NSC = '#FC8D62', Neuron = '#8DA0CB')
halo_col    <- '#F6C85F'
state_short <- c(Active_enhancer = 'active', Primed_enhancer = 'primed',
                 Repressed_enhancer = 'repressed', CTCF = 'CTCF')

# x layout (data units)
x_tf_strip  <- c(0, 1.8);   x_tf_label   <- 3.4;  x_tf_edge <- 3.5
x_enh       <- c(4.65, 5.95)
x_gene_edge <- 7.15;        x_gene_label <- 7.25; x_gene_strip <- c(10.65, 12.45)
n_bins      <- max(sn_activity$bin)

strip_rects <- function(act, x0, x1, y, h = 0.5) {
  w <- (x1 - x0) / n_bins
  data.frame(xmin = x0 + (act$bin - 1) * w, xmax = x0 + act$bin * w,
             ymin = y - h / 2, ymax = y + h / 2, value = act$value)
}

draw_subnetwork <- function(sn, title = NULL) {
  e  <- sn_edges[sn_edges$subnetwork == sn, ]
  nd <- sn_nodes[sn_nodes$subnetwork == sn, ]
  enh_row <- nd[nd$node_type == 'enhancer', ]
  enh <- enh_row$node

  genes <- nd[nd$node_type == 'gene', ]
  genes <- genes[order(genes$distance_kb), ]
  tfs   <- nd[nd$node_type == 'TF', ]
  # TFs with an accessibility edge on top (next to the ATAC half), then by strongest |estimate|
  tf_atac <- tfs$node %in% e$from[e$edge_type == 'TF_enhancer' & e$measurement == 'accessibility']
  tf_max  <- sapply(tfs$node, function(t) max(abs(e$estimate[e$from == t])))
  tfs     <- tfs[order(-tf_atac, -tf_max), ]

  n_rows  <- max(nrow(genes), nrow(tfs), 4)
  genes$y <- rev(seq(1, n_rows, length.out = nrow(genes) + 2)[-c(1, nrow(genes) + 2)])
  if (nrow(genes) >= 4) genes$y <- rev(seq(1, n_rows, length.out = nrow(genes)))
  y_mid <- (1 + n_rows) / 2
  tfs$y <- if (nrow(tfs) == 1) y_mid else
    rev(seq(y_mid - (nrow(tfs) - 1) * 0.6, y_mid + (nrow(tfs) - 1) * 0.6, length.out = nrow(tfs)))

  # enhancer box: ATAC half on top, TSS half below
  box_h <- 1.5
  enh_box <- data.frame(xmin = x_enh[1], xmax = x_enh[2],
                        ymin = c(y_mid, y_mid - box_h / 2), ymax = c(y_mid + box_h / 2, y_mid),
                        part = c('ATAC', 'TSS'))
  attach_y <- function(m) ifelse(m == 'accessibility', y_mid + box_h / 4, y_mid - box_h / 4)

  tf_e <- e[e$edge_type == 'TF_enhancer', ]
  tf_e$x <- x_tf_edge; tf_e$y <- tfs$y[match(tf_e$from, tfs$node)]
  tf_e$xend <- x_enh[1] - 0.06; tf_e$yend <- attach_y(tf_e$measurement)
  g_e <- e[e$edge_type == 'enhancer_gene', ]
  g_e$x <- x_enh[2] + 0.02; g_e$y <- attach_y(g_e$measurement)
  g_e$xend <- x_gene_edge; g_e$yend <- genes$y[match(g_e$to, genes$node)]
  ed <- rbind(tf_e, g_e)
  ed$w <- abs(ed$estimate)

  # activity strips
  act <- sn_activity[sn_activity$subnetwork == sn, ]
  strips <- rbind(
    do.call(rbind, lapply(seq_len(nrow(tfs)), function(i)
      strip_rects(act[act$node == tfs$node[i], ], x_tf_strip[1], x_tf_strip[2], tfs$y[i]))),
    do.call(rbind, lapply(seq_len(nrow(genes)), function(i)
      strip_rects(act[act$node == genes$node[i], ], x_gene_strip[1], x_gene_strip[2], genes$y[i]))),
    strip_rects(act[act$node == enh & act$track == 'accessibility', ], x_enh[1] - 0.1, x_enh[2] + 0.1, y_mid - box_h / 2 - 0.75),
    strip_rects(act[act$node == enh & act$track == 'transcription', ], x_enh[1] - 0.1, x_enh[2] + 0.1, y_mid - box_h / 2 - 1.5))
  enh_strip_lab <- data.frame(x = x_enh[2] + 0.18, y = y_mid - box_h / 2 - c(0.75, 1.5), lab = c('ATAC', 'TSS'))

  # stage bars above the strip columns
  st <- unique(act[, c('bin', 'stage')])
  y_top    <- max(genes$y) + 0.85
  y_top_tf <- max(tfs$y) + 0.85
  stage_bar <- function(x0, x1, y) {
    w <- (x1 - x0) / n_bins
    data.frame(xmin = x0 + (st$bin - 1) * w, xmax = x0 + st$bin * w,
               ymin = y - 0.16, ymax = y + 0.16, stage = st$stage)
  }
  bars <- rbind(stage_bar(x_tf_strip[1], x_tf_strip[2], y_top_tf),
                stage_bar(x_gene_strip[1], x_gene_strip[2], y_top))
  stage_lab <- do.call(rbind, lapply(list(list(x_tf_strip, y_top_tf), list(x_gene_strip, y_top)), function(z) {
    xr <- z[[1]]; w <- (xr[2] - xr[1]) / n_bins
    do.call(rbind, lapply(names(stage_cols), function(s) {
      b <- st$bin[st$stage == s]
      data.frame(x = xr[1] + (mean(range(b)) - 0.5) * w, y = z[[2]], lab = s)
    }))
  }))
  col_heads <- data.frame(x = c(mean(x_tf_strip), mean(x_gene_strip)),
                          y = c(y_top_tf, y_top) + 0.5,
                          lab = c('TF expression', 'Promoter activity'))

  genes$text <- paste0(genes$label, '  ', ifelse(genes$distance_kb > 0, '+', ''), genes$distance_kb, ' kb')
  enh_coord  <- strsplit(enh, '_')[[1]]
  enh_title  <- paste0(enh_coord[1], ':', sprintf('%.2f', as.numeric(enh_coord[2]) / 1e6), ' Mb')

  states <- sapply(c('iPSC', 'NSC', 'Neuron'), function(ct) {
    s <- state_short[enh_row[[paste0(ct, '_state')]]]
    s <- ifelse(is.na(s), 'unmarked', s)
    if (identical(enh_row[[paste0(ct, '_SE')]], 'Yes')) s <- paste0(s, ', SE')
    paste0(ct, ': ', s)
  })

  # stage bars use fixed fills, outside the activity fill scale
  stage_rects <- lapply(names(stage_cols), function(s)
    geom_rect(data = bars[bars$stage == s, ], aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = stage_cols[[s]], colour = NA))

  ggplot() +
    geom_diagonal(data = ed[ed$only_with_enhancer_tCRE, ],
                  aes(x = x, y = y, xend = xend, yend = yend),
                  linewidth = 1.9, colour = halo_col, strength = 0.6, lineend = 'round', show.legend = FALSE) +
    geom_diagonal(data = ed, aes(x = x, y = y, xend = xend, yend = yend, colour = sign, linewidth = w),
                  strength = 0.6, lineend = 'butt') +
    geom_point(data = ed, aes(x = xend, y = yend, colour = sign),
               shape = 17, size = 1.1, show.legend = FALSE) +
    geom_rect(data = enh_box, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = c('grey92', '#FFF3D6'), colour = 'black', linewidth = 0.3) +
    geom_text(data = enh_box, aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = part), size = 1.9) +
    annotate('text', x = mean(x_enh), y = y_mid + box_h / 2 + 0.45, label = enh_title,
             size = 2.1, fontface = 'bold') +
    annotate('text', x = mean(x_enh), y = y_mid - box_h / 2 - 2.1, label = paste(states, collapse = '\n'),
             size = 1.6, lineheight = 0.9, vjust = 1) +
    geom_rect(data = strips, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = value)) +
    geom_text(data = enh_strip_lab, aes(x = x, y = y, label = lab), size = 1.6, hjust = 0) +
    scale_fill_gradient(low = 'grey96', high = '#3F007D', limits = c(0, 1),
                        breaks = c(0, 1), labels = c('min', 'max'), name = 'Activity along\npseudotime') +
    stage_rects +
    geom_text(data = stage_lab, aes(x = x, y = y, label = lab), size = 1.3, colour = 'white', fontface = 'bold') +
    geom_text(data = col_heads, aes(x = x, y = y, label = lab), size = 1.8) +
    annotate('segment', x = 0.1, xend = 0.9, y = -1.9, yend = -1.9, colour = halo_col, linewidth = 1.9) +
    annotate('text', x = 1.05, y = -1.9, label = 'link found only when enhancer transcription is measured',
             size = 1.7, hjust = 0) +
    annotate('text', x = 0.1, y = -2.45, hjust = 0, size = 1.7,
             label = 'Each edge attaches to the enhancer measurement that carries it: ATAC (accessibility) or TSS (transcription).') +
    geom_text(data = tfs, aes(x = x_tf_label, y = y, label = label), size = 2.0, hjust = 1, fontface = 'bold') +
    geom_text(data = genes, aes(x = x_gene_label, y = y, label = text), size = 1.9, hjust = 0) +
    scale_colour_manual(values = sign_cols, breaks = c('positive', 'negative'), name = 'Coefficient') +
    scale_linewidth_continuous(range = c(0.25, 1.4), limits = c(0, 0.8), breaks = c(0.2, 0.4, 0.6),
                               name = '|estimate|') +
    coord_cartesian(clip = 'off') +
    labs(title = title) +
    guides(colour = guide_legend(order = 1, override.aes = list(linewidth = 0.8)),
           linewidth = guide_legend(order = 2), fill = guide_colourbar(order = 3, barwidth = unit(1.2, 'cm'))) +
    theme_void(base_size = 6) +
    theme(legend.position = 'bottom', legend.key.size = unit(0.25, 'cm'),
          legend.text = element_text(size = 5), legend.title = element_text(size = 5.5),
          plot.title = element_text(size = 7, hjust = 0.5, face = 'bold'),
          legend.box.margin = margin(t = 6),
          plot.margin = margin(4, 8, 4, 8))
}

ext_f7c <- draw_subnetwork('TEAD4_chr17', 'TEAD4 subnetwork (chr17)')
pdf(paste0(path_extfig7, "ext_f7c.subnetwork_TEAD4_chr17.pdf"), width = 4.3, height = 3.8)
print(ext_f7c)
dev.off()

#===============================================================================


