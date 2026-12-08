primary_folder <- '[primary_folder]'
path_fig6_data <- paste0(primary_folder, 'Fig6/data/')
path_fig6      <- paste0(primary_folder, 'Fig6/out/')
path_code      <- paste0(primary_folder, 'Data_and_code/')

library(ggplot2)
library(dplyr)
library(ggforce)
library(scales)
library(patchwork)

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
# fig 6a

category_table <- read.csv(paste0(path_fig6_data, 'sweep_category_table.csv'))

category_colours <- c(fully_uncoupled = '#4477AA',
                      intermediate    = '#CCBB44',
                      fully_coupled   = '#EE6677')
category_labels  <- c(fully_uncoupled = 'Fully uncoupled (Jaccard = 0)',
                      intermediate    = 'Intermediate (0 < Jaccard < 1)',
                      fully_coupled   = 'Fully coupled (Jaccard = 1)')

category_table1=category_table[which(category_table$theme == "TF_enhancer" & category_table$sweep=="estimate_percentile"),]
category_table1$category=factor(category_table1$category, levels=c("fully_uncoupled","intermediate","fully_coupled"))

f6a=ggplot(category_table1, aes(x = as.character(sweep_value), y=pct, fill=category)) +
  geom_bar(linewidth=0.25, alpha=1,  width=0.8,  color="black", stat="identity") + 
  scale_fill_manual(values=category_colours, labels=category_labels)+
  geom_text(aes(label=n),position = position_stack(vjust = 0.5), size=1.8,color="black")+
  labs(x="|estimate| percentile per stratum", y = "% of enhancers", title="Uncoupled TF contribution to enhancer transcription and accessibility") +
  theme1 +
  # centre the title on the whole panel: it is wider than the plotting area
  theme(plot.title.position = 'plot')
pdf(paste0(path_fig6,"f6a.stacked_TF_enhancer_estimate_pctl2.pdf"), width = 3.4, height = 2)
print(f6a)
dev.off()

#============================
# fig 6b

bin_df <- read.csv(paste0(path_fig6_data, 'distance_bin_with_tCRE.csv'))
bin_df$dist_bin <- factor(bin_df$dist_bin, levels = unique(bin_df$dist_bin))
bin_df$source_class <- factor(bin_df$source_class, levels = c("expressed enhancers","non-expressed enhancers"))

f6b <- ggplot(bin_df %>% dplyr::filter(n_enhancers >= 10),
              aes(x = dist_bin, y = y_mean,
                  colour = source_class, group = source_class)) +
  geom_line(linewidth = 0.4) +
  geom_point(aes(size = n_enhancers)) +
  scale_colour_manual(name = 'Enhancer type', labels = c("Transcribed","Non-transcribed"), values = c('darkorange','steelblue')) +
  scale_size_continuous(name = 'N enhancers', range = c(0.5, 2.5)) +
  scale_x_discrete(name = 'Enhancer-promoter distance bin (kb)') +
  scale_y_continuous(name = 'Mean elastic-net-selected edges per enhancer') +
  labs(title="Promoter connections per enhancer across EP distance") +
  theme1 + theme(axis.text.x = element_text(color ="black", angle=25, hjust=1, vjust=1))

pdf(paste0(path_fig6,"f6b.edges_per_enhancer_distance_bin2.pdf"), width = 3.4, height = 2)
print(f6b)
dev.off()

#============================
# fig 6c

triplets_tCRE <- read.csv(paste0(path_fig6_data, 'triplets_tCRE.csv'))

#### Inner ring: new-route vs shared ####

n_new    <- sum(triplets_tCRE$new_route)
n_shared <- sum(!triplets_tCRE$new_route)
n_total  <- nrow(triplets_tCRE)

message('Triplets: ', n_total, '  new route ', round(100 * n_new / n_total, 1),
        '%  shared ', round(100 * n_shared / n_total, 1), '%')

inner_df <- data.frame(
  label = c('New route\n(TSS only)', 'Shared with\nATAC network'),
  count = c(n_new, n_shared),
  frac  = c(n_new / n_total, n_shared / n_total)
)

#### Outer ring: top 10 TFs in new-route triplets ####

top_n_tfs     <- 10
tf_new_counts <- sort(table(triplets_tCRE$TF[triplets_tCRE$new_route]), decreasing = TRUE)
top_tfs       <- names(tf_new_counts)[seq_len(min(top_n_tfs, length(tf_new_counts)))]
n_top         <- as.integer(tf_new_counts[top_tfs])
n_other_new   <- n_new - sum(n_top)

# 'Remaining' matches the reference figure's own wording for the collapsed
# TF wedge (was 'Other TFs' in an earlier version of this panel).
outer_new_df <- data.frame(
  label    = c(top_tfs, 'Remaining'),
  count    = c(n_top, n_other_new),
  category = 'new_route'
)
outer_shared_df <- data.frame(
  label    = 'Shared with\nATAC network',
  count    = n_shared,
  category = 'shared'
)
outer_df      <- rbind(outer_new_df, outer_shared_df)
outer_df$frac <- outer_df$count / n_total

message('  Remaining: ', round(100 * n_other_new / n_new, 1), '% of new-route')

#### Colours ####

tf_colours    <- colorRampPalette(c('#08519c', '#6baed6'))(length(top_tfs) + 1)
outer_colours <- c(tf_colours, 'grey85')
names(outer_colours) <- c(top_tfs, 'Remaining', 'Shared with\nATAC network')
inner_colours <- c('New route\n(TSS only)'     = '#2171b5',
                   'Shared with\nATAC network' = 'grey85')
all_colours   <- c(inner_colours, outer_colours)

#### Arcs ####
# Angles start at the top and proceed clockwise -- see the IMPORTANT note
# below on ggforce::geom_arc_bar()'s actual angle convention, which this
# start/end formula is written against.

make_arc_df <- function(fracs, labels, r0, r1) {
  end_ang   <- pi/2 - cumsum(fracs) * 2 * pi
  start_ang <- c(pi/2, head(end_ang, -1))
  data.frame(
    x0 = 0, y0 = 0, r0 = r0, r = r1,
    start = start_ang, end = end_ang,
    mid   = (start_ang + end_ang) / 2,
    label = labels, frac = fracs,
    stringsAsFactors = FALSE
  )
}

# Grown from the earlier 1.5/2.4/2.6/3.5 now that 'Remaining' no longer
# needs its own far-side callout (see below) -- that freed up the panel's
# left side, which was previously reserved for 'Remaining''s label, so the
# donut itself can be larger within the same saved canvas.
r_inner_in <- 1.9; r_inner_out <- 3.0
r_outer_in <- 3.2; r_outer_out <- 4.3

arc_inner <- make_arc_df(inner_df$frac, inner_df$label, r_inner_in, r_inner_out)
arc_outer <- make_arc_df(outer_df$frac, outer_df$label, r_outer_in, r_outer_out)

#### Leader-line callouts for the top-10 TFs + 'Remaining' ####
# One label per new-route wedge (the 'Shared with ATAC network' wedge is
# not labelled here -- its share is already stated by the centre label
# below, since the two inner-ring slices are complementary).
callout_df <- arc_outer[arc_outer$label != 'Shared with\nATAC network', ]
callout_df$pct_of_newroute <- round(100 * (outer_df$count[match(callout_df$label, outer_df$label)] / n_new), 1)
callout_df$callout_label   <- paste0(callout_df$label, ' ', callout_df$pct_of_newroute, '%')


callout_df$anchor_angle <- ifelse(callout_df$label == 'Remaining',
                                  callout_df$end + 0.2, callout_df$mid)

callout_df$anchor_x <- (r_outer_out + 0.05) * sin(callout_df$anchor_angle)
callout_df$anchor_y <- (r_outer_out + 0.05) * cos(callout_df$anchor_angle)


callout_df$sort_key <- ifelse(callout_df$label == 'Remaining', -Inf, callout_df$anchor_y)
callout_df <- callout_df[order(callout_df$sort_key, decreasing = TRUE), ]
n_callout <- nrow(callout_df)
row_top   <- r_outer_out + 3.0
row_step  <- 0.62
gap_before_remaining <- 5
row_offset <- (seq_len(n_callout) - 1) * row_step +
  ifelse(callout_df$label == 'Remaining', gap_before_remaining, 0)
callout_df$label_x <- r_outer_out + 1.4
callout_df$label_y <- row_top - row_offset
callout_df$label_hjust <- 0


callout_df$text_colour <- ifelse(callout_df$label == 'Remaining', '#2171b5',
                                 unname(outer_colours[callout_df$label]))

#### Centre label: new-route share of ALL triplets ####

centre_label <- paste0('TSS only\n', round(100 * n_new / n_total, 1), '%')

f6c <- ggplot() +
  ggforce::geom_arc_bar(data = arc_inner,
                        aes(x0 = x0, y0 = y0, r0 = r0, r = r,
                            start = start, end = end, fill = label),
                        colour = 'white', linewidth = 0.5) +
  ggforce::geom_arc_bar(data = arc_outer,
                        aes(x0 = x0, y0 = y0, r0 = r0, r = r,
                            start = start, end = end, fill = label),
                        colour = 'white', linewidth = 0.3) +
  annotate('text', x = 0, y = 0, label = centre_label,
           size = 2.4, fontface = 'bold',
           colour = '#2171b5', lineheight = 0.9) +
  geom_segment(data = callout_df,
               aes(x = anchor_x, y = anchor_y, xend = label_x, yend = label_y),
               colour = 'grey50', linewidth = 0.25) +
  geom_text(data = callout_df,
            aes(x = label_x, y = label_y, label = callout_label, hjust = label_hjust),
            colour = callout_df$text_colour, size = 1.9,
            vjust = 0.5) +
  scale_fill_manual(values = all_colours) +
  coord_fixed(clip = 'off') +
  xlim(-(r_outer_out + 0.3), r_outer_out + 5.8) +
  ylim(-(r_outer_out + 0.5), r_outer_out + 3.2) +
  theme_void() +
  theme(legend.position = 'none',
        plot.margin = margin(5, 5, 5, 5))

pdf(paste0(path_fig6,"f6c.new_route_donut.pdf"), width = 3.66, height = 3.4)
print(f6c)
dev.off()

#===============================================================================

#============================
# fig 6d
# GSEA curves, stacked vertically to match the height of 6c.

gsea_df <- read.csv(paste0(path_fig6_data, 'gsea_results.csv'), stringsAsFactors = FALSE)
curves  <- read.csv(paste0(path_fig6_data, 'gsea_running_curves.csv'), stringsAsFactors = FALSE)
hits_df <- read.csv(paste0(path_fig6_data, 'gsea_hit_positions.csv'), stringsAsFactors = FALSE)

axis_labels  <- c(triplet_pairs = 'Rank (triplet-pair count)',
                  cum_abs_estimate_total = 'Rank (cumulative |estimate|)')
panel_labels <- c(expressed_TRUE = 'Transcribed enhancers',
                  mediating_TRUE = 'Mediating enhancers')
plot_sets <- c('expressed_TRUE', 'mediating_TRUE')
axes_names <- c('triplet_pairs', 'cum_abs_estimate_total')

make_gsea_cell <- function(axis_name, gs_name) {
  
  row <- gsea_df[gsea_df$axis == axis_name & gsea_df$gene_set == gs_name, ]
  fdr_label <- if (nrow(row) == 0) {
    'FDR=NA'
  } else if (!row$meaningful) {
    'FDR=N/A (trivial)'
  } else if (!is.na(row$fdr)) {
    paste0('FDR=', scientific(signif(row$fdr, 2)))
  } else 'FDR=NA'
  nes_label <- if (nrow(row) > 0 && !is.na(row$NES))
    paste0('NES=', round(row$NES, 2)) else ''
  annotation_colour <- if (nrow(row) > 0 && !is.na(row$fdr) && row$fdr < 0.05)
    'red3' else 'grey30'
  
  cv <- curves[curves$axis == axis_name & curves$gene_set == gs_name, ]
  hp <- hits_df[hits_df$axis == axis_name & hits_df$gene_set == gs_name, ]
  
  if (nrow(cv) == 0) return(patchwork::plot_spacer())
  
  col_curve <- if (nrow(row) > 0 && !is.na(row$NES) && row$NES > 0) '#B2182B' else '#2166AC'
  ylim_range <- range(cv$es)
  if (diff(ylim_range) < 0.01) ylim_range <- c(-0.05, 0.05)
  rug_y <- ylim_range[1] - 0.05 * diff(ylim_range)
  
  p <- ggplot(cv, aes(x = rank, y = es)) +
    geom_hline(yintercept = 0, colour = 'grey60', linetype = 'dashed', linewidth = 0.2) +
    geom_line(colour = col_curve, linewidth = 0.3) +
    { if (nrow(hp) > 0)
      geom_segment(data = hp, aes(x = rank, xend = rank, y = rug_y, yend = ylim_range[1]),
                   colour = col_curve, linewidth = 0.2, inherit.aes = FALSE) } +
    annotate('text', x = -Inf, y = Inf, label = paste(nes_label, fdr_label, sep = '  '),
             hjust = -0.05, vjust = 1.4, size = 1.8, colour = annotation_colour) +
    scale_y_continuous(name = 'Enrichment score',
                       limits = c(rug_y, ylim_range[2] * 1.05)) +
    scale_x_continuous(name = axis_labels[axis_name]) +
    ggtitle(panel_labels[gs_name]) +
    theme1 + theme(axis.text.x = element_text(color ="black", angle=25, hjust=1, vjust=1))
}

cells <- lapply(axes_names, function(axis_name)
  lapply(plot_sets, function(gs_name) make_gsea_cell(axis_name, gs_name)))

f6d <- (cells[[1]][[1]] / cells[[2]][[1]] / cells[[2]][[2]])

pdf(paste0(path_fig6,"f6d.gsea_enrichment_plots.pdf"), width = 3.3, height = 3.4)
print(f6d)
dev.off()


#==========================
# fig 6e
# Enhancer-centred subnetwork (TEAD4, chr17:29.04 Mb): regulating TFs (left),
# the enhancer (centre) and its target genes ordered by genomic position
# (right). The enhancer's accessibility (ATAC) and transcription (TSS) are
# modelled separately, and each edge attaches to the half that carries it.
# Edge colour is the sign of the coefficient, width its |estimate|; a yellow
# halo marks a TF-enhancer or enhancer-gene link absent from the network
# built without enhancer transcription. Strips show activity along
# pseudotime (20 metacell bins, min-max per row).

sn_edges    <- read.csv(paste0(path_fig6_data, 'subnetwork_edges.csv'),    stringsAsFactors = FALSE)
sn_nodes    <- read.csv(paste0(path_fig6_data, 'subnetwork_nodes.csv'),    stringsAsFactors = FALSE)
sn_activity <- read.csv(paste0(path_fig6_data, 'subnetwork_activity.csv'), stringsAsFactors = FALSE)

sign_cols   <- c(positive = '#B2182B', negative = '#2166AC')
stage_cols  <- c(iPSC = '#66C2A5', NSC = '#FC8D62', Neuron = '#8DA0CB')
halo_col    <- '#F6C85F'
state_short <- c(Active_enhancer = 'active', Primed_enhancer = 'primed',
                 Repressed_enhancer = 'repressed', CTCF = 'CTCF')

# x layout (data units)
x_tf_strip  <- c(0, 2.2);   x_tf_label   <- 3.4;  x_tf_edge <- 3.5
x_enh       <- c(4.65, 5.95)
x_gene_edge <- 7.15;        x_gene_label <- 7.25; x_gene_strip <- c(9.0, 11.2)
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
    annotate('segment', x = 0.1, xend = 0.9, y = -0.5, yend = -0.5, colour = halo_col, linewidth = 1.9) +
    annotate('text', x = 1.05, y = -0.5, label = 'link found only when enhancer transcription is measured',
             size = 1.7, hjust = 0) +
    annotate('text', x = 0.1, y = -1.05, hjust = 0, size = 1.7,
             label = 'Each edge attaches to the enhancer measurement that carries it: ATAC (accessibility) or TSS (transcription).') +
    geom_text(data = tfs, aes(x = x_tf_label, y = y, label = label), size = 2.0, hjust = 1, fontface = 'bold') +
    geom_text(data = genes, aes(x = x_gene_label, y = y, label = text), size = 1.9, hjust = 0) +
    scale_colour_manual(values = sign_cols, breaks = c('positive', 'negative'), name = 'Coefficient') +
    scale_linewidth_continuous(range = c(0.25, 1.4), limits = c(0, 0.8), breaks = c(0.2, 0.4, 0.6),
                               name = '|estimate|') +
    coord_cartesian(clip = 'off') +
    labs(title = title) +
    guides(colour = guide_legend(order = 1, override.aes = list(linewidth = 0.8)),
           linewidth = guide_legend(order = 2),
           fill = guide_colourbar(order = 3, barwidth = unit(0.3, 'cm'), barheight = unit(1.2, 'cm'))) +
    theme_void(base_size = 6) +
    theme(legend.position = 'right', legend.key.size = unit(0.25, 'cm'),
          legend.text = element_text(size = 5), legend.title = element_text(size = 5.5),
          plot.title = element_text(size = 7, hjust = 0.5, face = 'bold'),
          legend.box.margin = margin(l = 6),
          plot.margin = margin(4, 8, 4, 8))
}

# Full figure width, legends on the right.
f6e <- draw_subnetwork('TEAD4_chr17', 'TEAD4 subnetwork (chr17)')
pdf(paste0(path_fig6, "f6e.subnetwork_TEAD4_chr17.pdf"), width = 7.0, height = 3.1)
print(f6e)
dev.off()


#===============================================================================
