primary_folder <- '[primary_folder]'
path_fig6_data <- paste0(primary_folder, 'Fig6/data/')
path_fig6      <- paste0(primary_folder, 'Fig6/out/')
path_code      <- paste0(primary_folder, 'Data_and_code/')

library(ggplot2)
library(dplyr)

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
# fig ex6a

category_table <- read.csv(paste0(path_fig6_data, 'sweep_category_table.csv'))
category_colours <- c(fully_uncoupled = '#4477AA',
                      intermediate    = '#CCBB44',
                      fully_coupled   = '#EE6677')
category_labels  <- c(fully_uncoupled = 'Fully uncoupled (Jaccard = 0)',
                      intermediate    = 'Intermediate (0 < Jaccard < 1)',
                      fully_coupled   = 'Fully coupled (Jaccard = 1)')

category_table1=category_table[which(category_table$theme == "TF_enhancer" & category_table$sweep %in% c("adjpvalue_threshold","dev_ratio_threshold")),]
category_table1$category=factor(category_table1$category, levels=c("fully_uncoupled","intermediate","fully_coupled"))

ext_f6a=ggplot(category_table1, aes(x = as.character(sweep_value), y=pct, fill=category)) +
  facet_wrap(~sweep, ncol=2, scales="free")+
  geom_bar(linewidth=0.25, alpha=1,  width=0.8,  color="black", stat="identity") + 
  scale_fill_manual(values=category_colours, labels=category_labels)+
  geom_text(aes(label=n),position = position_stack(vjust = 0.5), size=1.8,color="black")+
  labs(x=NULL, y = "% of enhancers", title="Uncoupled TF contribution to enhancer transcription and accessibility") +
  theme1 +
  # centre the title on the whole panel: it is wider than the plotting area
  theme(plot.title.position = 'plot')
pdf(paste0(path_fig6,"ext_f6a.stacked_TF_enhancer_coupling.pdf"), width = 3.5, height = 2)
print(ext_f6a)
dev.off()

#============================
# fig ex6b

bin_df <- read.csv(paste0(path_fig6_data, 'distance_bin_without_tCRE.csv'))
bin_df$dist_bin <- factor(bin_df$dist_bin, levels = unique(bin_df$dist_bin))
bin_df$source_class <- factor(bin_df$source_class, levels = c("expressed enhancers","non-expressed enhancers"))

ext_f6b <- ggplot(bin_df %>% dplyr::filter(n_enhancers >= 10),
                  aes(x = dist_bin, y = y_mean,
                      colour = source_class, group = source_class)) +
  geom_line(linewidth = 0.4) +
  geom_point(aes(size = n_enhancers)) +
  scale_colour_manual(name = 'Enhancer type', labels = c("Transcribed","Non-transcribed"), values = c('darkorange','steelblue')) +
  scale_size_continuous(name = 'N enhancers', range = c(0.5, 2.5)) +
  scale_x_discrete(name = 'Enhancer-promoter distance bin (kb)') +
  scale_y_continuous(name = 'Mean elastic-net-selected edges per enhancer') +
  labs(title="Promoter connections per enhancer across EP distance (no TSS signal)") +
  theme1 + theme(axis.text.x = element_text(color ="black", angle=25, hjust=1, vjust=1))

pdf(paste0(path_fig6,"ext_f6b.edges_without_TSS_distance_bin.pdf"), width = 3.6, height = 2)
print(ext_f6b)
dev.off()

#============================
# fig ex6c

triplets_tCRE      <- read.csv(paste0(path_fig6_data, 'triplets_tCRE.csv'))
new_route_triplets <- triplets_tCRE[triplets_tCRE$new_route, ]

message('New-route triplets: ', nrow(new_route_triplets))

#### Top 20 TFs by new-route triplet count ####

tf_counts <- sort(table(new_route_triplets$TF), decreasing = TRUE)
n_tf      <- min(20, length(tf_counts))
tf_bar_df <- data.frame(
  feature    = factor(names(tf_counts)[seq_len(n_tf)],
                      levels = rev(names(tf_counts)[seq_len(n_tf)])),
  count = as.integer(tf_counts)[seq_len(n_tf)],
  group = "Top 20 TFs"
)

gene_counts <- sort(table(new_route_triplets$gene), decreasing = TRUE)
n_gene      <- min(20, length(gene_counts))
gene_bar_df <- data.frame(
  feature  = factor(names(gene_counts)[seq_len(n_gene)],
                    levels = rev(names(gene_counts)[seq_len(n_gene)])),
  count = as.integer(gene_counts)[seq_len(n_gene)],
  group = "Top 20 target genes"
)

all_df=rbind(tf_bar_df,gene_bar_df)
all_df$group=factor(all_df$group, levels=c("Top 20 TFs","Top 20 target genes"))

ext_f6c <- ggplot(all_df, aes(x = feature, y = count, fill=group)) +
  geom_bar(stat = 'identity') +
  facet_wrap(~group, ncol=2, scales="free") +
  scale_fill_manual(values=c("steelblue","darkorange"), guide = NULL) +
  coord_flip() +
  scale_y_continuous(name = 'Number of new-route TSS triplets',
                     expand = expansion(mult = c(0, 0.08))) +
  scale_x_discrete(name = '') +
  ggtitle('TFs & target genes from the new enhancer TSS routes') +
  theme1 

pdf(paste0(path_fig6,"ext_f6c.new_route_triplet_bars_TF_and_target.pdf"), width = 3.9, height = 2.7)
print(ext_f6c)
dev.off()

#===============================================================================
