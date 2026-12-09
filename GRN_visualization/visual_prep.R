library(shiny)
library(shinydashboard)
library(visNetwork)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(ggsci)

#=====================
theme1=theme(  panel.background = element_rect(fill = "white", color = "white", linewidth = 0.25, linetype = "solid"),
               panel.grid.major = element_line(linewidth = 0.25, linetype = 'solid', color = "grey90"), 
               axis.text.x = element_text(color ="black"),
               axis.text.y = element_text(color ="black"),
               plot.title = element_text(hjust = 0.5,  color ="black", margin = margin(0.1,0.1,0.1,0.1, "cm")),
               plot.subtitle = element_text(color="black", hjust=0.5),
               text = element_text(size=6),
               strip.text = element_text(size=6),
               legend.background = element_rect(fill="white", color="black", linewidth=0.25),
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
primary_folder="/analysisdata/fantom6/Interactome/single_cell_wallace/Figure/"
peak_folder=paste0(primary_folder,"Data_and_code/scATAC/merged_peak/")
CRE_folder=paste0(primary_folder,"Data_and_code/Fig2.CRE_feature/")
network_path=paste0(primary_folder,"Data_and_code/5_lasso_models/")
setwd(paste0(primary_folder,"GRN_visualization/"))
visual_path=paste0(primary_folder,"GRN_visualization/visual/")

#===============================================================================
# MOCK DATA for demonstration:
nodes <- data.frame(
  id = c("TF_Pax6", "TF_Sox2", "Enh_12", "Enh_55", "Gene_SALA1", "Gene_GAPDH"),
  label = c("Pax6 (TF)", "Sox2 (TF)", "Enh_12 (eRNA)", "Enh_55 (eRNA)", "SALA1 (Promoter)", "GAPDH"),
  group = c("TF", "TF", "Enhancer", "Enhancer", "Promoter", "Promoter"),
  stringsAsFactors = FALSE
)

edges <- data.frame(
  from = c("TF_Pax6", "TF_Sox2", "Enh_12", "Enh_55"),
  to   = c("Enh_12",  "Enh_12",  "Gene_SALA1", "Gene_SALA1"),
  estimate = c(0.8, 0.4, 1.2, 0.9), # Interaction strength
  stringsAsFactors = FALSE
)

# Mock Expression Data (Long format)
expression_data <- data.frame(
  id = rep(nodes$id, each = 3),
  timepoint = rep(c("Day0", "Day3", "Day7"), length(nodes$id)),
  value = runif(length(nodes$id)*3, 1, 100),
  stringsAsFactors = FALSE
)

#===============================================================================
aCREanno2_p=read.delim(paste0(CRE_folder,"CRE_to_gene/filtered_peaks.merged.all.table5gene_rank_selected.tsv.gz"),header=T, stringsAsFactors = F, check.names = F)

#network
lasso=readRDS(paste0(network_path,"lasso_network_with_randomization.rds"))
lasso=left_join(lasso, aCREanno2_p[,c("peakID","gene","geneName")], by=c("source"="peakID"), copy=F)
lasso=left_join(lasso, aCREanno2_p[,c("peakID","gene","geneName")], by=c("target"="peakID"), copy=F, suffix=c("_source","_target"))
lasso$gene_source=sapply(strsplit(lasso$gene_source, "\\."),"[",1)
lasso$gene_target=sapply(strsplit(lasso$gene_target, "\\."),"[",1)

#===============================================================================
#add marker genes
sample_markers=read.delim(paste0(primary_folder,"Data_and_code/Fig1.metacell/output/sample.marker.gene.tsv.gz"),header=T, check.names =F, stringsAsFactors = F)
Mature_neuron_markers=read.delim(paste0(primary_folder,"Data_and_code/Fig1.metacell/output/Mature_neuron_2cluster.marker.gene.tsv.gz"),header=T, check.names =F, stringsAsFactors = F)
all_markers=rbind(sample_markers,Mature_neuron_markers)

all_markers2=spread(all_markers[,c(2,6,7)], key=2, value=1)
colnames(all_markers2)[2:5]=paste0(colnames(all_markers2)[2:5],"_marker_log2FC")
all_markers2=all_markers2[,c(1,2,5,4,3)]
lasso=left_join(lasso,all_markers2, by=c("geneName_target"="gene"), copy=F)
lasso=lasso%>%mutate(any_markers = ifelse(rowSums(!is.na(lasso[,24:27])) > 0, "Yes","No"))

#link eQTL and GWAS
#===============================================================================
#which peak contain GWAS and eQTL SNPs?
#eqtl, brain or iPSC
system(paste0("bedtools intersect -wa -wb -a ",peak_folder,"filtered_peaks.merged.all.bed -b eqtl_LD_pip3.collapsed.bed.gz | gzip > CRE.eqtl_finemap.bed.gz"))
#trimmed GWAS, brain related disease
system(paste0("bedtools intersect -wa -wb -a ",peak_folder,"filtered_peaks.merged.all.bed -b credible_set.brain_hg38.bed.gz | gzip > CRE.fine_brain.bed.gz"))

#===============================================================================
CREeqtl=read.delim("CRE.eqtl_finemap.bed.gz", header=F, stringsAsFactors = F)
CREeqtl=unique(CREeqtl[,c(4,10)])
eqtl=read.delim("eqtl_LD_pip3.tsv.gz", header=T, stringsAsFactors = F, check.names = F)
eqtl1=eqtl[which(eqtl$ID %in% unique(CREeqtl$V10)),]
CREeqtl=left_join(CREeqtl, eqtl1[,c("ID","gene_id","sample_group")], by=c("V10"="ID"), copy=F)
colnames(CREeqtl)[c(1,2,3)]=c("peakID","SNP_ID","egene")
write.table(CREeqtl,gzfile("CRE.eqtl_finemap.tsv.gz"), col.names=T, row.names=F, sep="\t",quote=F)

CREgwas=read.delim("CRE.fine_brain.bed.gz", header=F, stringsAsFactors = F)
CREgwas=unique(CREgwas[,c(4,10)])
gwas=read.delim("credible_set.brain_hg38.txt.gz", header=T, stringsAsFactors = F, check.names = F)
gwas1=gwas[which(gwas$ID %in% unique(CREgwas$V10)),]
meta_brain=read.delim("brain_neuron_related_traits.tsv", header=T, stringsAsFactors = F, check.names = F)
gwas1=left_join(gwas1,unique(meta_brain[,c(1:3)]), by="meta_id", copy=F)
CREgwas=left_join(CREgwas, gwas1[,c("ID","trait","mesh_term")], by=c("V10"="ID"), copy=F)
colnames(CREgwas)[c(1,2)]=c("peakID","SNP_ID")
write.table(CREgwas,gzfile("CRE.fine_brain.tsv.gz"), col.names=T, row.names=F, sep="\t",quote=F)

#===============================================================================
CREeqtl=read.delim("CRE.eqtl_finemap.tsv.gz",header=T, stringsAsFactors = F, check.names = F)
CREeqtl$peakID=gsub("-","_",CREeqtl$peakID)
CREeqtl=CREeqtl%>%group_by(peakID,egene)%>%dplyr::summarise(SNP_ID=paste(unique(SNP_ID), collapse=";"),sample_group=paste(unique(sample_group), collapse=";"))
CREgwas=read.delim("CRE.fine_brain.tsv.gz",header=T, stringsAsFactors = F, check.names = F)
CREgwas$peakID=gsub("-","_",CREgwas$peakID)
CREgwas=CREgwas%>%group_by(peakID)%>%dplyr::summarise(SNP_ID=paste(unique(SNP_ID), collapse=";"),trait=paste(unique(trait), collapse=";"),mesh_term=paste(unique(mesh_term), collapse=";"))

colnames(CREeqtl)[c(3:4)]=c("SNP_ID_eQTL","sample_group_eQTL")
lasso=left_join(lasso, CREeqtl, by=c("source"="peakID","gene_target"="egene"), copy=F)
length(which(!is.na(lasso$SNP_ID_eQTL))) #3879 (connection between EP)

lasso=left_join(lasso, CREgwas, by=c("source"="peakID"), copy=F)
lasso=left_join(lasso, CREgwas, by=c("target"="peakID"), copy=F, suffix=c("_GWAS_source","_GWAS_target"))
length(which(!is.na(lasso$SNP_ID_GWAS_source))) #8116 (mainly enhancer)
length(which(!is.na(lasso$SNP_ID_GWAS_target))) #26115 (e+p)

#add open target to target geneID
opendata1=read.delim("combined_disease_association_02.tsv",header=T, stringsAsFactors=F, check.names = F)
opendata1$geneID=sapply(strsplit(opendata1$geneID,"\\."),"[",1)
opendata1=opendata1%>%group_by(geneID)%>%dplyr::summarise(disease=paste(unique(disease),collapse=";"),maxScore=paste(unique(maxScore),collapse=";"))
opendata1=opendata1[!is.na(opendata1$geneID),]
lasso=left_join(lasso, opendata1[,c("geneID","disease","maxScore")], by=c("gene_target"="geneID"), copy=F)
colnames(lasso)[c(37,38)]=paste0(colnames(lasso)[c(37,38)],"_openTarget")
length(which(!is.na(lasso$disease_openTarget))) #295662

lasso$subset="TF-P"
lasso$subset[which(lasso$source_type == "TF" & lasso$target_type == "Enhancer")]="TF-E"
lasso$subset[which(lasso$source_type == "Enhancer" & lasso$target_type == "Promoter")]="E-P"

lasso$group="aa"
lasso$group[which(lasso$source_measurement_type == "aCRE" & lasso$target_measurement_type == "tCRE")]="at"
lasso$group[which(lasso$source_measurement_type == "tCRE" & lasso$target_measurement_type == "aCRE")]="ta"
lasso$group[which(lasso$source_measurement_type == "tCRE" & lasso$target_measurement_type == "tCRE")]="tt"
lasso$group[which(lasso$source_measurement_type == "Expression" & lasso$target_measurement_type == "tCRE")]="TFt"
lasso$group[which(lasso$source_measurement_type == "Expression" & lasso$target_measurement_type == "aCRE")]="TFa"

#===============================================================================
#add filter for estimates across different group
#both 0.8, 0.9, knee

get_knee_idx <- function(v) {
  n <- length(v)
  if (n == 0L) return(NA_integer_)
  if (n < 5L) return(1L)
  ranks <- seq_len(n)
  rank_span <- n - 1L
  estimate_span <- v[n] - v[1L]
  distances <- abs(rank_span * (v - v[1L]) - estimate_span * (ranks - 1L))
  which.max(distances)
}

eligible = lasso %>% ungroup() %>% filter(dev_ratio >= 0.3, adjpvalue <= 0.05, is.finite(estimate))

cutoffs <- eligible %>%
  group_by(subset, group) %>%
  group_modify(function(.x, .y) {
    v <- sort(abs(.x$estimate), decreasing = TRUE)
    knee_idx <- get_knee_idx(v)
    p80 <- quantile(v, probs = 0.80, names = FALSE)
    p90 <- quantile(v, probs = 0.90, names = FALSE)
    data.frame(
      knee_idx = knee_idx,
      p80_index = sum(v >= p80),
      p90_index = sum(v >= p90),
      cutoff_knee = v[knee_idx],
      cutoff_p80 = p80,
      cutoff_p90 = p90)
  }) %>% ungroup()

# Visualize the Result
options(scipen=999)
df_plotted = lasso[which(lasso$dev_ratio >= 0.3 & lasso$adjpvalue <= 0.05),c("subset","group","estimate")] %>% group_by(subset,group) %>% mutate(rank = row_number(dplyr::desc(abs(estimate)))) 

co=ggplot() +
  labs(x = "Ranked Connections", y = "Abs(Estimate)", title = "Two levels of thresholds on Lasso estimate")+
  facet_wrap(~subset+group, nrow=2, scales = "free") +
  geom_line(data=df_plotted, mapping=aes(x = rank, y = abs(estimate)),color = "grey", linewidth = 0.3) +
  geom_vline(data=cutoffs, mapping=aes(xintercept = knee_idx), linetype = "dotted", color = "darkgreen", linewidth = 0.15) +
  geom_hline(data=cutoffs, mapping=aes(yintercept = cutoff_knee), linetype = "dashed", color = "red", linewidth = 0.15) +
  geom_point(data=cutoffs, mapping=aes(x = knee_idx, y = cutoff_knee), color = "red", size = 0.5) +
  geom_text(data=cutoffs, mapping=aes(x = knee_idx, y = cutoff_knee, label=paste0("lvl3: ",signif(cutoff_knee,3))), size = 1.8,  color = "red",  hjust=-0.25, vjust=-1.5) +
  geom_vline(data=cutoffs, mapping=aes(xintercept = p90_index), linetype = "dotted", color = "darkgreen", linewidth = 0.15) +
  geom_hline(data=cutoffs, mapping=aes(yintercept = cutoff_p90), linetype = "dashed", color = "steelblue", linewidth = 0.15) +
  geom_point(data=cutoffs, mapping=aes(x = p90_index, y = cutoff_p90), color = "steelblue", size = 0.5) +
  geom_text(data=cutoffs, mapping=aes(x = p90_index, y = cutoff_p90-0.02, label=paste0("lvl2: ",signif(cutoff_p90,3))), size = 1.8,  color = "steelblue",  hjust=-0.25, vjust=-0.5) +
  geom_vline(data=cutoffs, mapping=aes(xintercept = p80_index), linetype = "dotted", color = "darkgreen", linewidth = 0.15) +
  geom_hline(data=cutoffs, mapping=aes(yintercept = cutoff_p80), linetype = "dashed", color = "darkgreen", linewidth = 0.15) +
  geom_point(data=cutoffs, mapping=aes(x = p80_index, y = cutoff_p80), color = "darkgreen", size = 0.5) +
  geom_text(data=cutoffs, mapping=aes(x = p80_index, y = cutoff_p80-0.05, label=paste0("lvl1: ",signif(cutoff_p80,3))), size = 1.8,  color = "darkgreen",  hjust=-0.25, vjust=-0.5) +
  theme1+theme(axis.text.x = element_text(color ="black", angle=25, hjust=1, vjust=1))
pdf("visual.estimate_cutoff_prediction.pdf", width = 3.4, height = 2.4)
print(co)
dev.off() 

lasso=left_join(lasso, cutoffs[,c(1,2,6,7,8)], by=c("subset","group"), copy=F)
saveRDS(lasso,"/analysisdata/fantom6/Interactome/single_cell_wallace/Figure/Data_and_code/5_lasso_models/lasso_network_with_randomization_updated.rds")

#basic filter
lasso_filter1=lasso[which(lasso$dev_ratio >= 0.3 & lasso$adjpvalue <= 0.05 & abs(lasso$estimate) > lasso$cutoff_p80),]
#lasso_filter1=lasso_filter1[which(lasso_filter1$ols_adjpvalue < 0.1),]

lasso_TFp=lasso_filter1[which(lasso_filter1$source_type == "TF" & lasso_filter1$target_type == "Promoter"),]
lasso_TFe=lasso_filter1[which(lasso_filter1$source_type == "TF" & lasso_filter1$target_type == "Enhancer"),]
lasso_ep=lasso_filter1[which(lasso_filter1$source_type == "Enhancer" & lasso_filter1$target_type == "Promoter"),]

lasso_TFp=lasso_TFp[which(!is.na(lasso_TFp$target_gene)),]
lasso_ep=lasso_ep[which(!is.na(lasso_ep$target_gene)),]
lasso_ep=lasso_ep[which(lasso_ep$estimate>0),] #enhancer only take positive effect
lasso_ep=lasso_ep[which(lasso_ep$source %in% unique(lasso_TFe$target)),]
lasso_TFe=lasso_TFe[which(lasso_TFe$target %in% unique(lasso_ep$source)),]

lasso_TFp1=unique(lasso_TFp[,c("target","geneName_target")])
lasso_ep1=unique(lasso_ep[,c("target","geneName_target")])
promoter_name=unique(rbind(lasso_TFp1,lasso_ep1))

lasso_filter1=rbind(lasso_TFp,lasso_TFe,lasso_ep)
lasso_filter1$note="Null"
lasso_filter1$note[which(lasso_filter1$target_type == "Promoter")]=lasso_filter1$geneName_target[which(lasso_filter1$target_type == "Promoter")]
lasso_filter1$note[which(!is.na(lasso_filter1$iPS_marker_log2FC))]=paste0(lasso_filter1$geneName_target[which(!is.na(lasso_filter1$iPS_marker_log2FC))],";iPSC-specific")
lasso_filter1$note[which(!is.na(lasso_filter1$NSC_marker_log2FC))]=paste0(lasso_filter1$geneName_target[which(!is.na(lasso_filter1$NSC_marker_log2FC))],";NSC-specific")
lasso_filter1$note[which(!is.na(lasso_filter1$Neuron_marker_log2FC))]=paste0(lasso_filter1$geneName_target[which(!is.na(lasso_filter1$Neuron_marker_log2FC))],";Neuron-specific")
lasso_filter1$note[which(!is.na(lasso_filter1$disease_openTarget))]=paste0(lasso_filter1$geneName_target[which(!is.na(lasso_filter1$disease_openTarget))],";Disease-gene")

scACREv3=read.delim(paste0(peak_folder,"all_aCRE.PE.final.tsv.gz"), header=T, stringsAsFactors = F, check.names = F)
scACREv3$peakID=gsub("-","_",scACREv3$peakID)
lasso_filter1=left_join(lasso_filter1,scACREv3[,c("peakID","overall_state","group2","Reg_Ele","SE")],by=c("target"="peakID"),copy=F)
lasso_filter1$note[which(lasso_filter1$target_type=="Enhancer")]="Typical_E"
lasso_filter1$note[which(lasso_filter1$target_type=="Enhancer" & lasso_filter1$SE=="Super_E")]="Super_E"
lasso_filter1$note[which(lasso_filter1$target_type=="Enhancer")]=paste0(lasso_filter1$Reg_Ele[which(lasso_filter1$target_type=="Enhancer")],";",lasso_filter1$note[which(lasso_filter1$target_type=="Enhancer")])
lasso_filter1$note[which(lasso_filter1$target_type=="Enhancer"& !is.na(lasso_filter1$trait_GWAS_target))]=paste0(lasso_filter1$note[which(lasso_filter1$target_type=="Enhancer" &!is.na(lasso_filter1$trait_GWAS_target))],";GWAS:",substr(lasso_filter1$mesh_term_GWAS_target[which(lasso_filter1$target_type=="Enhancer"& !is.na(lasso_filter1$trait_GWAS_target))],1,15))

edges=lasso_filter1[,c("source","target","estimate","target_measurement_type","dev_ratio","ols_adjpvalue","adjpvalue","cutoff_knee","cutoff_p90")]
colnames(edges)[c(1:2,4)]=c("from","to","connection_type")
edges$connection_type[which(edges$connection_type == "tCRE")]="TSS"
edges$connection_type[which(edges$connection_type == "aCRE")]="ATAC"

source=unique(lasso_filter1[which(lasso_filter1$source_type=="TF"),c("source","source_type","geneName_source")])
colnames(source)=c("id","group","gene_name")
source$note="Null"
target=unique(lasso_filter1[,c("target","target_type","geneName_target","note")])
colnames(target)=c("id","group","gene_name","note")
nodes=unique(rbind(source,target))
nodes$label=paste0(nodes$id,"(",nodes$group,")")
nodes=nodes[,c(1,5,2,3,4)]
nodes1=nodes[which(nodes$group == "Promoter"),]%>%group_by(gene_name)%>%dplyr::mutate(label1=row_number())
nodes1$label=nodes1$gene_name
need=nodes1$gene_name[which(nodes1$label1>1)]
nodes1$label[which(nodes1$gene_name%in% need)]=paste0(nodes1$gene_name[which(nodes1$gene_name%in% need)],"-P",nodes1$label1[which(nodes1$gene_name%in% need)])
nodes=rbind(nodes[which(nodes$group != "Promoter"),],nodes1[,c(1:5)])
nodes$gene_name[which(nodes$group != "Promoter")]=nodes$id[which(nodes$group != "Promoter")]
nodes$label[which(nodes$group=="Enhancer")]=NA
nodes$note[which(nodes$group=="TF")]=nodes$label[which(nodes$group=="TF")]

#expression
RNAe = read.delim("/analysisdata/fantom6/Interactome/single_cell_wallace/Figure/Data_and_code/Fig1.metacell/output/RNA_expression_per_cluster.matrix.tsv.gz", header=T, stringsAsFactors = F, check.names = F)
ATACm = read.delim("/analysisdata/fantom6/Interactome/single_cell_wallace/Figure/Data_and_code/Fig1.metacell/output/CRE_ATAC_per_cluster.matrix.tsv.gz", header=T, stringsAsFactors = F, check.names = F)
TSSm = read.delim("/analysisdata/fantom6/Interactome/single_cell_wallace/Figure/Data_and_code/Fig1.metacell/output/CRE_TSS_per_cluster.matrix.tsv.gz", header=T, stringsAsFactors = F, check.names = F)
ATACm$peakID=gsub("-","_",ATACm$peakID)
TSSm$peakID=gsub("-","_",TSSm$peakID)

RNAe1=reshape2::melt(RNAe[which(RNAe$geneName %in% nodes$id[which(nodes$group == "TF")]),c(1:11)],id=11)
ATACm1=reshape2::melt(ATACm[which(ATACm$peakID %in% nodes$id[which(nodes$group == "Enhancer")]),], id=11)
TSSm1=reshape2::melt(TSSm[which(TSSm$peakID %in% nodes$id[which(nodes$group == "Promoter")]),], id=11)
colnames(RNAe1)=c("id","timepoint","value")
colnames(ATACm1)=c("id","timepoint","value")
colnames(TSSm1)=c("id","timepoint","value")
expression_data=rbind(RNAe1,ATACm1,TSSm1)

cluster=c("iPS_0_undifferentiaed","iPS_1_neuroepithelial","NSC_0_iPS_like", "NSC_1_differentiating", "NSC_2_astrocyte_like", "neuron_progenitor_n_schwann", "neuron_immature", "neuron_mature","neuron_mature_2", "OPC_like")
cluster1=c("iPSC_0","iPSC_1","NSC_0", "NSC_1", "NSC_2", "Neuron_0", "Neuron_1", "Neuron_2","Neuron_3", "Neuron_4")
label=c("iPSC_Sphase","iPSC_G2M","NSC_stem","NSC_1","NSC_2","NPC_like","Immature_neuron","Mature_neuron_1","Mature_neuron_2","OPC_like")
cluster_info=data.frame(cbind(cluster, cluster1, label))
cluster_info$cluster1[10]="NSC_3"
cluster_info$cluster1=factor(cluster_info$cluster1,levels=c("iPSC_0","iPSC_1","NSC_0", "NSC_1", "NSC_2", "NSC_3", "Neuron_0", "Neuron_1", "Neuron_2","Neuron_3"))

expression_data$timepoint=gsub("\\.","_",expression_data$timepoint)
expression_data$timepoint=gsub("-","_",expression_data$timepoint)
expression_data=left_join(expression_data, cluster_info, by=c("timepoint"="cluster"),copy=F)

#chromatin state
CREfinal=read.delim(paste0(peak_folder,"all_aCRE.TSS.access.markalone_cuttag.tsv.gz"), header=T, stringsAsFactors = F, check.names = F)
CREfinal$peakID=gsub("-","_",CREfinal$peakID)
CREfinal=CREfinal[which(CREfinal$peakID %in% nodes$id[which(nodes$group != "TF")]),]

chromatin_data=reshape2::melt(CREfinal[,c(1,8:10)],id=1)
chromatin_data$variable=gsub("_CT","",as.character(chromatin_data$variable))
chromatin_data$value=sapply(strsplit(chromatin_data$value,"_"),"[",1)
chromatin_data$value=gsub("Promoter","Active",chromatin_data$value)
chromatin_data$value[which(is.na(chromatin_data$value))]="Null"
colnames(chromatin_data)=c("id","timepoint","state")

saveRDS(edges, paste0(visual_path,"edges.rds"))
saveRDS(nodes, paste0(visual_path,"nodes.rds"))
saveRDS(expression_data, paste0(visual_path,"expression.rds"))
saveRDS(chromatin_data, paste0(visual_path,"state.rds"))
saveRDS(cluster_info, paste0(visual_path,"cluster_info.rds"))

#===
#output final GRN as supp table
lasso_filter2=lasso[which(lasso$dev_ratio>=0.3 & lasso$adjpvalue<=0.05 & abs(lasso$estimate)>=round(lasso$cutoff_p90,3)),]
lasso_filter2$source_measurement_type[which(lasso_filter2$source_measurement_type == "tCRE")]="TSS"
lasso_filter2$source_measurement_type[which(lasso_filter2$source_measurement_type == "aCRE")]="ATAC"
lasso_filter2$target_measurement_type[which(lasso_filter2$target_measurement_type == "tCRE")]="TSS"
lasso_filter2$target_measurement_type[which(lasso_filter2$target_measurement_type == "aCRE")]="ATAC"
write.table(lasso_filter2, gzfile("/analysisdata/fantom6/Interactome/single_cell_wallace/Figure/supp_table/grn2.tsv.gz"), col.names=T, row.names=F, sep="\t", quote=F)


