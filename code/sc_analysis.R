sce <- readRDS("Temra.rds")
source("~/Temra/yy_Dotplot.R")
obj<-sce
unique(obj$cell_type )
obj$cell_type <- factor(obj$cell_type, levels = c(
  "CD8T_Temra_CX3CR1","CD8T_Temra_FGFBP2", "CD8T_Tem_GZMK","CD8T_Tem_CMC1", "CD8T_Trm_ZNF683",
  "CD8T_Early_Tem_GZMK", "CD8T_Tn_SELL","CD8T_Tn_CCR7" ,"CD8T_Tm_IL7R","CD8T_Tex_CXCL13", "CD8T_Tpex_TOX"
  ,"CD8T_MAIT_KLRB1", "CD8T_Tprf_MKI67"
))
obj$cell_type = as.factor(obj$cell_type)
gene_list <- list(
  c( "FGFBP2", "CX3CR1", "ZEB2","GZMB"),
  c("CD74", "GZMK", "HLA-DRA","CMC1"),
  c("ZNF683","XCL1",'XCL2'),
  c("SELL", "LEF1","LTB",'IL7R',"CXCR4",'CCR7'),
  c("CTLA4", "CXCL13","LAYN","TOX"),
  c("CEBPD", "NCR3","KLRB1","SLC4A10"),
  c("TYMS","MKI67","MYBL2")
)
p = yy_Dotplot(seuratObj = obj,
               genes = gene_list,
               group.by = "cell_type",
               dot.scale =6)
p<-p +
  theme(
    panel.spacing = unit(x = 0.2, units = "lines"),
    strip.background = element_blank(),
    text = element_text(size = 0),
    panel.grid = element_line(
      colour = "grey",
      linetype = "dashed",
      size = 0.5
    )
  ) + theme(
    axis.text.x = element_text(
      size = 8,
      angle = 90,
      hjust = 1,
      vjust = 0.5
    ),
    axis.text.y = element_text(size = 8),
  ) + xlab("") + ylab("") +
  theme(
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    legend.position = 'bottom',
    legend.key.size = unit(0.15, "inch"),
    plot.margin = unit(c(0, 1, 0, 0), "char")
  ) +
  scale_radius(limits = c(0, 100), range = c(0,5))
p



setwd("~/TCR")
dir()
file_list <- list.files(pattern = "filtered_contig_annotations_.*\\.csv$")
list_of_dfs <- lapply(file_list, function(file) {
  df <- read.csv(file)
  sample_id <- gsub("filtered_contig_annotations_|_\\.csv", "", file)
  df$sampleID <- sample_id
  return(df)
})
merged_df <- bind_rows(list_of_dfs)
merged_df$file<-merged_df$sample
vdj <- merged_df %>%
  select(barcode, file, chain, v_gene,j_gene,c_gene,cdr3, reads, umis)
vdj <- vdj %>% 
  dplyr::filter( chain %in% c("TRA","TRB") )
vdj$Cell_name <- paste0(vdj$file,'_',vdj$barcode)
vdj_a <- vdj %>% filter(chain =="TRA") %>% dplyr::arrange(desc(umis), desc(reads)) 
vdj_b <- vdj %>% filter(chain =="TRB") %>% dplyr::arrange(desc(umis), desc(reads)) 
test <- vdj_a %>% 
  dplyr::group_by(Cell_name) %>% 
  dplyr::summarise(reads=max(reads), umis=max(umis)) 
vdj_a <- data.frame(inner_join(vdj_a, test))
dim(vdj_a)
test <- vdj_b %>% group_by(Cell_name) %>%
  dplyr::summarise(reads = max(reads), umis=max(umis) )
vdj_b <- data.frame(inner_join(vdj_b, test))
final_vdj = dplyr::full_join(x = vdj_a, y=vdj_b, by = c("Cell_name"), suffix = c(".TRA",".TRB"))
final_vdj<- final_vdj %>%
  filter(
    !is.na(cdr3.TRA) & !is.na(cdr3.TRB)
  )
final_vdj$file.TRA <- substring(final_vdj$file.TRA, 3)
final_vdj$file.TRB <- substring(final_vdj$file.TRB, 3)
final_vdj$file.TRB <- str_sub(final_vdj$file.TRB, 1, -2)
final_vdj$Cell_name <- paste0(final_vdj$file.TRA ,'_',final_vdj$barcode.TRA)
final_vdj$Clone_AA = paste(final_vdj$cdr3.TRA, final_vdj$cdr3.TRB, sep="_")
final_vdj$Clone_AA = paste(final_vdj$file.TRB, final_vdj$Clone_AA, sep="_")
final_vdj = final_vdj %>% arrange(.,Clone_AA)
tmp = final_vdj %>% 
  group_by(Clone_AA) %>%
  summarize(Clone_NUM = n()) %>%
  mutate(Clone_ID = paste0("Clone_",rownames(.)))
final_vdj = merge.data.frame(final_vdj, tmp)
library(readr)   
library(Seurat)
library(dplyr)
final_vdj$Clone_AA = paste(final_vdj$cdr3.TRA, final_vdj$cdr3.TRB, sep="_")
final_vdj$Clone_AA = paste(final_vdj$patientID, final_vdj$Clone_AA, sep="_")
final_vdj = final_vdj %>% arrange(.,Clone_AA)
tmp = final_vdj %>% 
  group_by(Clone_AA) %>%
  summarize(Clone_NUM = n()) %>%
  mutate(Clone_ID = paste0("Clone_",rownames(.)))
final_vdj = merge.data.frame(final_vdj, tmp)
TCRcombined<- final_vdj 
sce$cellID <- rownames(sce@meta.data)
subT <- subset(sce, cellID %in% TCRcombined$Cell_name)
TCRcombined <- TCRcombined %>%
  distinct(Cell_name, .keep_all = TRUE)
TCRcombined <- TCRcombined %>%
  filter(Cell_name %in% subT@meta.data$cellID)
subT@meta.data$Cell_name<-subT@meta.data$cellID
subT@meta.data <- subT@meta.data %>% 
  inner_join(TCRcombined, by = "Cell_name")
sampleID_as_char <- as.character(subT$sampleID)
subT$PatientID <- substr(sampleID_as_char, 1, nchar(sampleID_as_char) - 1)
subT@meta.data$clone.status <- ifelse(subT@meta.data$Clone_NUM >1 ,"Clonal","NoClonal")
slot(subT, "meta.data")$Clone_NUM<- cut(
  slot(subT, "meta.data")$Clone_NUM,
  breaks = c(0, 1, 5, 20, 100, Inf), 
  labels = c("Single (0 < X <= 1)", 
             "Small (1 < X <= 5)", 
             "Medium (5 < X <= 20)", 
             "Large (20 < X <= 100)", 
             "Hyperexpanded (100 < X)"),
  include.lowest = TRUE,  
  right = TRUE 
)
subT@meta.data <- subT@meta.data %>%
  mutate(
    Clone_type = case_when(
      Clone_NUM %in% c("Large (20 < X <= 100)", "Hyperexpanded (100 < X)") ~ "large",
      TRUE ~ "small" 
    )
  )
umap = subT@reductions$umap@cell.embeddings %>%  
  as.data.frame() %>% 
  cbind(Clone_NUM.subT_blood  = subT@meta.data$Clone_NUM)
data<-umap
colorblind_vector <- rev(c("#0D0887FF", 
                           "#9C179EFF",
                           "#ED7953FF","#FA9E3BFF", "#F0F921FF"))
ggplot(data,aes(x= umap_1 , y = umap_2 ,color = Clone_NUM.subT_blood)) +  
  ggrastr::geom_point_rast(aes(umap_1,umap_2,color = Clone_NUM.subT_blood),size =.4/.pt)   +  
  scale_color_manual(values = colorblind_vector )+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.border = element_blank(), 
        axis.title = element_blank(),  
        axis.text = element_blank(), 
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'), 
        plot.background=element_rect(fill="white"))+         
  theme(
    legend.title = element_blank(), 
    legend.key=element_rect(fill='white'), 
    legend.text = element_text(size=20), 
    legend.key.size=unit(1,'cm') ) +  
  guides(color = guide_legend(override.aes = list(size=5)))

blood_t_clone = subT@meta.data %>% 
  filter(group=='blood') %>%
  filter(cell_type== "CD8T_Temra_CX3CR1") %>%
  filter(Clone_type== "large") %>%
  pull(Clone_ID) %>% 
  unique()
table(subT$sub_cell_type)
subT@meta.data = subT@meta.data %>% 
  mutate(tissue_share = case_when(Clone_ID %in% blood_t_clone ~ 'Blood_shared',
                                  TRUE ~ 'Others'))
table(subT$tissue_share ,subT$cell_type)

unique(subT$group)
library(ggplot2)
library(Seurat)
library(dplyr)
subT@meta.data = subT @meta.data %>% 
  mutate(tissue_ttr = case_when(group=='blood' & tissue_share=='Others' ~ 'Blood_unshared',
                                group=='blood' & tissue_share=='Blood_shared'& cell_type== "CD8T_Temra_CX3CR1"~ 'Blood_shared',
                                group=='tumor' & tissue_share=='Blood_shared'& Clone_type== "large" ~ 'Tissue_shared',
                                group=='tumor' & tissue_share!='Blood_shared' ~ 'Tissue_unshared',
                                TRUE ~'Blood_unshared'))
DimPlot(subT,group.by = "tissue_ttr")
table(subT$tissue_ttr,subT$cell_type)
blood_b_clone = subT@meta.data %>% 
  filter(tissue_ttr=='Tissue_shared') %>% 
  pull(Clone_ID) %>% 
  unique()
subT@meta.data = subT@meta.data %>% 
  mutate(blood_share = case_when(Clone_ID %in% blood_b_clone ~ 'Blood_shared',
                                 TRUE ~ 'Others'))

table(subT$blood_share ,subT$cell_type)
subT@meta.data = subT @meta.data %>% 
  mutate(tissue_ttr = case_when(group=='blood' & blood_share=='Others' ~ 'Blood_unshared',
                                group=='blood' & blood_share=='Blood_shared'& cell_type== "CD8T_Temra_CX3CR1"~ 'Blood_shared',
                                group=='tumor' & tissue_share=='Blood_shared' ~ 'Tissue_shared',
                                group=='tumor' & tissue_share!='Blood_shared' ~ 'Tissue_unshared',
                                TRUE ~  'Blood_unshared'))
umap = subT@reductions$umap@cell.embeddings %>%  
  as.data.frame() %>% 
  cbind(tissue_ttr = subT@meta.data$tissue_ttr)%>% 
  cbind(group = subT@meta.data$group)%>% 
  cbind(Response = subT@meta.data$Response)%>%
  cbind(patient = subT@meta.data$PatientID)%>%
  cbind(celltype = subT@meta.data$cell_type)
data<-umap
P <- ggplot(data, aes(x = umap_1, y = umap_2)) +  
  ggrastr::geom_point_rast(aes(color = tissue_ttr), size = 0.4 / .pt) +
  scale_color_manual(values = c('Tissue_unshared' = "#d2d2d4",'Tissue_shared' = '#76a2be',"Blood_unshared"="#d2d2d4",'Blood_shared'="#e1a428")) +
  theme(panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank(),  
        panel.border = element_blank(),  
        axis.title = element_blank(),  
        axis.text = element_blank(),  
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'),  
        plot.background = element_rect(fill = "white")) +       
  theme(
    legend.title = element_blank(),  
    legend.key = element_rect(fill = 'white'),  
    legend.text = element_text(size = 20),  
    legend.key.size = unit(1, 'cm'),
    legend.position = "none"
  ) +  
  guides(color = guide_legend(override.aes = list(size = 5)))
label_positions <- data %>%
  group_by(celltype) %>%
  summarise(
    umap_1_median = median(umap_1),
    umap_2_median = median(umap_2),
    .groups = 'drop'
  )
P_with_simple_labels <- P +
  
  geom_text_repel(
    data = label_positions,
    aes(x = umap_1_median, y = umap_2_median, label = celltype),
    fontface = "plain",     
    color =  "black",     
    size = 3.5,            
    max.overlaps = Inf, 
    inherit.aes = FALSE
  )
print(P_with_simple_labels)
umap1 <- umap %>% filter(Response == "R")
umap2 <- umap %>% filter(Response  == "NR")
data<-umap1
library(dplyr)
library(ggrepel)
P1 <- ggplot(data, aes(x = umap_1, y = umap_2, color = tissue_ttr)) +  
  ggrastr::geom_point_rast(aes(color = tissue_ttr), size = 0.4 / .pt) +
  scale_color_manual(values = c('Tissue_unshared' = "#d2d2d4",'Tissue_shared' = '#76a2be',"Blood_unshared"="#d2d2d4",'Blood_shared'="#e1a428")) +
  theme(panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank(),  
        panel.border = element_blank(),  
        axis.title = element_blank(),  
        axis.text = element_blank(),  
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'),  
        plot.background = element_rect(fill = "white")) +       
  theme(
    legend.title = element_blank(),  
    legend.key = element_rect(fill = 'white'),  
    legend.text = element_text(size = 20),  
    legend.key.size = unit(1, 'cm'),
    legend.position = "none"
  ) +  
  guides(color = guide_legend(override.aes = list(size = 5)))
P1_with_simple_labels <- P1 +
  
  geom_text_repel(
    data = label_positions,
    aes(x = umap_1_median, y = umap_2_median, label = celltype),
    fontface = "plain",    
    color =  "black",       
    size = 3.5,         
    max.overlaps = Inf,   
    inherit.aes = FALSE  
  ) 
print(P1_with_simple_labels)


data<-umap2
label_positions <- data %>%
  group_by(celltype) %>% 
  summarise(
    umap_1_median = median(umap_1),
    umap_2_median = median(umap_2),
    .groups = 'drop'
  )
P2 <- ggplot(data, aes(x = umap_1, y = umap_2, color = tissue_ttr)) +  
  ggrastr::geom_point_rast(aes(color = tissue_ttr), size = 0.4 / .pt) +
  scale_color_manual(values = c('Tissue_unshared' = "#d2d2d4",'Tissue_shared' = '#76a2be',"Blood_unshared"="#d2d2d4",'Blood_shared'="#e1a428")) +
  theme(panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank(),  
        panel.border = element_blank(),  
        axis.title = element_blank(),  
        axis.text = element_blank(),  
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'),  
        plot.background = element_rect(fill = "white")) +       
  theme(
    legend.title = element_blank(),  
    legend.key = element_rect(fill = 'white'),  
    legend.text = element_text(size = 20),  
    legend.key.size = unit(1, 'cm')  ,
    legend.position = "none"
  ) +  
  guides(color = guide_legend(override.aes = list(size = 5)))
P2_with_simple_labels <- P2 +
  geom_text_repel(
    data = label_positions,
    aes(x = umap_1_median, y = umap_2_median, label = celltype),
    fontface = "plain",     
    color =  "black",       
    size = 3.5,
    max.overlaps = Inf, 
    inherit.aes = FALSE 
  ) 
print(P2_with_simple_labels)
library(patchwork)
P.total=wrap_plots(P1_with_simple_labels,P2_with_simple_labels)







umap<-umap%>%filter(umap$celltype=="CD8T_Temra_CX3CR1")
bar_tmp <- table(umap$tissue_ttr, umap$patient)[c(1, 2), ] %>%
  as.data.frame()
library(tidyr)
bar_tmp <- bar_tmp %>%
  spread(Var1, Freq) %>%
  mutate(Frequency = Blood_shared / (Blood_shared + Blood_unshared) ) %>%
  dplyr::select(-Blood_shared, -Blood_unshared) %>%
  dplyr::rename(patient = Var2)
bar_tmp <- bar_tmp %>%
  mutate(patient = as.character(patient)) %>%
  mutate(group = group_map[patient])
library(ggplot2)
library(ggpubr)
col <- c("#5CB85C", "#D9534F", "#F0AD4E")
comparisons <- list(c("R", "NR"))
pb1<-bar_tmp %>%ggplot(aes(x=group, y=Frequency)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_point(aes(color=group), size=1.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  scale_color_manual(values = c('#5778A2','#DCB44B'), name='group') +
  theme(strip.text.x = element_text(size = 15),
        strip.background =element_rect(fill=NA, color = 'black', size = 1), 
        axis.text.x = element_blank(), 
        axis.text.y = element_text(size=13),
        axis.title = element_text(size = 15),
        axis.line = element_line(size = .5),
        legend.position = 'right',
        legend.key.size = unit(1.4,'line'),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 15, face = 'bold'),
        plot.margin = margin(t=30, l=10))  
pb1 <- pb1 + stat_compare_means(method = "wilcox.test", hide.ns = FALSE,
                                comparisons = comparisons,
                                label ="p.format", vjust = 0.02,
                                bracket.size = 0.6)



table(subT$sampleID,subT$tissue_ttr)
shared_celltype_summary <- subT@meta.data %>%
  filter(tissue_ttr == 'Tissue_shared') %>%
  group_by(Response, cell_type) %>%
  summarise(count = n(), .groups = 'drop') %>%
  group_by(Response) %>%
  mutate(Proportion = count / sum(count)) %>%
  ungroup() %>%
  arrange(Response, desc(Proportion))
print(shared_celltype_summary, n=Inf)






all_samples <- unique(subT@meta.data$sampleID[endsWith(subT@meta.data$sampleID, "T")])
target_cell_types <- c("CD8T_Tn", "CD8T_Tem", "CD8T_Temra", "CD8T_Tex",
                       "CD8T_MAIT", "CD8T_Tm", "CD8T_Tprf")
celltype_proportion_by_sample <- subT@meta.data %>%
  filter(tissue_ttr == 'Tissue_shared') %>%
  filter(cell_type2 %in% target_cell_types) %>%
  dplyr::count(sampleID, cell_type2, name = "count") %>%
  group_by(sampleID) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup() %>%
  complete(sampleID = all_samples, 
           cell_type2 = target_cell_types, 
           fill = list(count = 0, proportion = 0))
wide_proportion_table2 <- celltype_proportion_by_sample %>%
  dplyr::select(sampleID, cell_type2, proportion) %>% 
  pivot_wider(
    names_from = cell_type2,
    values_from =proportion,
    values_fill = 0 
  )
group_df <- tibble(patientID = names(group_map), group = group_map)
plot_data <- wide_proportion_table2 %>%
  mutate(patientID = sub("T$", "", sampleID)) %>% 
  left_join(group_df, by = "patientID") %>%
  filter(!is.na(group)) %>%
  pivot_longer(
    cols = starts_with("CD8T_"), 
    names_to = "cell_type",      
    values_to = "proportion"     
  )
unique(plot_data$patientID)
group_colors <- c('R' = '#5778A2', 'NR' = '#DCB44B')
comparisons <- list(c("R", "NR"))
cell_types <- unique(plot_data$cell_type) 
library(tidyverse)
library(ggpubr)
library(patchwork)
plot_list <- map(cell_types, function(current_cell) {
  plot_subset <- filter(plot_data, cell_type == current_cell)
  p <- ggplot(plot_subset, aes(x = group, y = proportion)) +
    geom_boxplot(aes(color = group), outlier.color = NA, lwd = 1, width = .5, fill = NA) +
    geom_point(aes(color = group), size = 1.5, stroke = 1, position = position_jitter(width = .15)) +
    stat_compare_means(
      method = "t.test",
      hide.ns = FALSE,
      comparisons = comparisons,
      label = "p.format",
      vjust = 0.02,
      bracket.size = 0.6
    ) +
    theme_pubr() +
    scale_color_manual(values = group_colors, name = 'group') +
    theme(
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),
      strip.text.x = element_text(size = 15, face = "bold"),
      strip.background = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_text(size = 13),
      axis.title = element_text(size = 15),
      legend.position = 'right',
      legend.key.size = unit(1.4, 'line'),
      legend.text = element_text(size = 13),
      legend.title = element_text(size = 15, face = 'bold'),
      plot.margin = margin(t = 20, l = 10)
    ) +
    labs(
      title = current_cell,
      y = "Shared clones Frequency",
      x = "group"
    )
  return(p)
})
ggarrange(plotlist = plot_list, 
          ncol = 4, 
          common.legend = TRUE, 
          legend = "right")
wrap_plots(plot_list, ncol = 4, guides = 'auto')





library(dplyr)
library(forcats)
custom_colors <- c(
  "CD8T_Temra" = "#973130",   
  "CD8T_Tem"   = "#889BB9",   
  "CD8T_Tstr"  = "#789F5C",   
  "CD8T_Trm"   = "#D6783A",   
  "CD8T_MAIT"  = "#EFE4C4",   
  "CD8T_Tex"   = "#6A6E94",   
  "CD8T_Tn"    = "#FFB6C1",   
  "CD8T_Tprf"  = "#90EE90"    
)
target_cell_types <- c("CD8T_Tn", "CD8T_Tem", "CD8T_Temra", "CD8T_Tex",
                       "CD8T_MAIT", "CD8T_Tm", "CD8T_Tprf")
sharing_ratios <- subT@meta.data %>%
  filter(cell_type2 %in% target_cell_types) %>%
  filter(tissue_ttr %in% c('Tissue_shared', 'Tissue_unshared')) %>%
  group_by(cell_type2) %>%
  summarise(
    shared_count = sum(tissue_ttr == 'Tissue_shared'),
    total_count = n(),
    .groups = 'drop' 
  ) %>% mutate(
    shared_ratio_percent = (shared_count / total_count) * 100
  ) %>% mutate(
    cell_type2_ordered = fct_reorder(cell_type2, shared_ratio_percent)
  )
library(ggplot2)
ggplot(sharing_ratios, aes(x = shared_ratio_percent, y = cell_type2_ordered, fill = cell_type2_ordered)) +
  geom_col() +
  labs(
    title = "Sharing ratio of subclusters in tumor",
    x = "Shared ratio(%)",
    y = NULL
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14), 
    panel.grid.major.y = element_blank(), 
    panel.grid.minor.x = element_blank(), 
    legend.position = "none" 
  ) +  scale_fill_manual(values = custom_colors)



umap = subT@reductions$umap@cell.embeddings %>%  
  as.data.frame() %>% 
  cbind(tissue_ttr = subT@meta.data$tissue_ttr)%>% 
  cbind(SubCellType =  subT@meta.data$cell_type)%>% 
  cbind(group = subT@meta.data$group)%>% 
  cbind(Response = subT@meta.data$Response)%>%
  cbind(patient = subT@meta.data$PatientID)%>%
  cbind(celltype = subT@meta.data$cell_type)%>%
  cbind(celltype2 = subT@meta.data$cell_type2)
umap<-filter(umap,celltype2  %in%c( "CD8T_Tn", "CD8T_Tem", "CD8T_Temra", "CD8T_Tex",
                                    "CD8T_MAIT", "CD8T_Tm", "CD8T_Tprf"))


blood_shared_counts <- table(umap$tissue_ttr, umap$celltype2)[3, ]
blood_shared_counts 
blood_shared_proportions <- prop.table(blood_shared_counts)
blood_shared_df <- data.frame(
  celltype = names(blood_shared_proportions),
  Proportion = blood_shared_proportions
)


library(ggplot2)
color=c("#ede6df","#ffc100", "#649dcf", "#f29c63", "#31578b", "#acaeaf", "#c0d7ce", "#74a744", "#847f74","#a199be")


p <- ggdonutchart(blood_shared_df, 
                  label = NULL, 
                  x = "Proportion", 
                  fill = "celltype") +
  scale_fill_manual(values = color) +  
  theme(legend.position = "right", 
        axis.text = element_blank(),    
        axis.ticks = element_blank(),  
        plot.title = element_text(hjust = 0.5))
p 



#fig1B-----
cell_type_levels<-unique(sce$cell_type)
n_colors <- length(cell_type_levels)
paired_colors <- colorRampPalette(brewer.pal(12, "Paired"))(n_colors)
color <- setNames(paired_colors, cell_type_levels)
umap = sce@reductions$umap@cell.embeddings %>% 
  as.data.frame() %>% 
  cbind(cell_type = sce@meta.data$cell_type)%>% 
  cbind(tissue = sce@meta.data$group)
data<-umap
P <- ggplot(data, aes(x = umap_1, y = umap_2, color = cell_type)) +  
  ggrastr::geom_point_rast(size = .01 / .pt) +   
  scale_color_manual(values = color) +
  theme(
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.border = element_blank(),  
    axis.title = element_blank(),  
    axis.text = element_blank(),  
    axis.ticks = element_blank(),
    panel.background = element_rect(fill = 'white'),  
    plot.background = element_rect(fill = "white")
  ) +       
  theme(
    legend.title = element_blank(),  
    legend.key = element_rect(fill = 'white'),  
    legend.text = element_text(size = 20),  
    legend.key.size = unit(1, 'cm')
  ) +  
  guides(color = guide_legend(override.aes = list(size = 5)))
label_positions <- data %>%
  group_by(cell_type) %>% 
  summarise(
    umap_1_median = median(umap_1),
    umap_2_median = median(umap_2),
    .groups = 'drop'
  )
P_with_simple_labels <- P +
  
  geom_text_repel(
    data = label_positions,
    aes(x = umap_1_median, y = umap_2_median, label = cell_type),
    fontface = "plain",    
    color =  "black",      
    size = 3.5,     
    max.overlaps = Inf,  
    inherit.aes = FALSE  
  ) +
  theme(legend.position = "none")
print(P_with_simple_labels)



#figs2e-----
umap = sce@reductions$umap@cell.embeddings %>%  
  as.data.frame() %>% 
  cbind(cell_type = sce@meta.data$cell_type)%>% 
  cbind(tissue = sce@meta.data$group)
color=c("#E41B1B", "#4376AC")
data<-umap
unique(data$tissue)
P <- ggplot(data, aes(x = umap_1, y = umap_2, color = tissue)) +  
  ggrastr::geom_point_rast(size = .001 / .pt) +   
  scale_color_manual(values = color) +
  theme(
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.border = element_blank(),  
    axis.title = element_blank(),  
    axis.text = element_blank(),  
    axis.ticks = element_blank(),
    panel.background = element_rect(fill = 'white'),  
    plot.background = element_rect(fill = "white")
  ) +       
  theme(
    legend.title = element_blank(),  
    legend.key = element_rect(fill = 'white'),  
    legend.text = element_text(size = 20),  
    legend.key.size = unit(1, 'cm')
  ) +  
  guides(color = guide_legend(override.aes = list(size = 5)))
P

#figs2d-----
if(TRUE){
  divMatrix <- function(m1, m2){
    #' @m1: the first matrix
    #' @m2: the second matrix
    dim_m1 <- dim(m1)
    dim_m2 <- dim(m2)
    if( sum(dim_m1 == dim_m2) == 2 ){
      div.result <- matrix( rep(0,dim_m1[1] * dim_m1[2]) , nrow = dim_m1[1] )
      row.names(div.result) <- row.names(m1)
      colnames(div.result) <- colnames(m1)
      for(i in 1:dim_m1[1]){
        for(j in 1:dim_m1[2]){
          div.result[i,j] <- m1[i,j] / m2[i,j]
        }
      }   
      return(div.result)
    }
    else{
      warning("The dimensions of m1 and m2 are different")
    }
  }
  ROIE <- function(crosstab){
    rowsum.matrix <- matrix(0, nrow = nrow(crosstab), ncol = ncol(crosstab))
    rowsum.matrix[,1] <- rowSums(crosstab)
    colsum.matrix <- matrix(0, nrow = ncol(crosstab), ncol = ncol(crosstab))
    colsum.matrix[1,] <- colSums(crosstab)
    allsum <- sum(crosstab)
    roie <- divMatrix(crosstab, rowsum.matrix %*% colsum.matrix / allsum)
    row.names(roie) <- row.names(crosstab)
    colnames(roie) <- colnames(crosstab)
    return(roie)
  }
}
sce@meta.data$cell_type2 <- sub("_[^_]*$", "", sce@meta.data$cell_type)
unique(sce$cell_type2)
obj<-sce
meta = obj@meta.data
plot_df = meta %>% 
  filter(group %in% c("blood","tumor"))
plot_df$cell_type2 = as.character(plot_df$cell_type2)
plot_df$group= as.character(plot_df$group)
summary <- table(plot_df[,c('cell_type2','group')])
roe <- as.data.frame(ROIE(summary))
roe <- roe[,c("blood","tumor")]
require(ComplexHeatmap)
require(circlize)
col_fun <- colorRamp2(c(0, 1, 1.5, 2),
                      c("#fffde7", "#ffe0b2","#ff9800", "#e65100"))
Heatmap(
  roe,
  col = col_fun,
  cluster_rows = T,
  cluster_columns = F,
  clustering_distance_rows = "euclidean",
  clustering_method_rows = "ward.D",
  column_names_gp = grid::gpar(fontsize = 6),
  row_names_gp = grid::gpar(fontsize = 6),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(sprintf("%.1f", roe[i, j]), x, y, gp = gpar(fontsize = 6))
  },
  width = ncol(roe) * unit(0.3, "inch"),
  height = nrow(roe) * unit(0.15, "inch"),
  name = "Ro/e"
)

#figs1-----
unique(sce$cell_type)
plot_density(obj=sce, 
                marker=c('CXCL13','CTLA4','ZNF683','XCL1','XCL2','SELL',"TCF7",'LAYN','FGFBP2',"CX3CR1",'GZMK',"CMC1"), 
                dim = "UMAP", size =1, ncol =4)

color<-c("#d62e2d",'#5778A2')
table(Idents(sce))
umap = sce@reductions$umap@cell.embeddings %>% 
  as.data.frame() %>% 
  cbind(cell_type = sce@meta.data$cell_type)%>% 
  cbind(group = sce@meta.data$group)
data<-umap
ggplot(data,aes(x= umap_1 , y = umap_2 ,color = group)) +  
  ggrastr::geom_point_rast(aes(umap_1,umap_2,color = group),size =.4/.pt)   +  
  scale_color_manual(values = color)+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.border = element_blank(), 
        axis.title = element_blank(),  
        axis.text = element_blank(), 
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'), 
        plot.background=element_rect(fill="white"))+         
  theme(
    legend.title = element_blank(), 
    legend.key=element_rect(fill='white'), 
    legend.text = element_text(size=20), 
    legend.key.size=unit(1,'cm') ) +  
  guides(color = guide_legend(override.aes = list(size=5))) 



#figs3a-------
blood_t_clone = subT@meta.data %>% 
  filter(group=='blood') %>%
  filter(Clone_type== "large") %>%
  pull(Clone_ID) %>% 
  unique()
subT@meta.data = subT@meta.data %>% 
  mutate(tissue_share = case_when(Clone_ID %in% blood_t_clone ~ 'Blood_shared',
                                  TRUE ~ 'Others'))

library(ggplot2)
library(Seurat)
library(dplyr)
subT@meta.data = subT @meta.data %>% 
  mutate(tissue_ttr = case_when(group=='blood' & tissue_share=='Others' ~ 'Blood_unshared',
                                group=='blood' & tissue_share=='Blood_shared'& Clone_type== "large"~ 'Blood_shared',
                                group=='tumor' & tissue_share=='Blood_shared'& Clone_type== "large" ~ 'Tissue_shared',
                                group=='tumor' & tissue_share!='Blood_shared' ~ 'Tissue_unshared',
                                TRUE ~'Blood_unshared'))
blood_b_clone = subT@meta.data %>% 
  filter(tissue_ttr=='Tissue_shared') %>% 
  pull(Clone_ID) %>% 
  unique()
subT@meta.data = subT@meta.data %>% 
  mutate(blood_share = case_when(Clone_ID %in% blood_b_clone ~ 'Blood_shared',
                                 TRUE ~ 'Others'))
subT@meta.data = subT @meta.data %>% 
  mutate(tissue_ttr = case_when(group=='blood' & blood_share=='Others' ~ 'Blood_unshared',
                                group=='blood' & blood_share=='Blood_shared'& Clone_type== "large"~ 'Blood_shared',
                                group=='tumor' & tissue_share=='Blood_shared'& Clone_type== "large" ~ 'Tissue_shared',
                                group=='tumor' & tissue_share!='Blood_shared' ~ 'Tissue_unshared',
                                TRUE ~  'Blood_unshared'))
umap = subT@reductions$umap@cell.embeddings %>%  
  as.data.frame() %>% 
  cbind(tissue_ttr = subT@meta.data$tissue_ttr)%>% 
  cbind(group = subT@meta.data$group)%>% 
  cbind(Response = subT@meta.data$Response)%>%
  cbind(celltype = subT@meta.data$cell_type)
data<-umap
data <- data[order(data$tissue_ttr, decreasing = T), ]
P <- ggplot(data, aes(x = umap_1, y = umap_2)) +  
  ggrastr::geom_point_rast(aes(color = tissue_ttr), size = 0.4 / .pt) +
  scale_color_manual(values = c('Tissue_unshared' = "#d2d2d4",'Tissue_shared' = '#76a2be',"Blood_unshared"="#d2d2d4",'Blood_shared'="#e1a428")) +
  theme(panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank(),  
        panel.border = element_blank(),  
        axis.title = element_blank(),  
        axis.text = element_blank(),  
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'),  
        plot.background = element_rect(fill = "white")) +       
  theme(
    legend.title = element_blank(),  
    legend.key = element_rect(fill = 'white'),  
    legend.text = element_text(size = 20),  
    legend.key.size = unit(1, 'cm'),
    legend.position = "none"
  ) +  
  guides(color = guide_legend(override.aes = list(size = 5)))
P
label_positions <- data %>%
  group_by(celltype) %>% 
  summarise(
    umap_1_median = median(umap_1),
    umap_2_median = median(umap_2),
    .groups = 'drop'
  )
P_with_simple_labels <- P +
  
  geom_text_repel(
    data = label_positions,
    aes(x = umap_1_median, y = umap_2_median, label = celltype),
    fontface = "plain",     
    color =  "black",       
    size = 3.5,       
    max.overlaps = Inf,     
    inherit.aes = FALSE     
  ) 
umap1 <- umap %>% filter(Response == "R")
umap2 <- umap %>% filter(Response  == "NR")
data<-umap1
label_positions <- data %>%
  group_by(celltype) %>% 
  summarise(
    umap_1_median = median(umap_1),
    umap_2_median = median(umap_2),
    .groups = 'drop'
  )
P1 <- ggplot(data, aes(x = umap_1, y = umap_2, color = tissue_ttr)) +  
  ggrastr::geom_point_rast(aes(color = tissue_ttr), size = 0.4 / .pt) +
  scale_color_manual(values = c('Tissue_unshared' = "#d2d2d4",'Tissue_shared' = '#76a2be',"Blood_unshared"="#d2d2d4",'Blood_shared'="#e1a428")) +
  theme(panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank(),  
        panel.border = element_blank(),  
        axis.title = element_blank(),  
        axis.text = element_blank(),  
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'),  
        plot.background = element_rect(fill = "white")) +       
  theme(
    legend.title = element_blank(),  
    legend.key = element_rect(fill = 'white'),  
    legend.text = element_text(size = 20),  
    legend.key.size = unit(1, 'cm'),
    legend.position = "none"
  ) +  
  guides(color = guide_legend(override.aes = list(size = 5)))
P1_with_simple_labels <- P1 +
  geom_text_repel(
    data = label_positions,
    aes(x = umap_1_median, y = umap_2_median, label = celltype),
    fontface = "plain",     
    color =  "black",       
    size = 3.5, 
    max.overlaps = Inf, 
    inherit.aes = FALSE    
  ) 
print(P1_with_simple_labels)


data<-umap2
label_positions <- data %>%
  group_by(celltype) %>% 
  summarise(
    umap_1_median = median(umap_1),
    umap_2_median = median(umap_2),
    .groups = 'drop'
  )
P2 <- ggplot(data, aes(x = umap_1, y = umap_2, color = tissue_ttr)) +  
  ggrastr::geom_point_rast(aes(color = tissue_ttr), size = 0.4 / .pt) +
  scale_color_manual(values = c('Tissue_unshared' = "#d2d2d4",'Tissue_shared' = '#76a2be',"Blood_unshared"="#d2d2d4",'Blood_shared'="#e1a428")) +
  theme(panel.grid.major = element_blank(),  
        panel.grid.minor = element_blank(),  
        panel.border = element_blank(),  
        axis.title = element_blank(),  
        axis.text = element_blank(),  
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'),  
        plot.background = element_rect(fill = "white")) +       
  theme(
    legend.title = element_blank(),  
    legend.key = element_rect(fill = 'white'),  
    legend.text = element_text(size = 20),  
    legend.key.size = unit(1, 'cm')  ,
    legend.position = "none"
  ) +  
  guides(color = guide_legend(override.aes = list(size = 5)))
P2_with_simple_labels <- P2 +
  
  geom_text_repel(
    data = label_positions,
    aes(x = umap_1_median, y = umap_2_median, label = celltype),
    fontface = "plain",     
    color =  "black",     
    size = 3.5,         
    max.overlaps = Inf,    
    inherit.aes = FALSE    
  ) 
P.total=wrap_plots(P1_with_simple_labels,P2_with_simple_labels)
P.total








#tumor---------
sce <- readRDS("Temra_tumor.rds")
Cellratio <- prop.table(table(sce$sub_cell_type, sce$Response), margin = 2)
Cellratio <- as.data.frame(Cellratio)
allcolour <- colorRampPalette(brewer.pal(12, "Paired"))(12)
library(ggplot2)
ggplot(Cellratio) + 
  geom_bar(aes(x =Var2, y= Freq, fill = Var1),stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+ 
  theme_classic() +
  labs(x='Sample',y = 'Ratio')+
  scale_fill_manual(values = allcolour)+
  theme(panel.border = element_rect(fill=NA,color="black", size=0.5, linetype="solid"))

#figs4b------
df<-read_xlsx("gene_signatures_tumor.xlsx")%>% as.data.frame()
obj<-sce
addm_List = list()
for (i in colnames(df)){
  addm_List[[i]] = df[,i][!is.na(df[,i])]
}
obj= Seurat::AddModuleScore(object = obj,features = addm_List,search = TRUE)
n = length(addm_List)
plot_df = FetchData(obj,vars = paste("Cluster", 1:n, sep = ""))
colnames(plot_df) = names(addm_List)

plot_df$annotation = obj$sub_cell_type
plot_df = plot_df %>% group_by(annotation) %>% summarise_all(.funs = mean)
plot_df = plot_df %>% column_to_rownames(var = "annotation")
plot_df = scale(plot_df)
col_fun <- circlize::colorRamp2(
  c(-2, 0, 3),
  c("#0F7B9F", "white", "#D83215")
)
plot_df = t(plot_df)
ComplexHeatmap::Heatmap(
  plot_df,
  col = col_fun,
  cluster_rows = T,
  cluster_columns = FALSE,
  row_names_side = "right",
  column_names_side = "bottom",
  column_names_rot = 90,
  name = "Z-score",
  heatmap_legend_param = list(
    legend_direction = "vertical",
    title_position = "topcenter",
    legend_width = unit(0.8, "inch"),
    title_gp = gpar(fontsize = 8),
    labels_gp = gpar(fontsize = 7)
  ),
  column_names_gp = grid::gpar(fontsize = 7),
  row_names_gp = grid::gpar(fontsize = 7),
  width = ncol(plot_df) * unit(0.12, "inch"),
  height = nrow(plot_df) * unit(0.12, "inch")
)
#figs4d-----
library(ROGUE)
library(ggrastr)
expr <- GetAssayData(sce, assay = 'RNA',layer = 'counts') %>% as.matrix()
meta <- sce@meta.data
expr <- matr.filter(expr, min.cells = 10, min.genes = 10)
ent.res <- SE_fun(expr)
SEplot(ent.res)
rogue.value <- CalculateRogue(ent.res, platform = "UMI")
gc()
rogue.res <- rogue(expr, labels = meta$sub_cell_type, samples = meta$sampleID, platform = "UMI", span = 0.6)
myColor <- c("#E41B1B", "#4376AC", "#48A75A", "#87638F", "#D87F32", "#737690", "#D690C6","#B17A7D", "#847A74", "#4285BF","#204B75", "#588257", "#B6DB7B")
plotData <- rogue.res %>%
  tidyr::gather(key = clusters, value = ROGUE) %>%
  filter(!is.na(ROGUE))
ggplot(data = plotData, aes(clusters, ROGUE, color = clusters)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter_rast(shape = 16, position = position_jitter(0.2)) +
  scale_color_manual(values = myColor) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 12, colour = "black"),
    axis.title = element_text(size = 13, colour = "black")
  ) +
  labs(x = "", y = "ROGUE index") +
  ylim(0.6, 1)



#blood----------
sce <- readRDS("Temra_blood.rds")

#fig2f-------
obj<-peri
obj$Response = as.factor(obj$Response)
p = yy_Dotplot(seuratObj = obj,
               genes = gene_list,
               group.by = "Response",
               dot.scale =6)

p<-p +
  theme(
    panel.spacing = unit(x = 0.2, units = "lines"),
    strip.background = element_blank(),
    text = element_text(size = 0),
    panel.grid = element_line(
      colour = "grey",
      linetype = "dashed",
      size = 0.5
    )
  ) + theme(
    axis.text.x = element_text(
      size = 12,
      angle = 90,
      hjust = 1,
      vjust = 0.5
    ),
    axis.text.y = element_text(size = 12),
  ) + xlab("") + ylab("") +
  theme(
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.position = 'bottom',
    legend.key.size = unit(0.15, "inch"),
    plot.margin = unit(c(0, 1, 0, 0), "char")
  ) +
  scale_radius(limits = c(0, 100), range = c(2, 6))
p
library(clusterProfiler) 
library(org.Hs.eg.db)
library(ggplot2)
#f2g----
peri<- subset(sce, idents = c("CD8T_Temra_CX3CR1" ))
Idents(peri) <- peri$Response
unique(peri$Response)
CELLDEG <- FindMarkers(peri, ident.1 = "R", ident.2 = "NR", verbose = FALSE)
Temra <- CELLDEG %>%dplyr::arrange(desc(avg_log2FC)) %>% 
  filter(avg_log2FC>0 & p_val_adj<0.05)%>%
  rownames()
library(clusterProfiler) 
library(org.Hs.eg.db)
library(ggplot2)

Genes <- bitr(Temra,  
              fromType = "SYMBOL", 
              toType = c("ENTREZID"), 
              OrgDb = org.Hs.eg.db) 
KEGG <- enrichKEGG(gene = Genes$ENTREZID,
                   organism = "hsa", 
                   keyType = "kegg",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 1,
                   qvalueCutoff = 1)
dotplot(KEGG)

















#f2c-----
slot(subT, "meta.data")$Clone_NUM<- cut(
  slot(subT, "meta.data")$Clone_NUM,
  breaks = c(0, 1, 5, 20, 100, Inf), 
  labels = c("Single (0 < X <= 1)", 
             "Small (1 < X <= 5)", 
             "Medium (5 < X <= 20)", 
             "Large (20 < X <= 100)", 
             "Hyperexpanded (100 < X)"),
  include.lowest = TRUE,  
  right = TRUE 
)
umap = subT@reductions$umap@cell.embeddings %>%  #坐标信息
  as.data.frame() %>% 
  cbind(Clone_NUM.subT_blood  = subT@meta.data$Clone_NUM)
data<-umap
a<-subT@meta.data
colorblind_vector <- rev(c("#0D0887FF", 
                           "#9C179EFF",
                           "#ED7953FF","#FA9E3BFF", "#F0F921FF"))
ggplot(data,aes(x= umap_1 , y = umap_2 ,color = Clone_NUM.subT_blood)) +  
  ggrastr::geom_point_rast(aes(umap_1,umap_2,color = Clone_NUM.subT_blood),size =.4/.pt)   +  
  scale_color_manual(values = colorblind_vector )+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.border = element_blank(), 
        axis.title = element_blank(),  
        axis.text = element_blank(), 
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'), 
        plot.background=element_rect(fill="white"))+         
  theme(
    legend.title = element_blank(), 
    legend.key=element_rect(fill='white'), 
    legend.text = element_text(size=20), 
    legend.key.size=unit(1,'cm') ) +  
  guides(color = guide_legend(override.aes = list(size=5)))





subT.meta <-read_xlsx("Strac.xlsx")
library("Startrac")
library("tictoc")
library("circlize")
tic("Startrac.run")
out2 <- Startrac.run(subT.meta, proj="CRC",verbose=F)
ggboxplot(as.data.table(out2@cluster.sig.data)[,][order(majorCluster),],
          x="majorCluster",y="value",palette = "npg",
          color = "index", add = "point", outlier.colour=NULL) +
  facet_wrap(~index,ncol=1,scales = "free_y") +
  theme(axis.text.x=element_text(angle = 60,hjust = 1))
a <- out2@cluster.data %>% 
  filter(aid != "CRC") %>% 
  dplyr::select(1, 2, 6)%>% 
  filter(majorCluster == "CD8T_Temra_CX3CR1") 
a <- a %>%
  mutate(aid = str_remove(aid, "_.*"))
a_wide <- a %>%
  dplyr::select(aid, majorCluster, gini) %>%
  pivot_wider(
    names_from = aid,         
    names_sort = TRUE,        
    values_from = gini,     
    values_fill = list(expa = NA)
  )
a_wide <- a_wide %>%
  column_to_rownames(var = "majorCluster")
write.csv(a_wide, "gini.csv")


a<-out2@cluster.data
a <- a %>%
  mutate(aid = str_remove(aid, "_.*"))
a_wide <- a %>%
  dplyr::select(aid, majorCluster, expa) %>% 
  pivot_wider(
    names_from = aid,           
    names_sort = TRUE,        
    values_from = expa,    
    values_fill = list(expa = NA)  
  )
a_wide <- a_wide %>%
  column_to_rownames(var = "majorCluster")
write.csv(a_wide, "expa.csv")

library(ggsci)
library(ggrepel)
#fig2d----
ggplot(blood,aes(x=expa,y=gini,col=majorCluster))+
  geom_point(size=7) + 
  labs(x = "STARTRAC-expa" , y = "STARTRAC-gini") + 
  theme_classic() + 
  theme(legend.position = "",
        panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid")) +
  scale_color_npg() + 
  geom_text_repel(aes(label = majorCluster), color = "black", vjust = -0.3, size =5)+
  theme(text = element_text(size =15))   

#fig2b-----
obj<-sce
Idents(obj) <- obj$sub_cell_type

obj$sub_cell_type <- factor(obj$sub_cell_type, levels = c(
  "CD8T_Temra_CX3CR1","CD8T_Early_Tem_GZMK","CD8T_MAIT_KLRB1", 
  "CD8T_Tem_CMC1","CD8T_Tn_SELL", "CD8T_Tprf_MKI67" 
))
obj$sub_cell_type = as.factor(obj$sub_cell_type)
gene_list <- list(
  c("GNLY", "FGFBP2","CX3CR1", "ZEB2","GZMB","GZMH"),
  c("GZMK", "CLDND1"),
  c("KLRB1", "SLC4A10", "CEBPD","NCR3"),
  c("CD74","HLA-DRA","CMC1"),
  c("SELL", "LEF1","LTB"),
  c("MKI67", "TYMS","MYBL2")
)
p = yy_Dotplot(seuratObj = obj,
               genes = gene_list,
               group.by = "sub_cell_type",
               dot.scale =6)
p<-p + theme(
  panel.spacing = unit(x = 0.2, units = "lines"),
  strip.background = element_blank(),
  text = element_text(size = 0),
  panel.grid = element_line(
    colour = "grey",
    linetype = "dashed",
    size = 0.5
  )
) + theme(
  axis.text.x = element_text(
    size = 12,
    angle = 90,
    hjust = 1,
    vjust = 0.5
  ),
  axis.text.y = element_text(size = 12),
) + xlab("") + ylab("") +
  theme(
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.position = 'bottom',
    legend.key.size = unit(0.15, "inch"),
    plot.margin = unit(c(0, 1, 0, 0), "char")
  ) +
  scale_radius(limits = c(0, 100), range = c(0,6))
p


#fig2e----
meta_data <-sce@meta.data
meta_data$sub_cell_type <- as.character(meta_data$sub_cell_type)
meta_data$sub.cell.type <- ifelse(meta_data$sub_cell_type == "CD8T_Temra_CX3CR1", 
                                  meta_data$sub_cell_type, 
                                  "CD8T_CX3CR1-")
unique(meta_data$sub.cell.type )
unique(meta_data$sub_cell_type )
sce@meta.data <- meta_data
Idents(sce) <- "sub.cell.type"
all_markers = Seurat::FindMarkers(sce,
                                  ident.1 = "CD8T_Temra_CX3CR1",ident.2 = "CD8T_CX3CR1-",
                                  test.use = "wilcox",
                                  min.pct = 0.1,logfc.threshold = 0.25)
all_markers$gene = rownames(all_markers)

GO_a <- function(interest_gene, global_gene) {
  require(clusterProfiler)
  
  # Convert gene symbols to ENTREZ IDs for interest and global genes
  gene_entrez_id2GO <-
    clusterProfiler::bitr(interest_gene, "SYMBOL", "ENTREZID", "org.Hs.eg.db", drop = TRUE)$ENTREZID
  
  universe_gene_entrez_id2GO <-
    clusterProfiler::bitr(global_gene, "SYMBOL", "ENTREZID", "org.Hs.eg.db", drop = TRUE)$ENTREZID
  
  # Perform GO enrichment analysis and simplify results
  enr_res <- clusterProfiler::enrichGO(
    gene = gene_entrez_id2GO,
    universe = universe_gene_entrez_id2GO,
    ont = "BP",
    OrgDb = 'org.Hs.eg.db')
  enr_res2 <- clusterProfiler::simplify(enr_res)
  
  # Generate plots
  p1 <- goplot(enr_res)
  p2 <- barplot(enr_res2, showCategory = 20, color = "p.adjust")
  
  # Return results and plots as a list
  list(go_res = enr_res,
       go_res_simplify = enr_res2,
       p1 = p1,p2 = p2)
}

GCB_c01 = all_markers %>% filter(p_val_adj < 0.05, avg_log2FC < -0.25)
GCB_c02 = all_markers %>% filter(p_val_adj < 0.05, avg_log2FC > 0.25)

library(clusterProfiler)
library(org.Hs.eg.db)

GCB_C01_go = GO_a(rownames(GCB_c01),rownames(sce))
GCB_C02_go = GO_a(rownames(GCB_c02),rownames(sce))

process_GO <- function(GO_data, annotation) {
  GO_data$go_res_simplify@result %>%
    head(10) %>%mutate(annotation = annotation,
                       log10q = -log10(abs(qvalue)))}
GO_result <- bind_rows(
  process_GO(GCB_C02_go, "CD8T_Temra_CX3CR1"),
  process_GO(GCB_C01_go, "CD8T_CX3CR1-"))



GO_result$log10q = ifelse(GO_result$annotation =="CD8T_Temra_CX3CR1", GO_result$log10q * -1, GO_result$log10q)
GO_result$label_hjust=ifelse(GO_result$log10q>0,1,0)
GO_result <- GO_result[-3, ]
GO_result <- GO_result[-10, ]
GO_result <- GO_result[-7, ]
GO_result$log10q = -GO_result$log10q
ggplot(GO_result) +
  geom_bar(aes(
    x = reorder(Description, log10q),
    y = log10q,
    fill = annotation
  ),
  stat = "identity",
  color = "white") +
  geom_text(aes(
    x = reorder(Description,log10q),
    y = 0,
    label = Description,
    hjust = label_hjust
  ),
  size =15* 0.35,
  angle = 0) +
  scale_fill_manual(
    name = "",
    values = c("CD8T_Temra_CX3CR1" = "#d83215", "CD8T_CX3CR1-" = "#0f7b9f")
  ) +
  coord_flip() +
  cowplot::theme_cowplot() +
  theme(
    axis.text.x = element_text(size = 15),
    text = element_text(size = 15),
    axis.line = element_line(size = 0.3),
    axis.ticks = element_line(size = 0.3),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.border = element_blank(),
    legend.position = "none"
  ) +
  labs(x = "", y = "") +
  ylim(-21, 21)









cell_type_levels<-unique(sce$sub_cell_type)
n_colors <- length(cell_type_levels)
paired_colors <- colorRampPalette(brewer.pal(6, "Paired"))(n_colors)
color <- setNames(paired_colors, cell_type_levels)
table(Idents(sce))
umap = sce@reductions$umap@cell.embeddings %>%
  as.data.frame() %>% 
  cbind(cell_type = sce@meta.data$sub_cell_type)%>% 
  cbind(tissue = sce@meta.data$group)

data<-umap
P <- ggplot(data, aes(x = umap_1, y = umap_2, color = cell_type)) +  
  ggrastr::geom_point_rast(size = .01 / .pt) +   
  scale_color_manual(values = color) +
  theme(
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank(),  
    panel.border = element_blank(),  
    axis.title = element_blank(),  
    axis.text = element_blank(),  
    axis.ticks = element_blank(),
    panel.background = element_rect(fill = 'white'),  
    plot.background = element_rect(fill = "white")
  ) +       
  theme(
    legend.title = element_blank(),  
    legend.key = element_rect(fill = 'white'),  
    legend.text = element_text(size = 20),  
    legend.key.size = unit(1, 'cm')
  ) +  
  guides(color = guide_legend(override.aes = list(size = 5)))

label_positions <- data %>%
  group_by(cell_type) %>% 
  summarise(
    umap_1_median = median(umap_1),
    umap_2_median = median(umap_2),
    .groups = 'drop'
  )
P_with_simple_labels <- P +
  
  geom_text_repel(
    data = label_positions,
    aes(x = umap_1_median, y = umap_2_median, label = cell_type),
    fontface = "plain",      
    color =  "black",
    size = 3.5,   
    max.overlaps = Inf, 
    inherit.aes = FALSE
  ) +
  theme(legend.position = "none")
print(P_with_simple_labels)


#figs5b-------
df<-read_xlsx("gene_signatures.xlsx")%>% as.data.frame()
addm_List = list()
for (i in colnames(df)){
  addm_List[[i]] = df[,i][!is.na(df[,i])]
}
obj<-sce
obj= Seurat::AddModuleScore(object = obj,features = addm_List,search = TRUE)

n = length(addm_List)
plot_df = FetchData(obj,vars = paste("Cluster", 1:n, sep = ""))
colnames(plot_df) = names(addm_List)

plot_df$annotation = obj$sub_cell_type
plot_df = plot_df %>% group_by(annotation) %>% summarise_all(.funs = mean)
plot_df = plot_df %>% column_to_rownames(var = "annotation")
plot_df = scale(plot_df)
col_fun <- circlize::colorRamp2(
  c(-2, 0, 3),
  c("#0F7B9F", "white", "#D83215")
)
plot_df = t(plot_df)
ComplexHeatmap::Heatmap(
  plot_df,
  col = col_fun,
  cluster_rows = T,
  cluster_columns = FALSE,
  row_names_side = "right",
  column_names_side = "bottom",
  column_names_rot = 90,
  name = "Z-score",
  heatmap_legend_param = list(
    legend_direction = "vertical",
    title_position = "topcenter",
    legend_width = unit(0.8, "inch"),
    title_gp = gpar(fontsize = 8),
    labels_gp = gpar(fontsize = 7)
  ),
  column_names_gp = grid::gpar(fontsize = 7),
  row_names_gp = grid::gpar(fontsize = 7),
  width = ncol(plot_df) * unit(0.12, "inch"),
  height = nrow(plot_df) * unit(0.12, "inch")
)





#figs5c-e----
df<-read_xlsx("gene_signatures.xlsx")%>% as.data.frame()
addm_List = list()
for (i in colnames(df)){
  addm_List[[i]] = df[,i][!is.na(df[,i])]
}
obj<-sce
obj= Seurat::AddModuleScore(object = obj,features = addm_List,search = TRUE)
n = length(addm_List)
plot_df = FetchData(obj,vars = paste("Cluster", 1:n, sep = ""))
colnames(plot_df) = names(addm_List)

plot_df$annotation = obj$sub_cell_type


plot_df$Response <- obj$Response
plot_df$annotation = paste0(plot_df$annotation,'_',plot_df$Response)
plot_df <- plot_df[,-6]
plot_df <- plot_df %>%
  filter(annotation %in% c("CD8T_Temra_CX3CR1_R", "CD8T_Temra_CX3CR1_NR"))

cell_palette <- c("#377EB8", "#E41A1C")
unique(plot_df$annotation)
column_names <- colnames(plot_df)[1:9]
unique(plot_df$annotation)
for (i in seq_along(column_names)) {
  p <- ggplot(plot_df,
              aes(x = annotation, y = get(column_names[i]), fill = annotation)) +
    geom_violin(width = 0.8, color = "black", size = 0.5) +
    geom_boxplot(width = 0.2, fill = "white", alpha = 1) +
    stat_compare_means(aes(label = ..p.signif..), label.x = 1.5, label.y = 0.75) +
    scale_fill_manual(values = cell_palette) +
    theme(
      legend.position = "right",
      panel.background = element_rect(fill = "white"), 
      plot.background = element_rect(fill = "white"), 
      axis.line = element_line(color = "black"), 
      axis.text.x = element_text(color = "black"), 
      axis.text.y = element_text(color = "black") 
    ) +
    labs(x = "", y = column_names[i])
  
  plot_title <- paste("P", i, " - ", column_names[i], sep = "")
  p <- p + ggtitle(plot_title)
  ggsave(paste0("P1", i, ".pdf"), p, width = 8, height = 6)
}


#figs5a----
Cellratio <- prop.table(table(ratio$sub_cell_type,ratio$Response), margin = 2)
Cellratio <- as.data.frame(Cellratio)
colourCount = length(unique(Cellratio$Var1))
colors <-c("#ede6df","#ffc100", "#649dcf","#959595","#a199be", "#f29c63", "#BABCDB","#9C99C8", 
           "#C2E599", "#9C99C8", "#7F7DB9", "#6A51A2", "#4A1386")
ggplot(Cellratio,aes(x = Var2, y = Freq, fill = Var1))+ 
  geom_bar(position="fill",width = 0.7,size = 0.5,colour = '#222222', stat = "identity")+ 
  scale_fill_manual(values = colors) +   
  theme(panel.grid = element_blank(),        
        panel.background = element_rect(fill = "transparent",colour = NA),    
        axis.line.x = element_line(colour = "black") ,        axis.line.y = element_line(colour = "black") ,      
        plot.title = element_text(lineheight=.8, face="bold", hjust=0.5, size =16)  )+
  labs(y="Percentage")+RotatedAxis()
