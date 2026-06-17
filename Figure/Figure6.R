library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)


load("sample9.RData")

DefaultAssay(sample9) <- "SCT"
slc_expr <- FetchData(sample9, vars = "SLC24A3")  
apa_idx <- which(sample9$cell_type == "APA")
sample9$cell_type <- as.character(sample9$cell_type)
apa_pos_idx <- apa_idx[ slc_expr[apa_idx, "SLC24A3"] > 0 ]
apa_neg_idx <- setdiff(apa_idx, apa_pos_idx)
sample9$cell_type[apa_pos_idx] <- "APA_SLC24A3_pos"
sample9$cell_type[apa_neg_idx] <- "APA_SLC24A3_neg"
sample9$cell_type <- factor(sample9$cell_type)

table(sample9$cell_type)
p_celltype <- SpatialDimPlot(sample9,group.by = "cell_type",label = TRUE,label.size = 3)
p_slc <- SpatialFeaturePlot(sample9,features = "SLC24A3",pt.size.factor = 2) + theme(legend.position = "right")
p_celltype + p_slc + plot_layout(ncol = 2)


library(decoupleR)
library(mistyR)
library(future)
library(progeny)
library(purrr)
library(distances)
library(readr)
library(tidyr)
library(readxl)
library(ggpubr)


csea_df <- read_excel("CancerSEA_12states_genes.xlsx")
colnames(csea_df) <- c("state", "gene")
DefaultAssay(sample9) <- "SCT"
genes_use <- rownames(sample9[["SCT"]])

csea_df <- csea_df %>%
  filter(gene %in% genes_use)

csea_list <- split(csea_df$gene, csea_df$state)
length(csea_list)
names(csea_list)  


DefaultAssay(sample9) <- "SCT"

sample9 <- AddModuleScore(
  object   = sample9,
  features = csea_list, 
  assay    = "SCT",
  name     = "CSEA_"
)

new_cols <- tail(colnames(sample9@meta.data), length(csea_list))

state_names <- names(csea_list)  
stopifnot(length(state_names) == length(new_cols))
colnames(sample9@meta.data)[match(new_cols, colnames(sample9@meta.data))] <-
  paste0("CSEA_", state_names)
colnames(sample9@meta.data)[grepl("^CSEA_", colnames(sample9@meta.data))]

SpatialFeaturePlot(sample9, features = "CSEA_EMT",pt.size.factor = 2)
SpatialFeaturePlot(sample9, features = c("CYP11B2"), pt.size.factor = 2)
SpatialFeaturePlot(sample9, features = c("SLC24A3"), pt.size.factor = 2)

sample9$Group3 <- NA
sample9$Group3[sample9$cell_type %in% c("APA_SLC24A3_neg", "APA_SLC24A3_pos")] <- "APA"
sample9$Group3[sample9$cell_type %in% c("APM")] <- "APM"
sample9$Group3[is.na(sample9$Group3)] <- "Adjacent"   # 剩下的全归为邻近组织
sample9$Group3 <- factor(sample9$Group3, levels = c("APA", "APM", "Adjacent"))

df <- FetchData(sample9, vars = c("CSEA_EMT", "Group3"))
ggviolin(
  df, 
  x = "Group3", 
  y = "CSEA_EMT", 
  fill = "Group3",
  palette = c("#d73027","#fc8d59","#4575b4"),    # 你可以换颜色
  add = "boxplot",
  add.params = list(fill="white")
) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.signif",
    comparisons = list(
      c("APA", "APM"),
      c("APA", "Adjacent"),
      c("APM", "Adjacent")
    )
  ) +
  theme_bw() +
  ggtitle("EMT score across APA / APM / Adjacent groups")
VlnPlot(sample9,
        features = c("CSEA_Apoptosis", "CSEA_Proliferation"),
        group.by = "cell_type", pt.size = 0)

FeaturePlot(
  sample9,
  features = c("CSEA_Apoptosis", "CSEA_Proliferation"),
  reduction = "umap"
)

state_cols <- colnames(sample9@meta.data)[grepl("^CSEA_", colnames(sample9@meta.data))]

pdf("CancerSEA_violin_by_celltype_sample9.pdf", width = 10, height = 5)
for (f in state_cols) {
  p <- VlnPlot(
    sample9,
    features = f,
    group.by = "cell_type",
    pt.size  = 0
  ) + ggtitle(f)
  
  print(p)
}

dev.off()



###APA
apa_slc <- subset(sample9,subset = cell_type %in% c("APA_SLC24A3_pos", "APA_SLC24A3_neg"))
table(apa_slc$cell_type)

pvals <- setNames(numeric(length(state_cols)), state_cols)
for (f in state_cols) {
  df <- FetchData(
    apa_slc,
    vars = c(f, "cell_type")
  )
  colnames(df) <- c("score", "group")
    df <- df %>% filter(!is.na(score))
  if (length(unique(df$group)) == 2) {
    wt <- wilcox.test(score ~ group, data = df)
    pvals[f] <- wt$p.value
  } else {
    pvals[f] <- NA_real_
  }
}

fdrs <- p.adjust(pvals, method = "BH")
data.frame(
  feature = names(pvals),
  p_value = pvals,
  FDR     = fdrs
) %>%
  arrange(FDR)


pdf("CancerSEA_violin_SLC24A3_pos_vs_neg_APA_Spatial_integrated_with_pvalues.pdf",
    width =5, height = 4)

for (f in state_cols) {
  df <- FetchData(apa_slc, vars = c(f, "cell_type"))
  colnames(df) <- c("score", "group")
  
  wt <- wilcox.test(score ~ group, data = df)
  p_raw <- wt$p.value
  p_lab <- formatC(p_raw, format = "e", digits = 2)
  
  title_text <- paste0(f, "\nWilcoxon p = ", p_lab)
  
  p <- VlnPlot(
    apa_slc,
    features = f,
    group.by = "cell_type",
    pt.size  = 0
  ) +
    ggtitle(title_text) +
    theme(
      plot.title   = element_text(hjust = 0.5, size = 12),
      axis.title.x = element_blank()
    )
  
  print(p)
}
dev.off()


apa_slc <- subset(
  sample9,
  subset = cell_type %in% c("APA_SLC24A3_neg", "APA_SLC24A3_pos")
)
apa_slc$group <- factor(
  apa_slc$cell_type,
  levels = c("APA_SLC24A3_neg", "APA_SLC24A3_pos")
)

state_cols <- c(
  "CSEA_Angiogenesis","CSEA_Apoptosis","CSEA_EMT",
  "CSEA_Quiescence","CSEA_Hypoxia","CSEA_Differentiation"
)

library(patchwork)
plot_list <- list()

for (f in state_cols) {
  
  p <- VlnPlot(
    apa_slc,
    features = f,
    group.by = "group",
    pt.size  = 0,
    combine  = FALSE 
  )[[1]] +
    
    geom_boxplot(
      width = 0.15,
      position = position_dodge(width = 0.9),
      outlier.shape = NA,
      fill = "white",
      color = "black",
      linewidth = 0.4
    ) +
    
    theme_classic() +
    theme(
      axis.title.x = element_blank(),
      axis.text.x  = element_text(angle = 45, hjust = 1)
    )
  
  plot_list[[f]] <- p
}

p_stacked_fixed <- wrap_plots(plot_list, ncol = 3)

ggsave(
  "Stacked_Violin_SLC24A3_with_box_fixed.pdf",
  p_stacked_fixed,
  width = 12,
  height = 7
)

SpatialFeaturePlot(sample9, features = "CSEA_Angiogenesis",pt.size.factor = 2)
SpatialFeaturePlot(sample9, features = "CSEA_Apoptosis",pt.size.factor = 2)
SpatialFeaturePlot(sample9, features = "CSEA_EMT",pt.size.factor = 2)
SpatialFeaturePlot(sample9, features = "CSEA_Hypoxia",pt.size.factor = 2)
SpatialFeaturePlot(sample9, features = "CSEA_Differentiation",pt.size.factor = 2)
SpatialFeaturePlot(sample9, features = "CSEA_Quiescence",pt.size.factor = 2)


state_cols <- c(
  "CSEA_Angiogenesis","CSEA_Apoptosis","CSEA_EMT",
  "CSEA_Quiescence"
)

df_all <- FetchData(apa_slc, vars = c("group", state_cols))
summary_list <- lapply(state_cols, function(f) {
  df <- df_all[, c("group", f)]
  colnames(df) <- c("group", "score")
    stats <- df %>%
    group_by(group) %>%
    summarise(
      median = median(score, na.rm = TRUE),
      q25    = quantile(score, 0.25, na.rm = TRUE),
      q75    = quantile(score, 0.75, na.rm = TRUE),
      .groups = "drop"
    )
  
  wt <- wilcox.test(score ~ group, data = df)
  
  out <- tibble(
    feature      = f,
    median_neg   = stats$median[stats$group == "APA_SLC24A3_neg"],
    q25_neg      = stats$q25[stats$group == "APA_SLC24A3_neg"],
    q75_neg      = stats$q75[stats$group == "APA_SLC24A3_neg"],
    median_pos   = stats$median[stats$group == "APA_SLC24A3_pos"],
    q25_pos      = stats$q25[stats$group == "APA_SLC24A3_pos"],
    q75_pos      = stats$q75[stats$group == "APA_SLC24A3_pos"],
    delta_median = median_neg - median_pos,
    p_value      = wt$p.value
  )
  out
})

summary_tbl <- bind_rows(summary_list) %>%
  mutate(
    FDR = p.adjust(p_value, method = "fdr")
  )

summary_tbl



library(mistyR)

state_cols <- colnames(sample9@meta.data)[grepl("^CSEA_", colnames(sample9@meta.data))]
states_tbl <- as_tibble(sample9@meta.data[, state_cols, drop = FALSE])

geom_raw <- GetTissueCoordinates(sample9)  
str(geom_raw)

geometry <- geom_raw[, c("x", "y")]
rownames(geometry) <- geom_raw$cell


geometry <- geometry[rownames(sample9@meta.data), , drop = FALSE]
str(geometry)
summary(geometry)

misty.views <- create_initial_view(states_tbl) %>% add_juxtaview(geometry, neighbor.thr = 100) %>% add_paraview(geometry, l = 20)
names(misty.views)


run_misty(misty.views, outdir = "misty_cancersea_sample9")
misty_results <- collect_results("results")

names(misty_results$importances.aggregated %>% distinct(view))

misty_results %>%plot_interaction_heatmap(
  view   = "intra", 
  clean  = TRUE,
  cutoff = 0      
)


misty_results %>%
  plot_interaction_heatmap(
    view   = "juxta.100",  
    clean  = TRUE,
    cutoff = 0
  )

misty_results %>%
  plot_interaction_heatmap(
    view   = "para.20",
    clean  = TRUE,
    cutoff = 0
  )


state_cols <- grep("^CSEA_", colnames(sample9@meta.data), value = TRUE)
states_tbl <- sample9@meta.data[, state_cols, drop = FALSE]

celltype_mat <- model.matrix(~ cell_type - 1, data = sample9@meta.data)
colnames(celltype_mat) <- gsub("^cell_type", "", colnames(celltype_mat))

markers_tbl <- as_tibble(cbind(states_tbl, celltype_mat))

geom_raw <- GetTissueCoordinates(sample9)
geometry <- geom_raw[, c("x", "y")]
rownames(geometry) <- geom_raw$cell
geometry <- geometry[rownames(sample9@meta.data), , drop = FALSE]

misty_ct.views <- create_initial_view(markers_tbl) %>%
  add_juxtaview(geometry, neighbor.thr = 100) %>%
  add_paraview(geometry, l = 20)


run_misty(misty_ct.views, outdir = "results_ct")
misty_ct_results <- collect_results("results")

misty_ct <- misty_ct_results
misty_ct$importances.aggregated <- misty_ct_results$importances.aggregated %>%
  filter(
    view      == "intra",
    Target    %in% state_cols,
    Predictor %in% colnames(celltype_mat)
  ) %>%
  mutate(view = "intra_ct")

misty_ct %>% plot_interaction_heatmap("intra_ct", clean = TRUE, cutoff = 0)



state_cols    <- grep("^CSEA_", colnames(sample9@meta.data), value = TRUE)
celltype_cols <- colnames(celltype_mat)

imp_intra <- misty_ct_results$importances.aggregated %>%
  filter(view == "intra")

all_pairs <- expand.grid(
  Target    = state_cols,
  Predictor = celltype_cols,
  stringsAsFactors = FALSE
)

imp_full <- all_pairs %>%
  left_join(imp_intra, by = c("Target", "Predictor")) %>%
  mutate(
    view       = "intra_ct",
    importance = ifelse(is.na(Importance), 0, Importance)
  )

misty_ct_full <- misty_ct_results
misty_ct_full$importances.aggregated <- imp_full

misty_ct_full %>%
  plot_interaction_heatmap(
    view   = "intra_ct",
    clean  = FALSE,     
    cutoff = 0        
  )




state_cols <- colnames(sample9@meta.data)[grepl("^CSEA_", colnames(sample9@meta.data))]
states_tbl <- sample9@meta.data[, state_cols, drop = FALSE]

celltype_mat <- model.matrix(~ cell_type - 1, data = sample9@meta.data)
colnames(celltype_mat) <- gsub("^cell_type", "", colnames(celltype_mat))

markers_df <- cbind(states_tbl, celltype_mat)
markers_tbl <- as_tibble(markers_df)

celltype_cols <- colnames(celltype_mat)

misty_ct.views <- create_initial_view(markers_tbl) %>%
  add_juxtaview(geometry, neighbor.thr = 100) %>%   
  add_paraview(geometry, l = 20)                 

names(misty_ct.views)



run_misty(misty_ct.views,  outdir = "misty_cancersea_sample9")
misty_results <- collect_results("results")

imp_intra_ct <- misty_results$importances.aggregated %>%
  filter(
    view      == "intra",              
    Target    %in% state_cols,              
    Predictor %in% celltype_cols           
  )

mat_intra_ct <- imp_intra_ct %>%
  select(Target, Predictor, Importance) %>%
  pivot_wider(names_from = Predictor, values_from = Importance) %>%
  as.data.frame()

rownames(mat_intra_ct) <- mat_intra_ct$Target
mat_intra_ct$Target <- NULL

row_order <- state_cols  
col_order <- sort(celltype_cols) 

mat_intra_ct <- mat_intra_ct[row_order, col_order, drop = FALSE]

library(pheatmap)

pheatmap(
  mat_intra_ct,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "intra_ct: CancerSEA states vs cell types",
  color = colorRampPalette(c("white", "lightblue", "navy"))(50)
)

pheatmap(
  mat_intra_ct,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "intra_ct: CancerSEA states vs cell types",
  color = colorRampPalette(c("white", "lightblue", "navy"))(50),
  border_color = NA    
)




