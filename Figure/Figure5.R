################################Figure 5A################################
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(harmony)
library(data.table) 
library(Matrix)
library(pheatmap)

load("sce.RData")

sce_sct <- SCTransform(sce)
sce_sct <- RunPCA(sce_sct, verbose=F)


sce_sct_harm <- IntegrateLayers(object = sce_sct,  method = HarmonyIntegration, normalization.method = "SCT",  verbose = FALSE)
sce_sct_harm[["RNA"]] <- JoinLayers(sce_sct_harm[["RNA"]])
Seurat::ElbowPlot(sce_sct_harm, ndims = 50)
sce_sct_harm <- FindNeighbors(sce_sct_harm, reduction = "harmony", dims = 1:20)
sce_sct_harm <- FindClusters(sce_sct_harm, resolution = 0.7)
sce_sct_harm <- RunUMAP(sce_sct_harm, dims = 1:20, reduction = "harmony")

sce_sct_harm$celltype <- "no"
sce_sct_harm$celltype[which(sce_sct_harm$seurat_clusters %in% c("0",'1',"2"))] <- "APA"
sce_sct_harm$celltype[which(sce_sct_harm$seurat_clusters %in% c('4',"6"))] <- "zG"
sce_sct_harm$celltype[which(sce_sct_harm$seurat_clusters %in% c('3',"10"))] <- "zF/zR"
sce_sct_harm$celltype[which(sce_sct_harm$seurat_clusters %in% c('12'))] <- "Medullary cells"
sce_sct_harm$celltype[which(sce_sct_harm$seurat_clusters %in% c('5',"9","16"))] <- "Myeloid cells"
sce_sct_harm$celltype[which(sce_sct_harm$seurat_clusters %in% c('7',"11","14","15"))] <- "Fibroblasts & capsules"
sce_sct_harm$celltype[which(sce_sct_harm$seurat_clusters %in% c("8"))] <- "Endothelial"
sce_sct_harm$celltype[which(sce_sct_harm$seurat_clusters %in% c('13'))] <- "Lymphoid cells"

DotPlot(sce_sct_harm, features = select, col.min = 0,group.by = "celltype")+coord_flip()
DimPlot(sce_sct_harm, reduction = "umap", group.by = "celltype", label = T)

mycols <- c(
  "#4E79A7", "#F28E2B", "#E15759", "#76B7B2",
  "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7",
  "#9C755F", "#BAB0AC",
  "#1B9E77", 
  "#D95F02",  
  "#7570B3"  
)
DimPlot(sce_sct_harm, reduction = "umap", cols = mycols, label = T, pt.size = 0.5, group.by = "celltype")

################################Figure 5B################################
select=c("CYP11B2","KCNJ5","PCP4", #APA
         "ANO4","VCAN",# zG
         "GSTA1","APOC1",#zR#zR
         "HIF1A","MC2R",#zF
         "CHGA","CHGB",#Medulla
         'CD163',"CSF1R",#Myeloid cells
         'COL1A2',"LAMA2","RSPO3",#Fibroblasts
         "FLT1","TEK", #VEC
         "CD96","PRF1"#Lymphoid
)

unique(sce_sct_harm$celltype)
cell_order <- c(
  "Lymphoid cells",
  "Endothelial",
  "Fibroblasts & capsules",
  "Myeloid cells",
  "Medullary cells",
  "zF/zR",
  "zG",
  "APA"
)

sce_sct_harm$celltype <- factor(
  sce_sct_harm$celltype,
  levels = cell_order
)

marker_dotplot <- DotPlot(object = sce_sct_harm, features = select,scale = T,group.by ='celltype')+ 
  RotatedAxis()+ ggtitle("Marker Genes")+ 
  theme(plot.title = element_text(hjust = 0.5)) +xlab('') + scale_color_gradientn(values = seq(0,1,0.2),colours = c('#330066','#336699','#D7C969','#cc2a36'))

################################Figure 5C################################
gwas <- c(
  "IGF2", "ARHGAP24", "FURIN", "ITGB5", "KCNH2", "KDM6B", "ACHE",
  "DPF3", "MRC2", "NPR3", "HELLS", "FHL3", "TIE1", "ACADVL", "CLN8",
  "EPB41L2", "PAWR", "PHACTR1", "PHACTR4", "TPM1", "GIGYF1",
  "ADAMTS9", "MXD3", "CEP85L", "ARHGAP42", "THSD4", "EPN2", "ADCY3",
  "TMEM116", "SLC16A1", "SENP7", "SLC24A3", "FBN2", "SBF2", "CD151",
  "TCF7L1", "NBEAL1", "FES", "MAP1B", "COL21A1", "FNDC1", "PHIP", "PLCE1")

obj <- sce_sct_harm 
all_genes <- rownames(obj)
pleio_genes_use <- intersect(gwas, all_genes)
setdiff(gwas, pleio_genes_use)  


obj <- AddModuleScore(
  obj,
  features = list(pleio_genes_use),
  name = "pleio43"
)

grep("pleio43", colnames(obj@meta.data), value = TRUE)


df <- FetchData(obj, vars = c("pleio431", "celltype"))
cell_order <- df %>%
  group_by(celltype) %>%
  summarise(med_pleio = median(pleio431, na.rm = TRUE)) %>%
  arrange(desc(med_pleio)) %>%
  pull(celltype)

obj$celltype <- factor(obj$celltype, levels = cell_order)
VlnPlot(obj,features = "pleio431",group.by = "celltype",pt.size = 0) + NoLegend()


################################Figure 5D################################
avg_expr <- AverageExpression(
  obj,
  assays   = "SCT",
  features = gwas,
  group.by = "celltype"
)$SCT  

cell_order <- c(
  "APA",
  "zG",
  "zF/zR", 
  "Medullary cells",
  "Myeloid cells",
  "Fibroblasts & capsules",
  "Endothelial",
  "Lymphoid cells"
)

cell_order_use <- intersect(cell_order, colnames(avg_expr))
avg_expr <- avg_expr[, cell_order_use]

p1 <- pheatmap(
  avg_expr,
  scale = "row",             
  clustering_method = "complete",
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  cluster_cols = FALSE       
)
ggsave("heatmap.pdf", plot = p1, width = 4, height = 7)

################################Figure 5E################################
library(Nebulosa)
library(ggnetwork)
plot_density(sce_sct_harm, features = c("CYP11B2","SLC24A3"),
             pal = 'magma', raster = T, size = 0.8) &
  theme_blank()&
  theme(legend.frame = element_rect(colour = "black"),
        legend.ticks = element_line(colour = "black", linewidth  = 0),
        legend.key.width = unit(0.3, "cm"),
        legend.key.height = unit(0.8, "cm"),
        legend.title = element_text(color = 'black', face = "bold", size=8))

################################Figure 5F################################
count_matrix <- GetAssayData(seurat_obj, layer = "counts")
seurat_obj <- FindVariableFeatures(object=seurat_obj, selection.method="vst", nfeatures=10000)
high_variable_genes <- VariableFeatures(seurat_obj)
input_data <- as.data.frame(count_matrix[unique(c(target_gene_name, high_variable_genes)),])

ko_analysis_result <- scTenifoldKnk(countMatrix = input_data,
                                    gKO = target_gene_name,    
                                    qc = TRUE,               
                                    qc_mtThreshold = 0.2,      
                                    qc_minLSize = 1000,       
                                    nc_nNet = 10,              
                                    nc_nCells = 500          
)


diff_regulation_df <- ko_analysis_result$diffRegulation
diff_regulation_df <- diff_regulation_df[diff_regulation_df$gene != target_gene_name, ]
significant_diff_table <- diff_regulation_df[diff_regulation_df$p.adj<0.05,]
write.table(significant_diff_table, file="sigDiff.txt", sep="\t", quote=F, row.names=F)

diff_regulation_df$log_p.adj <- -log10(diff_regulation_df$p.adj)
diff_regulation_df$significant <- ifelse(diff_regulation_df$p.adj < 0.05, "Significant", "Not significant")
labeled_significant_genes <- subset(diff_regulation_df, p.adj < 0.05)

y_axis_upper_limit <- quantile(diff_regulation_df$log_p.adj, 0.999, na.rm = TRUE)
p2=ggplot(diff_regulation_df, aes(x=Z, y=log_p.adj, color=significant)) +
  geom_point(alpha=0.7, size=1) +
  scale_color_manual(values = c("Significant" = "red", "Not significant" = "gray50")) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="red") +
  geom_text_repel(data=labeled_significant_genes, aes(label=gene), size=3, max.overlaps=50) +
  labs(title="", x="Z-score", y="-log10(p.adj)") +
  theme_classic() + 
  coord_cartesian(ylim = c(0, y_axis_upper_limit)) + theme(legend.position = "none")
pdf(file="vol.pdf", width=6, height=5)
print(p2)
dev.off()

################################Figure 5G and H################################
GraphPad Prism (Version 10.4.1) 
