################################Figure 3A################################

library(ggVennDiagram)
library(ggplot2)
library(openxlsx)

SMR  <- read.table("SMR.txt",  header = TRUE, sep = "\t", stringsAsFactors = FALSE)$Gene
TWAS <- read.table("TWAS.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)$Gene
PoPS <- read.table("PoPS.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)$Gene
mBAT <- read.table("mBAT.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)$Gene



size_table <- data.frame(
  Method = names(gene_list),
  Gene_number = sapply(gene_list, length)
)


p <- ggVennDiagram(
  gene_list,
  label = "count",
  label_alpha = 0
) +
  scale_fill_gradient(low = "white", high = "#F4C430") +
  theme_void() +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold")
  ) +
  ggtitle("Overlap of SMR, TWAS, PoPS and mBAT gene lists")

ggsave("Four_method_Venn.pdf", p, width = 7, height = 6)


################################Figure 3B################################
library(fmsb)

dat <- read.table(
  "radar_input.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

rownames(dat) <- dat$Trait
dat$Trait <- NULL

radar_dat <- as.data.frame(t(dat))

max_value <- ceiling(max(radar_dat) / 500) * 500

radar_plot_dat <- rbind(
  max = rep(max_value, ncol(radar_dat)),
  min = rep(0, ncol(radar_dat)),
  radar_dat
)

line_cols <- c(
  SMR  = "#006D2C",
  TWAS = "#2B6CB0",
  PoPS = "#E34A4A",
  mBAT = "#BDB000"
)

fill_cols <- adjustcolor(line_cols, alpha.f = 0.08)

pdf("Radar_plot.pdf", width = 7, height = 6)

par(mar = c(2, 2, 2, 2))
radarchart(
  radar_plot_dat,
  axistype = 1,
  
  pcol = line_cols[rownames(radar_dat)],
  pfcol = fill_cols[rownames(radar_dat)],
  plwd = 2,
  plty = 1,
  
  cglcol = "grey80",
  cglty = 1,
  cglwd = 0.8,
  
  axislabcol = "grey30",
  caxislabels = seq(0, max_value, length.out = 6),
  vlcex = 0.9,
  
  title = ""
)

legend(
  "topright",
  legend = rownames(radar_dat),
  col = line_cols[rownames(radar_dat)],
  lwd = 2,
  bty = "n",
  cex = 0.9
)

dev.off()

################################Figure 3C################################
library(UpSetR)
library(openxlsx)

SMR  <- unique(na.omit(read.table("SMR.txt",  header = FALSE, sep = "\t", stringsAsFactors = FALSE)$V1))
TWAS <- unique(na.omit(read.table("TWAS.txt", header = FALSE, sep = "\t", stringsAsFactors = FALSE)$V1))
PoPS <- unique(na.omit(read.table("PoPS.txt", header = FALSE, sep = "\t", stringsAsFactors = FALSE)$V1))
mBAT <- unique(na.omit(read.table("mBAT.txt", header = FALSE, sep = "\t", stringsAsFactors = FALSE)$V1))

gene_list <- list(
  SMR  = SMR,
  TWAS = TWAS,
  PoPS = PoPS,
  mBAT = mBAT
)

all_genes <- sort(unique(unlist(gene_list)))

upset_df <- data.frame(
  Gene = all_genes,
  SMR  = as.integer(all_genes %in% SMR),
  TWAS = as.integer(all_genes %in% TWAS),
  PoPS = as.integer(all_genes %in% PoPS),
  mBAT = as.integer(all_genes %in% mBAT)
)


pdf("UpSet.pdf", width = 7.5, height = 5)
upset(
  upset_df,
  sets = c("SMR", "TWAS", "PoPS", "mBAT"),
  keep.order = TRUE,
  order.by = "freq",
  decreasing = TRUE,
  nintersects = NA,
  
  mainbar.y.label = "Intersection size",
  sets.x.label = "Gene list size",
  
  main.bar.color = "black",
  matrix.color = "black",
  sets.bar.color = c("#006D2C", "#2B6CB0", "#E34A4A", "#BDB000"),
  
  point.size = 3,
  line.size = 0.8,
  text.scale = c(1.3, 1.3, 1.1, 1.1, 1.3, 1.1)
)

dev.off()

################################Figure 3D################################
Adobe Illustrator

################################Figure 3E and F################################
Metascape website (https://metascape.org/) 

################################Figure 3G ################################

library(ggrepel)
library(dplyr)
library(patchwork)


cell_df <- read.table(
  "Top20_general_cell_types.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

tissue_df <- read.table(
  "Top20_tissues.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)


cell_df <- cell_df %>%
  mutate(
    minus_log10_p = -log10(Pvalue)
  ) %>%
  arrange(Pvalue) %>%
  slice(1:20)

tissue_df <- tissue_df %>%
  mutate(
    minus_log10_p = -log10(Pvalue)
  ) %>%
  arrange(Pvalue) %>%
  slice(1:20)


cell_label_terms <- c(
  "Pericyte cell",
  "Smooth muscle cell",
  "Endothelial cell",
  "Stromal cell",
  "Epithelial cell"
)

tissue_label_terms <- c(
  "TS_Muscle",
  "TS_Thymus",
  "Fetal_HCA_Adrenal",
  "TS_Vasculature",
  "TS_Heart"
)

cell_df <- cell_df %>%
  mutate(
    Label = ifelse(Term %in% cell_label_terms, Term, NA)
  )

tissue_df <- tissue_df %>%
  mutate(
    Label = ifelse(Term %in% tissue_label_terms, Term, NA)
  )

plot_enrichment <- function(df, title_text, x_breaks = NULL, y_limits = NULL) {
  
  p <- ggplot(df, aes(x = Gene_number, y = minus_log10_p)) +
    geom_point(
      aes(fill = minus_log10_p),
      shape = 21,
      size = 4,
      color = "black",
      stroke = 0.4
    ) +
    geom_text_repel(
      aes(label = Label),
      size = 3.6,
      color = "black",
      segment.color = "black",
      segment.size = 0.4,
      box.padding = 0.35,
      point.padding = 0.25,
      max.overlaps = Inf,
      na.rm = TRUE
    ) +
    scale_fill_gradient(
      low = "#FFF7BC",
      high = "#E31A1C"
    ) +
    labs(
      title = title_text,
      x = "Number of candidate genes",
      y = expression(-log[10](P~value))
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "plain"),
      panel.grid.major = element_line(color = "grey70", linetype = "dotted"),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(color = "black"),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12, color = "black"),
      legend.position = "none"
    )
  
  if (!is.null(x_breaks)) {
    p <- p + scale_x_continuous(breaks = x_breaks)
  }
  
  if (!is.null(y_limits)) {
    p <- p + coord_cartesian(ylim = y_limits)
  }
  
  return(p)
}


p_cell <- plot_enrichment(
  cell_df,
  title_text = "Top20 general cell types",
  x_breaks = c(10, 20, 30, 40),
  y_limits = c(5, 16)
)

p_tissue <- plot_enrichment(
  tissue_df,
  title_text = "Top20 tissues",
  x_breaks = c(30, 32.5, 35, 37.5, 40),
  y_limits = c(8, 16)
)


p_final <- p_cell + p_tissue + plot_layout(ncol = 2)
ggsave(
  "Top20_cell_types_and_tissues.pdf",
  p_final,
  width = 10,
  height = 4.5
)
