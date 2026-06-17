library(tidyverse)
library(ggrepel)
library(ggplot2)
library(dplyr)

files <- tribble(
  ~trait,          ~file,
  "COMETE_SBP",    "GCST90129620_GCST006624_mtag_meta.txt",
  "COMETE_DBP",    "GCST90129620_GCST006630_mtag_meta.txt",
  "MVP_SBP",       "GCST90475695_GCST006624_mtag_meta.txt",
  "MVP_DBP",       "GCST90475695_GCST006630_mtag_meta.txt",
  "MVP_PP",        "GCST90475695_GCST006629_mtag_meta.txt"
)

read_mtag_file <- function(file, trait){
  read_tsv(file, show_col_types = FALSE) %>%
    transmute(
      CHR = as.integer(CHR),
      POS = as.numeric(BP),
      SNP = as.character(SNP),
      P   = as.numeric(mtag_pval),
      trait = trait
    ) %>%
    filter(!is.na(CHR), !is.na(POS), !is.na(SNP), !is.na(P))
}

sum_long <- files %>%
  mutate(data = purrr::map2(file, trait, read_mtag_file)) %>%
  select(data) %>%
  tidyr::unnest(cols = data)
glimpse(sum_long)


pleio_snps <- c("rs113484129", "rs569550", "rs7483477", "rs73413011")
plot_locus_multi <- function(lead_snp,
                             window_kb = 500,
                             dat = sum_long,
                             pleio = pleio_snps) {
  lead_row <- dat %>% filter(SNP == lead_snp) %>% slice(1)
  if (nrow(lead_row) == 0) {
    stop("Lead SNP ", lead_snp, " not found in data")
  }
  
  chr_use <- lead_row$CHR
  pos_use <- lead_row$POS
  
  win <- dat %>%
    filter(
      CHR == chr_use,
      POS >= pos_use - window_kb * 1000,
      POS <= pos_use + window_kb * 1000
    ) %>%
    mutate(
      logP    = -log10(P),
      is_pleio = SNP %in% pleio  
    )
  
  trait_cols <- c(
    "COMETE_SBP" = "#E41A1C", 
    "COMETE_DBP" = "#377EB8",  
    "MVP_SBP"    = "#4DAF4A", 
    "MVP_DBP"    = "#984EA3", 
    "MVP_PP"     = "#FF7F00" 
  )
  trait_cols <- trait_cols[names(trait_cols) %in% unique(win$trait)]
  
  ggplot(win, aes(x = POS, y = logP)) +
    geom_hline(yintercept = -log10(5e-8),
               linetype = "dashed",
               color = "red",
               size = 0.4) +
    geom_point(aes(color = trait), alpha = 0.5, size = 1.4) +
    geom_point(
      data = subset(win, is_pleio),
      aes(color = trait),
      size  = 3.2,
      shape = 21,
      fill  = "white",
      stroke = 0.8,
      show.legend = FALSE
    ) +
    geom_text_repel(
      data = subset(win, is_pleio),
      aes(label = SNP),
      size = 3,
      box.padding = 0.3,
      point.padding = 0.2,
      segment.alpha = 0.7,
      max.overlaps = Inf,
      show.legend = FALSE
    ) +
    geom_vline(xintercept = pos_use, linetype = "dashed", color = "grey40") +
    scale_color_manual(values = trait_cols, name = NULL) +
    labs(
      title = paste0("Multi-trait MTAG locus around ", lead_snp),
      subtitle = "COMETE-SBP/DBP & MVP-SBP/DBP/PP (MTAG results)",
      x = paste0("Position on chr", chr_use),
      y = expression(-log[10](P))
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "top"
    )
}

p1 <- plot_locus_multi("rs569550")
print(p1)


