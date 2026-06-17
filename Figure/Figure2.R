
library(ggplot2)
library(dplyr)
library(CMplot)
library(readr)

################################Figure 2A################################

ldsc_df <- data.frame(
  Cohort = c("COMETE", "COMETE", "COMETE", "MVP", "MVP", "MVP"), Trait = c("SBP", "DBP", "PP", "SBP", "DBP", "PP"),
  rg = c(0.4621, 0.4736, 0.2800, 0.3983, 0.4016, 0.2819),
  se = c(0.1163, 0.1198, 0.0854, 0.1224, 0.1215, 0.1074),
  p = c(7.04e-5, 7.68e-5, 0.001, 0.0011, 9.00e-4, 0.0087)
)

ldsc_df <- ldsc_df %>%
  mutate(
    lower = rg - 1.96 * se,
    upper = rg + 1.96 * se,
    Pair = paste(Cohort, Trait, sep = "-"),
    Pair = factor(Pair, levels = rev(Pair))
  )

ggplot(ldsc_df, aes(x = rg, y = Pair)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.18, linewidth = 0.6) +
  geom_point(size = 3) +
  scale_x_continuous(
    limits = c(-0.10, 0.75),
    breaks = seq(-0.1, 0.7, by = 0.1)
  )+
  labs(
    x = "LDSC genetic correlation (rg)",
    y = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.y = element_text(size = 12),
    axis.title.x = element_text(size = 13)
  )



################################Figure 2B################################
df <- read_tsv("Manhattan.txt")

df_cm <- df %>%
  mutate(
    SNP = paste0("chr", chr, ":", start, "-", end),
    Chromosome = as.numeric(gsub("chr", "", chr)),
    Position = round((start + end) / 2),
    P = p
  ) %>%
  filter(
    !is.na(Chromosome),
    !is.na(Position),
    !is.na(P),
    P > 0
  )


outdir <- "CMplot_local_rg_pdf"
dir.create(outdir, showWarnings = FALSE)


groups <- unique(df_cm$group)

for (g in groups) {
  
  message("Plotting: ", g)
  
  plot_df <- df_cm %>%
    filter(group == g) %>%
    select(SNP, Chromosome, Position, P)
  
  sig_df <- df_cm %>%
    filter(group == g, FDR < 0.05)
  
  if (nrow(sig_df) > 0) {
    fdr_p_cutoff <- max(sig_df$P, na.rm = TRUE)
  } else {
    fdr_p_cutoff <- 0.05
  }
  
  group_name <- gsub("[^A-Za-z0-9_\\-]", "_", g)
  
  group_dir <- file.path(outdir, group_name)
  dir.create(group_dir, showWarnings = FALSE)
  
  out_pdf <- file.path(
    group_dir,
    paste0(group_name, "_local_rg_manhattan.pdf")
  )
  
  pdf(out_pdf, width = 9, height = 6)
  
  CMplot(
    plot_df,
    plot.type = "m",
    LOG10 = TRUE,
    ylim = NULL,
    threshold = c(fdr_p_cutoff),
    threshold.lty = 2,
    threshold.lwd = 1,
    amplify = TRUE,
    cex = 0.5,              
    signal.cex = 0.5,       
    signal.pch = 19,
    chr.den.col = NULL,
    file.output = FALSE,  
    verbose = TRUE
  )
  
  dev.off()
}


################################Figure 2C################################


df <- read_tsv("Heatmap.txt")


df_plot <- df %>%
  mutate(
    region = paste0("chr", chr, ":", round(st / 1e6, 2), "-", round(sp / 1e6, 2), " Mb"),
    PPA3_sig = ifelse(PPA_3 > 0.9, "*", ""),
    group = factor(group)
  )

region_order <- df_plot %>%
  distinct(chr, st, sp, region) %>%
  arrange(as.numeric(chr), st) %>%
  pull(region)

df_plot <- df_plot %>%
  mutate(
    region = factor(region, levels = rev(region_order))
  )


p_heat <- ggplot(df_plot, aes(x = group, y = region, fill = PPA_3)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = PPA3_sig), size = 5, color = "black") +
  scale_fill_gradient(
    low = "white",
    high = "firebrick",
    limits = c(0, 1),
    name = "PPA3"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "gwas-pw posterior probabilities across candidate regions"
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave(
  "gwas_pw_candidate_regions_PPA3_heatmap.pdf",
  p_heat,
  width = 8.5,
  height = 5.5
)