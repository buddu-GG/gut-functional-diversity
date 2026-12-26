suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(patchwork)
})

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

meta <- read.csv("data/processed/metadata.csv", check.names = FALSE)
tax  <- read.csv("data/processed/taxonomy.csv", check.names = FALSE, row.names = 1)
pwy  <- read.csv("data/processed/pathways.csv", check.names = FALSE, row.names = 1)

plot_pcoa <- function(mat, meta_df, title_label) {
  mat_t <- t(mat[, meta_df$sample_id])
  dist_bc <- vegdist(mat_t, method = "bray")

  perm <- adonis2(dist_bc ~ study_condition, data = meta_df, permutations = 999)
  r2_val <- round(perm$R2[1], 3)
  p_val  <- perm$`Pr(>F)`[1]

  pcoa <- cmdscale(dist_bc, eig = TRUE, k = 2)
  var_exp <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]), 1)

  df_plot <- tibble(
    sample_id = rownames(pcoa$points),
    PC1 = pcoa$points[, 1],
    PC2 = pcoa$points[, 2]
  ) %>% left_join(meta_df, by = "sample_id")

  ggplot(df_plot, aes(x = PC1, y = PC2, color = study_condition)) +
    geom_point(size = 2.5, alpha = 0.8) +
    stat_ellipse(level = 0.95, linetype = "dashed") +
    scale_color_manual(values = c("control" = "#2A9D8F", "CRC" = "#E76F51")) +
    labs(
      title = title_label,
      subtitle = paste0("PERMANOVA R2 = ", r2_val, ", p = ", p_val),
      x = paste0("PCoA1 (", var_exp[1], "%)"),
      y = paste0("PCoA2 (", var_exp[2], "%)"),
      color = "Condition"
    ) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "bottom")
}

p_tax <- plot_pcoa(tax, meta, "Taxonomic Diversity (Species)")
p_pwy <- plot_pcoa(pwy, meta, "Functional Diversity (MetaCyc Pathways)")

combined <- p_tax + p_pwy + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave("results/figures/01_tax_vs_func_pcoa.png", combined, width = 11, height = 5, dpi = 300)
message("Saved results/figures/01_tax_vs_func_pcoa.png")
