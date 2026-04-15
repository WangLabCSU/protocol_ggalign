# Install required packages (ggalign, remotes, BiocManager, curatedPCaData)
install.packages("ggalign")

# Install development version from r-universe
install.packages("ggalign", repos = c("https://yunuuuu.r-universe.dev", "https://cloud.r-project.org"))

# Install development version from GitHub (install remotes first if missing)
install.packages("remotes")
remotes::install_github("Yunuuuu/ggalign")

if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("curatedPCaData")

# Load packages
library(ggplot2)
library(ggalign)
library(curatedPCaData)


# Prepare required data
tcga_mae <- getPCa("tcga")
expr_full <- as.matrix(assay(tcga_mae[["gex.rsem.log"]]))
clin_full <- as.data.frame(colData(tcga_mae))

expr_50 <- expr_full[1:50, 1:10]
gene_vars <- apply(expr_50, 1, var)
expr_50 <- expr_50[gene_vars > 0.1, ]

expr <- expr_50[1:20, 1:10]

clin <- clin_full[1:10, c("gleason_grade"), drop = FALSE]
clin$group <- ifelse(clin$gleason_grade <= 6, "Low", "High")
clin$group[is.na(clin$group)] <- "High"


# Create PCA plot
pca <- prcomp(t(expr), scale. = TRUE)
var_exp <- round(pca$sdev^2 / sum(pca$sdev^2) * 100, 1)
pca_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], group = clin$group)

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = group)) +
  geom_point(size = 3, alpha = 0.8) +
  stat_ellipse(level = 0.95, linewidth = 0.6) +
  labs(
    x = paste0("PC1 (", var_exp[1], "%)"),
    y = paste0("PC2 (", var_exp[2], "%)")
  ) +
  theme_bw()


# Create boxplot for the first gene
gene1 <- rownames(expr)[1]
box_df <- data.frame(expr = expr[gene1, ], group = clin$group)

p_box <- ggplot(box_df, aes(group, expr, fill = group)) +
  geom_boxplot(alpha = 0.7, width = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.1, size = 2, alpha = 0.6, aes(color = group)) +
  labs(x = NULL, y = gene1) +
  theme_bw() +
  theme(legend.position = "none", panel.grid.major.x = element_blank())

# Create version with legend for alignment tests
p_box_with_legend <- p_box +
  theme(legend.position = "left")


# 1. Basic alignment
align_plots(p_pca, p_box, ncol = 1L, widths = c(1.2, 1))


# 2. Free alignment
align_plots(p_pca, free_align(p_box, axes = "r"), ncol = 1L)


# 3. Default alignment
align_plots(p_pca, p_box_with_legend)


# 4. Global legend control
align_plots(p_pca, p_box_with_legend, guides = "lr")


# 5. Individual guide control
align_plots(p_pca, free_guide(p_box_with_legend, "l"))

