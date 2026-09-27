# Load packages and prepare expression data
library(ggalign)
library(ggplot2)
library(curatedPCaData)

tcga_mae <- getPCa("tcga")
expr_full <- as.matrix(assay(tcga_mae[["gex.rsem.log"]]))
clin_full <- as.data.frame(colData(tcga_mae))

expr_50 <- expr_full[1:50, 1:10]
gene_vars <- apply(expr_50, 1, var)
expr_50 <- expr_50[gene_vars > 0.1, ]

expr <- expr_50[1:20, 1:10]

expr_scaled <- t(scale(t(expr)))


# 1. Create stacked heatmap with left dendrogram
stack_discretev(expr_scaled) +
  ggheatmap() +
  theme(axis.text.x = element_text(angle = -60, hjust = 0)) +
  anno_left() +
  align_dendro(aes(color = .panel), k = 3L) +
  scale_color_brewer(palette = "Dark2", name = "Sample Cluster")


# 2. Add right bar chart showing row sums
stack_discretev(expr_scaled) +
  ggheatmap() +
  theme(axis.text.x = element_text(angle = -60, hjust = 0)) +
  anno_left() +
  align_dendro(aes(color = .panel), k = 3L) +
  scale_color_brewer(palette = "Dark2", name = "Sample Cluster") +
  anno_right() +
  ggalign(data = rowSums) +
  geom_bar(aes(value, fill = .panel), orientation = "y", stat = "identity")


# 3. Add additional heatmap at bottom
stack_discretev(expr_scaled, sizes = c(1, 2, 1)) +
  ggheatmap() +
  theme(axis.text.x = element_text(angle = -60, hjust = 0)) +
  anno_left() +
  align_dendro(aes(color = .panel), k = 3L) +
  scale_color_brewer(palette = "Dark2", name = "Sample Cluster") +
  anno_right() +
  ggalign(data = rowSums) +
  geom_bar(aes(value, fill = .panel), orientation = "y", stat = "identity") +
  ggheatmap() +
  theme(axis.text.x = element_text(angle = -60, hjust = 0))
