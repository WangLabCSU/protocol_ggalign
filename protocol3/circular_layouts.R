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


# 1. Basic circular heatmap
circle_discrete(
  expr_scaled,
  radial = coord_radial(end = pi / 2, expand = FALSE)
) +
  ggalign() +
  geom_tile(aes(y = .column_index, fill = value)) +
  scale_fill_viridis_c()


# 2. Add dendrogram as inner track
circle_discrete(
  expr_scaled,
  radial = coord_radial(inner.radius = 0.1)
) +
  # add a dendrogram
  align_dendro(aes(color = branch), k = 3L, size = 0.5) +
  scale_color_brewer(palette = "Dark2") +
  # add a heatmap
  ggalign() +
  geom_tile(aes(y = .column_index, fill = value)) +
  scale_fill_viridis_c()


# 3. Add grouping bar on outer track
circle_discrete(
  expr_scaled,
  radial = coord_radial(inner.radius = 0.1)
) +
  # add a dendrogram
  align_dendro(aes(color = branch), k = 3L, size = 0.5) +
  scale_color_brewer(palette = "Dark2") +
  no_expansion("y") +
  theme(panel.spacing.r = unit(0, "mm")) +
  # add a heatmap
  ggalign() +
  geom_tile(aes(y = .column_index, fill = value)) +
  scale_fill_viridis_c() +
  no_expansion("y") +
  theme(panel.spacing.r = unit(0, "mm")) +
  # add a single tile for each group
  ggalign(NULL, size = 0.1) +
  geom_tile(aes(y = 1L, fill = .panel)) +
  theme_no_axes("y") +
  scale_fill_brewer(palette = "Dark2", guide = "none") +
  no_expansion("y") +
  theme(panel.spacing.r = unit(0, "mm"))
