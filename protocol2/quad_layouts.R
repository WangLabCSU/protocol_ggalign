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


# 1. Create basic heatmap
p_heatmap <- ggheatmap(expr_scaled)


# 2. Add dendrogram
p_dendro <- p_heatmap +
  anno_top() +
  align_dendro(aes(color = branch), k = 3L) +
  scale_color_brewer(palette = "Dark2")


# 3. Add k-means clustering and dendrogram
ggheatmap(expr_scaled) +
  anno_top() +
  align_kmeans(2) +
  align_dendro(aes(color = branch))


# 4. Apply global theme
p_dendro &
  theme(
    axis.text.y = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.y = element_blank(),
  )
