# Install and load required packages
BiocManager::install(
  c(
    "MultiAssayExperiment", "msigdbr", "dplyr",
    "broom", "purrr", "RColorBrewer", "viridis"
  ),
  update = FALSE, ask = FALSE
)
library(viridis)
library(MultiAssayExperiment)
library(msigdbr)
library(dplyr)
library(broom)
library(purrr)
library(RColorBrewer)


# Load expression data and preprocess
tcga_mae <- getPCa("tcga")
expr_matrix <- assay(tcga_mae[["gex.rsem.log"]])

clinical <- colData(tcga_mae) %>%
  as.data.frame() %>%
  filter(!is.na(gleason_grade)) %>%
  mutate(
    V1 = rownames(.),
    project = ifelse(gleason_grade <= 7, "Low_grade", "High_grade")
  ) %>%
  filter(!is.na(project))

common_samples <- intersect(colnames(expr_matrix), clinical$V1)
expr_matrix <- expr_matrix[, common_samples]
clinical <- clinical[match(common_samples, clinical$V1), ]


# Pathway enrichment analysis
pathways <- msigdbr(species = "Homo sapiens", category = "H") %>%
  select(gs_name, gene_symbol)

pathway_list <- split(pathways$gene_symbol, pathways$gs_name)
pathway_mat <- sapply(pathway_list, function(genes) {
  genes <- genes[genes %in% rownames(expr_matrix)]
  if (length(genes) > 0) {
    colMeans(expr_matrix[genes, , drop = FALSE])
  } else {
    rep(NA, ncol(expr_matrix))
  }
})

pathways_sig <- bind_rows(lapply(colnames(pathway_mat), function(x) {
  wilcox.test(pathway_mat[, x] ~ clinical$project) %>%
    broom::tidy() %>%
    mutate(pathway_mat = x)
})) %>%
  mutate(padj = p.adjust(p.value, "BH")) %>%
  filter(padj < 0.05)


# Differential expression for genes
genes_sig <- bind_rows(lapply(rownames(expr_matrix), function(x) {
  test_result <- wilcox.test(expr_matrix[x, ] ~ clinical$project) %>% broom::tidy()
  mean_low <- mean(expr_matrix[x, clinical$project == "Low_grade"])
  mean_high <- mean(expr_matrix[x, clinical$project == "High_grade"])
  logFC <- mean_high - mean_low
  test_result %>% mutate(genes = x, logFC = logFC)
})) %>%
  mutate(padj = p.adjust(p.value, "BH")) %>%
  filter(padj < 0.05 & abs(logFC) > 1) %>%
  arrange(padj) %>%
  slice_head(n = 200)


# Map genes to pathways (one pathway per gene)
gene_to_pathway <- pathways %>%
  filter(gene_symbol %in% genes_sig$genes, gs_name %in% pathways_sig$pathway_mat) %>%
  select(pathway_mat = gs_name, genes = gene_symbol) %>%
  distinct() %>%
  {
    merge(., genes_sig %>% select(genes, logFC), by = "genes", all.x = TRUE)
  } %>%
  arrange(genes, desc(abs(logFC))) %>%
  group_by(genes) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  select(pathway_mat, genes)


# Prepare data for plotting
metadata <- clinical
pathway_mat <- pathway_mat[, colnames(pathway_mat) %in% gene_to_pathway$pathway_mat, drop = FALSE]
n_pathway_mat <- ncol(pathway_mat)
genes <- t(expr_matrix[gene_to_pathway$genes, ])


# 1. Stacked heatmap with boxplots between pathway groups
stack_crossh(t(pathway_mat), sizes = c(0.1, 1, 1)) -
  scheme_theme(plot.margin = margin(), panel.background = element_blank()) +
  # add heatmap (pathway_low_grade)
  ggheatmap(~ .x[, metadata$project == "Low_grade"]) +
  scale_fill_viridis_c(name = "Expression", option = "plasma") +
  theme_no_axes("x") +
  anno_top() - scheme_align(free_spaces = "lr") +
  align_dendro(aes(color = branch), k = 3L) +
  scale_color_brewer(palette = "Set2", guide = "none") +
  theme_no_axes("y") + ggtitle("Pathway") + no_expansion() +
  # add boxplot
  stack_active() +
  ggmark(mark_line(
    !!!lapply(seq_len(n_pathway_mat), function(i) {
      I(i) ~ waiver()
    }),
    .element = element_line(colour = brewer.pal(3L, "Set1")[seq_len(2)])
  ), data = NULL, size = 0.4) +
  scheme_data(function(data) {
    ans <- pathway_mat[metadata$project %in% c("Low_grade", "High_grade"), , drop = FALSE]
    ans <- fortify_data_frame(ans)
    ans$.hand <- if_else(
      ans$.row_names %in% metadata$V1[metadata$project == "Low_grade"],
      "Low_grade", "High_grade"
    )
    data$.hand <- if_else(data$.hand == "left", "Low_grade", "High_grade")
    dplyr::full_join(ans, data, by = c(.column_names = ".names", ".hand")) %>%
      mutate(.hand = factor(.hand, c("Low_grade", "High_grade")))
  }) +
  geom_boxplot(aes(.hand, value, fill = .hand), outlier.size = 0.2, linewidth = 0.1) +
  scale_y_continuous(expand = expansion(add = c(0, 0.5), mult = c(0.1, 0))) +
  theme_no_axes("xy") +
  theme(
    strip.background = element_blank(),
    strip.text = element_blank(),
    strip.text.y = element_blank(),
    plot.margin = margin(t = 0.01, l = 0.1, r = 0.1, unit = "npc")
  ) +
  xlab(NULL) + scale_fill_brewer(palette = "Set1", guide = "none") +
  facet_grid(scales = "free_y", space = "free_y") +
  # add heatmap (pathway_high_grade)
  ggheatmap(~ .x[, metadata$project == "High_grade"]) +
  scale_fill_viridis_c(name = "Expression", option = "plasma") +
  theme_no_axes() + theme(plot.margin = margin()) +
  anno_top() - scheme_align(free_spaces = "lr") +
  align_dendro(aes(color = branch), k = 3L) +
  scale_color_brewer(palette = "Set2", guide = "none") +
  no_expansion("y") + theme_no_axes("y")


# 2. Add cross‑connections and gene heatmap
a <- stack_crossh(t(pathway_mat), sizes = c(0.1, 1, 1)) -
  scheme_theme(plot.margin = margin(), panel.background = element_blank()) +
  ggheatmap(~ .x[, metadata$project == "Low_grade"]) +
  scale_fill_viridis_c(name = "Pathway mean expression", option = "plasma") +
  theme_no_axes("x") +
  anno_top() - scheme_align(free_spaces = "lr") +
  align_dendro(aes(color = branch), k = 3L) +
  scale_color_brewer(palette = "Set2", guide = "none") +
  theme_no_axes("y") + ggtitle("Pathway") + no_expansion() +
  stack_active() +
  ggmark(mark_line(
    !!!lapply(seq_len(n_pathway_mat), function(i) {
      I(i) ~ waiver()
    }),
    .element = element_line(colour = brewer.pal(3L, "Set1")[seq_len(2)])
  ), data = NULL, size = 0.4) +
  scheme_data(function(data) {
    ans <- pathway_mat[metadata$project %in% c("Low_grade", "High_grade"), , drop = FALSE]
    ans <- fortify_data_frame(ans)
    ans$.hand <- if_else(
      ans$.row_names %in% metadata$V1[metadata$project == "Low_grade"],
      "Low_grade", "High_grade"
    )
    data$.hand <- if_else(data$.hand == "left", "Low_grade", "High_grade")
    dplyr::full_join(ans, data, by = c(.column_names = ".names", ".hand")) %>%
      mutate(.hand = factor(.hand, c("Low_grade", "High_grade")))
  }) +
  geom_boxplot(aes(.hand, value, fill = .hand), outlier.size = 0.2, linewidth = 0.1) +
  scale_y_continuous(expand = expansion(add = c(0, 0.5), mult = c(0.1, 0))) +
  theme_no_axes("xy") +
  theme(
    strip.background = element_blank(),
    strip.text = element_blank(),
    strip.text.y = element_blank(),
    plot.margin = margin(t = 0.01, l = 0.1, r = 0.1, unit = "npc")
  ) +
  xlab(NULL) + scale_fill_brewer(palette = "Set1", guide = "none") +
  facet_grid(scales = "free_y", space = "free_y") +
  ggheatmap(~ .x[, metadata$project == "High_grade"]) +
  scale_fill_viridis_c(name = "Pathway mean expression", option = "plasma") +
  theme_no_axes() + theme(plot.margin = margin()) +
  anno_top() - scheme_align(free_spaces = "lr") +
  align_dendro(aes(color = branch), k = 3L) +
  scale_color_brewer(palette = "Set2", guide = "none") +
  no_expansion("y") + theme_no_axes("y") +
  stack_active() +
  # visualize connections (pathway to gene)
  cross_link(
    link_tetragon(
      !!!purrr::imap(
        split(gene_to_pathway$genes, gene_to_pathway$pathway_mat),
        function(genes, pathway_mat) {
          pathway_mat ~ genes
        }
      ),
      .element = element_polygon(
        fill = brewer.pal(max(3, min(8, length(unique(gene_to_pathway$pathway_mat)))), "Dark2"),
        color = NA
      )
    ),
    t(genes)[gene_to_pathway$genes, metadata$project %in% c("Low_grade", "High_grade")],
    on_top = TRUE,
    size = 0.2
  ) +
  theme(plot.margin = margin()) +
  # group
  align_group(
    factor(
      gene_to_pathway$pathway_mat,
      levels = na.omit(gene_to_pathway$pathway_mat[
        match(colnames(pathway_mat), gene_to_pathway$pathway_mat)
      ])
    )
  ) +
  # add gene heatmap
  ggheatmap() +
  scale_fill_viridis_c(name = "Gene expression", option = "viridis") +
  scale_y_continuous(position = "right") +
  theme_no_axes("x") +
  theme(panel.border = element_rect(fill = NA), axis.text.y = element_text(size = 8)) +
  anno_top() - scheme_align(free_spaces = "l") +
  align_group(metadata$project[metadata$project %in% c("Low_grade", "High_grade")]) +
  align_dendro(aes(color = branch), key_glyph = draw_key_rect) +
  ggtitle("Gene expression") +
  scale_color_brewer(palette = "Set1", name = "Group") +
  no_expansion("y") + theme_no_axes("y")

