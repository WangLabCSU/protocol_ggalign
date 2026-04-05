# install necessary packages
install.packages("BiocManager")
BiocManager::install("maftools")


# load required data
laml.maf = system.file('extdata', 'tcga_laml.maf.gz', package = 'maftools')
laml.clin = system.file('extdata', 'tcga_laml_annot.tsv', package = 'maftools')
laml = read.maf(maf = laml.maf, clinicalData = laml.clin)


# 1. generate basic oncoplot
ggoncoplot(laml, n_top = 20) +
  scale_fill_brewer(palette = "Dark2", na.translate = FALSE) +
  theme_no_axes("x")


# 2. visualize multiple alterations
ggoncoplot(laml, n_top = 20, collapse_vars = FALSE, filling = FALSE) +
  geom_subtile(aes(fill = value), ncol = 1) +
  scale_fill_brewer(palette = "Dark2", na.translate = FALSE) +
  theme_no_axes("x")


# 3. add the TMB annotation track at the top
ggoncoplot(laml, n_top = 20, collapse_vars = FALSE, filling = FALSE) +
  geom_subtile(aes(fill = value), ncol = 1) +
  theme_no_axes("x") +
  anno_top(size = 0.2) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "sample_summary")
    as.matrix(data[2:(ncol(data) - 1L)])
  }) +
  geom_bar(aes(.x, value, fill = .column_names),
           stat = "identity"
  ) +
  ylab("TMB") &
  scale_fill_brewer(palette = "Dark2", na.translate = FALSE)


# 4. add the mutation sample summary annotation track on the right side
ggoncoplot(laml, n_top = 20, collapse_vars = FALSE, filling = FALSE) +
  geom_subtile(aes(fill = value), ncol = 1) +
  theme_no_axes("x") +
  guides(fill = "none") +
  anno_top(size = 0.2) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "sample_summary")
    as.matrix(data[2:(ncol(data) - 1L)])
  }) +
  geom_bar(aes(.x, value, fill = .column_names), stat = "identity") +
  ylab("TMB") +
  anno_right(size = 0.1) +
  ggalign(data = function(data) {
    ggalign_attr(data, "gene_summary")$AlteredSamples /
      ggalign_attr(data, "n_samples")
  }) +
  geom_text(aes(1, label = scales::label_percent()(value)), hjust = 1) +
  scale_x_continuous(
    expand = expansion(),
    name = NULL, breaks = NULL,
    limits = c(0, 1)
  ) +
  theme(plot.margin = margin()) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "gene_summary")
    as.matrix(data[2:8])
  }) +
  geom_bar(aes(value, fill = .column_names),
           stat = "identity",
           orientation = "y"
  ) +
  xlab("No. of samples") -
  quad_scope(
    scale_fill_brewer("Mutations",
                      palette = "Dark2", na.translate = FALSE
    ),
    position = "tri"
  )


# 5. add Ti/Tv annotation at the bottom
ggoncoplot(laml, n_top = 20, collapse_vars = FALSE, filling = FALSE) +
  geom_subtile(aes(fill = value), ncol = 1) +
  theme_no_axes("x") +
  guides(fill = "none") +
  anno_top(size = 0.2) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "sample_summary")
    as.matrix(data[2:(ncol(data) - 1L)])
  }) +
  geom_bar(aes(.x, value, fill = .column_names), stat = "identity") +
  ylab("TMB") +
  anno_right(size = 0.1) +
  ggalign(data = function(data) {
    ggalign_attr(data, "gene_summary")$AlteredSamples /
      ggalign_attr(data, "n_samples")
  }) +
  geom_text(aes(1, label = scales::label_percent()(value)), hjust = 1) +
  scale_x_continuous(
    expand = expansion(),
    name = NULL, breaks = NULL,
    limits = c(0, 1)
  ) +
  theme(plot.margin = margin()) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "gene_summary")
    as.matrix(data[2:8])
  }) +
  geom_bar(aes(value, fill = .column_names),
           stat = "identity",
           orientation = "y"
  ) +
  xlab("No. of samples") -
  quad_scope(
    scale_fill_brewer("Mutations",
                      palette = "Dark2", na.translate = FALSE
    ),
    position = "tri"
  ) +
  anno_bottom(size = 0.2) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "titv")$fraction.contribution
    as.matrix(data[2:7])
  }) +
  geom_bar(aes(y = value, fill = .column_names), stat = "identity") +
  ylab("Ti/Tv") +
  scale_fill_brewer("Ti/Tv", palette = "Set2")


# 6. add FAB as categorical annotation
clinical_raw <- as.data.frame(laml@clinical.data)
rownames(clinical_raw) <- clinical_raw$Tumor_Sample_Barcode
fab_col <- "FAB_classification"

ggoncoplot(laml, n_top = 20, collapse_vars = FALSE, filling = FALSE) +
  geom_subtile(aes(fill = value), ncol = 1) +
  theme_no_axes("x") +
  guides(fill = "none") +
  anno_top(size = 0.2) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "sample_summary")
    as.matrix(data[2:(ncol(data) - 1L)])
  }) +
  geom_bar(aes(.x, value, fill = .column_names), stat = "identity") +
  ylab("TMB") +
  anno_right(size = 0.1) +
  ggalign(data = function(data) {
    ggalign_attr(data, "gene_summary")$AlteredSamples /
      ggalign_attr(data, "n_samples")
  }) +
  geom_text(aes(1, label = scales::label_percent()(value)), hjust = 1) +
  scale_x_continuous(
    expand = expansion(),
    name = NULL, breaks = NULL,
    limits = c(0, 1)
  ) +
  theme(plot.margin = margin()) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "gene_summary")
    as.matrix(data[2:8])
  }) +
  geom_bar(aes(value, fill = .column_names),
           stat = "identity",
           orientation = "y"
  ) +
  xlab("No. of samples") -
  quad_scope(
    scale_fill_brewer("Mutations",
                      palette = "Dark2", na.translate = FALSE
    ),
    position = "tri"
  ) +
  anno_bottom(size = 0.2) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "titv")$fraction.contribution
    as.matrix(data[2:7])
  }) +
  geom_bar(aes(y = value, fill = .column_names), stat = "identity") +
  ylab("Ti/Tv") +
  scale_fill_brewer("Ti/Tv", palette = "Set2") +
  anno_bottom(size = 0.2) +
  ggalign(data = function(data) {
    sample_summary <- ggalign_attr(data, "sample_summary")
    samples_actual <- sample_summary[, 1]
    fab_matched <- clinical_raw[samples_actual, fab_col, drop = FALSE]
    data.frame(
      sample = samples_actual,
      x = seq_along(samples_actual),
      y = 1,
      FAB = fab_matched[, 1]
    )
  }) +
  geom_tile(aes(x = x, y = y, fill = FAB)) +
  scale_fill_brewer("FAB", palette = "Set1", na.value = "grey50") +
  ylab("FAB") +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank())


# 7. add follow-up days as continuous annotation
clinical_raw <- as.data.frame(laml@clinical.data)
rownames(clinical_raw) <- clinical_raw$Tumor_Sample_Barcode
fab_col <- "FAB_classification"
followup_col <- "days_to_last_followup"

ggoncoplot(laml, n_top = 20, collapse_vars = FALSE, filling = FALSE) +
  geom_subtile(aes(fill = value), ncol = 1) +
  theme_no_axes("x") +
  guides(fill = "none") +
  anno_top(size = 0.2) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "sample_summary")
    as.matrix(data[2:(ncol(data) - 1L)])
  }) +
  geom_bar(aes(.x, value, fill = .column_names), stat = "identity") +
  ylab("TMB") +
  anno_right(size = 0.1) +
  ggalign(data = function(data) {
    ggalign_attr(data, "gene_summary")$AlteredSamples /
      ggalign_attr(data, "n_samples")
  }) +
  geom_text(aes(1, label = scales::label_percent()(value)), hjust = 1) +
  scale_x_continuous(
    expand = expansion(),
    name = NULL, breaks = NULL,
    limits = c(0, 1)
  ) +
  theme(plot.margin = margin()) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "gene_summary")
    as.matrix(data[2:8])
  }) +
  geom_bar(aes(value, fill = .column_names),
           stat = "identity",
           orientation = "y"
  ) +
  xlab("No. of samples") -
  quad_scope(
    scale_fill_brewer("Mutations",
                      palette = "Dark2", na.translate = FALSE
    ),
    position = "tri"
  ) +
  anno_bottom(size = 0.2) +
  ggalign(data = function(data) {
    data <- ggalign_attr(data, "titv")$fraction.contribution
    as.matrix(data[2:7])
  }) +
  geom_bar(aes(y = value, fill = .column_names), stat = "identity") +
  ylab("Ti/Tv") +
  scale_fill_brewer("Ti/Tv", palette = "Set2") +
  anno_bottom(size = 0.2) +
  ggalign(data = function(data) {
    sample_summary <- ggalign_attr(data, "sample_summary")
    samples_actual <- sample_summary[, 1]
    fab_matched <- clinical_raw[samples_actual, fab_col, drop = FALSE]
    data.frame(
      sample = samples_actual,
      x = seq_along(samples_actual),
      y = 1,
      FAB = fab_matched[, 1]
    )
  }) +
  geom_tile(aes(x = x, y = y, fill = FAB)) +
  scale_fill_brewer("FAB", palette = "Set1", na.value = "grey50") +
  ylab("FAB") +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank()) +
  anno_bottom(size = 0.2) +
  ggalign(data = function(data) {
    sample_summary <- ggalign_attr(data, "sample_summary")
    samples_actual <- sample_summary[, 1]
    followup_values <- clinical_raw[samples_actual, followup_col, drop = FALSE]
    data.frame(
      sample = samples_actual,
      x = seq_along(samples_actual),
      y = 1,
      followup_days = followup_values[, 1]
    )
  }) +
  geom_tile(aes(x = x, y = y, fill = followup_days)) +
  scale_fill_gradient("Follow-up\ndays", low = "lightblue", high = "darkblue", na.value = "white") +
  ylab("Follow-up")
