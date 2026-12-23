#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(dplyr)
  library(readr)
  library(tibble)
})

# Academic 6-color blue-to-red diverging/discrete palette (see references/color_palette.md)
PAL_6   <- c("#2267B0", "#6BAED6", "#C6E0EF", "#F8E1D5", "#F1996B", "#B7182B")
PAL_DIV <- c("#2267B0", "#6BAED6", "#C6E0EF", "#F6F8FA", "#F8E1D5", "#F1996B", "#B7182B")
COL_UP  <- "#B7182B"
COL_DN  <- "#2267B0"
COL_NS  <- "#D0D7DE"

pick_discrete <- function(n) {
  if (n <= 2) return(c("#2267B0", "#B7182B")[seq_len(n)])
  if (n <= 4) return(c("#2267B0", "#6BAED6", "#F1996B", "#B7182B")[seq_len(n)])
  if (n <= 6) return(PAL_6[seq_len(n)])
  colorRampPalette(PAL_6)(n)
}

theme_academic <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      text = element_text(color = "#222222"),
      plot.title = element_text(hjust = 0.5, face = "bold", color = "#222222"),
      axis.text = element_text(color = "#333333"),
      axis.title = element_text(color = "#222222", face = "bold"),
      panel.background = element_rect(fill = "#FFFFFF", color = NA),
      plot.background = element_rect(fill = "#FFFFFF", color = NA),
      panel.border = element_rect(color = "#333333", fill = NA, linewidth = 0.8),
      panel.grid.major = element_line(color = "#EAEAEA", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      legend.background = element_rect(fill = "#FFFFFF", color = NA),
      legend.key = element_rect(fill = "#FFFFFF", color = NA)
    )
}

option_list <- list(
  make_option("--counts", type = "character", help = "Raw counts matrix TSV"),
  make_option("--tpm", type = "character", help = "TPM matrix TSV"),
  make_option("--samples", type = "character", help = "samples.tsv"),
  make_option("--comparisons", type = "character", help = "comparisons.tsv"),
  make_option("--annot", type = "character", default = NULL, help = "gene_annotation.tsv (optional)"),
  make_option("--lfc", type = "double", default = 1.0, help = "abs(log2FC) cutoff [default 1.0]"),
  make_option("--padj", type = "double", default = 0.05, help = "padj cutoff [default 0.05]"),
  make_option("--outdir", type = "character", default = "06_deg", help = "Output directory")
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

# 1. Load metadata and align matrix columns to sample order
meta <- read_tsv(opt$samples, show_col_types = FALSE) %>% as.data.frame()
rownames(meta) <- meta$sample
meta$group <- factor(meta$group)

group_levels <- levels(meta$group)
group_colors <- setNames(pick_discrete(length(group_levels)), group_levels)
annot_colors <- list(group = group_colors)

counts_df <- read_tsv(opt$counts, show_col_types = FALSE) %>% as.data.frame()
rownames(counts_df) <- counts_df$gene_id
counts_mat <- round(as.matrix(counts_df[, meta$sample, drop = FALSE]))

tpm_df <- read_tsv(opt$tpm, show_col_types = FALSE) %>% as.data.frame()
rownames(tpm_df) <- tpm_df$gene_id
tpm_mat <- as.matrix(tpm_df[, meta$sample, drop = FALSE])

annot_df <- NULL
if (!is.null(opt$annot) && file.exists(opt$annot)) {
  annot_df <- read_tsv(opt$annot, show_col_types = FALSE)
}

# 2. Filter lowly expressed genes without dropping condition-specific plant genes
min_group_n <- min(table(meta$group))
keep <- rowSums(counts_mat >= 10) >= min_group_n
counts_filtered <- counts_mat[keep, , drop = FALSE]
message(sprintf("[INFO] Retained %d / %d expressed genes (count >= 10 in >= %d samples).",
                nrow(counts_filtered), nrow(counts_mat), min_group_n))

# 3. Dynamically select design formula (~ batch + group if multi-batch, else ~ group)
use_batch <- ("batch" %in% colnames(meta)) && (length(unique(na.omit(meta$batch))) > 1)
if (use_batch) {
  meta$batch <- factor(meta$batch)
  design_formula <- ~ batch + group
  message("[INFO] Using design formula: ~ batch + group")
} else {
  design_formula <- ~ group
  message("[INFO] Using design formula: ~ group")
}

# 4. Run DESeq2
dds <- DESeqDataSetFromMatrix(countData = counts_filtered, colData = meta, design = design_formula)
dds <- DESeq(dds)

# 5. VST normalization for global QC
vsd <- vst(dds, blind = TRUE)
vst_mat <- assay(vsd)
write_tsv(as.data.frame(vst_mat) %>% rownames_to_column("gene_id"),
          file.path(opt$outdir, "vst_normalized_matrix.tsv"))

# 5a. PCA plot (academic palette, white-bordered points)
pca_data <- plotPCA(vsd, intgroup = "group", returnData = TRUE)
pct_var <- round(100 * attr(pca_data, "percentVar"), 1)
p_pca <- ggplot(pca_data, aes(PC1, PC2, fill = group, color = group, label = name)) +
  geom_point(shape = 21, size = 4.5, stroke = 0.8, color = "#FFFFFF", alpha = 0.92) +
  geom_text_repel(size = 3.5, fontface = "bold", show.legend = FALSE, box.padding = 0.4) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  xlab(paste0("PC1 (", pct_var[1], "%)")) +
  ylab(paste0("PC2 (", pct_var[2], "%)")) +
  ggtitle("Sample PCA (VST Normalized)") +
  theme_academic(12)
ggsave(file.path(opt$outdir, "PCA_plot.pdf"), p_pca, width = 7, height = 5.5)
ggsave(file.path(opt$outdir, "PCA_plot.png"), p_pca, width = 7, height = 5.5, dpi = 300)

# 5b. Sample-to-sample Pearson correlation heatmap (diverging blue-red + white cell gaps)
cor_mat <- cor(vst_mat, method = "pearson")
pheatmap(cor_mat,
         annotation_col = meta[, "group", drop = FALSE],
         annotation_colors = annot_colors,
         display_numbers = TRUE, number_format = "%.3f", number_color = "#222222",
         border_color = "#FFFFFF",
         color = colorRampPalette(PAL_DIV)(100),
         main = "Sample-to-Sample Pearson Correlation",
         filename = file.path(opt$outdir, "sample_correlation_heatmap.png"),
         width = 7.2, height = 6.2)

# 6. Per-contrast DEG extraction, ashr LFC shrinkage & plotting
comps <- read_tsv(opt$comparisons, show_col_types = FALSE)
summary_rows <- list()
deg_lists <- list()

for (i in seq_len(nrow(comps))) {
  cname <- comps$contrast[i]
  treat <- comps$treat[i]
  ctrl  <- comps$control[i]
  cdir  <- file.path(opt$outdir, cname)
  dir.create(cdir, recursive = TRUE, showWarnings = FALSE)

  message(sprintf("[INFO] Processing contrast: %s (%s vs %s)", cname, treat, ctrl))
  res <- results(dds, contrast = c("group", treat, ctrl), alpha = opt$padj)
  res_shrunk <- lfcShrink(dds, contrast = c("group", treat, ctrl), res = res, type = "ashr")

  res_df <- as.data.frame(res) %>%
    rownames_to_column("gene_id") %>%
    mutate(
      log2FC_shrunk = res_shrunk$log2FoldChange,
      regulation = factor(
        case_when(
          !is.na(padj) & padj < opt$padj & log2FoldChange >= opt$lfc  ~ "Up",
          !is.na(padj) & padj < opt$padj & log2FoldChange <= -opt$lfc ~ "Down",
          TRUE ~ "NS"
        ),
        levels = c("Up", "Down", "NS")
      )
    )

  treat_samples <- meta$sample[meta$group == treat]
  ctrl_samples  <- meta$sample[meta$group == ctrl]
  res_df[[paste0("mean_TPM_", treat)]] <- round(rowMeans(tpm_mat[res_df$gene_id, treat_samples, drop = FALSE]), 4)
  res_df[[paste0("mean_TPM_", ctrl)]]  <- round(rowMeans(tpm_mat[res_df$gene_id, ctrl_samples, drop = FALSE]), 4)

  if (!is.null(annot_df)) {
    res_df <- left_join(res_df, annot_df, by = "gene_id")
  }
  res_df <- res_df %>% arrange(padj, desc(abs(log2FoldChange)))

  write_tsv(res_df, file.path(cdir, paste0(cname, "_all_genes.tsv")))
  degs <- res_df %>% filter(regulation %in% c("Up", "Down"))
  write_tsv(degs, file.path(cdir, paste0(cname, "_DEGs_all.tsv")))
  write_tsv(degs %>% filter(regulation == "Up"),   file.path(cdir, paste0(cname, "_DEGs_up.tsv")))
  write_tsv(degs %>% filter(regulation == "Down"), file.path(cdir, paste0(cname, "_DEGs_down.tsv")))

  deg_lists[[cname]] <- degs$gene_id
  n_up   <- sum(res_df$regulation == "Up")
  n_down <- sum(res_df$regulation == "Down")
  summary_rows[[i]] <- tibble(contrast = cname, treat = treat, control = ctrl,
                              total_tested = nrow(res_df), up = n_up, down = n_down, total_deg = n_up + n_down)

  # Volcano plot (Up = #B7182B, Down = #2267B0, NS = #D0D7DE)
  pos_padj <- res_df$padj[!is.na(res_df$padj) & res_df$padj > 0]
  min_nonzero_padj <- if (length(pos_padj) > 0) min(pos_padj) else 1e-300
  vdf <- res_df %>%
    filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    mutate(
      neg_log10_padj = -log10(pmax(padj, min_nonzero_padj * 0.1)),
      label_txt = if ("Preferred_name" %in% colnames(res_df)) {
        ifelse(!is.na(Preferred_name) & Preferred_name != "-", Preferred_name, gene_id)
      } else {
        gene_id
      }
    )

  top_labels <- vdf %>% filter(regulation != "NS") %>% head(10)
  p_vol <- ggplot(vdf, aes(x = log2FoldChange, y = neg_log10_padj, color = regulation)) +
    geom_point(data = vdf %>% filter(regulation == "NS"), alpha = 0.45, size = 1.1) +
    geom_point(data = vdf %>% filter(regulation != "NS"), alpha = 0.78, size = 1.5) +
    geom_text_repel(data = top_labels, aes(label = label_txt), size = 3.1,
                    color = "#222222", max.overlaps = 15, show.legend = FALSE) +
    scale_color_manual(values = c("Up" = COL_UP, "Down" = COL_DN, "NS" = COL_NS), name = "Status") +
    geom_vline(xintercept = c(-opt$lfc, opt$lfc), linetype = "dashed", color = "#444444", linewidth = 0.5) +
    geom_hline(yintercept = -log10(opt$padj), linetype = "dashed", color = "#444444", linewidth = 0.5) +
    labs(
      title = sprintf("Volcano Plot: %s (Up: %d, Down: %d)", cname, n_up, n_down),
      x = "log2(Fold Change)", y = "-log10(Adjusted P-value)"
    ) +
    theme_academic(12)
  ggsave(file.path(cdir, paste0(cname, "_volcano.png")), p_vol, width = 7.8, height = 6.2, dpi = 300)

  # Publication-grade ggplot2 MA plot (ashr shrunk log2FC)
  madf <- res_df %>%
    filter(!is.na(baseMean), baseMean > 0, !is.na(log2FC_shrunk)) %>%
    mutate(log10_mean = log10(baseMean + 1))
  p_ma <- ggplot(madf, aes(x = log10_mean, y = log2FC_shrunk, color = regulation)) +
    geom_point(data = madf %>% filter(regulation == "NS"), alpha = 0.4, size = 1.0) +
    geom_point(data = madf %>% filter(regulation != "NS"), alpha = 0.75, size = 1.3) +
    scale_color_manual(values = c("Up" = COL_UP, "Down" = COL_DN, "NS" = COL_NS), name = "Status") +
    geom_hline(yintercept = 0, color = "#333333", linewidth = 0.6) +
    geom_hline(yintercept = c(-opt$lfc, opt$lfc), linetype = "dashed", color = "#444444", linewidth = 0.45) +
    labs(
      title = sprintf("MA Plot (ashr shrunk): %s", cname),
      x = "log10(Mean Normalized Counts + 1)", y = "Shrunk log2(Fold Change)"
    ) +
    theme_academic(12)
  ggsave(file.path(cdir, paste0(cname, "_MA_plot.png")), p_ma, width = 7.8, height = 5.8, dpi = 300)

  # Top 100 DEGs heatmap (diverging academic blue-red, Z-score centered at 0)
  if (nrow(degs) >= 2) {
    top_ids <- head(degs$gene_id, 100)
    sub_samples <- c(ctrl_samples, treat_samples)
    hm_mat <- vst_mat[top_ids, sub_samples, drop = FALSE]
    hm_mat <- hm_mat[apply(hm_mat, 1, sd) > 0, , drop = FALSE]
    if (nrow(hm_mat) >= 2) {
      hm_scaled <- t(scale(t(hm_mat)))
      max_abs <- max(abs(hm_scaled), na.rm = TRUE)
      brks <- seq(-max_abs, max_abs, length.out = 101)
      pheatmap(hm_scaled,
               breaks = brks,
               annotation_col = meta[sub_samples, "group", drop = FALSE],
               annotation_colors = annot_colors,
               show_rownames = nrow(hm_scaled) <= 40,
               border_color = NA,
               color = colorRampPalette(PAL_DIV)(100),
               main = sprintf("Top %d DEGs Expression Heatmap (%s)", nrow(hm_scaled), cname),
               filename = file.path(cdir, paste0(cname, "_topDEGs_heatmap.png")),
               width = 7.5, height = 8.2)
    }
  }
}

# 7. Multi-contrast UpSet plot (if >= 2 contrasts have DEGs)
non_empty_lists <- deg_lists[sapply(deg_lists, length) > 0]
if (length(non_empty_lists) >= 2 && requireNamespace("UpSetR", quietly = TRUE)) {
  png(file.path(opt$outdir, "DEG_overlap_upset.png"), width = 2400, height = 1600, res = 300)
  print(UpSetR::upset(
    UpSetR::fromList(non_empty_lists),
    order.by = "freq",
    main.bar.color = COL_DN,
    sets.bar.color = COL_UP,
    matrix.color = "#222222"
  ))
  dev.off()
}

write_tsv(bind_rows(summary_rows), file.path(opt$outdir, "DEG_summary.tsv"))
message("[OK] DESeq2 analysis completed successfully.")
