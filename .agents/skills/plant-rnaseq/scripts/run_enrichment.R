#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tibble)
  library(GO.db)
  library(AnnotationDbi)
})

# Academic 6-color blue-to-red palette (see references/color_palette.md)
PAL_6   <- c("#2267B0", "#6BAED6", "#C6E0EF", "#F8E1D5", "#F1996B", "#B7182B")
PAL_DIV <- c("#2267B0", "#6BAED6", "#C6E0EF", "#F6F8FA", "#F8E1D5", "#F1996B", "#B7182B")
# For p.adjust: lowest (most significant) = Crimson Red #B7182B -> highest = Deep Blue #2267B0
PAL_SIG <- rev(PAL_6)

theme_academic <- function(base_size = 11) {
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
      strip.background = element_rect(fill = "#F6F8FA", color = "#333333", linewidth = 0.6),
      strip.text = element_text(color = "#222222", face = "bold"),
      legend.background = element_rect(fill = "#FFFFFF", color = NA),
      legend.key = element_rect(fill = "#FFFFFF", color = NA)
    )
}

option_list <- list(
  make_option("--all_genes", type = "character", help = "DESeq2 *_all_genes.tsv"),
  make_option("--go_t2g", type = "character", help = "05_annotation/go_term2gene.tsv"),
  make_option("--kegg_t2g", type = "character", help = "05_annotation/kegg_term2gene.tsv"),
  make_option("--kegg_t2n", type = "character", default = NULL, help = "Optional KEGG map -> Pathway Name TSV"),
  make_option("--contrast", type = "character", help = "Contrast name"),
  make_option("--outdir", type = "character", default = "07_enrichment", help = "Output dir")
)
opt <- parse_args(OptionParser(option_list = option_list))
cdir <- file.path(opt$outdir, opt$contrast)
dir.create(cdir, recursive = TRUE, showWarnings = FALSE)

# 1. Load DESeq2 results and background universe
res_df <- read_tsv(opt$all_genes, show_col_types = FALSE)
universe_genes <- unique(res_df$gene_id)

gene_sets <- list(
  All  = res_df %>% filter(regulation %in% c("Up", "Down")) %>% pull(gene_id),
  Up   = res_df %>% filter(regulation == "Up") %>% pull(gene_id),
  Down = res_df %>% filter(regulation == "Down") %>% pull(gene_id)
)

# 2. Build GO TERM2GENE & TERM2NAME via GO.db
go_t2g <- read_tsv(opt$go_t2g, show_col_types = FALSE)
go_ids <- unique(go_t2g$TERM)
go_info <- suppressMessages(AnnotationDbi::select(
  GO.db, keys = go_ids, columns = c("TERM", "ONTOLOGY"), keytype = "GOID"
)) %>% filter(!is.na(TERM))
go_t2n <- tibble(
  TERM = go_info$GOID,
  NAME = paste0("[", go_info$ONTOLOGY, "] ", go_info$TERM)
)

# 3. Build KEGG TERM2GENE & TERM2NAME (local file or KEGG REST API fallback)
kegg_t2g <- read_tsv(opt$kegg_t2g, show_col_types = FALSE)
if (!is.null(opt$kegg_t2n) && file.exists(opt$kegg_t2n)) {
  kegg_t2n <- read_tsv(opt$kegg_t2n, show_col_types = FALSE)
} else {
  kegg_t2n <- tryCatch({
    lines <- readLines("https://rest.kegg.jp/list/pathway", warn = FALSE)
    parts <- strsplit(lines, "\t")
    tibble(
      TERM = sub("^path:", "", sapply(parts, `[`, 1)),
      NAME = sapply(parts, `[`, 2)
    )
  }, error = function(e) {
    message("[WARN] Could not fetch KEGG pathway names online; using map IDs.")
    tibble(TERM = unique(kegg_t2g$TERM), NAME = unique(kegg_t2g$TERM))
  })
}

# 4. Universal ORA helper with unified academic blue-red palette
run_ora <- function(genes, t2g, t2n, prefix, fc_vec) {
  if (length(genes) < 5) {
    message(sprintf("[WARN] Skipping %s: fewer than 5 genes.", prefix))
    return(NULL)
  }
  er <- enricher(
    gene = genes,
    universe = universe_genes,
    TERM2GENE = t2g,
    TERM2NAME = t2n,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2
  )
  if (is.null(er) || nrow(as.data.frame(er)) == 0) {
    message(sprintf("[INFO] No enriched terms for %s.", prefix))
    return(NULL)
  }
  write_tsv(as.data.frame(er), file.path(cdir, paste0(prefix, "_enrichment.tsv")))

  p_dot <- suppressMessages(
    dotplot(er, showCategory = 20, font.size = 9, label_format = 55) +
      scale_y_discrete(labels = function(x) ifelse(nchar(x) > 58, paste0(substr(x, 1, 55), "..."), x)) +
      scale_fill_gradientn(colors = PAL_SIG, name = "p.adjust") +
      scale_color_gradientn(colors = PAL_SIG, name = "p.adjust") +
      ggtitle(paste(opt$contrast, prefix)) +
      theme_academic(11)
  )
  ggsave(file.path(cdir, paste0(prefix, "_dotplot.png")), p_dot, width = 10, height = 8.5, dpi = 300)

  if (nrow(as.data.frame(er)) >= 2) {
    tryCatch({
      er_sim <- pairwise_termsim(er)
      p_emap <- suppressMessages(
        emapplot(er_sim, showCategory = min(20, nrow(as.data.frame(er)))) +
          scale_fill_gradientn(colors = PAL_SIG, name = "p.adjust") +
          scale_color_gradientn(colors = PAL_SIG, name = "p.adjust") +
          ggtitle(paste(opt$contrast, prefix, "Enrichment Map")) +
          theme(plot.title = element_text(hjust = 0.5, face = "bold", color = "#222222"))
      )
      ggsave(file.path(cdir, paste0(prefix, "_emapplot.png")), p_emap, width = 9.5, height = 8.2, dpi = 300)

      fc_lim <- max(abs(fc_vec), na.rm = TRUE)
      if (!is.finite(fc_lim) || fc_lim == 0) fc_lim <- 5
      p_cnet <- suppressMessages(
        cnetplot(er_sim, showCategory = 5, foldChange = fc_vec) +
          scale_color_gradientn(colors = PAL_DIV, limits = c(-fc_lim, fc_lim), name = "log2FC") +
          scale_fill_gradientn(colors = PAL_DIV, limits = c(-fc_lim, fc_lim), name = "log2FC") +
          ggtitle(paste(opt$contrast, prefix, "Gene-Concept Network")) +
          theme(plot.title = element_text(hjust = 0.5, face = "bold", color = "#222222"))
      )
      ggsave(file.path(cdir, paste0(prefix, "_cnetplot.png")), p_cnet, width = 9.5, height = 8.2, dpi = 300)
    }, error = function(e) {
      message(sprintf("[WARN] Network plot skipped for %s: %s", prefix, conditionMessage(e)))
    })
  }
}

fc_vec <- setNames(res_df$log2FoldChange, res_df$gene_id)
fc_vec <- fc_vec[!is.na(fc_vec)]

for (s in names(gene_sets)) {
  run_ora(gene_sets[[s]], go_t2g, go_t2n, paste0("GO_", s), fc_vec)
  run_ora(gene_sets[[s]], kegg_t2g, kegg_t2n, paste0("KEGG_", s), fc_vec)
}

# 5. GSEA ranked by DESeq2 Wald stat
rank_df <- res_df %>% filter(!is.na(stat)) %>% arrange(desc(stat))
gene_list <- setNames(rank_df$stat, rank_df$gene_id)

run_gsea <- function(t2g, t2n, prefix) {
  gs <- tryCatch(
    GSEA(geneList = gene_list, TERM2GENE = t2g, TERM2NAME = t2n,
         pvalueCutoff = 0.05, pAdjustMethod = "BH", verbose = FALSE),
    error = function(e) NULL
  )
  if (!is.null(gs) && nrow(as.data.frame(gs)) > 0) {
    write_tsv(as.data.frame(gs), file.path(cdir, paste0(prefix, "_GSEA.tsv")))
    p_gsea <- suppressMessages(
      dotplot(gs, showCategory = 15, split = ".sign", font.size = 9, label_format = 50) +
        scale_y_discrete(labels = function(x) ifelse(nchar(x) > 55, paste0(substr(x, 1, 52), "..."), x)) +
        scale_fill_gradientn(colors = PAL_SIG, name = "p.adjust") +
        scale_color_gradientn(colors = PAL_SIG, name = "p.adjust") +
        facet_grid(. ~ .sign) +
        ggtitle(paste(opt$contrast, prefix, "GSEA")) +
        theme_academic(11)
    )
    ggsave(file.path(cdir, paste0(prefix, "_GSEA_dotplot.png")), p_gsea, width = 11.2, height = 8.5, dpi = 300)
  }
}

run_gsea(go_t2g, go_t2n, "GO")
run_gsea(kegg_t2g, kegg_t2n, "KEGG")
message(sprintf("[OK] Enrichment analysis finished for %s.", opt$contrast))
