#!/usr/bin/env Rscript
# Figure 1c–e and Supplementary Figure 1a–c. Eight libraries, two Pre, three Mid and three End.
suppressPackageStartupMessages({
  library(DESeq2)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(ggplot2)
  library(ggrepel)
  library(ggpubr)
  library(tibble)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[[1]] else "data/bulk"
OUT_DIR <- if (length(args) >= 2) args[[2]] else "results/bulk"
FIG_DIR <- file.path(OUT_DIR, "figures")
TBL_DIR <- file.path(OUT_DIR, "tables")
for (folder in c(FIG_DIR, TBL_DIR)) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}
set.seed(42)
if (capabilities("cairo")) options(bitmapType = "cairo")

BULK_TPM <- file.path(input, "salmon.merged.gene_tpm.tsv")
BULK_COUNT <- file.path(input, "salmon.merged.gene_counts.tsv")
if (!all(file.exists(c(BULK_TPM, BULK_COUNT)))) {
  stop("Expected merged gene TPM and count TSVs in ", input)
}

theme_pub <- function(base = 8) {
  theme_classic(base_size = base, base_family = "sans") +
    theme(
      panel.grid       = element_blank(),
      panel.border     = element_blank(),
      axis.line        = element_line(linewidth = 0.3, color = "black"),
      axis.ticks       = element_line(linewidth = 0.3, color = "black"),
      axis.text        = element_text(color = "black", size = base - 1),
      axis.title       = element_text(size = base),
      plot.title       = element_text(face = "bold", size = base + 1, hjust = 0),
      plot.subtitle    = element_text(size = base - 1, color = "grey30"),
      legend.text      = element_text(size = base - 1),
      legend.title     = element_text(size = base, face = "bold"),
      legend.key.size  = unit(0.35, "cm"),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold", size = base)
    )
}
PATHWAY_COLORS <- c(
  "Sensors & TFs"        = "#2CA02C",
  "Translation control"  = "#9467BD",
  "ER chaperones / HSPs" = "#FF7F0E"
)

save_pub <- function(p, name, w, h) {
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")),
         p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIG_DIR, paste0(name, ".png")),
         p, width = w, height = h, dpi = 600)
  message("  saved: ", name, " (", w, " x ", h, " in)")
}

# crc -> ATF4 anywhere a gene is shown to the reader
display_name <- function(x) ifelse(x == "crc", "ATF4", x)

# The same 15-gene panel is used in both transcriptome analyses.
stress_panel <- list(
  "Sensors & TFs" = c(
    "PEK", "Gcn2", "Ire1", "Atf6", "crc", "Xrp1", "Xbp1"
  ),
  "Translation control" = c(
    "Thor", "PPP1R15"
  ),
  "ER chaperones / HSPs" = c(
    "Hsc70-3", "Pdi", "Hsp26", "Hsp27", "Hsp70Ba", "Hsp83"
  )
)

panel_df <- do.call(rbind, lapply(names(stress_panel), function(g)
  data.frame(group   = g,
             gene    = stress_panel[[g]],
             display = ifelse(stress_panel[[g]] == "crc",
                              "ATF4", stress_panel[[g]]),
             stringsAsFactors = FALSE)))
panel_df$group <- factor(panel_df$group, levels = names(stress_panel))

write.csv(panel_df, file.path(TBL_DIR, "stress_genes_curated.csv"),
          row.names = FALSE)
tpm    <- read.table(BULK_TPM,   header = TRUE, sep = "\t",
                     check.names = FALSE, stringsAsFactors = FALSE,
                     quote = "", comment.char = "")
gene_counts <- read.table(BULK_COUNT, header = TRUE, sep = "\t",
                     check.names = FALSE, stringsAsFactors = FALSE,
                     quote = "", comment.char = "")

# Exclude eGFP from the endogenous transcriptome.
tpm    <- tpm   [!grepl("eGFP", tpm$gene_name,    ignore.case = TRUE), ]
gene_counts <- gene_counts[!grepl("eGFP", gene_counts$gene_name, ignore.case = TRUE), ]

message("Bulk TPM: ",    nrow(tpm),    " genes")
message("Bulk count: ",  nrow(gene_counts), " genes")

# -- sample groups --
pre_samples <- c("Pre_rep2", "Pre_rep3")
mid_samples <- c("Mid_rep1", "Mid_rep2", "Mid_rep3")
end_samples <- c("End_rep1", "End_rep2", "End_rep3")
keep_samples <- c(pre_samples, mid_samples, end_samples)

for (tab in list(tpm, gene_counts)) {
  missing_cols <- setdiff(c("gene_id", "gene_name", keep_samples), names(tab))
  if (length(missing_cols)) stop("Missing columns: ", paste(missing_cols, collapse = ", "))
}
# -- per-stage average TPM (stage-balanced; each stage counted once) --
tpm$Pre <- rowMeans(tpm[, pre_samples, drop = FALSE])
tpm$Mid <- rowMeans(tpm[, mid_samples, drop = FALSE])
tpm$End <- rowMeans(tpm[, end_samples, drop = FALSE])
tpm$mean_TPM_all <- (tpm$Pre + tpm$Mid + tpm$End) / 3   # stage-balanced

# -- log2(TPM + 1) and genome-wide expression rank/percentile --
tpm$log2_mean_TPM_all <- log2(tpm$mean_TPM_all + 1)
tpm$expressed <- tpm$mean_TPM_all >= 1
tpm <- tpm[order(-tpm$mean_TPM_all), ]
tpm$expression_rank       <- seq_len(nrow(tpm))
tpm$expression_percentile <- (1 - (tpm$expression_rank - 1) / nrow(tpm)) * 100

write.csv(tpm[, c("gene_id", "gene_name",
                  "Pre", "Mid", "End",
                  "mean_TPM_all", "log2_mean_TPM_all",
                  "expressed",
                  "expression_rank", "expression_percentile")],
          file.path(TBL_DIR, "ALL_genes_TPM_rank_table.csv"),
          row.names = FALSE)

# Supplementary Table 4. Retain the original integer conversion and model sequence.
cnt_mat <- as.matrix(gene_counts[, keep_samples, drop = FALSE])
rownames(cnt_mat) <- gene_counts$gene_id
# Convert fractional counts by truncation, as in the manuscript analysis.
storage.mode(cnt_mat) <- "integer"
cnt_mat[is.na(cnt_mat)] <- 0L

coldata <- data.frame(
  row.names = keep_samples,
  group     = factor(
    ifelse(keep_samples %in% pre_samples, "Pre",
           ifelse(keep_samples %in% mid_samples, "Mid", "End")),
    levels = c("Pre", "Mid", "End")
  )
)

dds  <- DESeqDataSetFromMatrix(cnt_mat, coldata, design = ~ group)
dds  <- dds[rowSums(counts(dds)) >= 10, ]
dds  <- DESeq(dds)
# LRT = "did this gene change across any stage?"
dds_lrt <- DESeq(dds, test = "LRT", reduced = ~ 1)
res_lrt <- results(dds_lrt)
dynamic_genes <- rownames(res_lrt)[!is.na(res_lrt$padj) & res_lrt$padj < 0.05]
message("DESeq2 LRT dynamic genes (padj<0.05): ", length(dynamic_genes))

# Join genome-wide results before extracting the panel.
lrt_all <- as.data.frame(res_lrt) %>%
  rownames_to_column("gene_id") %>%
  left_join(
    gene_counts %>%
      select(gene_id, gene_name) %>%
      distinct(),
    by = "gene_id"
  ) %>%
  left_join(
    tpm %>%
      select(gene_id, Pre, Mid, End),
    by = "gene_id"
  ) %>%
  mutate(
    dynamic = !is.na(padj) & padj < 0.05
  ) %>%
  arrange(padj)

# Keep only the literature-curated stress genes
lrt_stress <- lrt_all %>%
  filter(gene_name %in% panel_df$gene) %>%
  left_join(
    panel_df %>% select(gene, group, display),
    by = c("gene_name" = "gene")
  ) %>%
  select(
    display,
    gene_name,
    gene_id,
    group,
    Pre,
    Mid,
    End,
    baseMean,
    stat,
    pvalue,
    padj,
    dynamic
  )

write.csv(
  lrt_stress,
  file.path(TBL_DIR, "DESeq2_LRT_curated_stress_genes.csv"),
  row.names = FALSE
)

# Figure 1c. The printed panel shows the absolute heatmap with a pathway strip.
hm_df <- panel_df %>%
  mutate(
    Pre        = tpm$Pre[match(gene, tpm$gene_name)],
    Mid        = tpm$Mid[match(gene, tpm$gene_name)],
    End        = tpm$End[match(gene, tpm$gene_name)],
    gene_id    = tpm$gene_id[match(gene, tpm$gene_name)],
    dynamic    = gene_id %in% dynamic_genes
  ) %>%
  filter(!is.na(Pre))
stopifnot(nrow(hm_df) == 15L)

# Mark dynamic genes with a trailing asterisk on the displayed label
hm_df$display_lab <- ifelse(hm_df$dynamic,
                            paste0(hm_df$display, " *"),
                            hm_df$display)

# Row ordering: group, then by Mid expression
hm_df <- hm_df %>% arrange(group, desc(Mid))

# Stage means on the log2 scale
m_abs <- log2(as.matrix(hm_df[, c("Pre", "Mid", "End")]) + 1)
rownames(m_abs) <- hm_df$display_lab
abs_max <- ceiling(max(m_abs, na.rm = TRUE))
col_abs <- colorRamp2(c(0, abs_max / 2, abs_max),
                      c("#F7FBFF", "#6BAED6", "#08306B"))
row_anno <- rowAnnotation(
  Pathway = hm_df$group,
  col = list(Pathway = PATHWAY_COLORS),
  annotation_name_gp = gpar(fontsize = 7, fontface = "bold"),
  annotation_legend_param = list(
    Pathway = list(title_gp  = gpar(fontsize = 7, fontface = "bold"),
                   labels_gp = gpar(fontsize = 6))),
  simple_anno_size = unit(0.30, "cm"),
  show_annotation_name = FALSE
)

ROW_HEIGHT_CM <- 0.38
ROW_FONT_SIZE <- 7

ht_abs <- Heatmap(
  m_abs,
  name = "log2(TPM+1)",
  col  = col_abs,
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_split = hm_df$group, row_title = NULL,
  row_gap   = unit(1.2, "mm"),
  row_names_gp    = gpar(fontsize = ROW_FONT_SIZE, fontface = "italic"),
  row_names_side  = "left",
  column_title    = "Absolute abundance",
  column_title_gp = gpar(fontsize = 5, fontface = "bold"),
  column_names_gp = gpar(fontsize = 7),
  column_names_rot = 0, column_names_centered = TRUE,
  left_annotation  = row_anno,
  border = TRUE, border_gp = gpar(col = "black", lwd = 0.4),
  rect_gp = gpar(col = "white", lwd = 0.5),
  width  = unit(2.0, "cm"),
  height = unit(ROW_HEIGHT_CM, "cm") * nrow(m_abs),
  heatmap_legend_param = list(
    title_gp  = gpar(fontsize = 7, fontface = "bold"),
    labels_gp = gpar(fontsize = 6),
    legend_height = unit(1.8, "cm"),
    grid_width    = unit(0.30, "cm"))
)

draw_absolute <- function() {
  draw(ht_abs, merge_legend = TRUE, annotation_legend_side = "right",
       heatmap_legend_side = "right")
}
height_in <- max(5.2, ROW_HEIGHT_CM * nrow(m_abs) / 2.54 + 2.4)
pdf(file.path(FIG_DIR, "Fig1c_abundance.pdf"), width = 6.2,
    height = height_in, useDingbats = FALSE)
draw_absolute()
dev.off()
png(file.path(FIG_DIR, "Fig1c_abundance.png"), width = 6.2,
    height = height_in, units = "in", res = 600)
draw_absolute()
dev.off()

write.csv(data.frame(gene_display = rownames(m_abs), m_abs,
                     check.names = FALSE),
          file.path(TBL_DIR, "Fig1_heatmap_abs_log2TPM_matrix.csv"),
          row.names = FALSE)

# Figure 1e. Highlight the full panel and label the same subset as the source plot.
rank_tab <- tpm %>%
  select(gene_id, gene_name,
         mean_TPM_all, log2_mean_TPM_all,
         expression_rank, expression_percentile) %>%
  mutate(pathway   = panel_df$group[match(gene_name, panel_df$gene)],
         is_stress = !is.na(pathway),
         display   = display_name(gene_name))
rank_tab$pathway <- factor(rank_tab$pathway, levels = names(stress_panel))

hl_label_genes <- c("crc", "PEK", "Gcn2", "Atf6", "Ire1", "Xbp1", "Xrp1",
                    "Thor", "PPP1R15",
                    "Hsc70-3", "Pdi", "Hsp83", "Hsp26")

hl <- rank_tab %>%
  filter(is_stress, gene_name %in% hl_label_genes) %>%
  arrange(expression_rank)

p_rank <- ggplot(rank_tab, aes(expression_rank, log2_mean_TPM_all)) +
  # background = all non-stress genes
  geom_point(data = subset(rank_tab, !is_stress),
             color = "grey85", size = 0.25, alpha = 0.45) +
  # foreground = stress genes, pathway-colored
  geom_point(data = subset(rank_tab,  is_stress),
             aes(color = pathway, fill = pathway),
             size = 2.0, shape = 21, stroke = 0.25, color = "black") +
  scale_fill_manual(values = PATHWAY_COLORS, name = NULL, drop = FALSE) +
  scale_color_manual(values = PATHWAY_COLORS, guide = "none") +
  geom_text_repel(data = hl,
                  aes(label = display, color = pathway),
                  size = 2.6, max.overlaps = 30,
                  segment.size = 0.2, box.padding = 0.35,
                  fontface = "italic", show.legend = FALSE) +
  scale_x_log10(labels = scales::comma_format(),
                breaks = c(1, 10, 100, 1000, 10000)) +
  annotation_logticks(sides = "b", short = unit(0.04, "cm"),
                      mid   = unit(0.07, "cm"),
                      long  = unit(0.10, "cm"),
                      size = 0.25) +
  theme_pub(base = 9) +
  theme(legend.position = "right",
        legend.text     = element_text(size = 7)) +
  guides(fill = guide_legend(override.aes = list(size = 2.6))) +
  labs(x = "Gene rank by mean TPM (log10)",
       y = expression(log[2]~"(mean TPM + 1)"),
       title = "Stress / ISR / UPR genes rank among the most highly expressed in border cells",
       subtitle = paste0("n = ",
                         format(nrow(rank_tab), big.mark = ","),
                         " genes  |  ranking averaged across Pre, Mid, End"))

save_pub(p_rank, "Fig1e_ranks", w = 7.0, h = 4.2)

# write the labeled subset as a table for the figure legend
write.csv(hl %>% select(display, gene_id, pathway,
                        mean_TPM_all, log2_mean_TPM_all,
                        expression_rank, expression_percentile),
          file.path(TBL_DIR, "Fig1e_labels.csv"),
          row.names = FALSE)

# Supplementary Figure 1a. Reuse this background for Figure 1d and the ECDF.
expressed_genes <- tpm %>% filter(expressed)
stress_in_data  <- expressed_genes %>%
  filter(gene_name %in% panel_df$gene) %>%
  distinct(gene_id, .keep_all = TRUE)

background_df   <- expressed_genes %>%
  filter(!gene_id %in% stress_in_data$gene_id)

n_stress <- nrow(stress_in_data)
if (n_stress != 15L) stop("Expected 15 expressed panel genes, found ", n_stress)
n_random <- 10000
set.seed(123)

observed_mean    <- mean(log2(stress_in_data$mean_TPM_all + 1))
background_log2  <- log2(background_df$mean_TPM_all + 1)
random_means     <- replicate(
  n_random,
  mean(sample(background_log2, n_stress, replace = FALSE))
)
empirical_p <- (sum(random_means >= observed_mean) + 1) / (n_random + 1)

# write the summary
write.csv(
  data.frame(
    n_stress_genes_tested    = n_stress,
    n_random_iterations      = n_random,
    observed_mean_log2TPM    = observed_mean,
    random_mean_of_means     = mean(random_means),
    random_sd_of_means       = sd(random_means),
    z_score                  = (observed_mean - mean(random_means)) /
      sd(random_means),
    empirical_p_value        = empirical_p
  ),
  file.path(TBL_DIR, "SuppFig_permutation_test_summary.csv"),
  row.names = FALSE
)

# --- left panel: density of random means with observed line ---
rand_df <- data.frame(random_mean_log2TPM = random_means)

p_perm_density <- ggplot(rand_df, aes(x = random_mean_log2TPM)) +
  geom_density(fill = "grey75", color = "grey30",
               linewidth = 0.3, alpha = 0.9) +
  geom_vline(xintercept = observed_mean,
             color = "#B2182B", linewidth = 0.7) +
  annotate("text",
           x = observed_mean, y = Inf,
           label = paste0("observed = ",
                          round(observed_mean, 2),
                          "\nempirical p = ",
                          formatC(empirical_p, digits = 2, format = "e")),
           hjust = 1.05, vjust = 1.4,
           color = "#B2182B", size = 2.6, fontface = "bold") +
  theme_pub(base = 9) +
  labs(
    x = paste0("Mean log2(TPM + 1) of ", n_stress, "-gene random samples"),
    y = "Density",
    title = "Curated stress genes are more highly expressed than random gene sets",
    subtitle = paste0(
      n_stress, " curated stress genes vs ",
      n_random, " random size-matched sets from the expressed background"
    )
  )
save_pub(p_perm_density, "SuppFig1a_random_sets", w = 5.8, h = 3.8)

# Figure 1d. Three unadjusted comparisons, each against the expressed background.
bg_df <- expressed_genes %>%
  filter(!gene_id %in% stress_in_data$gene_id) %>%
  transmute(pathway = "Background\n(all expressed genes)",
            log2_TPM = log2(mean_TPM_all + 1))

path_df <- expressed_genes %>%
  inner_join(panel_df %>% select(gene, group), by = c("gene_name" = "gene")) %>%
  transmute(pathway = as.character(group),
            log2_TPM = log2(mean_TPM_all + 1))

combo_df <- bind_rows(bg_df, path_df)
combo_df$pathway <- factor(
  combo_df$pathway,
  levels = c("Background\n(all expressed genes)", names(stress_panel))
)

pathway_pal_extended <- c(
  "Background\n(all expressed genes)" = "grey75",
  PATHWAY_COLORS
)

# Wilcoxon vs background, for each pathway group
comps <- lapply(names(stress_panel),
                function(g) c("Background\n(all expressed genes)", g))

p_pathbox <- ggplot(combo_df, aes(pathway, log2_TPM, fill = pathway)) +
  geom_violin(scale = "width", width = 0.65, color = NA, alpha = 0.85) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               fill = "white", linewidth = 0.3) +
  scale_fill_manual(values = pathway_pal_extended, guide = "none") +
  scale_x_discrete(labels = c(
    "Background\n(all expressed genes)" = "Background",
    "Sensors & TFs" = "Sensors\n& TFs",
    "Translation control" = "Translation\ncontrol",
    "ER chaperones / HSPs" = "ER chaperones\n/ HSPs"
  )) +
  stat_compare_means(comparisons = comps,
                     method = "wilcox.test",
                     label = "p.signif",
                     size = 2.4,
                     bracket.size = 0.25,
                     tip.length = 0.005) +
  theme_pub(base = 8) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 6.2)) +
  labs(x = NULL,
       y = expression(log[2]~"(mean TPM + 1)"),
       title = "Each stress pathway group is more highly expressed than the background",
       subtitle = "Wilcoxon rank-sum vs all expressed non-stress genes")

save_pub(p_pathbox, "Fig1d_pathways",
         w = 3.5, h = 3.5)

path_tests <- do.call(rbind, lapply(names(stress_panel), function(g) {
  values <- path_df$log2_TPM[path_df$pathway == g]
  test <- wilcox.test(values, bg_df$log2_TPM, alternative = "two.sided")
  data.frame(group = g, n_panel = length(values), n_background = nrow(bg_df),
             W = unname(test$statistic), p_value = test$p.value)
}))
write.csv(path_tests, file.path(TBL_DIR, "Fig1d_Wilcoxon.csv"), row.names = FALSE)

# Supplementary Figure 1b. A right shift corresponds to a lower panel CDF.
ecdf_df <- bind_rows(
  data.frame(set = "Background (all expressed)",
             log2_TPM = log2(background_df$mean_TPM_all + 1)),
  data.frame(set = "Curated stress genes",
             log2_TPM = log2(stress_in_data$mean_TPM_all + 1))
)
ks <- suppressWarnings(ks.test(
  log2(stress_in_data$mean_TPM_all + 1),
  log2(background_df$mean_TPM_all   + 1),
  alternative = "less"   # "stress CDF < background CDF" means stress shifted RIGHT
))

p_ecdf <- ggplot(ecdf_df, aes(log2_TPM, color = set)) +
  stat_ecdf(geom = "step", linewidth = 0.7) +
  scale_color_manual(values = c("Background (all expressed)" = "grey55",
                                "Curated stress genes"      = "#B2182B"),
                     name = NULL) +
  annotate("text", x = Inf, y = 0.05,
           hjust = 1.05,
           label = paste0("KS test p = ",
                          formatC(ks$p.value, digits = 2, format = "e"),
                          "\n(stress shifted to higher expression)"),
           size = 2.8, color = "#B2182B", fontface = "bold") +
  theme_pub(base = 9) +
  theme(legend.position = c(0.30, 0.90),
        legend.background = element_blank(),
        legend.key = element_blank()) +
  labs(x = expression(log[2]~"(mean TPM + 1)"),
       y = "Cumulative fraction of genes",
       title = "Stress gene expression distribution is shifted higher",
       subtitle = "Curated ISR / UPR genes vs all expressed background genes")

save_pub(p_ecdf, "SuppFig1b_ECDF", w = 5.5, h = 4.0)

write.csv(data.frame(D = unname(ks$statistic), p_value = ks$p.value),
          file.path(TBL_DIR, "SuppFig1b_KS.csv"), row.names = FALSE)

# Supplementary Figure 1c. Percentile labels are computed from genome-wide ranks.
abundance_df <- stress_in_data %>%
  inner_join(panel_df %>% select(gene, group, display),
             by = c("gene_name" = "gene")) %>%
  mutate(dynamic = gene_id %in% dynamic_genes) %>%
  arrange(desc(mean_TPM_all)) %>%
  mutate(display = factor(display, levels = rev(display)))

write.csv(
  abundance_df %>% select(display, gene_id, group,
                        mean_TPM_all, log2_mean_TPM_all,
                        expression_rank, expression_percentile, dynamic),
  file.path(TBL_DIR, "SuppFig1c_abundance.csv"),
  row.names = FALSE
)

p_abundance <- ggplot(abundance_df,
                    aes(x = log2_mean_TPM_all, y = display,
                        fill = group)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2) +
  geom_text(aes(label = paste0("top ",
                               sprintf("%.1f", 100 - expression_percentile),
                               "%")),
            hjust = -0.15, size = 2.2, color = "grey25") +
  scale_fill_manual(values = PATHWAY_COLORS, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  theme_pub(base = 9) +
  theme(axis.text.y = element_text(face = "italic", size = 7),
        legend.position = "top",
        legend.text = element_text(size = 7)) +
  labs(x = expression(log[2]~"(mean TPM + 1)"),
       y = NULL,
       title = "Highly expressed stress-response genes",
       subtitle = "Ranked by bulk abundance; labels show genome-wide percentile rank")

save_pub(p_abundance, "SuppFig1c_abundance",
         w = 6.0, h = max(4.5, 0.20 * nrow(abundance_df) + 1.5))

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
