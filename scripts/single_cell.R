#!/usr/bin/env Rscript
# Figure 1f–i and Supplementary Figure 1d–e. Use the existing atlas embedding and annotations.
suppressPackageStartupMessages({
  library(Seurat)
  library(UCell)
  library(grid)
  library(ggplot2)
  library(ggrepel)
  library(ggpubr)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[[1]] else "data/single_cell/FINAL_jevitt_with_BCCC_and_ATF4_signature.rds"
OUT_DIR <- if (length(args) >= 2) args[[2]] else "results/single_cell"
FIG_DIR <- file.path(OUT_DIR, "figures")
TBL_DIR <- file.path(OUT_DIR, "tables")
for (folder in c(FIG_DIR, TBL_DIR)) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}
set.seed(42)
if (capabilities("cairo")) options(bitmapType = "cairo")

if (!file.exists(input) || dir.exists(input)) {
  stop("Provide an annotated Seurat RDS file as the first argument. Input path: ", input)
}
if (!requireNamespace("presto", quietly = TRUE)) stop("Install presto before running.")
THEME_BASE_SIZE <- 12
THEME_AXIS_LWD <- 0.8

theme_pub <- function(base = THEME_BASE_SIZE, axis_lwd = THEME_AXIS_LWD) {
  theme_classic(base_size = base, base_family = "sans") +
    theme(
      panel.grid       = element_blank(),
      panel.border     = element_blank(),
      axis.line        = element_line(linewidth = axis_lwd, color = "black"),
      axis.ticks       = element_line(linewidth = axis_lwd, color = "black"),
      axis.text        = element_text(color = "black", size = base - 1),
      axis.title       = element_text(size = base, face = "plain"),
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

# Group colors for BC/CC vs Other comparisons
GROUP_COLORS <- c(
  "Border cells"        = "#C7051A",
  "Centripetal cells"   = "#2171B5",
  "Other ovarian cells" = "#BDBDBD"
)
display_name <- function(x) ifelse(x == "crc", "ATF4", x)
save_panel <- function(p, name, w, h, dpi = 600) {
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), p,
         width = w, height = h, device = cairo_pdf)
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), p,
         width = w, height = h, dpi = dpi)
}

# Panel membership is identical to the bulk analysis.
stress_panel <- list(
  "Sensors & TFs" = c(
    "PEK",        # PERK orthologue - eIF2alpha kinase
    "Gcn2",       # amino-acid stress kinase
    "Ire1",       # UPR sensor; splices Xbp1
    "Atf6",       # UPR sensor / bZIP
    "crc",        # ATF4 (relabeled in figures)
    "Xrp1",       # parallel ISR TF
    "Xbp1"        # IRE1-spliced bZIP
  ),
  "Translation control" = c(
    "Thor",       # 4E-BP, canonical ATF4 target
    "PPP1R15"     # GADD34, ISR negative feedback
  ),
  "ER chaperones / HSPs" = c(
    "Hsc70-3",    # BiP/GRP78
    "Pdi",        # protein disulfide isomerase
    "Hsp26", "Hsp27", "Hsp70Ba", "Hsp83"
  )
)
panel_df <- do.call(rbind, lapply(names(stress_panel), function(g)
  data.frame(group   = g,
             gene    = stress_panel[[g]],
             display = display_name(stress_panel[[g]]),
             stringsAsFactors = FALSE)))
write.csv(panel_df, file.path(TBL_DIR, "00_stress_panel_curated.csv"),
          row.names = FALSE)

obj <- readRDS(input)
if (inherits(obj[["RNA"]], "Assay5")) {
  obj <- JoinLayers(obj, assay = "RNA")
}
DefaultAssay(obj) <- "RNA"
needed_cols <- c("ClusterName", "ClusterID", "bc_cc_status")
miss <- setdiff(needed_cols, colnames(obj@meta.data))

if (length(miss)) {
  stop("Missing meta.data columns: ", paste(miss, collapse = ", "))
}
stopifnot("umap" %in% Reductions(obj))
obj$bc_vs_others <- ifelse(obj$bc_cc_status == "Border cells",
                           "Border cells", "Other ovarian cells")
obj$bc_vs_others <- factor(obj$bc_vs_others,
                           levels = c("Border cells", "Other ovarian cells"))

message("Cells:        ", ncol(obj))
if (length(unique(obj$ClusterName)) != 32L || anyNA(obj$ClusterID)) {
  stop("Expected 32 annotated groups with ClusterID labels.")
}
message("Border cells: ", sum(obj$bc_cc_status == "Border cells"))
message("Centripetal:  ", sum(obj$bc_cc_status == "Centripetal cells"))

if (anyNA(obj$bc_cc_status) || ncol(obj) != 7053L ||
    sum(obj$bc_cc_status == "Border cells") != 57L ||
    sum(obj$bc_cc_status == "Centripetal cells") != 14L) {
  stop("Expected the annotated 7,053-cell atlas with 57 border and 14 centripetal cells.")
}
stress_genes_present <- intersect(unique(unlist(stress_panel)), rownames(obj))
if (length(stress_genes_present) != 15L) {
  stop("Missing stress genes: ", paste(setdiff(panel_df$gene, stress_genes_present), collapse = ", "))
}

# Figure 1f–g. Use ClusterID for labels, including repeated name prefixes.
emb <- as.data.frame(Embeddings(obj, "umap"))
colnames(emb) <- c("UMAP_1", "UMAP_2")
emb$cluster_name <- as.character(obj$ClusterName)
emb$bc_cc_status <- as.character(obj$bc_cc_status)
# Order names by numeric prefix. The labels below use the atlas IDs.
emb$cluster_num  <- sub("^([0-9]+(?:\\.[0-9]+)?)\\..*$", "\\1", emb$cluster_name, perl = TRUE)

ord_levels <- emb %>%
  distinct(cluster_name, cluster_num) %>%
  mutate(num_sort = suppressWarnings(as.numeric(cluster_num))) %>%
  arrange(num_sort, cluster_name) %>%
  pull(cluster_name)
emb$cluster_name <- factor(emb$cluster_name, levels = ord_levels)
emb$bc_cc_status <- factor(emb$bc_cc_status,
                           levels = c("Border cells", "Centripetal cells",
                                      "Other ovarian cells"))
emb$story_group <- ifelse(
  emb$bc_cc_status == "Border cells",
  "Border cells",
  ifelse(
    emb$bc_cc_status == "Centripetal cells",
    "Centripetal cells",
    "Other follicle-cell states"
  )
)
emb$story_group <- factor(
  emb$story_group,
  levels = c("Border cells", "Centripetal cells",
             "Other follicle-cell states")
)
story_cols <- c(
  "Border cells"               = GROUP_COLORS[["Border cells"]],
  "Centripetal cells"          = GROUP_COLORS[["Centripetal cells"]],
  "Other follicle-cell states" = GROUP_COLORS[["Other ovarian cells"]]
)

paper_cluster_colors <- c(
  "1"  = "#E97132",
  "2"  = "#E69F00",
  "3"  = "#A3A500",
  "4"  = "#F564E3",
  "5"  = "#7CAE00",
  "6"  = "#C77CFF",
  "7"  = "#F8766D",
  "8"  = "#9590FF",
  "9"  = "#00BA38",
  "10" = "#00B0F6",
  "11" = "#C49A00",
  "12" = "#00BF7D",
  "13" = "#00C08B",
  "14" = "#F564E3",
  "15" = "#8DAA00",
  "16" = "#00C1A2",
  "17" = "#FF61C3",
  "18" = "#00A9FF",
  "19" = "#F876C5",
  "20" = "#FF6B8A",
  "21" = "#00A6A6",
  "22" = "#B79F00",
  "23" = "#00BFC4",
  "24" = "#39B54A",
  "25" = "#00B4C5",
  "26" = "#FF8C00",
  "27" = "#FF5A7A",
  "28" = "#00BA38",
  "29" = "#00AEEF",
  "30" = "#00A9E0",
  "31" = "#8EA0FF",
  "32" = "#C77CFF"
)

# Use ClusterID for color and UMAP labels
emb$cluster_id  <- as.character(obj$ClusterID)
emb$cluster_num <- emb$cluster_id

cluster_color_key <- emb %>%
  distinct(cluster_name, cluster_id) %>%
  mutate(cluster_id_num = suppressWarnings(as.numeric(cluster_id))) %>%
  arrange(cluster_id_num)

big_pal <- paper_cluster_colors[cluster_color_key$cluster_id]
big_pal[is.na(big_pal)] <- "#BDBDBD"
names(big_pal) <- as.character(cluster_color_key$cluster_name)

centroids <- emb %>%
  group_by(cluster_name, cluster_num) %>%
  summarize(
    x = median(UMAP_1),
    y = median(UMAP_2),
    .groups = "drop"
  )
p_full_umap <- ggplot(emb, aes(UMAP_1, UMAP_2, color = cluster_name)) +
  geom_point(size = 0.3, alpha = 0.85) +
  scale_color_manual(
    values = big_pal,
    name = NULL,
    guide = "none"
  ) +
  geom_text(
    data = centroids,
    aes(x, y, label = cluster_num),
    inherit.aes = FALSE,
    color = "black",
    size = 2.6,
    fontface = "bold"
  ) +
  theme_pub() +
  theme(
    legend.position = "none",
    axis.text = element_blank(),
    axis.ticks = element_blank()
  ) +
  labs(
    title = "Adult Drosophila ovary atlas",
    subtitle = paste0(
      "Jevitt et al. 2020 - ",
      nrow(emb),
      " cells, ",
      nlevels(emb$cluster_name),
      " cell-type clusters"
    ),
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  coord_fixed(ratio = 1)

save_panel(p_full_umap, "Fig1f_atlas", w = 6, h = 5.2, dpi = 300)
p_bccc_umap <- ggplot() +
  # background: all cells outside the border/centripetal cluster
  geom_point(data = subset(emb, story_group == "Other follicle-cell states"),
             aes(UMAP_1, UMAP_2),
             color = story_cols[["Other follicle-cell states"]],
             size = 0.3, alpha = 0.40) +
  # cluster 23 centripetal cells
  geom_point(data = subset(emb, story_group == "Centripetal cells"),
             aes(UMAP_1, UMAP_2, color = story_group),
             size = 0.7, alpha = 0.90) +
  # cluster 23 border cells, drawn last and larger
  geom_point(data = subset(emb, story_group == "Border cells"),
             aes(UMAP_1, UMAP_2, color = story_group),
             size = 1, alpha = 1) +
  scale_color_manual(
    values = story_cols,
    breaks = c("Centripetal cells", "Border cells"),
    name = NULL
  ) +
  theme_pub() +
  theme(legend.position = c(0.78, 0.92),
        legend.background = element_rect(fill = scales::alpha("white", 0.7), color = NA),
        axis.text  = element_blank(),
        axis.ticks = element_blank()) +
  guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(title = "Border and centripetal cells in cluster 23",
       subtitle = paste0("Border cells highlighted in deep red, n = ",
                         sum(emb$bc_cc_status == "Border cells"),
                         "  (cells outside cluster 23 shown in grey)"),
       x = "UMAP 1", y = "UMAP 2") +
  coord_fixed(ratio = 1)
save_panel(p_bccc_umap, "Fig1g_cluster23", w = 6, h = 5.2)

# Preserve the cluster identity used upstream of the two-group marker DotPlot.
obj$cluster_name_factor <- factor(as.character(obj$ClusterName),
                                  levels = ord_levels)
Idents(obj) <- "cluster_name_factor"

# Supplementary Figure 1d. These labels come from bc_cc_status in the RDS.
bc_just_features_all <- c("slbo", "sn", "jar", "Inx2", "Cad99C")

bc_just_features <- intersect(bc_just_features_all, rownames(obj))

.bc_just_missing_feat <- setdiff(bc_just_features_all, rownames(obj))
if (length(.bc_just_missing_feat))
  stop("Missing BC/CC marker genes: ",
          paste(.bc_just_missing_feat, collapse = ", "))
obj$bc_cc_marker_group <- NA_character_

obj$bc_cc_marker_group[obj$bc_cc_status == "Border cells"] <-
  "23a. Border cells"

obj$bc_cc_marker_group[obj$bc_cc_status == "Centripetal cells"] <-
  "23b. Centripetal cells"

bc_just_levels <- c("23a. Border cells", "23b. Centripetal cells")
bc_just_levels <- bc_just_levels[bc_just_levels %in% obj$bc_cc_marker_group]
bc_just_cells <- rownames(obj@meta.data)[obj$bc_cc_marker_group %in% bc_just_levels]
obj_bc_just   <- subset(obj, cells = bc_just_cells)
obj_bc_just$bc_cc_marker_group <- factor(obj_bc_just$bc_cc_marker_group,
                                         levels = rev(bc_just_levels)) # BC at top
Idents(obj_bc_just) <- "bc_cc_marker_group"

p_bc_just <- DotPlot(
  obj_bc_just,
  features = bc_just_features,
  cols = c("grey92", "#B2182B"),
  dot.scale = 4.5
) +
  scale_x_discrete(labels = function(x) display_name(x)) +
  RotatedAxis() +
  guides(
    size = guide_legend(
      title = "Percent\nexpressed",
      title.position = "top",
      nrow = 1,
      override.aes = list(color = "black")
    ),
    color = guide_colorbar(
      title = "Average\nexpression",
      title.position = "top",
      barwidth = 3.0,
      barheight = 0.35
    )
  ) +
  theme_pub(base = 7) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 7,
      face = "italic"
    ),
    axis.text.y = element_text(size = 7),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 9),
    plot.subtitle = element_text(hjust = 0.5, size = 7),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 7, face = "bold"),
    legend.text = element_text(size = 6),
    legend.key.size = unit(0.25, "cm"),
    plot.margin = margin(5, 5, 5, 5)
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Marker-based split of cluster 23",
    subtitle = "BC markers: slbo, sn, jar, Inx2; CC marker: Cad99C"
  )
save_panel(p_bc_just, "SuppFig1d_markers", w = 4.2, h = 2.7)

# supporting table of the dot-plot values
write.csv(p_bc_just$data,
          file.path(TBL_DIR, "07b_BC_vs_CC_marker_justification_dotplot_data.csv"),
          row.names = FALSE)

# Supplementary Figure 1e and Supplementary Table 6.
# presto tests the log-normalized data layer. Convert the mean difference to base 2.
de_bc <- presto::wilcoxauc(obj, group_by = "bc_vs_others", assay = "data") %>%
  filter(group == "Border cells") %>%
  arrange(desc(logFC))
n_pre_filter <- nrow(de_bc)
de_bc <- de_bc %>%
  filter(logFC != 0) %>%
  mutate(padj = pmax(padj, 1e-300))
n_filtered_out <- n_pre_filter - nrow(de_bc)

de_bc$logp     <- -log10(de_bc$padj)
de_bc$pathway  <- panel_df$group[match(de_bc$feature, panel_df$gene)]
de_bc$is_stress <- !is.na(de_bc$pathway)
de_bc$display  <- display_name(de_bc$feature)
de_bc$log2FC <- de_bc$logFC / log(2)
de_bc$sig_class <- with(de_bc,
  case_when(
    padj < 0.05 & log2FC >=  1                ~ "Up in BC",
    padj < 0.05 & log2FC <= -1                ~ "Down in BC",
    padj < 0.05 & abs(log2FC) >= 0.25 & abs(log2FC) < 1 ~ "Modest, sig.",
    TRUE                                      ~ "n.s."
  ))
de_bc$sig_class <- factor(de_bc$sig_class,
  levels = c("n.s.", "Modest, sig.", "Down in BC", "Up in BC"))

write.csv(de_bc, file.path(TBL_DIR, "03_DE_BC_vs_Other_volcano.csv"),
          row.names = FALSE)
ylim_max <- quantile(de_bc$logp, 0.999, na.rm = TRUE) * 1.05
ylim_max <- max(ylim_max, 35)  # never cut below the most informative tail

# Labels: top stress genes by combined |log2FC| * logp ranking
hl_genes <- de_bc %>%
  filter(is_stress, padj < 0.05) %>%
  mutate(score = abs(log2FC) * logp) %>%
  arrange(desc(score))

# Also label the top 8 non-stress upregulated genes for context
top_other <- de_bc %>%
  filter(!is_stress, padj < 0.05, log2FC >= 1) %>%
  arrange(desc(log2FC)) %>% slice_head(n = 8)

SIG_COLORS <- c("n.s." = "grey85",
                "Modest, sig." = "grey55",
                "Down in BC" = "#3182BD",
                "Up in BC" = "#FDB863")  # warm gold

p_volcano <- ggplot(de_bc, aes(log2FC, logp)) +
  geom_point(data = subset(de_bc, !is_stress),
             aes(color = sig_class), size = 0.45, alpha = 0.55) +
  geom_point(data = subset(de_bc,  is_stress),
             aes(fill = pathway),
             shape = 21, color = "black", stroke = 0.25, size = 2.2) +
  geom_text_repel(data = hl_genes,
                  aes(label = display, color = pathway),
                  size = 2.6, max.overlaps = 40,
                  box.padding = 0.45, segment.size = 0.25,
                  fontface = "italic", show.legend = FALSE) +
  geom_text_repel(data = top_other,
                  aes(label = display), color = "grey25",
                  size = 2.2, max.overlaps = 20,
                  box.padding = 0.35, segment.size = 0.2,
                  fontface = "italic", show.legend = FALSE) +
  scale_fill_manual(values  = PATHWAY_COLORS,
                    name    = "Stress pathway",
                    na.value = "grey80") +
  scale_color_manual(values = c(SIG_COLORS, PATHWAY_COLORS),
                     name   = "Significance",
                     breaks = names(SIG_COLORS),
                     guide  = guide_legend(override.aes = list(size = 2))) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed",
             color = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             color = "grey50", linewidth = 0.3) +
  coord_cartesian(ylim = c(0, ylim_max)) +
  theme_pub() +
  theme(legend.position  = "right",
        legend.box       = "vertical",
        legend.text      = element_text(size = 6.5),
        legend.spacing.y = unit(0.1, "cm")) +
  labs(x = expression(log[2]~"FC (Border cells vs Other ovarian cells)"),
       y = expression(-log[10]~"adj. p-value"),
       title = "Stress / ISR / UPR genes are enriched in border cells",
       subtitle = paste0(
         "presto Wilcoxon test  |  n = ",
         sum(obj$bc_vs_others == "Border cells"), " BC vs ",
         sum(obj$bc_vs_others == "Other ovarian cells"), " other ",
         "(filtered: ", n_filtered_out,
         " zero-effect rows removed; y-axis capped at the 99.9th pct)"))

save_panel(p_volcano, "SuppFig1e_volcano", w = 7.0, h = 5.2)

# Figure 1h. The comparison group includes centripetal cells.
obj <- AddModuleScore_UCell(
  obj,
  features  = list(Combined_stress = stress_genes_present),
  name      = "_score",
  maxRank   = 1500,
  assay     = "RNA")

score_df <- data.frame(
  group = obj$bc_vs_others,
  score = obj$Combined_stress_score)

write.csv(
  score_df,
  file.path(TBL_DIR, "04b_UCell_stress_program_BC_vs_Other.csv"),
  row.names = FALSE
)

ucell_test <- wilcox.test(
  score ~ group,
  data = score_df,
  alternative = "two.sided",
  exact = FALSE
)

write.csv(
  data.frame(
    n_stress_genes = length(stress_genes_present),
    n_border_cells = sum(score_df$group == "Border cells"),
    n_other_cells = sum(score_df$group == "Other ovarian cells"),
    W = unname(ucell_test$statistic),
    p_value = ucell_test$p.value
  ),
  file.path(TBL_DIR, "04b_UCell_stress_program_Wilcoxon.csv"),
  row.names = FALSE
)

p_score <- ggplot(score_df, aes(group, score, fill = group)) +
  geom_violin(scale = "width", color = NA, alpha = 0.85) +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white",
               linewidth = 0.3) +
  scale_fill_manual(values = GROUP_COLORS) +
  stat_compare_means(comparisons = list(c("Border cells",
                                           "Other ovarian cells")),
                     method = "wilcox.test", label = "p.signif", size = 4) +
  theme_pub() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 0, hjust = 0.5)) +
  labs(x = NULL, y = "UCell stress-program score",
       title = "Combined stress-response program in border cells",
       subtitle = paste0(length(stress_genes_present),
                         " curated ISR/UPR/HSP genes"))

save_panel(p_score, "Fig1h_UCell", w = 3.6, h = 4.0)

# Figure 1i. Later matches overwrite earlier ones, e.g. Post-Mitotic after Mitotic.
obj$cluster_split23_for_devline <- as.character(obj$ClusterName)

obj$cluster_split23_for_devline[obj$bc_cc_status == "Border cells"] <-
  "23a. Border cells"

obj$cluster_split23_for_devline[obj$bc_cc_status == "Centripetal cells"] <-
  "23b. Centripetal cells"
stage_names <- rep(NA_character_, ncol(obj))

set_stage <- function(pattern, label) {
  hits <- grepl(pattern, obj$cluster_split23_for_devline)
  stage_names[hits] <<- label
}

set_stage("Somatic Cells in the Germarium",        "01_Germarium")
set_stage("FSC/pre-Follicle Cells",                "02_PreFC")
set_stage("Mitotic Follicle Cells",                "03_Early_FCs")
set_stage("Post-Mitotic Follicle Cells",           "04_Mid_FCs")
set_stage("Vitellogenic MBFCs \\(Stg\\. 8\\)",      "05_MBFC_Stg8")
set_stage("Vitellogenic MBFCs \\(Stg\\. 9-10A\\)",  "06_MBFC_Stg9_10A")
set_stage("^23a\\. Border cells$",                 "07_Border_cells")
set_stage("Terminal Follicle Cells",               "08_Other_FCs")
set_stage("^23b\\. Centripetal cells$",            "08_Other_FCs")
set_stage("Stretched Cells",                       "08_Other_FCs")
set_stage("Choriogenic MBFCs \\(Stg\\. 10B\\)",     "09_MBFC_Stg10B")
set_stage("Choriogenic MBFCs \\(Stg\\. 12\\)",      "10_MBFC_Stg12")
set_stage("Choriogenic MBFCs \\(Stg\\. 14\\)",      "11_MBFC_Stg14")

# internal group order (left -> right along the x-axis)
dev_order <- c(
  "01_Germarium",
  "02_PreFC",
  "03_Early_FCs",
  "04_Mid_FCs",
  "05_MBFC_Stg8",
  "06_MBFC_Stg9_10A",
  "07_Border_cells",
  "08_Other_FCs",
  "09_MBFC_Stg10B",
  "10_MBFC_Stg12",
  "11_MBFC_Stg14"
)

dev_display_labels <- c(
  "01_Germarium"     = "Germarium",
  "02_PreFC"         = "Pre-FC",
  "03_Early_FCs"     = "Early FC",
  "04_Mid_FCs"       = "Mid FC",
  "05_MBFC_Stg8"     = "S8",
  "06_MBFC_Stg9_10A" = "S9–10A",
  "07_Border_cells"  = "Border cells",
  "08_Other_FCs"     = "Other FC",
  "09_MBFC_Stg10B"   = "S10B",
  "10_MBFC_Stg12"    = "S12",
  "11_MBFC_Stg14"    = "S14"
)

dev_helper_labels <- c(
  "01_Germarium"     = "Germarium",
  "02_PreFC"         = "pre-FC",
  "03_Early_FCs"     = "Stg 1-5",
  "04_Mid_FCs"       = "Stg 6-8",
  "05_MBFC_Stg8"     = "Stg 8",
  "06_MBFC_Stg9_10A" = "Stg 9-10A",
  "07_Border_cells"  = "Stg 9-10",
  "08_Other_FCs"     = "Stg 9-10",
  "09_MBFC_Stg10B"   = "Stg 10B",
  "10_MBFC_Stg12"    = "Stg 12",
  "11_MBFC_Stg14"    = "Stg 14"
)

obj$dev_stage_bin <- factor(stage_names, levels = dev_order)
cluster_inclusion_table <- obj@meta.data %>%
  dplyr::mutate(
    original_cluster_name = as.character(ClusterName),
    split_cluster_name    = as.character(cluster_split23_for_devline),
    new_internal_group    = as.character(dev_stage_bin)
  ) %>%
  dplyr::count(original_cluster_name, split_cluster_name,
               new_internal_group, name = "n_cells") %>%
  dplyr::mutate(
    xaxis_display_label = unname(dev_display_labels[new_internal_group]),
    stage_helper_label  = unname(dev_helper_labels[new_internal_group])
  ) %>%
  dplyr::select(original_cluster_name, split_cluster_name, new_internal_group,
                xaxis_display_label, stage_helper_label, n_cells) %>%
  dplyr::arrange(is.na(new_internal_group), new_internal_group,
                 original_cluster_name)

write.csv(
  cluster_inclusion_table,
  file.path(TBL_DIR, "07_developmental_line_plot_grouping_table.csv"),
  row.names = FALSE
)
cells_keep <- rownames(obj@meta.data)[!is.na(obj$dev_stage_bin)]
obj_dev <- subset(obj, cells = cells_keep)

obj_dev$dev_stage_bin <- droplevels(obj_dev$dev_stage_bin)

message("Cells kept for developmental stress plot: ", ncol(obj_dev))
print(table(obj_dev$dev_stage_bin))
stopifnot(ncol(obj_dev) == 5834L)
Idents(obj_dev) <- "dev_stage_bin"

avg_stress <- AverageExpression(
  obj_dev,
  features = stress_genes_present,
  assays = "RNA",
  layer = "data"
)$RNA

avg_stress <- as.matrix(avg_stress)

# Recover group order from the Seurat output.
clean_cols <- colnames(avg_stress)

# Remove possible leading g or X added by some Seurat/R versions
clean_cols <- sub("^[gX](?=[0-9])", "", clean_cols, perl = TRUE)

# Convert Seurat/R-safe names back to our internal underscore format
clean_cols <- gsub("-", "_", clean_cols)
clean_cols <- gsub("\\.", "_", clean_cols)

colnames(avg_stress) <- clean_cols

# Validate the developmental group labels after Seurat name conversion.
if (length(intersect(dev_order, colnames(avg_stress))) == 0) {
  stop("None of the expected developmental group codes were found in the ",
       "AverageExpression output. Got columns: ",
       paste(colnames(avg_stress), collapse = ", "))
}

# Keep the desired developmental order
col_order <- dev_order[dev_order %in% colnames(avg_stress)]

if (length(col_order) != 11L) stop("Expected all 11 developmental groups.")

# Each point is the mean across cells of their 15-gene log-expression averages.
dev_expr <- as.matrix(
  GetAssayData(obj_dev, layer = "data", assay = "RNA")[stress_genes_present, ,
                                                       drop = FALSE]
)

# per-cell absolute score: mean log-norm expression across stress genes
cell_abs <- colMeans(dev_expr, na.rm = TRUE)
stage_fac <- factor(as.character(obj_dev$dev_stage_bin), levels = col_order)
.summarise_metric <- function(values, groups, levels_order) {
  do.call(rbind, lapply(levels_order, function(g) {
    v  <- values[groups == g]
    v  <- v[is.finite(v)]
    n  <- length(v)
    m  <- if (n > 0) mean(v) else NA_real_
    s  <- if (n > 1) sd(v)   else NA_real_
    se <- if (n > 1) s / sqrt(n) else 0        # 0-length bar when n < 2
    data.frame(dev_stage = g, mean = m, sd = s, sem = se, n = n,
               stringsAsFactors = FALSE)
  }))
}

abs_summ <- .summarise_metric(cell_abs, stage_fac, col_order)

kw_abs <- kruskal.test(cell_abs ~ stage_fac)
kw_tbl <- data.frame(metric = "absolute_log_expression",
                     statistic = unname(kw_abs$statistic),
                     df = unname(kw_abs$parameter), p_value = kw_abs$p.value)
write.csv(kw_tbl,
          file.path(TBL_DIR, "07_developmental_stress_kruskal_wallis.csv"),
          row.names = FALSE)

# Correct across all 55 comparisons before selecting border cell contrasts.
pw <- pairwise.wilcox.test(cell_abs, stage_fac, p.adjust.method = "BH")
write.csv(as.data.frame(pw$p.value),
          file.path(TBL_DIR, "07_developmental_stress_pairwise_wilcoxon_abs.csv"),
          row.names = TRUE)

.fmt_p <- function(kw) {
  if (kw$p.value < 2.2e-16) return("< 2.2e-16")
  formatC(kw$p.value, format = "e", digits = 2)
}
line_df <- data.frame(
  dev_stage     = factor(col_order, levels = col_order),
  mean_log_expr = abs_summ$mean,
  sem_log_expr  = abs_summ$sem,
  sd_log_expr   = abs_summ$sd,
  n_cells       = abs_summ$n
)
line_df$point_group <- "Other follicle-cell states"
line_df$point_group[line_df$dev_stage == "07_Border_cells"] <- "Border cells"

line_df$point_group <- factor(
  line_df$point_group,
  levels = c("Other follicle-cell states", "Border cells")
)
line_df$xaxis_display_label <- unname(dev_display_labels[as.character(line_df$dev_stage)])
line_df$stage_helper_label  <- unname(dev_helper_labels[as.character(line_df$dev_stage)])

write.csv(
  line_df,
  file.path(TBL_DIR, "07_stress_program_score_by_developmental_stage.csv"),
  row.names = FALSE
)
DEVABS_W <- 12.0   # absolute figure width  (inches)
DEVABS_H <- 3.0    # absolute figure height (inches)
ERRORBAR_LWD   <- 0.4
ERRORBAR_WIDTH <- 0.18
DEV_TRAJ_LWD <- 0.8

point_cols <- c(
  "Other follicle-cell states" = "grey90",     # quiet white/grey background
  "Border cells"               = "#C7051A"      # deep red (matches GROUP_COLORS)
)
p_stress_dev_abs <- ggplot(line_df, aes(x = dev_stage, y = mean_log_expr, group = 1)) +
  # rounded line ends/joins for a smoother developmental trajectory
  geom_line(linewidth = DEV_TRAJ_LWD, color = "grey25",
            lineend = "round", linejoin = "round") +
  # error bars: mean +/- SEM across cells within each stage
  geom_errorbar(
    aes(ymin = mean_log_expr - sem_log_expr,
        ymax = mean_log_expr + sem_log_expr),
    width = ERRORBAR_WIDTH, linewidth = ERRORBAR_LWD, color = "grey30"
  ) +
  geom_point(
    aes(fill = point_group),
    shape = 21,
    size = 3.4,
    color = "black",
    stroke = 0.35
  ) +
  scale_fill_manual(values = point_cols, name = NULL) +
  scale_x_discrete(labels = dev_display_labels) +
  theme_pub() +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  ) +
  labs(
    title = "Stress-gene abundance across follicle-cell development",
    subtitle = paste0(
      "Per-cell mean log-normalized expression of ",
      length(stress_genes_present),
      " curated stress / ISR / UPR genes; mean \u00B1 SEM across cells  |  ",
      "Kruskal-Wallis p = ", .fmt_p(kw_abs)
    ),
    x = NULL,
    y = "Mean log-normalized expression"
  )

save_panel(p_stress_dev_abs, "Fig1i_development",
         w = DEVABS_W, h = DEVABS_H, dpi = 300)

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
