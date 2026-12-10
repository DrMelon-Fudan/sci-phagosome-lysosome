# 第21B步：用新结果表重绘 Fig2 与 FigS7（统一分析链）
# 关键修复：
#   1. 共有基因/Jaccard 来自 leading_edge_shared_v2.csv / leading_edge_jaccard_v2.csv
#   2. 去重叠 NES 来自 dedup_reGSEA_v2.csv（含正确的 D42-uninjured 对比）
#   3. Fig2C log2FC 热图用正确的 D42-uninjured 对比 + v2 映射
#   4. FigS7 谱系偏倚用新的 96 个共有基因（小鼠 symbol）重算
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(limma)
  library(fgsea)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(reshape2)
  library(grid)
  library(gridExtra)
})
# theme_spec.R 随脚本同目录或 scripts/ 目录均可
theme_path <- "theme_spec.R"
if (!file.exists(theme_path)) theme_path <- "scripts/theme_spec.R"
source(theme_path)

F <- "results/figures"
dir.create(F, showWarnings = FALSE)

# ============ 1. 读新结果表 ============
shared_df <- read.csv("results/tables/leading_edge_shared_v2.csv", stringsAsFactors = FALSE)
jaccard_df <- read.csv("results/tables/leading_edge_jaccard_v2.csv", stringsAsFactors = FALSE)
dedup_df <- read.csv("results/tables/dedup_reGSEA_v2.csv", stringsAsFactors = FALSE)

# 严格一对一档（主分析）
jaccard_strict <- jaccard_df[jaccard_df$map == "strict", ]
rownames(jaccard_strict) <- jaccard_strict$module

# 共有基因（小鼠 symbol）
phago_shared <- strsplit(shared_df$shared_orthologs[shared_df$module == "phagosome"], ";")[[1]]
lyso_shared  <- strsplit(shared_df$shared_orthologs[shared_df$module == "lysosome"], ";")[[1]]
all_shared <- unique(c(phago_shared, lyso_shared))
both <- intersect(phago_shared, lyso_shared)
cat(sprintf("共有基因：phagosome %d、lysosome %d、两模块共有 %d、去重合计 %d\n",
            length(phago_shared), length(lyso_shared), length(both), length(all_shared)))

# ============ 2. 正确的 D42 - uninjured 对比 + v2 映射（复用 step21 逻辑） ============
# 大鼠 d56-sham
rat_fit <- readRDS("results/limma_fit.rds")$fit
tt <- topTable(rat_fit, coef = "d56-sham", number = Inf, sort.by = "none")
rat_fc <- data.frame(gene = rownames(tt), rat_fc = tt$logFC, stringsAsFactors = FALSE)

# 小鼠 42d - uninjured（显式对照）
mouse_expr <- as.matrix(read.csv("data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv",
                                 row.names = 1, check.names = FALSE))
mouse_samples <- read.csv("data_raw/STTT_mouse_bulk/sci_bulkrna_samples.csv",
                          row.names = 1, check.names = FALSE)
colnames(mouse_samples) <- "time"
common <- intersect(rownames(mouse_samples), colnames(mouse_expr))
mouse_expr <- mouse_expr[, common]; mouse_samples <- mouse_samples[common, , drop = FALSE]
time_order <- c("uninjured", "15min", "1d", "3d", "7d", "14d", "28d", "42d")
mouse_samples$time <- factor(mouse_samples$time, levels = time_order)
design <- model.matrix(~ 0 + time, data = mouse_samples)
colnames(design) <- make.names(levels(mouse_samples$time))
mfit <- lmFit(mouse_expr, design); mfit <- eBayes(mfit)
cm <- makeContrasts("X42d-uninjured", levels = design)
mfit2 <- contrasts.fit(mfit, cm); mfit2 <- eBayes(mfit2)
tt_m <- topTable(mfit2, coef = 1, number = Inf, sort.by = "none")
mouse_fc <- data.frame(gene = rownames(tt_m), mouse_fc = tt_m$logFC, stringsAsFactors = FALSE)

# 版本化 Ensembl 正交映射完整表（用于热图 rat symbol 反向查找）
orth <- read.delim("metadata/ortholog/rat_mouse_ensembl_ortholog_map_final.tsv",
                   stringsAsFactors = FALSE, colClasses = "character")

# ============ 3. Fig2A：UpSet 式交集图 ============
j_phago <- jaccard_strict["phagosome", ]
j_lyso  <- jaccard_strict["lysosome", ]
intersect_df <- data.frame(
  module = c("Phagosome", "Phagosome", "Phagosome",
             "Lysosome", "Lysosome", "Lysosome"),
  set = c("Rat LE (mapped)", "Mouse LE", "Shared",
          "Rat LE (mapped)", "Mouse LE", "Shared"),
  n = c(j_phago$n_rat_le_mapped, j_phago$n_mouse_le_bg, j_phago$n_shared,
        j_lyso$n_rat_le_mapped,  j_lyso$n_mouse_le_bg,  j_lyso$n_shared),
  stringsAsFactors = FALSE
)
intersect_df$set <- factor(intersect_df$set,
                           levels = c("Rat LE (mapped)", "Mouse LE", "Shared"))
intersect_df$module <- factor(intersect_df$module, levels = c("Phagosome", "Lysosome"))

p_upset <- ggplot(intersect_df, aes(x = set, y = n, fill = module)) +
  geom_col(position = "dodge", width = 0.65) +
  geom_text(aes(label = n), position = position_dodge(0.65), vjust = -0.4, size = 3.2) +
  scale_fill_manual(values = unname(PATHWAY_COLORS[c("phagosome", "lysosome")])) +
  facet_wrap(~ module, ncol = 2) +
  labs(title = "Late-phase leading-edge overlap",
       x = "", y = "Number of genes",
       subtitle = sprintf("Jaccard (common measurable background): Phagosome %.3f | Lysosome %.3f",
                          j_phago$jaccard, j_lyso$jaccard)) +
  BASE_THEME(10) +
  theme(legend.position = "none", plot.margin = margin(6, 6, 6, 6))
ggsave(file.path(F, "figS_new_upset.png"), p_upset, width = 6, height = 3.2, dpi = 200)

# ============ 4. Fig2B：去重叠 NES 哑铃图 ============
# 未去重叠 NES（读原始 GSEA 结果）
gsea_rat <- read.csv("results/tables/gsea_results.csv", stringsAsFactors = FALSE)
gsea_mouse <- read.csv("results/tables/STTT_mouse_gsea_results.csv", stringsAsFactors = FALSE)

# 未去重叠的晚期 NES
rat_orig <- data.frame(
  pathway = c("phagosome", "lysosome"),
  NES = c(
    gsea_rat$NES[gsea_rat$contrast == "d56-sham" & gsea_rat$pathway == "phagosome"],
    gsea_rat$NES[gsea_rat$contrast == "d56-sham" & gsea_rat$pathway == "lysosome"]
  ), stringsAsFactors = FALSE)
mouse_orig <- data.frame(
  pathway = c("phagosome", "lysosome"),
  NES = c(
    gsea_mouse$NES[gsea_mouse$contrast == "42d" & gsea_mouse$pathway == "phagosome"],
    gsea_mouse$NES[gsea_mouse$contrast == "42d" & gsea_mouse$pathway == "lysosome"]
  ), stringsAsFactors = FALSE)

# 去重叠 NES（dedup_df，pathway 为 *_unique）
get_dedup <- function(sp, mod) {
  dedup_df$NES[dedup_df$species == sp & dedup_df$pathway == paste0(mod, "_unique")]
}
dumbbell_df <- data.frame(
  species = c("Rat (d56)", "Rat (d56)", "Mouse (d42)", "Mouse (d42)"),
  pathway = c("Phagosome", "Lysosome", "Phagosome", "Lysosome"),
  NES_before = c(rat_orig$NES[rat_orig$pathway == "phagosome"],
                 rat_orig$NES[rat_orig$pathway == "lysosome"],
                 mouse_orig$NES[mouse_orig$pathway == "phagosome"],
                 mouse_orig$NES[mouse_orig$pathway == "lysosome"]),
  NES_after = c(get_dedup("rat", "phagosome"), get_dedup("rat", "lysosome"),
                get_dedup("mouse", "phagosome"), get_dedup("mouse", "lysosome")),
  stringsAsFactors = FALSE
)
dumbbell_df$pathway <- factor(dumbbell_df$pathway, levels = c("Phagosome", "Lysosome"))
dumbbell_df$species <- factor(dumbbell_df$species, levels = c("Rat (d56)", "Mouse (d42)"))

p_dumbbell <- ggplot(dumbbell_df) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_segment(aes(x = NES_after, xend = NES_before, y = pathway, yend = pathway),
               color = "grey50", linewidth = 1.2) +
  geom_point(aes(x = NES_before, y = pathway, color = pathway), shape = 19, size = 3.2) +
  geom_point(aes(x = NES_after, y = pathway, color = pathway), shape = 21, size = 3.2,
             fill = "white", stroke = 1.3) +
  scale_color_manual(values = unname(PATHWAY_COLORS[c("phagosome", "lysosome")])) +
  facet_wrap(~ species, ncol = 2) +
  labs(title = "Re-enrichment after removing shared genes",
       x = "NES (filled = before, open = after removal)", y = "") +
  BASE_THEME(11) +
  theme(legend.position = "none", plot.margin = margin(6, 6, 6, 6))
ggsave(file.path(F, "figS_new_dumbbell.png"), p_dumbbell, width = 6.5, height = 3, dpi = 200)

# ============ 5. Fig2C：跨物种 log2FC 热图（代表基因，按明确规则筛选） ============
# 模块归属
gene_module <- rep(NA, length(all_shared))
gene_module[all_shared %in% phago_shared & all_shared %in% lyso_shared] <- "Both"
gene_module[all_shared %in% phago_shared & !(all_shared %in% lyso_shared)] <- "Phagosome"
gene_module[all_shared %in% lyso_shared  & !(all_shared %in% phago_shared)] <- "Lysosome"

heat_df <- data.frame(gene = all_shared, module = gene_module, stringsAsFactors = FALSE)

# 大鼠侧：小鼠 symbol -> 大鼠同源 symbol -> 大鼠 log2FC
rat_orth_lookup <- orth[orth$mouse_symbol %in% all_shared, c("mouse_symbol", "rat_symbol")]
heat_df$rat_gene <- rat_orth_lookup$rat_symbol[match(heat_df$gene, rat_orth_lookup$mouse_symbol)]
heat_df$rat_fc <- rat_fc$rat_fc[match(heat_df$rat_gene, rat_fc$gene)]
heat_df$mouse_fc <- mouse_fc$mouse_fc[match(heat_df$gene, mouse_fc$gene)]

# 按大鼠 log2FC 排序（完整 96 基因用）
heat_df <- heat_df[order(heat_df$rat_fc, decreasing = TRUE, na.last = TRUE), ]
heat_df$gene <- factor(heat_df$gene, levels = heat_df$gene)

# 源数据：完整 96 个共有基因的跨物种 log2FC 表（供审稿/复现）
write.csv(heat_df[, c("gene", "rat_gene", "module", "rat_fc", "mouse_fc")],
          "results/tables/shared_genes_log2fc_v2.csv", row.names = FALSE)

# 完整 96 基因热图（FigS7D，补图 + 源数据）
make_fc_heatmap <- function(df, title_text, subtitle_text, y_lab, y_size, width, height) {
  heat_long <- data.frame(
    gene = rep(df$gene, 2),
    species = rep(c("Rat d56", "Mouse d42"), each = nrow(df)),
    fc = c(df$rat_fc, df$mouse_fc),
    module = rep(df$module, 2)
  )
  fc_lim <- ceiling(max(abs(heat_long$fc), na.rm = TRUE) * 2) / 2
  ggplot(heat_long, aes(x = species, y = gene, fill = fc)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradient2(low = DIVERGING_LOW, mid = DIVERGING_MID, high = DIVERGING_HIGH,
                         midpoint = 0, limits = c(-fc_lim, fc_lim), na.value = MISSING_COLOR,
                         name = "log2FC") +
    facet_grid(. ~ species, scales = "free_x", space = "free_x") +
    labs(title = title_text, subtitle = subtitle_text, x = "", y = y_lab) +
    BASE_THEME(8) +
    theme(axis.text.y = element_text(size = y_size, face = "italic"),
          strip.text = element_blank(),
          panel.spacing = unit(0, "lines"),
          plot.subtitle = element_text(size = 8, color = "grey40"))
}

# 完整 96 基因热图 -> FigS7D（补图）
p_heat_full <- make_fc_heatmap(
  heat_df,
  "Shared late-phase leading-edge genes: log2FC (complete)",
  sprintf("Rat d56 vs sham | Mouse d42 vs uninjured (n = %d shared genes, versioned orthology)",
          length(all_shared)),
  "Gene (mouse symbol)", 5.5, 5.5, 13
)
ggsave(file.path(F, "figS7D_full_fc_heatmap.png"), p_heat_full, width = 5.5, height = 13, dpi = 200)
ggsave(file.path(F, "figS7D_full_fc_heatmap.pdf"), p_heat_full, width = 5.5, height = 13)

# 代表基因（Fig2C 主图，明确规则）：
#   规则 = 每模块取 |大鼠 d56 log2FC| 最大的 10 个 + 两模块共有（Both）基因
top10_phago <- head(heat_df[heat_df$module == "Phagosome", "gene"], 10)
top10_lyso  <- head(heat_df[heat_df$module == "Lysosome",  "gene"], 10)
both_genes  <- heat_df[heat_df$module == "Both", "gene"]
rep_genes <- unique(c(top10_phago, top10_lyso, both_genes))
heat_rep <- heat_df[heat_df$gene %in% rep_genes, ]
heat_rep <- heat_rep[order(heat_rep$rat_fc, decreasing = TRUE, na.last = TRUE), ]
heat_rep$gene <- factor(heat_rep$gene, levels = heat_rep$gene)
cat(sprintf("Fig2C 代表基因: %d 个（phago top10 %d + lyso top10 %d + both %d，去重）\n",
            length(rep_genes), length(top10_phago), length(top10_lyso), length(both_genes)))

p_heat_rep <- make_fc_heatmap(
  heat_rep,
  "Representative shared genes: log2FC",
  sprintf("Top 10 per module by |rat d56 log2FC| + genes in both modules (%d of %d shared genes)",
          length(rep_genes), length(all_shared)),
  "Gene (mouse symbol)", 8, 4.5, 5.5
)
ggsave(file.path(F, "figS_new_fc_heatmap.png"), p_heat_rep, width = 5.5, height = 5.5, dpi = 200)

# ============ 6. FigS7A：共有基因点阵（两模块 × 共有基因） ============
mod_mat <- data.frame(
  gene = all_shared,
  Phagosome = all_shared %in% phago_shared,
  Lysosome = all_shared %in% lyso_shared
)
mod_mat$cat <- ifelse(mod_mat$Phagosome & mod_mat$Lysosome, "Both",
               ifelse(mod_mat$Phagosome, "Phagosome only", "Lysosome only"))
mod_mat$cat <- factor(mod_mat$cat, levels = c("Both", "Phagosome only", "Lysosome only"))
mod_mat <- mod_mat[order(mod_mat$cat, mod_mat$gene), ]
mod_mat$gene <- factor(mod_mat$gene, levels = mod_mat$gene)

mod_long <- reshape2::melt(mod_mat, id.vars = c("gene", "cat"),
                           measure.vars = c("Phagosome", "Lysosome"),
                           variable.name = "module", value.name = "in_le")

p25 <- ggplot(mod_long, aes(x = gene, y = module, fill = in_le)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_manual(values = c("FALSE" = "#f0f0f0", "TRUE" = "#2166ac"),
                    name = "In leading edge", labels = c("FALSE" = "No", "TRUE" = "Yes")) +
  facet_grid(cat ~ ., scales = "free", space = "free") +
  labs(x = "Shared late-phase leading-edge gene (versioned orthology, common measurable background)",
       y = "",
       title = "Late-phase leading-edge shared genes across species",
       subtitle = sprintf("Phagosome: %d shared | Lysosome: %d shared | %d in both",
                          length(phago_shared), length(lyso_shared), length(both))) +
  BASE_THEME(9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
        strip.text.y = element_text(angle = 0),
        plot.title = element_text(face = "bold"))
ggsave(file.path(F, "fig25_leading_edge_shared.png"), p25, width = 14, height = 7, dpi = 300)
ggsave(file.path(F, "fig25_leading_edge_shared.pdf"), p25, width = 14, height = 7)

# ============ 7. FigS7B：共有基因谱系偏倚（新 98 基因） ============
pb_data <- readRDS("results/lineage_pseudobulk_data.rds")
pb_meta <- pb_data$pb_meta; cpm <- pb_data$cpm

shared_expr <- data.frame()
for (g in all_shared) {
  if (!(g %in% rownames(cpm))) next
  sub_meta <- pb_meta[pb_meta$stage %in% c("D1", "D2", "D3", "D10", "D21"), ]
  mg_vals  <- cpm[g, sub_meta$sample[sub_meta$lineage == "MG"]]
  mdm_vals <- cpm[g, sub_meta$sample[sub_meta$lineage == "MDM"]]
  shared_expr <- rbind(shared_expr, data.frame(
    gene = g,
    median_MG = median(mg_vals, na.rm = TRUE),
    median_MDM = median(mdm_vals, na.rm = TRUE),
    fold_MDM_MG = median(mdm_vals, na.rm = TRUE) / median(mg_vals, na.rm = TRUE),
    direction = ifelse(median(mdm_vals, na.rm = TRUE) > median(mg_vals, na.rm = TRUE),
                       "MDM高", "MG高")
  ))
}
shared_expr <- shared_expr[order(shared_expr$fold_MDM_MG, decreasing = TRUE), ]
write.csv(shared_expr, "results/tables/leading_edge_shared_lineage_v2.csv", row.names = FALSE)

shared_expr$gene <- factor(shared_expr$gene, levels = shared_expr$gene)
shared_expr$log2fold <- log2(shared_expr$fold_MDM_MG)
shared_expr$direction_label <- ifelse(shared_expr$direction == "MDM高", "MDM", "MG")

p26 <- ggplot(shared_expr, aes(x = gene, y = log2fold, fill = log2fold)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, color = "grey30", linewidth = 0.4) +
  scale_fill_gradient2(low = "#4d9221", mid = "white", high = "#c51b7d", midpoint = 0,
                       name = "log2(infil./resid.)") +
  labs(x = "Shared late-phase leading-edge gene (ordered by MDM/MG)",
       y = "log2(MDM / MG) CPM",
       title = "Lineage bias of shared late-phase leading-edge genes",
       subtitle = "Descriptive (merged D1-D21 pseudobulk): magenta = higher in infiltrating gate; green = higher in resident gate. One step removed from a functional-division claim.") +
  BASE_THEME(9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.5),
        plot.title = element_text(face = "bold"))
ggsave(file.path(F, "fig26_shared_lineage_bias.png"), p26, width = 13, height = 5.5, dpi = 300)
ggsave(file.path(F, "fig26_shared_lineage_bias.pdf"), p26, width = 13, height = 5.5)

# ============ 8. FigS7C：去重叠前后 NES 对比（柱状） ============
comp <- data.frame(
  species = c("Rat d56", "Rat d56", "Mouse d42", "Mouse d42"),
  pathway = c("Phagosome", "Lysosome", "Phagosome", "Lysosome"),
  NES_original = dumbbell_df$NES_before,
  NES_unique = dumbbell_df$NES_after,
  stringsAsFactors = FALSE
)
comp$label <- paste0(comp$species, " ", comp$pathway)
comp_long <- reshape2::melt(comp, id.vars = c("species", "pathway", "label"),
                            measure.vars = c("NES_original", "NES_unique"),
                            variable.name = "geneset", value.name = "NES")
comp_long$geneset <- factor(comp_long$geneset,
                            levels = c("NES_original", "NES_unique"),
                            labels = c("Full gene set", "After removing shared genes"))

p27 <- ggplot(comp_long, aes(x = pathway, y = NES, fill = geneset)) +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  geom_hline(yintercept = 0, color = "grey40", linewidth = 0.3) +
  facet_wrap(~ species, scales = "free_y") +
  scale_fill_manual(values = c("Full gene set" = "#7f7f7f",
                               "After removing shared genes" = "#2166ac"), name = "") +
  labs(x = "Pathway", y = "NES",
       title = "Re-enrichment after removing genes shared between Phagosome and Lysosome",
       subtitle = "Both signals remain positively enriched (same preranked vector); mouse d42 uses explicit d42-uninjured contrast") +
  BASE_THEME(10) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
ggsave(file.path(F, "fig27_independence_nes.png"), p27, width = 8, height = 5, dpi = 300)
ggsave(file.path(F, "fig27_independence_nes.pdf"), p27, width = 8, height = 5)

cat("\n===== Fig2 + FigS7 panel 重绘完成 =====\n")
cat("Fig2A: figS_new_upset.png (Jaccard", j_phago$jaccard, "/", j_lyso$jaccard, ")\n")
cat("Fig2B: figS_new_dumbbell.png (mouse phago", get_dedup("mouse","phagosome"),
    ", lyso", get_dedup("mouse","lysosome"), ")\n")
cat("Fig2C: figS_new_fc_heatmap.png (", length(rep_genes), "representative genes)\n")
cat("FigS7A: fig25_leading_edge_shared.png\n")
cat("FigS7B: fig26_shared_lineage_bias.png\n")
cat("FigS7C: fig27_independence_nes.png\n")
cat("FigS7D: figS7D_full_fc_heatmap.png (", length(all_shared), "genes complete)\n")
