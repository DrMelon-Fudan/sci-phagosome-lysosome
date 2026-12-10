# ⚠️ DEPRECATED：本脚本 Fig2C 部分用无截距 coef="42d"（D42 组均值 bug）+ 旧映射，
#   已被 step21b_redraw_fig2_figS7.R 取代。Fig1 部分仍有效（见 step19b_compose_fig1_fig2.R）。
# 第19步：重排主图 Fig 1 + Fig 2（按审稿建议 + 配色规范）
# Fig 1 = 两物种晚期通路富集（A 采样时间轴 / B-C 左右 NES 时序 / D 动物级模块分数散点）
# Fig 2 = 跨物种共有基因 + 去重叠（A UpSet 交集 / B NES 哑铃 / C log2FC 热图+排名）
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(reshape2)
})
theme_path <- "theme_spec.R"
if (!file.exists(theme_path)) theme_path <- "scripts/theme_spec.R"
source(theme_path)

F <- "results/figures"
dir.create(F, showWarnings = FALSE)

# ============ 数据 ============
gsea_rat <- read.csv("results/tables/gsea_results.csv", stringsAsFactors = FALSE)
gsea_mouse <- read.csv("results/tables/STTT_mouse_gsea_results.csv", stringsAsFactors = FALSE)
module_scores <- read.csv("results/tables/animal_module_scores.csv", stringsAsFactors = FALSE)
module_effect <- read.csv("results/tables/module_score_effect.csv", stringsAsFactors = FALSE)
jaccard_df <- read.csv("results/tables/leading_edge_jaccard.csv", stringsAsFactors = FALSE)
indep_df <- read.csv("results/tables/gene_set_independence.csv", stringsAsFactors = FALSE)
le_df <- read.csv("results/tables/leading_edge_late_orthologs.csv", stringsAsFactors = FALSE)
ranking <- read.csv("results/tables/candidate_ranking.csv", stringsAsFactors = FALSE)

# 通路顺序与标签
PATH_LABELS <- c(phagosome = "Phagosome", lysosome = "Lysosome", inflammation = "TNF (ref)")

# ============ Fig 1B/C：NES 时序（左右并排，统一配色与纵轴） ============
rat_tp <- c("d1-sham", "d3-sham", "d7-sham", "d14-sham", "d56-sham")
mouse_tp <- c("15min", "1d", "3d", "7d", "14d", "28d", "42d")

gsea_rat$contrast <- factor(gsea_rat$contrast, levels = rat_tp)
gsea_mouse$contrast <- factor(gsea_mouse$contrast, levels = mouse_tp)
gsea_rat$pathway <- factor(gsea_rat$pathway, levels = names(PATH_LABELS), labels = unname(PATH_LABELS))
gsea_mouse$pathway <- factor(gsea_mouse$pathway, levels = names(PATH_LABELS), labels = unname(PATH_LABELS))

# 统一 NES 纵轴范围
nes_range <- range(c(gsea_rat$NES, gsea_mouse$NES), na.rm = TRUE)
nes_lim <- c(floor(min(nes_range) * 2) / 2, ceiling(max(nes_range) * 2) / 2)

plot_nes_ts <- function(df, title, xlab) {
  ggplot(df, aes(x = contrast, y = NES, group = pathway, color = pathway)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
    geom_line(linewidth = 0.9) +
    geom_point(aes(shape = padj < 0.05), size = 2.6) +
    scale_shape_manual(values = c("FALSE" = 1, "TRUE" = 16), name = "padj < 0.05") +
    scale_color_manual(values = unname(PATHWAY_COLORS[names(PATH_LABELS)])) +
    ylim(nes_lim) +
    labs(title = title, x = xlab, y = "Normalized Enrichment Score (NES)",
         color = "Pathway") +
    BASE_THEME(11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

p_rat_nes <- plot_nes_ts(gsea_rat, "Rat discovery cohort (GSE45006)", "Time post-injury (vs sham)")
p_mouse_nes <- plot_nes_ts(gsea_mouse, "Mouse validation cohort (STTT 2022)", "Time post-injury")
ggsave(file.path(F, "figS_new_rat_nes.png"), p_rat_nes, width = 5.5, height = 4, dpi = 200)
ggsave(file.path(F, "figS_new_mouse_nes.png"), p_mouse_nes, width = 6.5, height = 4, dpi = 200)

# ============ Fig 1D：动物级模块分数散点 ============
# 大鼠动物级 + 小鼠样本级，按物种与通路分面
rat_scores <- module_scores[module_scores$species == "rat", ]
mouse_scores <- module_scores[module_scores$species == "mouse", ]

rat_scores$module <- factor(rat_scores$module, levels = c("phagosome", "lysosome"))
mouse_scores$module <- factor(mouse_scores$module, levels = c("phagosome", "lysosome"))

# 时间点标签
rat_scores$tp_label <- ifelse(rat_scores$group == "sham", "sham", paste0("D", rat_scores$day))
rat_scores$tp_label <- factor(rat_scores$tp_label,
                              levels = c("sham", "D1", "D3", "D7", "D14", "D56"))
mouse_scores$tp_label <- mouse_scores$day
mouse_scores$tp_label <- factor(mouse_scores$tp_label,
                                levels = c("uninjured", "15min", "1d", "3d", "7d", "14d", "28d", "42d"))

p_rat_mod <- ggplot(rat_scores, aes(x = tp_label, y = score, color = module)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_jitter(width = 0.12, size = 2.4, alpha = 0.85) +
  scale_color_manual(values = unname(PATHWAY_COLORS[c("phagosome", "lysosome")])) +
  facet_wrap(~ module, ncol = 2) +
  labs(title = "Rat: per-animal module score", x = "Time post-injury",
       y = "Module score (mean z)") +
  BASE_THEME(10) +
  theme(legend.position = "none")

p_mouse_mod <- ggplot(mouse_scores, aes(x = tp_label, y = score, color = module)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_jitter(width = 0.12, size = 2.4, alpha = 0.85) +
  scale_color_manual(values = unname(PATHWAY_COLORS[c("phagosome", "lysosome")])) +
  facet_wrap(~ module, ncol = 2) +
  labs(title = "Mouse: per-sample module score (animal ID not verifiable)",
       x = "Time post-injury", y = "Module score (mean z)") +
  BASE_THEME(10) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1, size = 8))

ggsave(file.path(F, "figS_new_rat_module.png"), p_rat_mod, width = 6, height = 4, dpi = 200)
ggsave(file.path(F, "figS_new_mouse_module.png"), p_mouse_mod, width = 6.5, height = 4, dpi = 200)

# ============ Fig 1D 备选：效应量森林图（D56 vs sham / D42 vs uninjured） ============
effect_df <- module_effect
effect_df$species_label <- ifelse(effect_df$species == "rat", "Rat (D56 vs sham, animal-level)",
                                  "Mouse (D42 vs uninjured, sample-level)")
effect_df$module <- factor(effect_df$module, levels = c("phagosome", "lysosome"))
p_effect <- ggplot(effect_df, aes(x = diff, y = module, color = module)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.3, linewidth = 1) +
  scale_color_manual(values = unname(PATHWAY_COLORS[c("phagosome", "lysosome")])) +
  facet_wrap(~ species_label, ncol = 1, scales = "free_y") +
  labs(x = "Module score difference (late vs control, mean z)", y = "") +
  BASE_THEME(11) +
  theme(legend.position = "none")
ggsave(file.path(F, "figS_new_module_effect.png"), p_effect, width = 6, height = 3.5, dpi = 200)

# ============ Fig 2A：UpSet 式交集图 ============
# 展示 phagosome(19) 和 lysosome(53) 的跨物种重叠 + 两模块重叠(9)
# 用柱状图简化表达（避免额外依赖 UpSetR 包）
# 大鼠 LE -> 小鼠同源投影 与 小鼠 LE 的交集
intersect_df <- data.frame(
  module = c("Phagosome", "Phagosome", "Phagosome",
             "Lysosome", "Lysosome", "Lysosome"),
  set = c("Rat LE (mapped)", "Mouse LE", "Shared",
          "Rat LE (mapped)", "Mouse LE", "Shared"),
  n = c(jaccard_df$n_rat_le_mapped[1], jaccard_df$n_mouse_le[1], jaccard_df$n_shared[1],
        jaccard_df$n_rat_le_mapped[2], jaccard_df$n_mouse_le[2], jaccard_df$n_shared[2]),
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
  labs(title = "Cross-species leading-edge overlap (symbol-matched)",
       x = "", y = "Number of genes",
       subtitle = sprintf("Jaccard: Phagosome %.3f | Lysosome %.3f",
                          jaccard_df$jaccard[1], jaccard_df$jaccard[2])) +
  BASE_THEME(10) +
  theme(legend.position = "none",
        plot.margin = margin(6, 6, 6, 6))
ggsave(file.path(F, "figS_new_upset.png"), p_upset, width = 6, height = 3.2, dpi = 200)

# ============ Fig 2B：NES 哑铃图（去重叠前后） ============
# 去重叠前后：原 GSEA NES vs gene_set_independence 的 NES
# 需要原始 GSEA 的 d56/d42 NES
rat_d56_nes <- gsea_rat[gsea_rat$contrast == "d56-sham" & gsea_rat$pathway != "TNF (ref)", ]
mouse_d42_nes <- gsea_mouse[gsea_mouse$contrast == "42d" & gsea_mouse$pathway != "TNF (ref)", ]

# indep_df 结构：species, pathway(pathagosome_unique/lysosome_unique), NES
dumbbell_df <- data.frame(
  species = c("Rat (d56)", "Rat (d56)", "Mouse (d42)", "Mouse (d42)"),
  pathway = c("Phagosome", "Lysosome", "Phagosome", "Lysosome"),
  NES_before = c(
    rat_d56_nes$NES[rat_d56_nes$pathway == "Phagosome"],
    rat_d56_nes$NES[rat_d56_nes$pathway == "Lysosome"],
    mouse_d42_nes$NES[mouse_d42_nes$pathway == "Phagosome"],
    mouse_d42_nes$NES[mouse_d42_nes$pathway == "Lysosome"]
  ),
  NES_after = c(
    indep_df$NES[indep_df$species == "rat" & indep_df$pathway == "phagosome_unique"],
    indep_df$NES[indep_df$species == "rat" & indep_df$pathway == "lysosome_unique"],
    indep_df$NES[indep_df$species == "mouse" & indep_df$pathway == "phagosome_unique"],
    indep_df$NES[indep_df$species == "mouse" & indep_df$pathway == "lysosome_unique"]
  ),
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
  theme(legend.position = "none",
        plot.margin = margin(6, 6, 6, 6))
ggsave(file.path(F, "figS_new_dumbbell.png"), p_dumbbell, width = 6.5, height = 3, dpi = 200)

# ============ Fig 2C：跨物种 log2FC 热图（双列：大鼠 d56 / 小鼠 d42） ============
# 读 log2FC
suppressPackageStartupMessages(library(limma))
rat_fit <- readRDS("results/limma_fit.rds")$fit
tt <- topTable(rat_fit, coef = "d56-sham", number = Inf, sort.by = "none")
rat_fc <- data.frame(gene = rownames(tt), rat_fc = tt$logFC, stringsAsFactors = FALSE)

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
tt_m <- topTable(mfit, coef = make.names("42d"), number = Inf, sort.by = "none")
mouse_fc <- data.frame(gene = rownames(tt_m), mouse_fc = tt_m$logFC, stringsAsFactors = FALSE)

# 同源映射
orth <- read.delim("metadata/ortholog/rat_mouse_symbol_map.tsv", stringsAsFactors = FALSE)

# 63 个共有基因（从 le_df 提取）
shared_genes <- list(
  phagosome = strsplit(le_df$shared_orthologs[le_df$module == "phagosome"], ";")[[1]],
  lysosome  = strsplit(le_df$shared_orthologs[le_df$module == "lysosome"], ";")[[1]]
)
all_shared <- unique(unlist(shared_genes))
gene_module <- rep(NA, length(all_shared))
gene_module[all_shared %in% shared_genes$phagosome & all_shared %in% shared_genes$lysosome] <- "Both"
gene_module[all_shared %in% shared_genes$phagosome & !(all_shared %in% shared_genes$lysosome)] <- "Phagosome"
gene_module[all_shared %in% shared_genes$lysosome & !(all_shared %in% shared_genes$phagosome)] <- "Lysosome"

# 构建 log2FC 热图数据（小鼠基因符号为 anchor）
heat_df <- data.frame(
  gene = all_shared,
  module = gene_module,
  stringsAsFactors = FALSE
)
# 大鼠侧：小鼠基因 -> 大鼠同源 symbol -> 大鼠 log2FC
rat_orth_lookup <- orth[orth$mouse_symbol %in% all_shared, c("mouse_symbol", "rat_symbol")]
heat_df$rat_gene <- rat_orth_lookup$rat_symbol[match(heat_df$gene, rat_orth_lookup$mouse_symbol)]
heat_df$rat_fc <- rat_fc$rat_fc[match(heat_df$rat_gene, rat_fc$gene)]
heat_df$mouse_fc <- mouse_fc$mouse_fc[match(heat_df$gene, mouse_fc$gene)]

# 按大鼠 log2FC 排序
heat_df <- heat_df[order(heat_df$rat_fc, decreasing = TRUE), ]
heat_df$gene <- factor(heat_df$gene, levels = heat_df$gene)

# 长表
heat_long <- data.frame(
  gene = rep(heat_df$gene, 2),
  species = rep(c("Rat d56", "Mouse d42"), each = nrow(heat_df)),
  fc = c(heat_df$rat_fc, heat_df$mouse_fc),
  module = rep(heat_df$module, 2)
)
# 统一发散色带上下限
fc_lim <- max(abs(c(heat_long$fc)), na.rm = TRUE)
fc_lim <- ceiling(fc_lim * 2) / 2

p_heat <- ggplot(heat_long, aes(x = species, y = gene, fill = fc)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = DIVERGING_LOW, mid = DIVERGING_MID, high = DIVERGING_HIGH,
                       midpoint = 0, limits = c(-fc_lim, fc_lim), na.value = MISSING_COLOR,
                       name = "log2FC", breaks = seq(-fc_lim, fc_lim, length.out = 5)) +
  facet_grid(. ~ species, scales = "free_x", space = "free_x") +
  labs(title = "Shared leading-edge genes: log2FC",
       subtitle = "Rat d56 vs sham (0.16~1.89) | Mouse d42 vs uninjured (-0.35~3.36)",
       x = "", y = "Gene (symbol-matched)") +
  BASE_THEME(9) +
  theme(axis.text.y = element_text(size = 7, face = "italic"),
        strip.text = element_blank(),
        panel.spacing = unit(0, "lines"),
        plot.subtitle = element_text(size = 8, color = "grey40"))
ggsave(file.path(F, "figS_new_fc_heatmap.png"), p_heat, width = 5.5, height = 10, dpi = 200)

cat("Fig 1/2 新 panel 生成完成\n")
cat("  大鼠 NES 时序、小鼠 NES 时序、动物级模块分数、效应量森林图\n")
cat("  UpSet 交集、NES 哑铃、log2FC 热图\n")
