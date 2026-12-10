#!/usr/bin/env Rscript
# Task 27: 拼版 7 个主图（含 A/B/C 标注）
# 用 png 包读入 panel，grid 排版，输出 main_fig1..7
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(png)
  library(grid)
  library(gridExtra)
})

dir.create("results/main_figures", showWarnings = FALSE)

# 读入 PNG 为 rasterGrob
read_panel <- function(path) {
  img <- readPNG(path)
  rasterGrob(img, interpolate = TRUE)
}

# 给每个 panel 加左上角字母标注（字号统一为 18，与 step19b 系列一致）
label_panel <- function(grob, letter, fontsize = 18) {
  gTree(children = gList(
    grob,
    textGrob(letter, x = 0.012, y = 0.985, just = c("left", "top"),
             gp = gpar(fontsize = fontsize, fontface = "bold"))
  ))
}

# 拼版函数：给定 panel 列表和布局矩阵，输出到文件
compose_figure <- function(panels, labels, layout_matrix, outname, title = NULL,
                           width = 11, height = 8, widths = NULL, heights = NULL) {
  # panels: 命名的 grob 列表
  # labels: 对应字母
  gs <- lapply(seq_along(panels), function(i) label_panel(panels[[i]], labels[i]))
  names(gs) <- names(panels)

  # 构建 arrangeGrob（支持自定义行列比例）
  grid.newpage()
  g <- arrangeGrob(grobs = gs, layout_matrix = layout_matrix,
                   widths = widths, heights = heights)
  if (!is.null(title)) {
    g <- arrangeGrob(textGrob(title, gp = gpar(fontsize = 14, fontface = "bold")),
                     g, heights = c(0.06, 0.94))
  }
  png(file.path("results/main_figures", paste0(outname, ".png")),
      width = width, height = height, units = "in", res = 300)
  grid.draw(g)
  dev.off()
  pdf(file.path("results/main_figures", paste0(outname, ".pdf")),
      width = width, height = height)
  grid.draw(g)
  dev.off()
  cat("已生成", outname, "\n")
}

F <- "results/figures"

# ============ 图 1: 跨物种时序差异表达与模块激活 ============
p1 <- list(
  A = read_panel(file.path(F, "fig03_volcano_core.png")),
  B = read_panel(file.path(F, "fig02b_module_scores.png")),
  C = read_panel(file.path(F, "fig03_cross_species.png")),
  D = read_panel(file.path(F, "fig05_candidate_ranking.png"))
)
compose_figure(p1, c("A", "B", "C", "D"),
               matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE),
               "main_fig1_cross_species_DEG")

# ============ 图 2: GSEA 慢性期持续激活 ============
p2 <- list(
  A = read_panel(file.path(F, "fig04_gsea.png")),
  B = read_panel(file.path(F, "fig04b_mouse_gsea.png")),
  C = read_panel(file.path(F, "fig10_gsea_nes_heatmap_rat.png")),
  D = read_panel(file.path(F, "fig04d_gsea_quad.png"))
)
# 布局：上排 A(大鼠) B(小鼠) 各占2列，下排 C(NES热图) D(四联图) 各占2列
# C 和 D 等宽，D 方形自然更高；上排稍矮、下排稍高
compose_figure(p2, c("A", "B", "C", "D"),
               matrix(c(1, 1, 2, 2,
                        1, 1, 2, 2,
                        3, 3, 4, 4,
                        3, 3, 4, 4), nrow = 4, byrow = TRUE),
               "main_fig2_gsea_temporal", width = 13, height = 11,
               widths = c(1, 1, 1, 1), heights = c(1, 1, 1.6, 1.6))

# ============ 图 3: 无偏富集 ============
p3 <- list(
  A = read_panel(file.path(F, "fig08_kegg_bubble.png")),
  B = read_panel(file.path(F, "fig09_go_bp_bubble.png")),
  C = read_panel(file.path(F, "fig11_kegg_keypathway_heatmap.png"))
)
compose_figure(p3, c("A", "B", "C"),
               matrix(c(1, 2, 3), nrow = 1, byrow = TRUE),
               "main_fig3_unbiased_enrichment", width = 16, height = 5.5)

# ============ 图 4: 单细胞定位 ============
p4 <- list(
  A = read_panel(file.path(F, "fig06b_umap_16celltype.png")),
  B = read_panel(file.path(F, "fig06c_umap_feature_16.png")),
  C = read_panel(file.path(F, "fig06_scRNA_localization.png"))
)
compose_figure(p4, c("A", "B", "C"),
               matrix(c(1, 2, 3), nrow = 1, byrow = TRUE),
               "main_fig4_scRNA_localization", width = 16, height = 5.5)

# ============ 图 5: MDM 时间动态 ============
# 注：原 D panel（fig19_spatial_radial 距几何质心分布）因"切片几何中心=病灶中心"
# 对应关系未建立、且无法映射原研究病灶分区，已按定稿前第 1 条删除，图 5 仅保留 A/B/C。
p5 <- list(
  A = read_panel(file.path(F, "fig12_scRNA_proportion_stack.png")),
  B = read_panel(file.path(F, "fig13_scRNA_lineage_dynamic.png")),
  C = read_panel(file.path(F, "fig14_scRNA_mdm_subtype.png"))
)
compose_figure(p5, c("A", "B", "C"),
               matrix(c(1, 2, 3), nrow = 1, byrow = TRUE),
               "main_fig5_mdm_dynamics", width = 15, height = 5)

# ============ 图 6: 共表达 + 无监督网络 ============
p6 <- list(
  A = read_panel(file.path(F, "fig15_coexpression_heatmap.png")),
  B = read_panel(file.path(F, "fig17_wgcna_module_trait.png")),
  C = read_panel(file.path(F, "fig18_blue_module_kegg.png")),
  D = read_panel(file.path(F, "fig20_ppi_network.png"))
)
compose_figure(p6, c("A", "B", "C", "D"),
               matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE),
               "main_fig6_network_validation")

# ============ 图 7: 空间转录组 ============
# 注：A panel 由原 spot 级小提琴图改为切片级图（fig21），与图注"切片级描述性"一致（定稿前第 1 条）
p7 <- list(
  A = read_panel(file.path(F, "fig21_spatial_section_level.png")),
  B = read_panel(file.path(F, "fig07_spatial_map.png"))
)
compose_figure(p7, c("A", "B"),
               matrix(c(1, 2), nrow = 1, byrow = TRUE),
               "main_fig7_spatial", width = 16, height = 5.5)

cat("\n全部 7 个主图拼版完成\n")
