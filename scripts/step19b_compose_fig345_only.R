# 拼版主图 Fig 3/4/5（重排为 2 行布局，改善原横排 3 列的过扁问题）
# 统一：panel 标签字号 18（与 step19b 系列一致）
# Fig3：上 A(KEGG气泡)+B(GO气泡) 并排，下 C(关键通路热图) 横跨
# Fig4：上 A(主UMAP)+C(dotplot) 并排，下 B(6基因feature UMAP) 横跨
# Fig5：上 A(堆积柱) 横跨，下 B(折线)+C(折线) 并排
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(png)
  library(grid)
  library(gridExtra)
})

theme_path <- "theme_spec.R"
if (!file.exists(theme_path)) theme_path <- "scripts/theme_spec.R"
if (file.exists(theme_path)) source(theme_path)

dir.create("results/main_figures", showWarnings = FALSE)
F <- "results/figures"

read_panel <- function(path) rasterGrob(readPNG(path), interpolate = TRUE)

label_panel <- function(grob, letter, fontsize = 18) {
  gTree(children = gList(grob, textGrob(letter, x = 0.012, y = 0.985,
                                        just = c("left", "top"),
                                        gp = gpar(fontsize = fontsize, fontface = "bold"))))
}

compose2 <- function(panels, labels, layout_matrix, outname, width, height,
                     widths = NULL, heights = NULL) {
  gs <- lapply(seq_along(panels), function(i) label_panel(panels[[i]], labels[i]))
  g <- arrangeGrob(grobs = gs, layout_matrix = layout_matrix,
                   widths = widths, heights = heights)
  png(file.path("results/main_figures", paste0(outname, ".png")),
      width = width, height = height, units = "in", res = 300)
  grid.draw(g); dev.off()
  pdf(file.path("results/main_figures", paste0(outname, ".pdf")),
      width = width, height = height)
  grid.draw(g); dev.off()
  cat("已生成", outname, "\n")
}

# ============ Fig 3 ============
p3 <- list(
  A = read_panel(file.path(F, "fig08_kegg_bubble.png")),
  B = read_panel(file.path(F, "fig09_go_bp_bubble.png")),
  C = read_panel(file.path(F, "fig11_kegg_keypathway_heatmap.png"))
)
# 上 A+B 并排（气泡图，宽扁），下 C 横跨（热图）
compose2(p3, c("A", "B", "C"),
         matrix(c(1, 2,
                  3, 3), nrow = 2, byrow = TRUE),
         "main_fig3_unbiased_enrichment", width = 11, height = 8,
         heights = c(1.15, 1))

# ============ Fig 4 ============
p4 <- list(
  A = read_panel(file.path(F, "fig06b_umap_16celltype.png")),
  B = read_panel(file.path(F, "fig06c_umap_feature_16.png")),
  C = read_panel(file.path(F, "fig06_scRNA_localization.png"))
)
# 保持 A/B/C 顺序：上 A(主UMAP) 横跨，下 B(6基因feature UMAP)+C(dotplot) 并排
compose2(p4, c("A", "B", "C"),
         matrix(c(1, 1,
                  2, 3), nrow = 2, byrow = TRUE),
         "main_fig4_scRNA_localization", width = 11, height = 9,
         heights = c(0.9, 1.3))

# ============ Fig 5 ============
p5 <- list(
  A = read_panel(file.path(F, "fig12_scRNA_proportion_stack.png")),
  B = read_panel(file.path(F, "fig13_scRNA_lineage_dynamic.png")),
  C = read_panel(file.path(F, "fig14_scRNA_mdm_subtype.png"))
)
# 上 A(堆积柱) 横跨，下 B+C(折线) 并排
compose2(p5, c("A", "B", "C"),
         matrix(c(1, 1,
                  2, 3), nrow = 2, byrow = TRUE),
         "main_fig5_mdm_dynamics", width = 11, height = 7.5,
         heights = c(1, 1.1))

cat("\nFig 3/4/5 重排（2 行布局）完成\n")
