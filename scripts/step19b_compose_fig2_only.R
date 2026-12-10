# 拼版主图 Fig 2（仅 Fig 2，不涉及 Fig 1）
# 4 panel：A(UpSet) 左上、B(哑铃) 左下、C(log2FC 代表基因热图) 右侧整列、D(经典 GSEA 四联图) 底部整行
# 依赖输入（均须先就位）：
#   results/figures/figS_new_upset.png        <- step21b 输出
#   results/figures/figS_new_dumbbell.png     <- step21b 输出
#   results/figures/figS_new_fc_heatmap.png   <- step21b 输出（29 个代表基因）
#   results/figures/fig04d_gsea_quad.png      <- step8_gsea_three_panel.R 输出（未随稿，外部输入）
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

# 前置检查：4 个面板是否齐全
need <- c("figS_new_upset.png", "figS_new_dumbbell.png",
          "figS_new_fc_heatmap.png", "fig04d_gsea_quad.png")
missing <- need[!file.exists(file.path(F, need))]
if (length(missing) > 0) {
  stop("缺少 Fig2 拼版输入面板：", paste(missing, collapse = ", "),
       "。请先运行 step21b 生成 A/B/C 面板，并把 fig04d_gsea_quad.png 放到 results/figures/ 下。")
}

p2 <- list(
  A = read_panel(file.path(F, "figS_new_upset.png")),
  B = read_panel(file.path(F, "figS_new_dumbbell.png")),
  C = read_panel(file.path(F, "figS_new_fc_heatmap.png")),
  D = read_panel(file.path(F, "fig04d_gsea_quad.png"))
)

gs <- lapply(seq_along(p2), function(i) label_panel(p2[[i]], c("A", "B", "C", "D")[i]))
# 布局：A(UpSet)/B(哑铃) 左上+左下，C(热图) 右侧整列，D(GSEA 四联图) 底部整行
# 放大 D：heights 底行加大到 2.2（D 是 4 张小图，需更大高度才可读）
g <- arrangeGrob(grobs = gs,
                 layout_matrix = matrix(c(1, 3, 3,
                                          2, 3, 3,
                                          4, 4, 4), nrow = 3, byrow = TRUE),
                 widths = c(1.2, 0.9, 0.9),
                 heights = c(1, 1, 2.2))

png(file.path("results/main_figures", "main_fig2_shared_genes.png"),
    width = 12, height = 13.5, units = "in", res = 300)
grid.draw(g); dev.off()
pdf(file.path("results/main_figures", "main_fig2_shared_genes.pdf"),
    width = 12, height = 13.5)
grid.draw(g); dev.off()

cat("已生成 main_fig2_shared_genes（A-D 整图）\n")
