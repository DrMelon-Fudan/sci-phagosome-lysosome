# 拼版主图 Fig 7（仅 Fig 7）：空间转录组（切片级描述性 + 空间分布）
# 布局：A/B 上下排列（A 切片级 spot 均值，B 代表切片空间分布）
# 依赖输入：
#   results/figures/fig21_spatial_section_level.png   <- 切片级（定稿前第 1 条：撤下动物级推断）
#   results/figures/fig07_spatial_map.png             <- 代表切片空间分布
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

need <- c("fig21_spatial_section_level.png", "fig07_spatial_map.png")
missing <- need[!file.exists(file.path(F, need))]
if (length(missing) > 0) {
  stop("缺少 Fig7 拼版输入面板：", paste(missing, collapse = ", "))
}

p7 <- list(
  A = read_panel(file.path(F, "fig21_spatial_section_level.png")),
  B = read_panel(file.path(F, "fig07_spatial_map.png"))
)

gs <- lapply(seq_along(p7), function(i) label_panel(p7[[i]], c("A", "B")[i]))
# A/B 上下排列：A 整行（宽扁图，占比略小），B 整行（方图，占比更大以放大切片）
# A 源图 2.83:1 很扁、B 源图 1.33:1 近方 → A 给 0.9、B 给 1.6，压缩 A 的上下留白、放大 B
g <- arrangeGrob(grobs = gs,
                 layout_matrix = matrix(c(1, 2), nrow = 2, byrow = TRUE),
                 heights = c(0.9, 1.6))

png(file.path("results/main_figures", "main_fig7_spatial.png"),
    width = 9, height = 8.5, units = "in", res = 300)
grid.draw(g); dev.off()
pdf(file.path("results/main_figures", "main_fig7_spatial.pdf"),
    width = 9, height = 8.5)
grid.draw(g); dev.off()

cat("已生成 main_fig7_spatial（A/B 上下排列）\n")
