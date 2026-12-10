# 第19B步：拼版主图 Fig 1 + Fig 2（新结构）
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(png)
  library(grid)
  library(gridExtra)
  library(ggplot2)
})
theme_path <- "theme_spec.R"
if (!file.exists(theme_path)) theme_path <- "scripts/theme_spec.R"
source(theme_path)

dir.create("results/main_figures", showWarnings = FALSE)
F <- "results/figures"

read_panel <- function(path) rasterGrob(readPNG(path), interpolate = TRUE)

label_panel <- function(grob, letter, fontsize = 18) {
  gTree(children = gList(grob, textGrob(letter, x = 0.012, y = 0.985,
                                        just = c("left", "top"),
                                        gp = gpar(fontsize = fontsize, fontface = "bold"))))
}

compose_figure <- function(panels, labels, layout_matrix, outname, width, height,
                           widths = NULL, heights = NULL) {
  gs <- lapply(seq_along(panels), function(i) label_panel(panels[[i]], labels[i]))
  g <- arrangeGrob(grobs = gs, layout_matrix = layout_matrix, widths = widths, heights = heights)
  png(file.path("results/main_figures", paste0(outname, ".png")),
      width = width, height = height, units = "in", res = 300)
  grid.draw(g); dev.off()
  pdf(file.path("results/main_figures", paste0(outname, ".pdf")),
      width = width, height = height)
  grid.draw(g); dev.off()
  cat("已生成", outname, "\n")
}

# ============ Fig 1A：采样时间轴 ============
make_timeline <- function(timepoints, labels, y = 1) {
  df <- data.frame(x = seq_along(timepoints), y = rep(y, length(timepoints)),
                   label = labels, stringsAsFactors = FALSE)
  p <- ggplot(df, aes(x = x, y = y)) +
    geom_segment(aes(x = 1, xend = length(timepoints), y = y, yend = y),
                 linewidth = 1.5, color = "grey40") +
    geom_point(size = 3, color = "black") +
    geom_text(aes(label = label), vjust = -1.4, size = 3) +
    scale_x_continuous(expand = expansion(mult = 0.04)) +
    scale_y_continuous(limits = c(0.3, 2.0)) +
    BASE_THEME(10) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank(),
          panel.grid = element_blank())
  p
}

rat_timeline <- make_timeline(c("sham", "1d", "3d", "7d", "14d", "56d"),
                              c("sham", "D1", "D3", "D7", "D14", "D56"))
mouse_timeline <- make_timeline(c("uninjured", "15min", "1d", "3d", "7d", "14d", "28d", "42d"),
                                c("uninj", "15m", "1d", "3d", "7d", "14d", "28d", "42d"))

# 合成一张上下两行的组合时间轴（带物种标题）
timeline_grob <- gridExtra::arrangeGrob(
  gridExtra::arrangeGrob(
    grid::textGrob("Rat (GSE45006)", gp = grid::gpar(fontsize = 11, fontface = "bold"),
                   x = 0.02, just = "left"),
    ggplot2::ggplotGrob(rat_timeline),
    heights = c(0.3, 1)
  ),
  gridExtra::arrangeGrob(
    grid::textGrob("Mouse (STTT 2022)", gp = grid::gpar(fontsize = 11, fontface = "bold"),
                   x = 0.02, just = "left"),
    ggplot2::ggplotGrob(mouse_timeline),
    heights = c(0.3, 1)
  ),
  ncol = 1
)
png(file.path(F, "figS_new_timeline_combined.png"), width = 12, height = 2, units = "in", res = 200)
grid::grid.draw(timeline_grob); dev.off()

p1 <- list(
  A = read_panel(file.path(F, "figS_new_timeline_combined.png")),
  B = read_panel(file.path(F, "figS_new_rat_nes.png")),
  C = read_panel(file.path(F, "figS_new_mouse_nes.png")),
  D = read_panel(file.path(F, "figS_new_rat_module.png")),
  E = read_panel(file.path(F, "figS_new_mouse_module.png"))
)
compose_figure(p1, c("A", "B", "C", "D", "E"),
               matrix(c(1, 1, 1, 1, 1, 1,
                        2, 2, 2, 3, 3, 3,
                        4, 4, 4, 5, 5, 5), nrow = 3, byrow = TRUE),
               "main_fig1_late_enrichment", width = 12, height = 9,
               heights = c(0.9, 2.6, 2.2))

# ============ 拼版 Fig 2 ============
# 4 panel：A(UpSet) 左上、B(哑铃) 左下、C(log2FC热图) 右侧整列、D(经典GSEA四联图) 底部整行
p2 <- list(
  A = read_panel(file.path(F, "figS_new_upset.png")),
  B = read_panel(file.path(F, "figS_new_dumbbell.png")),
  C = read_panel(file.path(F, "figS_new_fc_heatmap.png")),
  D = read_panel(file.path(F, "fig04d_gsea_quad.png"))
)
compose_figure(p2, c("A", "B", "C", "D"),
               matrix(c(1, 3, 3,
                        2, 3, 3,
                        4, 4, 4), nrow = 3, byrow = TRUE),
               "main_fig2_shared_genes", width = 12, height = 13.5,
               widths = c(1.2, 0.9, 0.9),
               heights = c(1, 1, 2.2))

cat("\nFig 1 + Fig 2 拼版完成\n")
