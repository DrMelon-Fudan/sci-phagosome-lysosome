# 拼版 Fig S7：创新点重定位（第5条新增）
# A: fig25 共有 leading-edge 同源基因  B: fig26 谱系偏倚  C: fig27 信号独立性
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(png)
  library(grid)
  library(gridExtra)
})

dir.create("results/supplementary_figures", showWarnings = FALSE)

read_panel <- function(path) {
  img <- readPNG(path)
  rasterGrob(img, interpolate = TRUE)
}

label_panel <- function(grob, letter, fontsize = 18) {
  gTree(children = gList(
    grob,
    textGrob(letter, x = 0.012, y = 0.985, just = c("left", "top"),
             gp = gpar(fontsize = fontsize, fontface = "bold"))
  ))
}

compose <- function(panels, labels, layout_matrix, outname, width = 11, height = 8) {
  gs <- lapply(seq_along(panels), function(i) label_panel(panels[[i]], labels[i]))
  g <- arrangeGrob(grobs = gs, layout_matrix = layout_matrix)
  png(file.path("results/supplementary_figures", paste0(outname, ".png")),
      width = width, height = height, units = "in", res = 300)
  grid.draw(g); dev.off()
  pdf(file.path("results/supplementary_figures", paste0(outname, ".pdf")),
      width = width, height = height)
  grid.draw(g); dev.off()
  cat("已生成", outname, "\n")
}

F <- "results/figures"

panels <- list(
  A = read_panel(file.path(F, "fig25_leading_edge_shared.png")),
  B = read_panel(file.path(F, "fig26_shared_lineage_bias.png")),
  C = read_panel(file.path(F, "fig27_independence_nes.png"))
)
# A 整行（宽），B 整行（宽），C 放中间
compose(panels, c("A", "B", "C"), rbind(c(1,1), c(2,2), c(3,3)),
        "figS7_leading_edge", width = 13, height = 15)

cat("\nFig S7 拼版完成\n")
