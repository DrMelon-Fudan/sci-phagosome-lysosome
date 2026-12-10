# 配色与排版规范（审稿建议第四部分固化）
# 所有绘图脚本 source 本文件，统一颜色、形状、排版
# 使用：source("scripts/theme_spec.R")

# ============ 通路配色（跨图固定） ============
PATHWAY_COLORS <- c(
  phagosome = "#0072B2",   # 吞噬体：蓝
  lysosome  = "#D55E00",   # 溶酶体：朱红
  inflammation = "#6B7280" # TNF 参照：灰
)

# ============ 门控组配色 ============
GATING_COLORS <- c(
  resident    = "#009E73",  # 驻留门控组：青绿
  infiltrating = "#882E72"  # 浸润门控组：紫
)

GATING_SHAPES <- c(
  resident    = 16,  # 圆点
  infiltrating = 17   # 三角
)

# ============ 物种配色 ============
SPECIES_COLORS <- c(
  rat   = "#0072B2",
  mouse = "#D55E00"
)

# ============ 发散色带（有正负的量：NES、log2FC、门控表达差） ============
# 以零为中心，缺失值用浅灰
DIVERGING_LOW  <- "#2166AC"
DIVERGING_MID  <- "#F7F7F7"
DIVERGING_HIGH <- "#B2182B"
MISSING_COLOR  <- "#D9D9D9"  # 缺失值：浅灰

# ============ 连续色带（只有高低的量：UMAP feature、Visium 表达） ============
SEQUENTIAL_LOW  <- "#440154"  # viridis 起点
SEQUENTIAL_HIGH <- "#FDE725"  # viridis 终点

# ============ 排版 ============
BASE_THEME <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      text = element_text(color = "#333333"),
      axis.text = element_text(color = "#333333"),
      axis.title = element_text(color = "#333333"),
      legend.text = element_text(color = "#333333"),
      legend.title = element_text(color = "#333333"),
      plot.title = element_text(face = "bold", color = "#333333")
    )
}

# ============ 面板标签（A/B/C 从同一位置起排） ============
add_panel_label <- function(p, label, x = 0.012, y = 0.985, size = 16) {
  p + annotation_custom(
    grid::textGrob(label, x = unit(x, "npc"), y = unit(y, "npc"),
                   just = c("left", "top"),
                   gp = grid::gpar(fontsize = size, fontface = "bold"))
  )
}

cat("theme_spec.R 已加载：通路/门控/物种配色、发散与连续色带、排版规范\n")
