# 第5步：fig05 候选基因优先级排序图（双模块 Top 并列水平条形图）
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(dplyr))

d <- read.csv("results/tables/candidate_ranking.csv", stringsAsFactors = FALSE)

# 各模块取 Top 15
top <- d %>%
  group_by(module) %>%
  slice_max(order_by = score, n = 15) %>%
  ungroup()

# 每个模块内按 score 降序排列，基因名作为因子
top <- top %>%
  group_by(module) %>%
  mutate(gene = reorder(rat_symbol, score)) %>%
  ungroup()

module_colors <- c("phagosome" = "firebrick", "lysosome" = "steelblue")

p <- ggplot(top, aes(x = gene, y = score, fill = module)) +
  geom_col(width = 0.7, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.2f", score)), hjust = -0.15, size = 2.8,
            color = "grey30") +
  scale_fill_manual(values = module_colors, guide = "none") +
  facet_wrap(~ module, scales = "free_y", ncol = 2,
             labeller = labeller(module = c(phagosome = "Phagosome module",
                                            lysosome = "Lysosome module"))) +
  coord_flip() +
  theme_minimal(base_size = 11) +
  labs(
    title = "Top candidate genes ranked by cross-species evidence",
    subtitle = "Composite score = 40% directional concordance + 25% chronic-phase concordance + 20% significance + 15% effect size",
    x = "Gene symbol", y = "Composite priority score"
  ) +
  theme(
    plot.subtitle = element_text(size = 9, color = "grey40"),
    strip.text = element_text(size = 11, face = "bold"),
    axis.text.y = element_text(size = 9)
  ) +
  expand_limits(y = 1.08)

ggsave("results/figures/fig05_candidate_ranking.pdf", p, width = 9, height = 7)
ggsave("results/figures/fig05_candidate_ranking.png", p, width = 9, height = 7, dpi = 150)
cat("fig05 候选基因排序图已生成\n")
cat("Top 基因数（各模块）:", nrow(top), "\n")
