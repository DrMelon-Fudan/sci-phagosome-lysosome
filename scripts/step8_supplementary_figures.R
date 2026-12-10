# 补充主图生成：小鼠GSEA时序图、火山图、模块分数时序图、跨物种散点图
# ⚠️ 部分 DEPRECATED：本脚本"图D 跨物种 log2FC 散点图"用旧映射 rat_mouse_symbol_map.tsv（530 对），
#   方向一致性已由 step22_cross_species_concordance_v2.R（Ensembl 532 对）取代。图A/B/C 仍有效。
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(reshape2))
suppressPackageStartupMessages(library(ggrepel))

dir.create("results/figures", showWarnings=FALSE)

# 统一主题
th <- theme_minimal(base_size=11) +
  theme(plot.title=element_text(face="bold", size=12),
        legend.position="bottom",
        panel.grid.minor=element_blank())

# ============ 图A：小鼠 GSEA 时序图 ============
cat("=== 生成小鼠 GSEA 时序图 ===\n")
mg <- read.csv("results/tables/STTT_mouse_gsea_results.csv", stringsAsFactors=FALSE)
# 时间点排序（15min,1d,3d,7d,14d,28d,42d）
tp_order <- c("15min","1d","3d","7d","14d","28d","42d")
mg$contrast <- factor(mg$contrast, levels=tp_order)
mg$pathway <- factor(mg$pathway, levels=c("phagosome","lysosome","inflammation"),
                     labels=c("Phagosome","Lysosome","Inflammation (TNF)"))

p_mouse_gsea <- ggplot(mg, aes(x=contrast, y=NES, group=pathway, color=pathway)) +
  geom_hline(yintercept=0, linetype="dashed", color="grey60") +
  geom_line(linewidth=0.8) +
  geom_point(aes(shape=padj<0.05), size=2.5) +
  scale_shape_manual(values=c("FALSE"=1, "TRUE"=16), name="padj<0.05") +
  scale_color_manual(values=c("Phagosome"="firebrick","Lysosome"="steelblue","Inflammation (TNF)"="grey50")) +
  labs(title="Mouse validation cohort: GSEA across time (STTT 2022)",
       subtitle="Phagosome enriched from 1d; Lysosome from 3d (1d not significant, padj=0.832)",
       x="Time post-injury", y="Normalized Enrichment Score (NES)", color="Pathway") +
  th
ggsave("results/figures/fig04b_mouse_gsea.png", p_mouse_gsea, width=9, height=5, dpi=150)
ggsave("results/figures/fig04b_mouse_gsea.pdf", p_mouse_gsea, width=9, height=5)

# ============ 图B：火山图（Day3 + 慢性期d14）高亮候选基因 ============
cat("=== 生成火山图 ===\n")
de <- read.csv("results/tables/limma_de_results.csv", stringsAsFactors=FALSE)
core <- c("Msr1","Cd68","Cd36","Clec7a","Cybb","Ctsb","Ctsl","Lyz2","Cyba","Fcgr2b","Cd14","Itgb2")

plot_volcano <- function(ct, title) {
  sub <- de[de$contrast==ct, ]
  sub$sig <- ifelse(sub$adjP<0.05 & abs(sub$log2FC)>1, "significant", "ns")
  sub$label <- ifelse(sub$gene %in% core & sub$adjP<0.05, sub$gene, "")
  ggplot(sub, aes(x=log2FC, y=-log10(adjP), color=sig)) +
    geom_point(size=0.6, alpha=0.55) +
    geom_vline(xintercept=c(-1,1), linetype="dashed", color="grey50", linewidth=0.3) +
    geom_hline(yintercept=-log10(0.05), linetype="dashed", color="grey50", linewidth=0.3) +
    scale_color_manual(values=c("ns"="grey75","significant"="firebrick"), guide="none") +
    geom_text_repel(data=subset(sub, label!=""), aes(label=label),
                    size=3, color="black", fontface="italic", max.overlaps=20) +
    labs(title=title, x="log2 fold change", y="-log10(adjusted P)") +
    theme_minimal(base_size=11)
}
p_v3 <- plot_volcano("d3-sham", "Differential expression: Day 3 vs sham (GSE45006)")
p_v14 <- plot_volcano("d14-sham", "Differential expression: Day 14 vs sham (GSE45006)")
ggsave("results/figures/fig03_volcano_core.png", p_v3, width=7, height=6, dpi=150)
ggsave("results/figures/fig03_volcano_core.pdf", p_v3, width=7, height=6)
ggsave("results/figures/fig03b_volcano_d14.png", p_v14, width=7, height=6, dpi=150)
ggsave("results/figures/fig03b_volcano_d14.pdf", p_v14, width=7, height=6)

# ============ 图C：模块分数时序图 ============
cat("=== 生成模块分数时序图 ===\n")
ms <- read.csv("results/tables/module_scores.csv", stringsAsFactors=FALSE)
ms$group <- factor(ms$group, levels=c("sham","SCI"))
ms$day_f <- factor(ms$day, levels=c(0,1,3,7,14,56),
                   labels=c("sham","1d","3d","7d","14d","56d"))
ms_long <- reshape2::melt(ms, id.vars=c("sample","group","day","day_f"),
                          measure.vars=c("phagosome","lysosome","inflammation"),
                          variable.name="module", value.name="score")
ms_long$module <- factor(ms_long$module,
                         levels=c("phagosome","lysosome","inflammation"),
                         labels=c("Phagosome","Lysosome","Inflammation (TNF)"))

p_module <- ggplot(ms_long, aes(x=day_f, y=score, fill=module)) +
  geom_boxplot(alpha=0.7, outlier.size=0.5, linewidth=0.3) +
  facet_wrap(~module, ncol=3) +
  scale_fill_manual(values=c("Phagosome"="firebrick","Lysosome"="steelblue","Inflammation (TNF)"="grey60"), guide="none") +
  labs(title="Module expression scores across time (GSE45006)",
       subtitle="Mean absolute log2 expression of module genes",
       x="Time", y="Module score (mean log2 expression)") +
  th
ggsave("results/figures/fig02b_module_scores.png", p_module, width=11, height=4.5, dpi=150)
ggsave("results/figures/fig02b_module_scores.pdf", p_module, width=11, height=4.5)

# ============ 图D：跨物种 log2FC 散点图 ============
cat("=== 生成跨物种散点图 ===\n")
de_rat <- read.csv("results/tables/limma_de_results.csv", stringsAsFactors=FALSE)
de_mouse <- read.csv("results/tables/STTT_mouse_de_results.csv", stringsAsFactors=FALSE)
orth <- read.delim("metadata/ortholog/rat_mouse_symbol_map.tsv", stringsAsFactors=FALSE)

# 时间点匹配：大鼠 "dX-sham" vs 小鼠 "Xd-uninjured"
plot_scatter <- function(rat_ct, mouse_ct, title) {
  r <- de_rat[de_rat$contrast==rat_ct, c("gene","log2FC")]
  m <- de_mouse[de_mouse$contrast==mouse_ct, c("gene","log2FC")]
  names(r) <- c("rat_symbol","fc_rat"); names(m) <- c("mouse_symbol","fc_mouse")
  df <- merge(orth, r, by="rat_symbol")
  df <- merge(df, m, by="mouse_symbol")
  df <- df[!is.na(df$fc_rat) & !is.na(df$fc_mouse), ]
  # 相关性
  rho <- cor(df$fc_rat, df$fc_mouse, method="pearson")
  conc <- mean(sign(df$fc_rat)==sign(df$fc_mouse))
  core <- c("Msr1","Cd68","Cd36","Clec7a","Cybb","Ctsb","Ctsl")
  df$label <- ifelse(df$rat_symbol %in% core, df$rat_symbol, "")
  ggplot(df, aes(x=fc_rat, y=fc_mouse)) +
    geom_point(size=0.7, alpha=0.5, color="grey45") +
    geom_abline(slope=1, intercept=0, linetype="dashed", color="grey60") +
    geom_hline(yintercept=0, color="grey70", linewidth=0.3) +
    geom_vline(xintercept=0, color="grey70", linewidth=0.3) +
    geom_point(data=subset(df, label!=""), aes(x=fc_rat, y=fc_mouse), color="firebrick", size=2) +
    geom_text_repel(data=subset(df, label!=""), aes(label=label), size=3, fontface="italic", max.overlaps=15) +
    labs(title=title,
         subtitle=sprintf("Pearson r=%.3f, direction concordance=%.1f%% (n=%d)",
                          rho, conc*100, nrow(df)),
         x="Rat log2FC", y="Mouse log2FC") +
    theme_minimal(base_size=11)
}
p_sc1 <- plot_scatter("d7-sham","7d-uninjured","Cross-species log2FC: 7 days")
p_sc2 <- plot_scatter("d14-sham","14d-uninjured","Cross-species log2FC: 14 days")
ggsave("results/figures/fig03c_scatter_7d.png", p_sc1, width=6.5, height=6, dpi=150)
ggsave("results/figures/fig03c_scatter_7d.pdf", p_sc1, width=6.5, height=6)
ggsave("results/figures/fig03d_scatter_14d.png", p_sc2, width=6.5, height=6, dpi=150)
ggsave("results/figures/fig03d_scatter_14d.pdf", p_sc2, width=6.5, height=6)

cat("\n全部4类补充图生成完成\n")
