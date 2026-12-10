# 第14步补充：创新点重定位可视化（英文标签）
# fig25: 两物种晚期 leading-edge 共有同源基因（UpSet/韦恩）
# fig26: 共有 LE 基因的谱系差异（MDM vs MG fold 排序）
# fig27: 基因集独立性检验（去重叠前后 NES 对比）
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(gridExtra)
  library(grid)
})

dir.create("results/figures", showWarnings=FALSE)

d <- readRDS("results/leading_edge_analysis.rds")
le <- d$le_summary
indep <- read.csv("results/tables/gene_set_independence.csv", stringsAsFactors=FALSE)
shared_expr <- read.csv("results/tables/leading_edge_shared_lineage.csv", stringsAsFactors=FALSE)

# ---------- fig25: 两物种晚期 LE 共有同源基因（按模块的条形 + 交集说明） ----------
phago_shared <- le$phagosome$shared
lyso_shared <- le$lysosome$shared
both <- intersect(phago_shared, lyso_shared)

# 构建一个清晰的两模块 × 共有基因 矩阵
all_shared <- sort(unique(c(phago_shared, lyso_shared)))
mod_mat <- data.frame(
  gene = all_shared,
  Phagosome = all_shared %in% phago_shared,
  Lysosome = all_shared %in% lyso_shared
)
# 排序：两模块共有在前，然后仅phago，仅lyso
mod_mat$cat <- ifelse(mod_mat$Phagosome & mod_mat$Lysosome, "Both",
               ifelse(mod_mat$Phagosome, "Phagosome only", "Lysosome only"))
mod_mat$cat <- factor(mod_mat$cat, levels=c("Both","Phagosome only","Lysosome only"))
mod_mat <- mod_mat[order(mod_mat$cat, mod_mat$gene), ]
mod_mat$gene <- factor(mod_mat$gene, levels=mod_mat$gene)

# 转长格式画点
mod_long <- reshape2::melt(mod_mat, id.vars=c("gene","cat"),
                           measure.vars=c("Phagosome","Lysosome"),
                           variable.name="module", value.name="in_le")

p25 <- ggplot(mod_long, aes(x=gene, y=module, fill=in_le)) +
  geom_tile(color="white", linewidth=0.3) +
  scale_fill_manual(values=c("FALSE"="#f0f0f0","TRUE"="#2166ac"), name="In leading edge",
                    labels=c("FALSE"="No","TRUE"="Yes")) +
  facet_grid(cat~., scales="free", space="free") +
  labs(x="Shared gene (rat d56 & mouse d42 leading edge, symbol-matched)",
       y="",
       title="Late-phase leading-edge shared genes across species",
       subtitle=sprintf("Phagosome: %d shared | Lysosome: %d shared | %d in both",
                        length(phago_shared), length(lyso_shared), length(both))) +
  theme_minimal(base_size=9) +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, size=6),
        strip.text.y=element_text(angle=0), plot.title=element_text(face="bold"))
ggsave("results/figures/fig25_leading_edge_shared.png", p25, width=13, height=6, dpi=300)
ggsave("results/figures/fig25_leading_edge_shared.pdf", p25, width=13, height=6)
cat("fig25 saved\n")

# ---------- fig26: 共有 LE 基因谱系差异（MDM/MG fold 排序） ----------
shared_expr$gene <- factor(shared_expr$gene, levels=shared_expr$gene)
shared_expr$log2fold <- log2(shared_expr$fold_MDM_MG)
shared_expr$direction_label <- ifelse(shared_expr$direction=="MDM高","MDM","MG")

p26 <- ggplot(shared_expr, aes(x=gene, y=log2fold, fill=log2fold)) +
  geom_col(width=0.7) +
  geom_hline(yintercept=0, color="grey30", linewidth=0.4) +
  scale_fill_gradient2(low="#4d9221", mid="white", high="#c51b7d", midpoint=0,
                       name="log2(infil./resid.)") +
  labs(x="Shared leading-edge gene (ordered by MDM/MG)", y="log2(MDM / MG) CPM",
       title="Lineage bias of shared late-phase leading-edge genes",
       subtitle="Descriptive (merged D1-D21 pseudobulk): magenta = higher in infiltrating gate; green = higher in resident gate. One step removed from a functional-division claim.") +
  theme_minimal(base_size=9) +
  theme(axis.text.x=element_text(angle=90, hjust=1, vjust=0.5, size=5.5),
        plot.title=element_text(face="bold"))
ggsave("results/figures/fig26_shared_lineage_bias.png", p26, width=12, height=5.5, dpi=300)
ggsave("results/figures/fig26_shared_lineage_bias.pdf", p26, width=12, height=5.5)
cat("fig26 saved\n")

# ---------- fig27: 基因集独立性检验（去重叠前后 NES 对比） ----------
# 读原始 GSEA NES 用于对比
rat_orig <- read.csv("results/tables/gsea_results.csv", stringsAsFactors=FALSE)
mouse_orig <- read.csv("results/tables/STTT_mouse_gsea_results.csv", stringsAsFactors=FALSE)
rat_d56 <- rat_orig[rat_orig$contrast=="d56-sham" & rat_orig$pathway %in% c("phagosome","lysosome"),]
mouse_d42 <- mouse_orig[mouse_orig$contrast=="42d" & mouse_orig$pathway %in% c("phagosome","lysosome"),]

# 组装对比表
comp <- data.frame(
  species = c("Rat d56","Rat d56","Mouse d42","Mouse d42"),
  pathway = c("Phagosome","Lysosome","Phagosome","Lysosome"),
  NES_original = c(rat_d56$NES[rat_d56$pathway=="phagosome"],
                   rat_d56$NES[rat_d56$pathway=="lysosome"],
                   mouse_d42$NES[mouse_d42$pathway=="phagosome"],
                   mouse_d42$NES[mouse_d42$pathway=="lysosome"]),
  NES_unique = c(indep$NES[indep$species=="rat" & indep$pathway=="phagosome_unique"],
                 indep$NES[indep$species=="rat" & indep$pathway=="lysosome_unique"],
                 indep$NES[indep$species=="mouse" & indep$pathway=="phagosome_unique"],
                 indep$NES[indep$species=="mouse" & indep$pathway=="lysosome_unique"])
)
comp$label <- paste0(comp$species, " ", comp$pathway)
comp_long <- reshape2::melt(comp, id.vars=c("species","pathway","label"),
                            measure.vars=c("NES_original","NES_unique"),
                            variable.name="geneset", value.name="NES")
comp_long$geneset <- factor(comp_long$geneset,
                            levels=c("NES_original","NES_unique"),
                            labels=c("Full gene set","After removing shared genes"))

p27 <- ggplot(comp_long, aes(x=pathway, y=NES, fill=geneset)) +
  geom_col(position=position_dodge(0.7), width=0.6) +
  geom_hline(yintercept=0, color="grey40", linewidth=0.3) +
  facet_wrap(~species, scales="free_y") +
  scale_fill_manual(values=c("Full gene set"="#7f7f7f","After removing shared genes"="#2166ac"),
                    name="") +
  labs(x="Pathway", y="NES",
       title="Re-enrichment after removing genes shared between Phagosome and Lysosome",
       subtitle="47 (rat) / 46 (mouse) overlapping genes removed; both signals remain positively enriched (same preranked vector)") +
  theme_minimal(base_size=10) +
  theme(legend.position="bottom", plot.title=element_text(face="bold"))
ggsave("results/figures/fig27_independence_nes.png", p27, width=8, height=5, dpi=300)
ggsave("results/figures/fig27_independence_nes.pdf", p27, width=8, height=5)
cat("fig27 saved\n")

cat("=== 可视化完成 ===\n")
