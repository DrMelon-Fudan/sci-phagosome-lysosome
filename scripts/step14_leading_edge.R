# ⚠️ DEPRECATED：本脚本已被 step21_unified_shared_gene_analysis.R 取代（D42 对比 bug + 旧映射）。
# 第14步：创新点重定位（审核意见第5条）
# 三项核心分析：
#   1. 比较两物种晚期 GSEA 的 leading-edge 同源基因（大鼠 d56 vs 小鼠 d42）
#   2. 共有 leading-edge 信号在同时间点的 MDM vs MG 差异（复用第3条 pseudobulk）
#   3. 去除共有基因后，Phagosome 与 Lysosome 是否仍分别富集（信号独立性）
# 目的：把"跨数据集整合"变成一个可被验证的增量
.libPaths(c("~/R/library", .libPaths()))

suppressPackageStartupMessages({
  library(limma)
  library(fgsea)
  library(dplyr)
})

cat("=== 第14步：创新点重定位 ===\n\n")

# ---------- 0. 读入数据 ----------
# 大鼠 limma fit（含 t 统计量）
rat_fit <- readRDS("results/limma_fit.rds")$fit
# 小鼠表达 + 样本
mouse_expr <- read.csv("data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv",
                       row.names=1, check.names=FALSE)
mouse_expr <- as.matrix(mouse_expr)
mouse_samples <- read.csv("data_raw/STTT_mouse_bulk/sci_bulkrna_samples.csv",
                          row.names=1, check.names=FALSE)
colnames(mouse_samples) <- "time"
common <- intersect(rownames(mouse_samples), colnames(mouse_expr))
mouse_expr <- mouse_expr[, common]; mouse_samples <- mouse_samples[common, , drop=FALSE]

# 基因集
gs_all <- read.delim("metadata/gene_sets.tsv", stringsAsFactors=FALSE, colClasses="character")
gs_rat <- gs_all[gs_all$species=="rat", ]
gs_mouse <- gs_all[gs_all$species=="mouse", ]
rat_sets <- split(gs_rat$gene_symbol, gs_rat$module)
mouse_sets <- split(gs_mouse$gene_symbol, gs_mouse$module)

# 同源映射
orth <- read.delim("metadata/ortholog/rat_mouse_symbol_map.tsv", stringsAsFactors=FALSE)

cat("大鼠基因集:", paste(names(rat_sets), sapply(rat_sets, length), sep="=", collapse=", "), "\n")
cat("小鼠基因集:", paste(names(mouse_sets), sapply(mouse_sets, length), sep="=", collapse=", "), "\n")
cat("同源映射:", nrow(orth), "对\n\n")

# ---------- 1. 大鼠 d56 GSEA（提取 leading edge） ----------
tt <- topTable(rat_fit, coef="d56-sham", number=Inf, sort.by="none")
rat_ranking <- tt$t; names(rat_ranking) <- rownames(tt)
rat_ranking <- rat_ranking[!is.na(rat_ranking)]
rat_ranking <- rat_ranking[!duplicated(names(rat_ranking))]
set.seed(42)
rat_gsea <- fgseaSimple(pathways=rat_sets, stats=rat_ranking, nperm=10000,
                        minSize=5, maxSize=500)
cat("=== 大鼠 d56 GSEA ===\n")
print(rat_gsea[, c("pathway","pval","padj","ES","NES","size")])

# ---------- 2. 小鼠 d42 GSEA（提取 leading edge） ----------
time_order <- c("uninjured","15min","1d","3d","7d","14d","28d","42d")
mouse_samples$time <- factor(mouse_samples$time, levels=time_order)
design <- model.matrix(~ 0 + time, data=mouse_samples)
colnames(design) <- make.names(levels(mouse_samples$time))
mfit <- lmFit(mouse_expr, design); mfit <- eBayes(mfit)
tt_m <- topTable(mfit, coef=make.names("42d"), number=Inf, sort.by="none")
mouse_ranking <- tt_m$t; names(mouse_ranking) <- rownames(tt_m)
mouse_ranking <- mouse_ranking[!is.na(mouse_ranking)]
mouse_ranking <- mouse_ranking[!duplicated(names(mouse_ranking))]
set.seed(42)
mouse_gsea <- fgseaSimple(pathways=mouse_sets, stats=mouse_ranking, nperm=10000,
                          minSize=5, maxSize=500)
cat("\n=== 小鼠 d42 GSEA ===\n")
print(mouse_gsea[, c("pathway","pval","padj","ES","NES","size")])

# ---------- 3. 提取 leading-edge 基因并做同源比较 ----------
extract_le <- function(gsea_res, pathway_name) {
  row <- gsea_res[gsea_res$pathway == pathway_name, ]
  if (nrow(row) == 0) return(character(0))
  le <- row$leadingEdge[[1]]
  return(le)
}

cat("\n=== 晚期 leading-edge 基因 ===\n")
le_summary <- list()
for (mod in c("phagosome","lysosome")) {
  rat_le <- extract_le(rat_gsea, mod)
  mouse_le <- extract_le(mouse_gsea, mod)
  cat(sprintf("\n--- %s ---\n", mod))
  cat(sprintf("大鼠 d56 leading-edge: %d 基因\n", length(rat_le)))
  cat(sprintf("小鼠 d42 leading-edge: %d 基因\n", length(mouse_le)))

  # 同源映射：大鼠 LE -> 小鼠同源
  rat_le_orth <- orth[orth$rat_symbol %in% rat_le, ]
  # 大鼠 LE 的直系同源（小鼠侧）
  rat_le_mouse_homologs <- unique(rat_le_orth$mouse_symbol)
  cat(sprintf("大鼠 LE 中可映射到小鼠同源: %d / %d\n", length(rat_le_mouse_homologs), length(rat_le)))

  # 交集：大鼠 LE 的小鼠同源 ∩ 小鼠 LE
  shared <- intersect(rat_le_mouse_homologs, mouse_le)
  cat(sprintf("两物种晚期 LE 共有同源基因: %d 个\n", length(shared)))
  cat("  共有基因:", paste(sort(shared), collapse=", "), "\n")

  le_summary[[mod]] <- list(
    rat_le = rat_le,
    mouse_le = mouse_le,
    rat_le_mouse_homologs = rat_le_mouse_homologs,
    shared = shared
  )
}

# ---------- 4. 保存 leading-edge 结果 ----------
le_df <- data.frame()
for (mod in names(le_summary)) {
  s <- le_summary[[mod]]
  le_df <- rbind(le_df, data.frame(
    module = mod,
    rat_d56_leading_edge = paste(s$rat_le, collapse=";"),
    mouse_d42_leading_edge = paste(s$mouse_le, collapse=";"),
    shared_orthologs = paste(s$shared, collapse=";"),
    n_rat_le = length(s$rat_le),
    n_mouse_le = length(s$mouse_le),
    n_shared = length(s$shared)
  ))
}
write.csv(le_df, "results/tables/leading_edge_late_orthologs.csv", row.names=FALSE)
cat("\nleading-edge 结果已保存: results/tables/leading_edge_late_orthologs.csv\n")

# ---------- 5. 去除共有基因后信号独立性检验 ----------
# 问题：Phagosome 与 Lysosome 两个基因集是否有重叠基因，去除重叠后信号是否仍各自富集
cat("\n=== 基因集重叠与信号独立性 ===\n")
rat_overlap <- intersect(rat_sets$phagosome, rat_sets$lysosome)
mouse_overlap <- intersect(mouse_sets$phagosome, mouse_sets$lysosome)
cat(sprintf("大鼠 Phagosome∩Lysosome 重叠基因: %d 个\n", length(rat_overlap)))
cat("  大鼠重叠基因:", paste(sort(rat_overlap), collapse=", "), "\n")
cat(sprintf("小鼠 Phagosome∩Lysosome 重叠基因: %d 个\n", length(mouse_overlap)))
cat("  小鼠重叠基因:", paste(sort(mouse_overlap), collapse=", "), "\n")

# 去除重叠后重跑 GSEA（大鼠 d56 + 小鼠 d42）
rat_phago_unique <- setdiff(rat_sets$phagosome, rat_overlap)
rat_lyso_unique <- setdiff(rat_sets$lysosome, rat_overlap)
mouse_phago_unique <- setdiff(mouse_sets$phagosome, mouse_overlap)
mouse_lyso_unique <- setdiff(mouse_sets$lysosome, mouse_overlap)

cat(sprintf("\n大鼠 Phagosome 去重叠后: %d 基因；Lysosome 去重叠后: %d 基因\n",
            length(rat_phago_unique), length(rat_lyso_unique)))
cat(sprintf("小鼠 Phagosome 去重叠后: %d 基因；Lysosome 去重叠后: %d 基因\n",
            length(mouse_phago_unique), length(mouse_lyso_unique)))

# 大鼠 d56 独立基因集 GSEA
set.seed(42)
rat_indep <- fgseaSimple(
  pathways = list(phagosome_unique=rat_phago_unique, lysosome_unique=rat_lyso_unique),
  stats = rat_ranking, nperm=10000, minSize=5, maxSize=500)
cat("\n大鼠 d56 去重叠后 GSEA:\n")
print(rat_indep[, c("pathway","pval","padj","ES","NES","size")])

# 小鼠 d42 独立基因集 GSEA
set.seed(42)
mouse_indep <- fgseaSimple(
  pathways = list(phagosome_unique=mouse_phago_unique, lysosome_unique=mouse_lyso_unique),
  stats = mouse_ranking, nperm=10000, minSize=5, maxSize=500)
cat("\n小鼠 d42 去重叠后 GSEA:\n")
print(mouse_indep[, c("pathway","pval","padj","ES","NES","size")])

# 保存独立性检验结果
indep_df <- data.frame(
  species = c("rat","rat","mouse","mouse"),
  pathway = c("phagosome_unique","lysosome_unique","phagosome_unique","lysosome_unique"),
  n_genes = c(length(rat_phago_unique), length(rat_lyso_unique),
              length(mouse_phago_unique), length(mouse_lyso_unique)),
  pval = c(rat_indep$pval[rat_indep$pathway=="phagosome_unique"],
           rat_indep$pval[rat_indep$pathway=="lysosome_unique"],
           mouse_indep$pval[mouse_indep$pathway=="phagosome_unique"],
           mouse_indep$pval[mouse_indep$pathway=="lysosome_unique"]),
  padj = c(rat_indep$padj[rat_indep$pathway=="phagosome_unique"],
           rat_indep$padj[rat_indep$pathway=="lysosome_unique"],
           mouse_indep$padj[mouse_indep$pathway=="phagosome_unique"],
           mouse_indep$padj[mouse_indep$pathway=="lysosome_unique"]),
  NES = c(rat_indep$NES[rat_indep$pathway=="phagosome_unique"],
          rat_indep$NES[rat_indep$pathway=="lysosome_unique"],
          mouse_indep$NES[mouse_indep$pathway=="phagosome_unique"],
          mouse_indep$NES[mouse_indep$pathway=="lysosome_unique"])
)
write.csv(indep_df, "results/tables/gene_set_independence.csv", row.names=FALSE)
cat("\n独立性检验结果已保存: results/tables/gene_set_independence.csv\n")

# ---------- 6. 共有 leading-edge 基因的谱系差异（复用第3条 pseudobulk） ----------
cat("\n=== 共有 leading-edge 基因的谱系差异 ===\n")
# 读第3条的 pseudobulk 结果
wilcox_res <- read.csv("results/tables/lineage_pseudobulk_wilcox.csv", stringsAsFactors=FALSE)
dir_cons <- read.csv("results/tables/lineage_direction_consistency.csv", stringsAsFactors=FALSE)

# 合并 phagosome + lysosome 的共有基因
shared_all <- unique(c(le_summary$phagosome$shared, le_summary$lysosome$shared))
cat("两物种晚期 LE 共有基因总计:", length(shared_all), "\n")

# 这些共有基因中，哪些在第3条的候选基因谱系比较里（8个候选基因 + 其他）
shared_lineage <- data.frame()
for (g in shared_all) {
  # 小鼠 symbol 首字母归一化匹配到候选基因
  g_norm <- g  # 已经是 symbol
  if (g_norm %in% dir_cons$gene) {
    row <- dir_cons[dir_cons$gene == g_norm, ]
    shared_lineage <- rbind(shared_lineage, data.frame(
      gene = g_norm,
      per_stage_direction = row$per_stage_direction,
      merged_lfc = row$merged_lfc,
      merged_direction = row$merged_direction
    ))
  }
}
cat("\n共有 LE 基因中可做谱系比较的（在8候选基因内）:\n")
if (nrow(shared_lineage) > 0) {
  print(shared_lineage, row.names=FALSE)
} else {
  cat("  （共有 LE 基因与8候选基因无重叠，谱系比较见第3条）\n")
}

# 更全面：对共有 LE 基因直接做 MDM vs MG 的 pseudobulk 比较（合并时间）
# 读 pseudobulk 数据
pb_data <- readRDS("results/lineage_pseudobulk_data.rds")
pb <- pb_data$pb; pb_meta <- pb_data$pb_meta; cpm <- pb_data$cpm

# 共有基因在 pseudobulk 中的谱系差异（合并 D1-D21，用 DESeq2 或简单中位比）
cat("\n共有 LE 基因的 MDM vs MG 表达（合并 D1-D21，pseudobulk 中位 CPM 比）:\n")
shared_expr <- data.frame()
for (g in shared_all) {
  if (!(g %in% rownames(cpm))) next
  sub_meta <- pb_meta[pb_meta$stage %in% c("D1","D2","D3","D10","D21"), ]
  mg_vals <- cpm[g, sub_meta$sample[sub_meta$lineage=="MG"]]
  mdm_vals <- cpm[g, sub_meta$sample[sub_meta$lineage=="MDM"]]
  shared_expr <- rbind(shared_expr, data.frame(
    gene = g,
    median_MG = median(mg_vals),
    median_MDM = median(mdm_vals),
    fold_MDM_MG = median(mdm_vals)/median(mg_vals),
    direction = ifelse(median(mdm_vals) > median(mg_vals), "MDM高", "MG高")
  ))
}
shared_expr <- shared_expr[order(shared_expr$fold_MDM_MG, decreasing=TRUE), ]
print(shared_expr, row.names=FALSE)
write.csv(shared_expr, "results/tables/leading_edge_shared_lineage.csv", row.names=FALSE)

# ---------- 7. 保存数据 ----------
saveRDS(list(rat_gsea=rat_gsea, mouse_gsea=mouse_gsea,
             le_summary=le_summary, indep_df=indep_df,
             shared_expr=shared_expr, rat_overlap=rat_overlap, mouse_overlap=mouse_overlap),
        "results/leading_edge_analysis.rds")
cat("\n数据已保存: results/leading_edge_analysis.rds\n")
cat("=== 第14步完成 ===\n")
