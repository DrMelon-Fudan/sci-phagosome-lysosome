# 重算跨物种 5 时间点配对方向一致性（用 Ensembl 严格一对一映射）
# 修复：旧脚本用 rat_mouse_symbol_map.tsv（530对旧映射），此处改用 Ensembl one2one+corrected（双向唯一，532对 = 520 one2one + 12 symbol_corrected）
# 输出：results/tables/cross_species_concordance_v2.csv
.libPaths(c("~/R/library", .libPaths()))

# Ensembl 版本化正交映射完整表 + 严格一对一（与 step21 同一定义：经校订的双向唯一配对）
orth <- read.delim("metadata/ortholog/rat_mouse_ensembl_ortholog_map_final.tsv",
                   stringsAsFactors = FALSE, colClasses = "character")
orth_one2one <- orth[orth$orthology_type %in% c("ortholog_one2one", "symbol_corrected"), ]
mouse_counts <- table(orth_one2one$mouse_symbol)
orth_strict <- orth_one2one[mouse_counts[orth_one2one$mouse_symbol] == 1, ]
rat_counts <- table(orth_strict$rat_symbol)
orth_strict <- orth_strict[rat_counts[orth_strict$rat_symbol] == 1, ]
cat(sprintf("Ensembl 映射: %d | 严格一对一(双向唯一): %d\n", nrow(orth), nrow(orth_strict)))

rat_de <- read.csv("results/tables/limma_de_results.csv", stringsAsFactors = FALSE)
mouse_de <- read.csv("results/tables/STTT_mouse_de_results.csv", stringsAsFactors = FALSE)

align <- data.frame(
  rat = c("d1-sham","d3-sham","d7-sham","d14-sham","d56-sham"),
  mouse = c("1d-uninjured","3d-uninjured","7d-uninjured","14d-uninjured","42d-uninjured"),
  label = c("1d","3d","7d","14d","56d-42d"),
  stringsAsFactors = FALSE
)

rat_fc <- list(); mouse_fc <- list()
for (i in 1:nrow(align)) {
  r <- rat_de[rat_de$contrast == align$rat[i], c("gene","log2FC")]
  m <- mouse_de[mouse_de$contrast == align$mouse[i], c("gene","log2FC")]
  rat_fc[[align$label[i]]] <- setNames(r$log2FC, r$gene)
  mouse_fc[[align$label[i]]] <- setNames(m$log2FC, m$gene)
}

cat("\n=== 跨队列方向一致性（v2 严格一对一） ===\n\n")
summary_rows <- list()
for (tp in align$label) {
  rf <- rat_fc[[tp]]; mf <- mouse_fc[[tp]]
  pairs <- data.frame(rat_gene = orth_strict$rat_symbol,
                      mouse_gene = orth_strict$mouse_symbol,
                      stringsAsFactors = FALSE)
  pairs$rat_fc <- rf[pairs$rat_gene]
  pairs$mouse_fc <- mf[pairs$mouse_gene]
  pairs <- pairs[!is.na(pairs$rat_fc) & !is.na(pairs$mouse_fc), ]
  same_dir <- sum(sign(pairs$rat_fc) == sign(pairs$mouse_fc))
  total <- nrow(pairs)
  concordance <- same_dir / total
  corr <- cor(pairs$rat_fc, pairs$mouse_fc, method = "pearson")
  summary_rows[[tp]] <- data.frame(
    timepoint = tp, n_genes = total, concordance = concordance,
    pearson = corr, stringsAsFactors = FALSE)
  cat(sprintf("%-8s: %d 同源基因, 方向一致率 %.1f%%, Pearson r=%.3f\n",
              tp, total, concordance * 100, corr))
}
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, "results/tables/cross_species_concordance_v2.csv", row.names = FALSE)

# 保存配对数据供 Fig2C 复用
saveRDS(list(rat_fc = rat_fc, mouse_fc = mouse_fc, orth = orth_strict, align = align),
        "results/cross_species_data_v2.rds")
cat("\n已保存 cross_species_concordance_v2.csv + cross_species_data_v2.rds\n")
