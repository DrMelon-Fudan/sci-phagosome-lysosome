# 统一共有基因分析（修复版）
# 修复内容：
#   1. 小鼠 D42 对比改为显式 "42d - uninjured"（原 step14/18 用无截距 coef="42d"，取的是组均值而非差值）
#   2. 映射改用 v2（559 对，含组合 module 标签），并按审稿人建议分"严格一对一"（经校订的双向唯一配对）与"扩展映射"两档
#   3. module 组合标签（"lysosome,phagosome" 等）按逗号拆分，含目标模块即纳入
#   4. Jaccard 背景：每通路分别定义两物种共同可测背景，两侧 leading edge 都限制到同一背景
# 输出：
#   results/tables/leading_edge_shared_v2.csv   （共有基因清单，含背景）
#   results/tables/leading_edge_jaccard_v2.csv   （Jaccard，主=严格一对一，敏感=扩展）
#   results/tables/direction_concordance_v2.csv  （方向一致性）
#   results/tables/dedup_reGSEA_v2.csv           （去重叠后重富集）
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(limma)
  library(fgsea)
})

set.seed(42)

# ============ 1. 读数据 ============
rat_fit <- readRDS("results/limma_fit.rds")$fit
mouse_expr <- as.matrix(read.csv("data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv",
                                 row.names = 1, check.names = FALSE))
mouse_samples <- read.csv("data_raw/STTT_mouse_bulk/sci_bulkrna_samples.csv",
                          row.names = 1, check.names = FALSE)
colnames(mouse_samples) <- "time"
common <- intersect(rownames(mouse_samples), colnames(mouse_expr))
mouse_expr <- mouse_expr[, common]; mouse_samples <- mouse_samples[common, , drop = FALSE]

gs_all <- read.delim("metadata/gene_sets.tsv", stringsAsFactors = FALSE, colClasses = "character")
gs_rat <- gs_all[gs_all$species == "rat", ]
gs_mouse <- gs_all[gs_all$species == "mouse", ]
rat_sets <- split(gs_rat$gene_symbol, gs_rat$module)
mouse_sets <- split(gs_mouse$gene_symbol, gs_mouse$module)

# 版本化 Ensembl 正交映射完整表（559 对，含 orthology_type / module 组合标签）
orth <- read.delim("metadata/ortholog/rat_mouse_ensembl_ortholog_map_final.tsv",
                   stringsAsFactors = FALSE, colClasses = "character")

# ============ 2. 构建映射两档 ============
# 严格一对一 = "经校订的双向唯一配对"：
#   按 Ensembl orthology_type 定义 = ortholog_one2one 或 symbol_corrected
#   （symbol_corrected 为 Ensembl 基因树错配后人工按 symbol 纠正的真一对一，
#     如 Ctsl->Ctsl、Dctn3->Dctn3；二者共同构成"Ensembl 标记的一对一同源"）
# 额外要求 大鼠侧 与 小鼠侧 双方向均唯一：
#   - 小鼠侧唯一：避免 leading-edge 投影时同一 mouse 基因被多个 rat 基因映射导致重复计数
#     （剔除 Potef-ps1->Actg1 假基因误配、Dctn3l1->Dctn3 错配两条冗余）
#   - 大鼠侧唯一：防止将来更换映射表时引入"同一 rat 基因被多 mouse 基因映射"的重复配对
#     （当前数据中 strict 子集大鼠侧已唯一，该校验为稳健性保障，不改变 532 对结果）
orth_one2one <- orth[orth$orthology_type %in% c("ortholog_one2one", "symbol_corrected"), ]
mouse_counts <- table(orth_one2one$mouse_symbol)
orth_strict <- orth_one2one[mouse_counts[orth_one2one$mouse_symbol] == 1, ]
rat_counts <- table(orth_strict$rat_symbol)
n_before_rat <- nrow(orth_strict)
orth_strict <- orth_strict[rat_counts[orth_strict$rat_symbol] == 1, ]
cat(sprintf("Ensembl 完整映射: %d | 严格一对一(Ensembl one2one+corrected, 双向唯一): %d\n",
            nrow(orth), nrow(orth_strict)))
cat(sprintf("  -> 小鼠侧唯一: %d 对；再施加大鼠侧唯一: %d 对（剔除 %d 对大鼠侧重复）\n",
            n_before_rat, nrow(orth_strict), n_before_rat - nrow(orth_strict)))

# module 匹配：组合标签按逗号拆分
has_module <- function(modstr, target) {
  target %in% strsplit(modstr, ",", fixed = TRUE)[[1]]
}

# ============ 3. 正确的 D42 - uninjured 排名 ============
# 大鼠 d56-sham
tt <- topTable(rat_fit, coef = "d56-sham", number = Inf, sort.by = "none")
rat_ranking <- tt$t; names(rat_ranking) <- rownames(tt)
rat_ranking <- rat_ranking[!is.na(rat_ranking)]
rat_ranking <- rat_ranking[!duplicated(names(rat_ranking))]
rat_fc_vec <- tt$logFC; names(rat_fc_vec) <- rownames(tt)

# 小鼠 42d - uninjured（显式对照，复用 step5_mouse_de 的写法）
time_order <- c("uninjured", "15min", "1d", "3d", "7d", "14d", "28d", "42d")
mouse_samples$time <- factor(mouse_samples$time, levels = time_order)
design <- model.matrix(~ 0 + time, data = mouse_samples)
colnames(design) <- make.names(levels(mouse_samples$time))
mfit <- lmFit(mouse_expr, design); mfit <- eBayes(mfit)
cm <- makeContrasts("X42d-uninjured", levels = design)  # make.names("42d") == "X42d"
mfit2 <- contrasts.fit(mfit, cm); mfit2 <- eBayes(mfit2)
tt_m <- topTable(mfit2, coef = 1, number = Inf, sort.by = "none")
mouse_ranking <- tt_m$t; names(mouse_ranking) <- rownames(tt_m)
mouse_ranking <- mouse_ranking[!is.na(mouse_ranking)]
mouse_ranking <- mouse_ranking[!duplicated(names(mouse_ranking))]
mouse_fc_vec <- tt_m$logFC; names(mouse_fc_vec) <- rownames(tt_m)

cat(sprintf("大鼠可测基因: %d | 小鼠可测基因: %d\n",
            length(rat_ranking), length(mouse_ranking)))

# ============ 4. 两物种晚期 GSEA ============
rat_gsea <- fgseaSimple(pathways = rat_sets, stats = rat_ranking, nperm = 10000,
                        minSize = 5, maxSize = 500)
mouse_gsea <- fgseaSimple(pathways = mouse_sets, stats = mouse_ranking, nperm = 10000,
                          minSize = 5, maxSize = 500)

extract_le <- function(gsea_res, pathway_name) {
  row <- gsea_res[gsea_res$pathway == pathway_name, ]
  if (nrow(row) == 0) return(character(0))
  row$leadingEdge[[1]]
}

# ============ 5. 共有基因 + Jaccard（两档映射 × 背景限制） ============
cat("\n========== 共有基因 + Jaccard ==========\n")
jaccard_rows <- list()
shared_rows <- list()

for (mapname in c("strict", "extended")) {
  map <- if (mapname == "strict") orth_strict else orth
  for (mod in c("phagosome", "lysosome")) {
    # 该模块的映射子集（组合标签拆分）
    map_mod <- map[sapply(map$module, has_module, target = mod), ]

    # 两物种共同可测背景：该模块内、两物种均可测的同源对
    bg <- map_mod[map_mod$rat_symbol %in% names(rat_ranking) &
                    map_mod$mouse_symbol %in% names(mouse_ranking), ]
    bg_rat <- unique(bg$rat_symbol)
    bg_mouse <- unique(bg$mouse_symbol)

    rat_le <- extract_le(rat_gsea, mod)
    mouse_le <- extract_le(mouse_gsea, mod)

    # 背景限制：leading edge 只保留落在共同可测背景内的基因
    rat_le_bg <- intersect(rat_le, bg_rat)
    mouse_le_bg <- intersect(mouse_le, bg_mouse)

    # 大鼠 LE -> 小鼠同源（从共同可测背景 bg 投影，而非更宽的 map_mod，
    #   以保证投影只落在"两物种共同可测"的同源对上）
    rat_le_to_mouse <- unique(bg$mouse_symbol[bg$rat_symbol %in% rat_le_bg])
    shared <- intersect(rat_le_to_mouse, mouse_le_bg)
    union_set <- union(rat_le_to_mouse, mouse_le_bg)
    jaccard <- if (length(union_set) > 0) length(shared) / length(union_set) else 0

    jaccard_rows[[paste(mapname, mod, sep = "_")]] <- data.frame(
      map = mapname, module = mod,
      n_rat_le = length(rat_le), n_mouse_le = length(mouse_le),
      n_rat_le_bg = length(rat_le_bg), n_mouse_le_bg = length(mouse_le_bg),
      n_rat_le_mapped = length(rat_le_to_mouse),
      n_shared = length(shared), jaccard = jaccard,
      bg_size = nrow(bg),
      stringsAsFactors = FALSE
    )
    if (mapname == "strict") {
      shared_rows[[mod]] <- data.frame(
        module = mod,
        shared_orthologs = paste(sort(shared), collapse = ";"),
        n_shared = length(shared),
        stringsAsFactors = FALSE
      )
    }
    cat(sprintf("[%s/%s] 背景=%d, 大鼠LE=%d->背景%d, 小鼠LE=%d->背景%d, 共有=%d, Jaccard=%.3f\n",
                mapname, mod, nrow(bg), length(rat_le), length(rat_le_bg),
                length(mouse_le), length(mouse_le_bg), length(shared), jaccard))
  }
}
jaccard_df <- do.call(rbind, jaccard_rows)
shared_df <- do.call(rbind, shared_rows)

# ============ 6. 方向一致性（严格一对一，可测背景） ============
cat("\n========== 方向一致性（严格一对一，可测背景） ==========\n")
dir_rows <- list()
for (mod in c("phagosome", "lysosome", "inflammation")) {
  map_mod <- orth_strict[sapply(orth_strict$module, has_module, target = mod), ]
  bg <- map_mod[map_mod$rat_symbol %in% names(rat_ranking) &
                  map_mod$mouse_symbol %in% names(mouse_ranking), ]
  # 去重（严格一对一已保证唯一，但保险起见）
  bg <- bg[!duplicated(bg$rat_symbol) & !duplicated(bg$mouse_symbol), ]
  r_fc <- rat_fc_vec[bg$rat_symbol]
  m_fc <- mouse_fc_vec[bg$mouse_symbol]
  both <- !is.na(r_fc) & !is.na(m_fc)
  n <- sum(both)
  if (n == 0) next
  same <- sum(sign(r_fc[both]) == sign(m_fc[both]))
  dir_rows[[mod]] <- data.frame(
    module = mod, n = n, concordant = same,
    concord_rate = same / n, stringsAsFactors = FALSE
  )
  cat(sprintf("%s: n=%d, 同向=%d, 一致率=%.1f%%\n", mod, n, same, same / n * 100))
}
dir_df <- do.call(rbind, dir_rows)

# ============ 7. 去重叠后重富集 ============
cat("\n========== 去重叠后重富集 ==========\n")
# 固有重叠基因（两模块基因集共有）
overlap_rat <- intersect(rat_sets[["phagosome"]], rat_sets[["lysosome"]])
overlap_mouse <- intersect(mouse_sets[["phagosome"]], mouse_sets[["lysosome"]])
cat(sprintf("固有重叠基因：大鼠 %d 个、小鼠 %d 个\n",
            length(overlap_rat), length(overlap_mouse)))

dedup_rows <- list()
for (sp in c("rat", "mouse")) {
  sets <- if (sp == "rat") rat_sets else mouse_sets
  ranking <- if (sp == "rat") rat_ranking else mouse_ranking
  overlap <- if (sp == "rat") overlap_rat else overlap_mouse
  # 一次运行同时传入两个去重基因集，使 padj 为两个基因集共同 BH 校正
  dedup_phago <- setdiff(sets[["phagosome"]], overlap)
  dedup_lyso <- setdiff(sets[["lysosome"]], overlap)
  gs_list <- list(phagosome_unique = dedup_phago, lysosome_unique = dedup_lyso)
  res <- fgseaSimple(pathways = gs_list, stats = ranking, nperm = 10000,
                     minSize = 5, maxSize = 500)
  for (mod in c("phagosome", "lysosome")) {
    pname <- paste0(mod, "_unique")
    row <- res[res$pathway == pname, ]
    n_genes <- if (mod == "phagosome") length(dedup_phago) else length(dedup_lyso)
    if (nrow(row) == 0) {
      dedup_rows[[paste(sp, mod, sep = "_")]] <- data.frame(
        species = sp, pathway = pname, n_genes = n_genes,
        pval = NA, padj = NA, NES = NA, stringsAsFactors = FALSE)
    } else {
      dedup_rows[[paste(sp, mod, sep = "_")]] <- data.frame(
        species = sp, pathway = pname, n_genes = n_genes,
        pval = row$pval[1], padj = row$padj[1], NES = row$NES[1],
        stringsAsFactors = FALSE)
    }
    cat(sprintf("[%s/%s] 去重后 %d 基因, NES=%.3f, pval=%.3g, padj=%.3g\n",
                sp, mod, n_genes,
                if (nrow(row)) row$NES[1] else NA,
                if (nrow(row)) row$pval[1] else NA,
                if (nrow(row)) row$padj[1] else NA))
  }
}
dedup_df <- do.call(rbind, dedup_rows)

# ============ 8. 保存 ============
write.csv(jaccard_df, "results/tables/leading_edge_jaccard_v2.csv", row.names = FALSE)
write.csv(shared_df, "results/tables/leading_edge_shared_v2.csv", row.names = FALSE)
write.csv(dir_df, "results/tables/direction_concordance_v2.csv", row.names = FALSE)
write.csv(dedup_df, "results/tables/dedup_reGSEA_v2.csv", row.names = FALSE)

cat("\n========== 汇总 ==========\n")
cat("共有基因（严格一对一）：\n")
for (mod in c("phagosome", "lysosome")) {
  r <- shared_df[shared_df$module == mod, ]
  cat(sprintf("  %s: %d 个\n", mod, r$n_shared))
}
cat("\n全部输出已保存。\n")
