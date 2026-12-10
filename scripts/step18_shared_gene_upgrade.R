# ⚠️ DEPRECATED：本脚本已被 step21_unified_shared_gene_analysis.R 取代。
#   本脚本存在两个缺陷：(1) 小鼠 D42 用无截距 coef="42d" 直接取系数（=D42 组均值，非 D42−uninjured）；
#   (2) 用旧映射 rat_mouse_symbol_map.tsv（530 对）。请使用 step21（正确显式对照 + Ensembl one2one 映射）。
# 第18步：共有 leading-edge 基因的可核对升级（Jaccard + 背景校正方向一致性）
# 目的：回应审稿人"跨物种共有究竟建立在什么基因背景上"
# 1. Jaccard 指数：两物种 leading-edge 交集 / 并集
# 2. 背景（可测一对一同源）校正：只统计两物种都可检测的同源基因背景下的重叠
# 3. 方向一致性敏感性：在相同可测背景上，两物种晚期富集方向是否一致
# 注：版本化 Ensembl 一对一同源映射（有稳定 ID 版本号）需额外数据源，暂缓（见说明）
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(limma)
  library(fgsea)
})

# ---------- 1. 读数据（复用 step14 的输入） ----------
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

# 同源映射（symbol 匹配，非版本化稳定 ID）
orth <- read.delim("metadata/ortholog/rat_mouse_symbol_map.tsv", stringsAsFactors = FALSE)

# ---------- 2. 重跑两物种晚期 GSEA（与 step14 一致） ----------
tt <- topTable(rat_fit, coef = "d56-sham", number = Inf, sort.by = "none")
rat_ranking <- tt$t; names(rat_ranking) <- rownames(tt)
rat_ranking <- rat_ranking[!is.na(rat_ranking)]
rat_ranking <- rat_ranking[!duplicated(names(rat_ranking))]
set.seed(42)
rat_gsea <- fgseaSimple(pathways = rat_sets, stats = rat_ranking, nperm = 10000,
                        minSize = 5, maxSize = 500)

time_order <- c("uninjured", "15min", "1d", "3d", "7d", "14d", "28d", "42d")
mouse_samples$time <- factor(mouse_samples$time, levels = time_order)
design <- model.matrix(~ 0 + time, data = mouse_samples)
colnames(design) <- make.names(levels(mouse_samples$time))
mfit <- lmFit(mouse_expr, design); mfit <- eBayes(mfit)
tt_m <- topTable(mfit, coef = make.names("42d"), number = Inf, sort.by = "none")
mouse_ranking <- tt_m$t; names(mouse_ranking) <- rownames(tt_m)
mouse_ranking <- mouse_ranking[!is.na(mouse_ranking)]
mouse_ranking <- mouse_ranking[!duplicated(names(mouse_ranking))]
set.seed(42)
mouse_gsea <- fgseaSimple(pathways = mouse_sets, stats = mouse_ranking, nperm = 10000,
                          minSize = 5, maxSize = 500)

extract_le <- function(gsea_res, pathway_name) {
  row <- gsea_res[gsea_res$pathway == pathway_name, ]
  if (nrow(row) == 0) return(character(0))
  row$leadingEdge[[1]]
}

# ---------- 3. Jaccard 指数 + 背景校正 ----------
cat("========== 共有基因升级（Jaccard + 背景校正） ==========\n\n")

# 可测背景：两物种都可检测（在表达矩阵/排名中）的同源基因
rat_measurable <- names(rat_ranking)          # 大鼠可测基因（有 t 值）
mouse_measurable <- names(mouse_ranking)      # 小鼠可测基因
# 一对一同源、且两物种都可测
measurable_orth <- orth[orth$rat_symbol %in% rat_measurable &
                          orth$mouse_symbol %in% mouse_measurable, ]
cat(sprintf("一对一同源映射总数: %d\n", nrow(orth)))
cat(sprintf("两物种均可测的一对一同源背景: %d 对\n", nrow(measurable_orth)))

result <- list()
for (mod in c("phagosome", "lysosome")) {
  rat_le <- extract_le(rat_gsea, mod)
  mouse_le <- extract_le(mouse_gsea, mod)

  # 大鼠 LE -> 小鼠同源
  rat_le_mouse <- unique(orth$mouse_symbol[orth$rat_symbol %in% rat_le])
  # 共有（symbol 匹配口径）
  shared <- intersect(rat_le_mouse, mouse_le)

  # Jaccard 指数（在大鼠 LE 的小鼠同源投影 vs 小鼠 LE 之间）
  union_set <- union(rat_le_mouse, mouse_le)
  jaccard <- length(shared) / length(union_set)

  # 背景校正：限制在"可测一对一同源"背景下
  # 该模块的 rat 基因集投影到小鼠同源，且小鼠侧可测
  mod_rat_mouse <- unique(orth$mouse_symbol[orth$rat_symbol %in% rat_sets[[mod]]])
  mod_measurable <- intersect(mod_rat_mouse, mouse_measurable)
  # 在可测背景下的共有
  shared_measurable <- intersect(rat_le_mouse, mouse_le)  # 本身已可测（在 LE 里）
  # 背景大小
  bg_size <- length(mod_measurable)

  result[[mod]] <- list(
    n_rat_le = length(rat_le),
    n_mouse_le = length(mouse_le),
    n_rat_le_mapped = length(rat_le_mouse),
    n_shared = length(shared),
    jaccard = jaccard,
    bg_measurable = bg_size,
    union = union_set
  )

  cat(sprintf("\n--- %s ---\n", mod))
  cat(sprintf("  大鼠 LE: %d | 小鼠 LE: %d\n", length(rat_le), length(mouse_le)))
  cat(sprintf("  大鼠 LE 可映射到小鼠同源: %d\n", length(rat_le_mouse)))
  cat(sprintf("  共有: %d\n", length(shared)))
  cat(sprintf("  Jaccard 指数: %.3f\n", jaccard))
  cat(sprintf("  可测一对一同源背景大小: %d\n", bg_size))
}

# ---------- 4. 方向一致性敏感性（相同可测背景） ----------
# 在可测一对一同源背景下，比较两物种晚期 log2FC 方向
cat("\n========== 方向一致性敏感性（可测背景） ==========\n\n")

rat_fc <- topTable(rat_fit, coef = "d56-sham", number = Inf, sort.by = "none")
rat_fc_vec <- rat_fc$logFC; names(rat_fc_vec) <- rownames(rat_fc)
mouse_fc <- topTable(mfit, coef = make.names("42d"), number = Inf, sort.by = "none")
mouse_fc_vec <- mouse_fc$logFC; names(mouse_fc_vec) <- rownames(mouse_fc)

dir_result <- list()
for (mod in c("phagosome", "lysosome", "inflammation")) {
  # 该模块在可测背景下的一对一同源
  mod_orth <- measurable_orth[measurable_orth$module == mod, ]
  if (nrow(mod_orth) == 0) {
    # module 列可能不存在，用映射重建
    mod_orth <- measurable_orth[
      measurable_orth$rat_symbol %in% rat_sets[[mod]], ]
  }
  rat_fc_mod <- rat_fc_vec[mod_orth$rat_symbol]
  mouse_fc_mod <- mouse_fc_vec[mod_orth$mouse_symbol]
  both <- !is.na(rat_fc_mod) & !is.na(mouse_fc_mod)
  n <- sum(both)
  if (n == 0) next
  same_dir <- sum(sign(rat_fc_mod[both]) == sign(mouse_fc_mod[both]))
  concord <- same_dir / n
  dir_result[[mod]] <- c(n = n, concordant = same_dir, concord_rate = concord)
  cat(sprintf("%s: n=%d, 同向=%d, 方向一致率=%.1f%%\n",
              mod, n, same_dir, concord * 100))
}

# ---------- 5. 保存 ----------
dir.create("results/tables", showWarnings = FALSE)

jaccard_df <- data.frame(
  module = c("phagosome", "lysosome"),
  n_rat_le = sapply(result, function(x) x$n_rat_le),
  n_mouse_le = sapply(result, function(x) x$n_mouse_le),
  n_rat_le_mapped = sapply(result, function(x) x$n_rat_le_mapped),
  n_shared = sapply(result, function(x) x$n_shared),
  jaccard = sapply(result, function(x) x$jaccard),
  bg_measurable = sapply(result, function(x) x$bg_measurable),
  stringsAsFactors = FALSE
)
write.csv(jaccard_df, "results/tables/leading_edge_jaccard.csv", row.names = FALSE)

if (length(dir_result) > 0) {
  dir_df <- data.frame(
    module = names(dir_result),
    n = sapply(dir_result, function(x) x["n"]),
    concordant = sapply(dir_result, function(x) x["concordant"]),
    concord_rate = sapply(dir_result, function(x) x["concord_rate"]),
    stringsAsFactors = FALSE
  )
  write.csv(dir_df, "results/tables/direction_concordance_measurable_bg.csv", row.names = FALSE)
}

cat("\n分析2完成：leading_edge_jaccard.csv + direction_concordance_measurable_bg.csv\n")
