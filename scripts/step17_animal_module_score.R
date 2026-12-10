# 第17步：动物级模块分数验证晚期效应 + CAMERA 敏感性
# 目的：回应审稿人"晚期差异在动物间有多稳定"——把 GSEA 的群体富集落到动物级模块分数
# 方法：固定吞噬体/溶酶体基因集，对单基因表达 z 标准化后求每只动物模块分数（mean z-score）
#      大鼠用独立动物（24只）；小鼠因动物ID不可靠推断，退为样本级并标注
# 输出：results/tables/animal_module_scores.csv + 绘图数据
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(limma)
})

# ============ 1. 读取数据 ============
# 大鼠：gene_expr_rat.rds（14658基因 × 24样本，RMA log2，独立动物）
rat_expr <- readRDS("data_raw/GSE45006/gene_expr_rat.rds")
rat_meta <- read.csv("metadata/GSE45006_review.csv", stringsAsFactors = FALSE)
# 样本列名对齐：列名形如 GSM1095721_MF01_M3.CEL.gz，meta 的 sample_id 是 GSM1095721
col_gsm <- sub("_.*$", "", colnames(rat_expr))
rat_meta <- rat_meta[match(col_gsm, rat_meta$sample_id), ]
stopifnot(identical(col_gsm, rat_meta$sample_id))

# 小鼠：sci_bulkrna_expression.csv（基因符号 × 39样本）
mouse_expr <- as.matrix(read.csv("data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv",
                                 row.names = 1, check.names = FALSE))
mouse_meta <- read.csv("data_raw/STTT_mouse_bulk/sci_bulkrna_samples.csv", stringsAsFactors = FALSE)
# mouse_meta 第一列是样本名，第二列是 time
mouse_names <- mouse_meta[[1]]
mouse_time <- mouse_meta[[2]]
# 对齐表达矩阵列名与样本名
mouse_expr <- mouse_expr[, mouse_names, drop = FALSE]

# ============ 2. 基因集 ============
gs <- read.delim("metadata/gene_sets.tsv", stringsAsFactors = FALSE)
modules <- c("phagosome", "lysosome")
# 提取每个物种、每个模块的基因符号
get_set <- function(species, mod) {
  unique(gs$gene_symbol[gs$species == species & gs$module == mod])
}
gene_sets <- list()
for (sp in c("rat", "mouse")) {
  for (mod in modules) {
    gene_sets[[paste(sp, mod, sep = "_")]] <- get_set(sp, mod)
  }
}

# ============ 3. 模块分数计算（mean z-score per animal） ============
module_score <- function(expr, genes) {
  # expr: 基因×样本矩阵（log2）
  # 对每个基因跨样本 z 标准化后，取该基因集成员的均值
  genes <- intersect(genes, rownames(expr))
  if (length(genes) == 0) return(rep(NA, ncol(expr)))
  sub <- expr[genes, , drop = FALSE]
  # 基因 z 标准化（跨样本）
  z <- t(scale(t(sub)))
  colMeans(z, na.rm = TRUE)
}

# 大鼠动物级模块分数
rat_scores <- data.frame(
  sample_id = colnames(rat_expr),
  animal_id = rat_meta$biological_id,
  group = rat_meta$group,
  day = rat_meta$day,
  stringsAsFactors = FALSE
)
rat_scores$phagosome <- module_score(rat_expr, gene_sets$rat_phagosome)
rat_scores$lysosome  <- module_score(rat_expr, gene_sets$rat_lysosome)

# 小鼠样本级模块分数（动物ID不可靠，退样本级）
mouse_scores <- data.frame(
  sample_id = mouse_names,
  time = mouse_time,
  stringsAsFactors = FALSE
)
mouse_scores$phagosome <- module_score(mouse_expr, gene_sets$mouse_phagosome)
mouse_scores$lysosome  <- module_score(mouse_expr, gene_sets$mouse_lysosome)

# ============ 4. 效应量 + 95% CI（大鼠 D56 vs sham） ============
calc_effect <- function(scores, mod, treat_day, ctrl_group = "sham") {
  # treat 组：group=="SCI" & day==treat_day；ctrl：group==sham
  tr <- scores$group == "SCI" & scores$day == treat_day
  ct <- scores$group == ctrl_group
  x <- scores[[mod]][tr]
  y <- scores[[mod]][ct]
  if (length(x) < 2 || length(y) < 2) {
    return(c(n_treat = length(x), n_ctrl = length(y), mean_treat = NA, mean_ctrl = NA,
             diff = NA, se = NA, ci_low = NA, ci_high = NA, t = NA, p = NA))
  }
  m1 <- mean(x); m2 <- mean(y)
  s1 <- sd(x); s2 <- sd(y)
  n1 <- length(x); n2 <- length(y)
  # Welch t
  se <- sqrt(s1^2/n1 + s2^2/n2)
  df <- (s1^2/n1 + s2^2/n2)^2 / ((s1^2/n1)^2/(n1-1) + (s2^2/n2)^2/(n2-1))
  tstat <- (m1 - m2) / se
  p <- 2 * pt(-abs(tstat), df)
  ci <- (m1 - m2) + c(-1, 1) * qt(0.975, df) * se
  c(n_treat = n1, n_ctrl = n2, mean_treat = m1, mean_ctrl = m2,
    diff = m1 - m2, se = se, ci_low = ci[1], ci_high = ci[2], t = tstat, p = p)
}

rat_effect <- list()
for (mod in modules) {
  rat_effect[[mod]] <- calc_effect(rat_scores, mod, 56)
}

# 小鼠 D42 vs uninjured（样本级，同样标注）
mouse_scores$is_late <- mouse_scores$time == "42d"
mouse_scores$is_ctrl <- mouse_scores$time == "uninjured"
mouse_effect <- list()
for (mod in modules) {
  x <- mouse_scores[[mod]][mouse_scores$is_late]
  y <- mouse_scores[[mod]][mouse_scores$is_ctrl]
  if (length(x) >= 2 && length(y) >= 2) {
    m1 <- mean(x); m2 <- mean(y)
    s1 <- sd(x); s2 <- sd(y)
    n1 <- length(x); n2 <- length(y)
    se <- sqrt(s1^2/n1 + s2^2/n2)
    df <- (s1^2/n1 + s2^2/n2)^2 / ((s1^2/n1)^2/(n1-1) + (s2^2/n2)^2/(n2-1))
    tstat <- (m1 - m2) / se
    p <- 2 * pt(-abs(tstat), df)
    ci <- (m1 - m2) + c(-1, 1) * qt(0.975, df) * se
    mouse_effect[[mod]] <- c(n_treat = n1, n_ctrl = n2, diff = m1 - m2, se = se,
                             ci_low = ci[1], ci_high = ci[2], t = tstat, p = p)
  } else {
    mouse_effect[[mod]] <- c(n_treat = length(x), n_ctrl = length(y),
                             diff = NA, se = NA, ci_low = NA, ci_high = NA, t = NA, p = NA)
  }
}

# ============ 5. CAMERA 敏感性（基因间相关性） ============
# 大鼠：D56 vs sham，用 limma camera，索引按基因符号
camera_run <- function(expr, meta_vec, mod, species) {
  genes <- gene_sets[[paste(species, mod, sep = "_")]]
  genes <- intersect(genes, rownames(expr))
  # 设计：只保留 D56 和 sham 样本做两两比较
  idx <- meta_vec %in% c("SCI_D56", "sham")
  # 构造 design
  group <- ifelse(meta_vec == "SCI_D56", "late", "sham")
  design <- model.matrix(~ 0 + factor(group))
  colnames(design) <- c("late", "sham")
  contr <- makeContrasts(late - sham, levels = design)
  idx_set <- list()
  idx_set[[mod]] <- which(rownames(expr) %in% genes)
  res <- camera(expr, idx_set, design, contrast = contr, inter.gene.cor = 0.01)
  res
}

# 大鼠 camera
rat_group <- paste(rat_meta$group, rat_meta$day, sep = "_")
rat_group[rat_meta$group == "sham"] <- "sham"
# 用 D56 样本
rat_idx <- rat_group %in% c("SCI_56", "sham")
rat_sub <- rat_expr[, rat_idx]
rat_grp <- ifelse(rat_group[rat_idx] == "SCI_56", "late", "sham")
rat_design <- model.matrix(~ 0 + factor(rat_grp))
colnames(rat_design) <- c("late", "sham")
rat_contr <- makeContrasts(late - sham, levels = rat_design)
rat_idx_set <- list(
  phagosome = which(rownames(rat_sub) %in% gene_sets$rat_phagosome),
  lysosome  = which(rownames(rat_sub) %in% gene_sets$rat_lysosome)
)
rat_camera <- camera(rat_sub, rat_idx_set, rat_design, contrast = rat_contr, inter.gene.cor = 0.01)

# 小鼠 camera（D42 vs uninjured，样本级）
mouse_idx <- mouse_time %in% c("42d", "uninjured")
mouse_sub <- mouse_expr[, mouse_idx]
mouse_grp <- ifelse(mouse_time[mouse_idx] == "42d", "late", "sham")
mouse_design <- model.matrix(~ 0 + factor(mouse_grp))
colnames(mouse_design) <- c("late", "sham")
mouse_contr <- makeContrasts(late - sham, levels = mouse_design)
mouse_idx_set <- list(
  phagosome = which(rownames(mouse_sub) %in% gene_sets$mouse_phagosome),
  lysosome  = which(rownames(mouse_sub) %in% gene_sets$mouse_lysosome)
)
mouse_camera <- camera(mouse_sub, mouse_idx_set, mouse_design, contrast = mouse_contr, inter.gene.cor = 0.01)

# ============ 6. 保存结果 ============
dir.create("results/tables", showWarnings = FALSE)

# 动物级模块分数（长表）
rat_long <- data.frame(
  species = "rat", unit = "animal",
  sample_id = rep(rat_scores$sample_id, 2),
  animal_id = rep(rat_scores$animal_id, 2),
  group = rep(rat_scores$group, 2),
  day = rep(rat_scores$day, 2),
  module = rep(modules, each = nrow(rat_scores)),
  score = c(rat_scores$phagosome, rat_scores$lysosome),
  stringsAsFactors = FALSE
)
mouse_long <- data.frame(
  species = "mouse", unit = "sample",
  sample_id = rep(mouse_scores$sample_id, 2),
  animal_id = NA,
  group = ifelse(rep(mouse_scores$time, 2) == "uninjured", "uninjured", "SCI"),
  day = rep(mouse_scores$time, 2),
  module = rep(modules, each = nrow(mouse_scores)),
  score = c(mouse_scores$phagosome, mouse_scores$lysosome),
  stringsAsFactors = FALSE
)
scores_all <- rbind(rat_long, mouse_long)
write.csv(scores_all, "results/tables/animal_module_scores.csv", row.names = FALSE)

# 效应量汇总
effect_df <- data.frame(
  species = c("rat", "rat", "mouse", "mouse"),
  module = rep(modules, 2),
  stringsAsFactors = FALSE
)
effect_df$n_treat <- c(rat_effect$phagosome["n_treat"], rat_effect$lysosome["n_treat"],
                       mouse_effect$phagosome["n_treat"], mouse_effect$lysosome["n_treat"])
effect_df$n_ctrl <- c(rat_effect$phagosome["n_ctrl"], rat_effect$lysosome["n_ctrl"],
                      mouse_effect$phagosome["n_ctrl"], mouse_effect$lysosome["n_ctrl"])
effect_df$diff <- c(rat_effect$phagosome["diff"], rat_effect$lysosome["diff"],
                    mouse_effect$phagosome["diff"], mouse_effect$lysosome["diff"])
effect_df$ci_low <- c(rat_effect$phagosome["ci_low"], rat_effect$lysosome["ci_low"],
                      mouse_effect$phagosome["ci_low"], mouse_effect$lysosome["ci_low"])
effect_df$ci_high <- c(rat_effect$phagosome["ci_high"], rat_effect$lysosome["ci_high"],
                       mouse_effect$phagosome["ci_high"], mouse_effect$lysosome["ci_high"])
effect_df$p <- c(rat_effect$phagosome["p"], rat_effect$lysosome["p"],
                 mouse_effect$phagosome["p"], mouse_effect$lysosome["p"])
write.csv(effect_df, "results/tables/module_score_effect.csv", row.names = FALSE)

# CAMERA 结果
saveRDS(list(rat = rat_camera, mouse = mouse_camera),
        "results/tables/camera_sensitivity.rds")

# 打印关键结果
cat("\n========== 大鼠动物级模块分数效应量（D56 vs sham） ==========\n")
for (mod in modules) {
  e <- rat_effect[[mod]]
  cat(sprintf("%s: diff=%.3f (95%%CI %.3f ~ %.3f), t=%.2f, p=%.3g, n=%d/%d\n",
              mod, e["diff"], e["ci_low"], e["ci_high"], e["t"], e["p"],
              e["n_treat"], e["n_ctrl"]))
}
cat("\n========== 小鼠样本级模块分数效应量（D42 vs uninjured） ==========\n")
for (mod in modules) {
  e <- mouse_effect[[mod]]
  cat(sprintf("%s: diff=%.3f (95%%CI %.3f ~ %.3f), p=%.3g, n=%d/%d\n",
              mod, e["diff"], e["ci_low"], e["ci_high"], e["p"],
              e["n_treat"], e["n_ctrl"]))
}
cat("\n========== CAMERA 敏感性（基因间相关性校正） ==========\n")
cat("大鼠 D56 vs sham:\n")
print(rat_camera)
cat("\n小鼠 D42 vs uninjured:\n")
print(mouse_camera)

# CAMERA 结果导出 CSV
camera_csv <- rbind(
  data.frame(species = "rat", module = rownames(rat_camera), rat_camera, stringsAsFactors = FALSE),
  data.frame(species = "mouse", module = rownames(mouse_camera), mouse_camera, stringsAsFactors = FALSE)
)
write.csv(camera_csv, "results/tables/camera_sensitivity.csv", row.names = FALSE)

cat("\n分析1完成：animal_module_scores.csv + module_score_effect.csv + camera_sensitivity.rds\n")
