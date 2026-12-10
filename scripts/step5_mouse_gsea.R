# 第5步：小鼠队列 GSEA 富集验证（用小鼠版基因集）
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(fgsea))

# 读数据
expr <- read.csv("data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv", row.names=1, check.names=FALSE)
expr <- as.matrix(expr)
samples <- read.csv("data_raw/STTT_mouse_bulk/sci_bulkrna_samples.csv", row.names=1, check.names=FALSE)
colnames(samples) <- "time"
common <- intersect(rownames(samples), colnames(expr))
expr <- expr[, common]
samples <- samples[common, , drop=FALSE]

# 小鼠版基因集
gs_all <- read.delim("metadata/gene_sets.tsv", stringsAsFactors=FALSE, colClasses="character")
gs_mouse <- gs_all[gs_all$species=="mouse", ]
# 只保留表达矩阵里测到的基因
gs_mouse <- gs_mouse[gs_mouse$gene_symbol %in% rownames(expr), ]
gene_sets <- split(gs_mouse$gene_symbol, gs_mouse$module)
cat("=== 小鼠版基因集(可测基因) ===\n")
print(sapply(gene_sets, length))

# 设计矩阵 + limma
time_order <- c("uninjured","15min","1d","3d","7d","14d","28d","42d")
samples$time <- factor(samples$time, levels=time_order)
design <- model.matrix(~ 0 + time, data=samples)
colnames(design) <- make.names(levels(samples$time))
fit <- lmFit(expr, design); fit <- eBayes(fit)

tn_tp <- make.names(c("15min","1d","3d","7d","14d","28d","42d"))
contrasts <- paste0(tn_tp, "-", make.names("uninjured"))
cm <- makeContrasts(contrasts=contrasts, levels=design)
fit2 <- contrasts.fit(fit, cm); fit2 <- eBayes(fit2)

set.seed(42)

gsea_rows <- list()
orig_names <- c("15min","1d","3d","7d","14d","28d","42d")
for (i in seq_along(contrasts)) {
  tt <- topTable(fit2, coef=contrasts[i], number=Inf, sort.by="none")
  ranking <- tt$t
  names(ranking) <- rownames(tt)
  ranking <- ranking[!is.na(ranking)]
  ranking <- ranking[!duplicated(names(ranking))]
  
  gsea_res <- fgseaSimple(pathways=gene_sets, stats=ranking, nperm=10000, minSize=5, maxSize=500)
  gsea_res$contrast <- orig_names[i]
  gsea_rows[[i]] <- gsea_res[, c("pathway","pval","padj","ES","NES","nMoreExtreme","size","contrast")]
}
gsea_df <- do.call(rbind, gsea_rows)
write.csv(gsea_df, "results/tables/STTT_mouse_gsea_results.csv", row.names=FALSE)

cat("\n=== 小鼠 GSEA 结果（各时间点 × 各模块 NES）===\n")
for (tp in orig_names) {
  sub <- gsea_df[gsea_df$contrast==tp, c("pathway","NES","pval","padj")]
  cat("\n---", tp, "---\n")
  print(sub[order(-sub$NES), ])
}
