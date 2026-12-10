# 第4步：全基因预排序 GSEA（各时间点 vs sham）
.libPaths(c("~/R/library", .libPaths()))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(fgsea))

gene_expr <- readRDS("data_raw/GSE45006/gene_expr_rat.rds")
meta <- read.csv("metadata/GSE45006_review.csv", stringsAsFactors=FALSE)
gs_all <- read.delim("metadata/gene_sets.tsv", stringsAsFactors=FALSE, colClasses="character")
gs_rat <- gs_all[gs_all$species=="rat", ]
gene_sets <- split(gs_rat$gene_symbol, gs_rat$module)

meta$group_factor <- factor(meta$day, levels=c(0,1,3,7,14,56))
design <- model.matrix(~ 0 + group_factor, data=meta)
colnames(design) <- c("sham","d1","d3","d7","d14","d56")
fit <- lmFit(gene_expr, design); fit <- eBayes(fit)
contrasts <- c("d1-sham","d3-sham","d7-sham","d14-sham","d56-sham")
cm <- makeContrasts(contrasts=contrasts, levels=design)
fit2 <- contrasts.fit(fit, cm); fit2 <- eBayes(fit2)

set.seed(42)  # GSEA 置换种子（可复现）

gsea_rows <- list()
for (ct in contrasts) {
  tt <- topTable(fit2, coef=ct, number=Inf, sort.by="none")
  ranking <- tt$t
  names(ranking) <- rownames(tt)
  ranking <- ranking[!is.na(ranking)]
  ranking <- ranking[!duplicated(names(ranking))]
  
  gsea_res <- fgseaSimple(pathways=gene_sets, stats=ranking, nperm=10000, minSize=5, maxSize=500)
  # 只提取标量列，去掉 leadingEdge 等 list 列
  gsea_res$contrast <- ct
  gsea_rows[[ct]] <- gsea_res[, c("pathway","pval","padj","ES","NES","nMoreExtreme","size","contrast")]
}

gsea_df <- do.call(rbind, gsea_rows)
write.csv(gsea_df, "results/tables/gsea_results.csv", row.names=FALSE)

cat("=== GSEA 结果（各时间点 × 各模块 NES）===\n")
for (ct in contrasts) {
  sub <- gsea_df[gsea_df$contrast==ct, c("pathway","NES","pval","padj")]
  cat("\n---", ct, "---\n")
  print(sub[order(-sub$NES), ])
}
