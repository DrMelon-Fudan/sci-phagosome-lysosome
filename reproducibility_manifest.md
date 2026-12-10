# 结果生成链归档（Reproducibility Manifest）

> 本文件归档全文结果的可追溯生成链：样本清单、输入文件版本、FACS 门控对应表、分析环境锁定。用于审稿核查与复现。

生成日期：2026-12-07

---

## 1. 数据集与样本清单

### 1.1 发现队列 — GSE45006（大鼠 bulk 微阵列，24 样本）

| 项目 | 内容 |
|------|------|
| GEO 编号 | GSE45006 |
| 平台 | GPL1355（Affymetrix Rat Genome 230 2.0），31,099 探针 |
| 物种/品系 | Rattus norvegicus，Wistar（雌性） |
| 损伤模型 | T7 Walsh 夹 35 g 撞击压缩，1 min |
| 组织 | 脊髓 T7 损伤中心 |
| 分组 | 6 组 × 4 只（sham / d1 / d3 / d7 / d14 / d56） |
| 作者归一化 | GCRMA（Affymetrix na32 注释） |
| **本研究预处理** | **从原始 CEL 重跑 RMA**（区别于作者 GCRMA，保证可复现） |
| 原始文献 | Chamankhah 等；24 只独立动物，无技术重复/混样 |

样本分组（biological_id → 组）：
- sham（n=4）：MF05_M12、MF06_M13、MF07_M15、MF08_M16
- d1（n=4）：MF17_M28、MF18_M29、MF19_M30、MF20_M31
- d3（n=4）：MF21_M32、MF22_M34、MF23_M35、MF24_M36
- d7（n=4）：MF13_M23、MF14_M24、MF15_M25、MF16_M26
- d14（n=4）：MF09_M17、MF10_M18、**MF11_M19**、MF12_M20（MF11_M19 为离群样本，见敏感性对照）
- d56（n=4）：MF01_M3、MF02_M4、MF03_M5、MF04_M6

### 1.2 验证队列 — STTT 小鼠 bulk RNA-seq（figshare DOI 10.6084/m9.figshare.17702045.v2）

| 项目 | 内容 |
|------|------|
| 数据文件 | `data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv`（+ `sci_bulkrna_samples.csv`） |
| 物种 | Mus musculus |
| 时间标签分布 | uninjured（6）、15min（3）、1d（3）、3d（6）、7d（6）、14d（5）、28d（6）、42d（4） |

> 注：STTT 样本列表含 `jerry.*` 与 `normal.*` 前缀样本，其中 `uninjured` 与 `normal` 为对照。本研究使用的有效时间点为 1d/3d/7d/14d/28d/42d 与对照。

### 1.3 单细胞队列 — GSE159638（小鼠 scRNA-seq，30,958 细胞 / 25 混样）

| 项目 | 内容 |
|------|------|
| GEO 编号 | GSE159638 |
| 平台 | 10x Genomics（Cell Ranger 3.1.0，mm10） |
| 模型 | Cx3cr1-CreERT2 × tdTomato 命运图谱 |
| 文献 | Hamel 等，2023（PMID 37636454） |
| 谱系口径 | Fate_Map 1/3 = RFP⁺/YFP⁺ 驻留小胶质；Fate_Map 2 = RFP⁻/YFP⁺ 浸润髓系 |
| 细胞数 | 30,958（FACS 富集，来自病灶中心） |
| 时间点 | Ctrl / D1 / D2 / D3 / D10 / D21（**共 6 时间点，含 D2**） |
| 混样单位 | sampleID 1–25（25 个 FACS 混样，每个单谱系 + 单时间点） |

### 1.4 空间转录组 — GSE234774（Visium，33,941 spot / 3 捕获区 / 36 切片）

| 项目 | 内容 |
|------|------|
| 数据 | `data_raw/GSE234774/` |
| 结构 | 3 捕获区（capture area）× 3 时间组（未损伤 / 7d / 2mo）× 4 区域 = 36 切片 |
| spot 数 | 33,941 |
| 层级 | meta 的 `slide` 字段（078/105/106）= **玻片/捕获区物理标签**（非动物 ID）；`replicate`（1/2/3）与 slide 逐一对应，亦为玻片级编号；`spot` = 区域（A/B/C/D）；`id` = 切片标识 |
| 关键限制 | 每张玻片同时承载 uninjured/7d/2mo 三种时间组切片，原始元数据**无独立动物 ID 字段**，故不作动物级推断，仅作切片级描述性报告 |

---

## 2. 输入文件版本与哈希

| 文件 | 用途 | 说明 |
|------|------|------|
| `data_raw/GSE45006/CEL/*.CEL.gz` | 大鼠原始表达 | 24 个 CEL，重跑 RMA 输入 |
| `data_raw/GSE45006/expr_rma.csv` / `gene_expr_rat.rds` | 大鼠 RMA 归一化 | 本研究预处理产物 |
| `data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv` | 小鼠表达矩阵 | 作者提供 |
| `data_raw/GSE159638/raw_counts.txt.gz` | **GEO 附带计数子集（非完整矩阵）** | 仅 62 基因 × 30,958 细胞，为 GEO 上传的示例/子集文件，**未用于正文任何分析** |
| `data_raw/GSE159638/norm_counts.txt.gz` | GEO 附带归一化计数 | 作者提供（同样为子集，未用于正文） |
| `data_raw/GSE159638/GSE159638_RAW.tar` | **完整计数矩阵归档** | 解压得到 `raw_samples/` 下 25 个样本的 `*_raw_gene_counts_matrix.txt.gz`，每个 22,439 基因，为单细胞分析的**实际输入** |
| `data_raw/GSE159638/raw_samples/*_raw_gene_counts_matrix.txt.gz` | 各样本原始 UMI 计数 | 25 个文件 × 22,439 基因，cbind 合并为完整矩阵 |
| `data_raw/GSE159638/cell_annotations.csv.gz` | 单细胞注释 | sampleID/SLX/Cluster/Cell_Type/Fate_Map/Sex/SCI_Stage |
| `metadata/gene_sets.tsv` | 基因集 | Phagosome/Lysosome/TNF 及炎症参照 |
| `metadata/ortholog/rat_mouse_ensembl_ortholog_map_final.tsv` | 版本化 Ensembl ID 正交映射（**现行主映射**） | 559 对（one2one 523 + one2many symbol 匹配 23 + symbol_corrected 13；含版本化稳定 ID、orthology 类型、mapping_quality、GRCr8/GRCm39 assembly 版本） |
| `metadata/ortholog/rat_mouse_symbol_map_v2.tsv` | 下游分析对齐格式 | 559 对（`rat_symbol`/`mouse_symbol`/`module` 三列，由主映射派生） |
| `metadata/ortholog/rat_mouse_symbol_map.tsv` | 早期 symbol 匹配映射（历史存档，已弃用） | 530 对（symbol 大小写归一化匹配，保留作追溯） |
| `metadata/GSE45006_review.csv` | 大鼠样本分组 | 含离群标注 |

> **单细胞计数矩阵的层级关系（22,439 → 15,731）**：完整矩阵由 `GSE159638_RAW.tar` 解压的 25 个样本文件合并得到（22,439 基因 × 30,958 细胞）；随后在 `step8_umap.R` 中以 `CreateSeuratObject(counts=merged, min.cells=3, min.features=200)` 构建 Seurat 对象，`min.cells=3` 过滤掉在 <3 个细胞中检出的基因，得到 **15,731 基因 × 30,958 细胞**（`results/scRNA_GSE159638_seurat.rds`）；谱系 pseudobulk（`step13_lineage_pseudobulk.R`）从该 Seurat 对象的 counts 层按 sampleID 求和，得到 15,731 基因 × 25 混样。故正文所述"22,439 基因的合并矩阵"指完整计数输入，图 S7B 所用 pseudobulk 为过滤后的 15,731 基因。

---

## 3. FACS 门控对应表（GSE159638，sampleID → SLX / 谱系 / 时间）

命运图谱 FACS 分选策略（据 Hamel 2023 方法）：Cx3cr1-CreERT2 × tdTomato 中，**RFP⁺/YFP⁺ = 驻留小胶质**，**RFP⁻/YFP⁺ = 浸润髓系**。每个 FACS 混样为单谱系 + 单时间点。

| sampleID | SLX 泳道 | Fate_Map | 谱系 | SCI_Stage | 时间点 |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 1 | SLX-19290 | 1 | 驻留 MG | 3 | D2 |
| 2 | SLX-18641 | 1 | 驻留 MG | 4 | D3 |
| 3 | SLX-17850 | 2 | 浸润 MDM | 5 | D10 |
| 4 | SLX-18703 | 2 | 浸润 MDM | 2 | D1 |
| 5 | SLX-18641 | 2 | 浸润 MDM | 4 | D3 |
| 6 | SLX-18703 | 1 | 驻留 MG | 4 | D3 |
| 7 | SLX-17850 | 3 | 驻留 MG | 1 | Ctrl |
| 8 | SLX-18703 | 2 | 浸润 MDM | 4 | D3 |
| 9 | SLX-17383 | 3 | 驻留 MG | 4 | D3 |
| 10 | SLX-17850 | 3 | 驻留 MG | 5 | D10 |
| 11 | SLX-17998 | 3 | 驻留 MG | 3 | D2 |
| 12 | SLX-17383 | 3 | 驻留 MG | 4 | D3 |
| 13 | SLX-19290 | 1 | 驻留 MG | 5 | D10 |
| 14 | SLX-18703 | 2 | 浸润 MDM | 2 | D1 |
| 15 | SLX-17850 | 3 | 驻留 MG | 5 | D10 |
| 16 | SLX-17998 | 3 | 驻留 MG | 3 | D2 |
| 17 | SLX-19290 | 2 | 浸润 MDM | 5 | D10 |
| 18 | SLX-18703 | 2 | 浸润 MDM | 3 | D2 |
| 19 | SLX-17931 | 3 | 驻留 MG | 2 | D1 |
| 20 | SLX-17931 | 3 | 驻留 MG | 6 | D21 |
| 21 | SLX-17998 | 2 | 浸润 MDM | 6 | D21 |
| 22 | SLX-17931 | 3 | 驻留 MG | 2 | D1 |
| 23 | SLX-17998 | 3 | 驻留 MG | 4 | D3 |
| 24 | SLX-17931 | 3 | 驻留 MG | 2 | D1 |
| 25 | SLX-19290 | 1 | 驻留 MG | 1 | Ctrl |

> 时间点映射：SCI_Stage 1=Ctrl、2=D1、3=D2、4=D3、5=D10、6=D21。
> 关键限制：D21 每谱系仅 1 个混样（MG=20、MDM=21），无法做同时间点统计检验。

---

## 4. 分析环境锁定

| 项目 | 版本 |
|------|------|
| R | 4.5.3（2026-03-11） |
| Seurat | 6.0.1 |
| limma | 3.66.0 |
| fgsea | 1.36.2 |
| DESeq2 | 1.50.2 |
| edgeR | 4.8.2 |
| Matrix | 1.7-4 |
| clusterProfiler | 4.18.4 |
| ggplot2 | 4.0.5 |
| dplyr | 1.2.1 |
| reshape2 | 1.4.5 |
| patchwork | 1.3.2 |
| cowplot | 1.2.0 |
| ggrepel | 0.9.8 |

> 注：WGCNA、pheatmap、org.Rn.eg.db 未安装（WGCNA 分析由独立脚本以自有实现完成，见 step9e_wgcna.R 说明）。

---

## 5. 分析步骤索引

| 步骤脚本 | 功能 |
|------|------|
| step1_* | 样本清单 / 处理检查 / 动物 ID / 纳排流程 |
| step2_* | 基因集 / 基因符号映射 / 炎症参照 / 覆盖审计 |
| step3a_* | 探针映射 / RMA 归一化 / QC |
| step4_* | limma 差异分析 / 模块分数 / GSEA / 图 3-4 |
| step5_* | 候选排序 / 跨物种 / 小鼠 DE+GSEA / 同源映射 / 敏感性 |
| step6_* | scRNA 定位 / 图 6 |
| step7_* | 空间分析 / 图 7 |
| step8_* | 富集图 / UMAP / 补充图 |
| step9* | KEGG/GO 富集 / scRNA 比例 / 共表达 / WGCNA |
| step10* | blue 模块富集 / 空间径向 / PPI 网络 |
| step11* | 主图拼版 / 补充图拼版 |
| step12* | 排序配对修复 / 空间动物级重算 |
| step13* | 谱系 pseudobulk / 绘图 / Fig S6 拼版 |
| step14* | ⚠️ 历史版本（已弃用）：leading-edge 共有基因 / 绘图 / Fig S7 拼版（旧 530 对 symbol 映射、小鼠 D42 对比有 bug，已被 step21 取代） |
| step15* | 空间切片级重算 / 切片级图（fig21，撤回动物级推断） |
| step16* | 排序显著性分项口径对齐（双方各 5 配对时间点）+ 四分项透明表 |
| step17* | 动物级模块分数验证晚期效应 + CAMERA 基因间相关性敏感性（figS_new_*） |
| step18* | ⚠️ 历史版本（已弃用）：共有 leading-edge 升级（Jaccard + 可测背景方向一致性，旧映射/旧 D42 对比，已被 step21 取代） |
| step19* | 主图重排：新 Fig 1（晚期富集）/ Fig 2（共有基因+去重叠）+ theme_spec.R 配色规范 |
| step16b* | 完整四项评分同步扰动（d42→28d）：复用 step16 评分逻辑，方向/慢性期/显著性/效应量四分项同步用 28d 版本，检验晚期时间点选择稳健性 |
| step20* | 版本化 Ensembl ID 正交映射（release-116）：`step20b` TSV 过滤、`step20d` 完整映射（含 one2many + symbol 纠错） |
| step21* | 统一共有基因分析（重算版，现行）：正确 D42−uninjured 对照 + v2 映射 + 共同可测背景，**替换 step14/step18**。严格一对一主映射为「经校订的双向唯一配对」（532 对 = 520 `ortholog_one2one` + 12 `symbol_corrected`，大鼠侧/小鼠侧符号均唯一）。输出（脚本内原名 → 投稿包表名）：`leading_edge_jaccard_v2.csv` → `leading_edge_jaccard.csv`、`leading_edge_shared_v2.csv` → `leading_edge_shared_v2.csv`（同名）、`direction_concordance_v2.csv` → `direction_concordance_measurable_bg.csv`、`dedup_reGSEA_v2.csv` → `gene_set_independence.csv` |
| step21b* | 重绘 Fig2（UpSet/哑铃/log2FC 热图）+ FigS7（点阵/谱系偏倚/独立性），用新结果表。读取 `leading_edge_jaccard_v2.csv`、`leading_edge_shared_v2.csv`、`dedup_reGSEA_v2.csv`（脚本内原名；投稿包中对应 `leading_edge_jaccard.csv`、`leading_edge_shared_v2.csv`、`gene_set_independence.csv`，运行前需按上一条映射重命名或直接以 results 目录原名运行，见第 7 节运行入口） |
| step19b_compose_fig2_only* | 仅拼 Fig2 A–D 整图（不依赖未随稿的 Fig1 面板）：A/B/C 取 step21b 输出，D 取 `fig04d_gsea_quad.png`（外部输入）。入口脚本 `--compose` 自动调用，产出 `main_fig2_shared_genes.png/pdf` |
| step22* | 5 时间点配对方向一致性重算（Ensembl 严格一对一「经校订的双向唯一配对」，372 对） |

---

## 6. 关键处理决策记录

1. **大鼠预处理**：从 CEL 重跑 RMA（而非作者 GCRMA），保证可复现。
2. **跨物种配对**：统一为 4 个精确配对（1/3/7/14d）+ 1 个晚期单一配对（大鼠 d56 → 小鼠 42d），n_pairs = 5（修复了原 d56 被重复配到 28d 和 42d 的 bug）。
3. **候选筛选透明链条**：映射已升级为版本化 Ensembl ID 正交映射（559 对）；方向一致性用 **372 对**（Ensembl 严格一对一子集 532 对中两物种都有 DE）、排序用 413（phagosome+lysosome）→ 278（两物种都有 DE、可评分）；inflammation 为并列第三模块，非从 372 剔除。新旧映射实质配对高度一致，故下游链条数值基本不变（375→372 对，方向一致率 72.0%–87.6%）。
4. **空间层级**：slide=捕获区（非动物），无法解析独立动物，仅作切片级（n=36）描述性报告，不作动物级 bootstrap 区间。
5. **谱系 pseudobulk**：重复单位 = sampleID（25 个 FACS 混样），同时间点浸润（Fate_Map 2）vs 驻留（Fate_Map 1/3）门控组用 DESeq2；D1/D3/D10 可检验，D2/D21 仅描述性（不作 Wilcoxon 假设检验）。
6. **信号独立性**：排除 Phagosome∩Lysosome 重叠基因后重跑 GSEA（同一预排序向量），两信号在两种属晚期仍分别正向富集。
7. **显著性分项口径对齐（定稿前第 1 条）**：综合得分的显著性分项与效应量分项统一使用双方各 5 个跨物种配对对应的时间点（大鼠 d1/d3/d7/d14/d56、小鼠 1d/3d/7d/14d/42d，排除 28d），与方向一致性、慢性期一致性两分项口径自洽；此前 n_sig_mouse 取自小鼠单队列 6 时间点（含 28d）导致可取 6，已修正为最大 5。四分项透明表见 `results/tables/candidate_ranking_components.csv`。
8. **动物级模块分数（第五稿建议）**：固定吞噬体/溶酶体基因集，单基因 z 标准化后取每动物模块分数（mean z-score）。大鼠 24 只独立动物级成立（原始文献确认无技术重复/混样）；小鼠样本名（jerry/normal/D 三套前缀混用、数字后缀跨时间点重复）无法可靠推断独立动物 ID，故小鼠退为样本级并标注"动物来源无法核实"。
9. **共有基因 Jaccard（重算，统一分析链）**：共有基因与 Jaccard 均在**两物种共同可测的同源基因背景**下计算（主分析用严格一对一子集，即"经校订的双向唯一配对"：Ensembl `orthology_type` ∈ {one2one, symbol_corrected} 且大鼠侧、小鼠侧基因符号均唯一，共 532 对 = 520 `ortholog_one2one` + 12 `symbol_corrected`；扩展映射 559 对作敏感性）——phagosome Jaccard 0.667（42 共有 / 63 并集）、lysosome 0.685（63 共有 / 92 并集），去重共 96 个共有基因。**关键修复**：此前 step14/step18 的小鼠 D42 对比误用无截距 `coef="42d"`（取 D42 组均值而非 D42−uninjured），现已改用显式对照 `42d − uninjured` 重算（`scripts/step21_unified_shared_gene_analysis.R`），去重叠后重富集的小鼠 NES 由错误的 1.18/1.25 修正为 2.06/1.97。

---

## 7. 最小复现包（重生核心图）

为满足审稿核查，投稿包附带一个**最小复现包**（`submission/manuscript/minimal_repro/`），可重生三张核心图：

| 目标图 | 依赖脚本（按顺序） | 脚本实际读取的输入（含模型对象/表达矩阵） |
|--------|-------------------|-------------|
| **图 1D 候选排序** | `step16_ranking_sig_alignment.py` → `step5_fig05_ranking.R` | `metadata/ortholog/rat_mouse_ensembl_ortholog_map_final.tsv`（现行版本化映射）、`results/tables/limma_de_results.csv`、`results/tables/STTT_mouse_de_results.csv` |
| **图 2 GSEA 富集** | `step4_gsea.R`（大鼠）→ `step5_mouse_gsea.R`（小鼠）→ `step8_supplementary_figures.R`（fig04b 时序图） | 大鼠侧读 `data_raw/GSE45006/gene_expr_rat.rds`（RMA 表达矩阵）+ `metadata/GSE45006_review.csv`；小鼠侧读 `data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv`（表达矩阵）+ `sci_bulkrna_samples.csv`；基因集 `metadata/gene_sets.tsv` |
| **图 S7 共有 leading-edge 基因** | `step21_unified_shared_gene_analysis.R`（重算版，替换 step14/18）→ `step21b_redraw_fig2_figS7.R`（重绘 Fig2/FigS7） | `results/limma_fit.rds`（大鼠 limma 模型对象）、`data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv`（小鼠表达矩阵）、`metadata/gene_sets.tsv`、`metadata/ortholog/rat_mouse_ensembl_ortholog_map_final.tsv`（版本化 Ensembl 正交映射）、`results/lineage_pseudobulk_data.rds`（谱系 pseudobulk 中间对象） |

> **文件名对应关系与运行入口（定稿核对）**：`step21` 生成的中间结果表可直接被 `step21b` 读取，两脚本均已随稿提供；若读者希望从随稿结果表直接重画（跳过 `step21`），`step21b` 读取的是脚本内原名 `leading_edge_jaccard_v2.csv`、`leading_edge_shared_v2.csv`、`dedup_reGSEA_v2.csv`，而投稿包 `submission/tables/` 中的同内容文件分别名为 `leading_edge_jaccard.csv`、`leading_edge_shared_v2.csv`、`gene_set_independence.csv`。两种方式任选其一：① **推荐**——保留脚本原名，直接从 `results/tables/` 目录以原名运行 `step21 → step21b`；② 或从投稿包结果表重画时，先按上述对应关系重命名（`leading_edge_jaccard.csv` → `leading_edge_jaccard_v2.csv`、`gene_set_independence.csv` → `dedup_reGSEA_v2.csv`；`leading_edge_shared_v2.csv` 同名不改）。旧版 `step14`/`step18` 仍保留在目录中，仅供历史追溯，已在第 5 节脚本索引中标为历史版本（已弃用），读者应直接从 `step21 → step21b` 进入。此外 `step21b` 另产出 `shared_genes_log2fc_v2.csv`（完整 96 个共有基因的跨物种 log2FC 源数据，Fig2C 代表基因与 FigS7D 完整热图的底层数据）。

**核心中间对象**（脚本直接 `readRDS` 读取、而非结果 CSV，附 MD5 供核查）：

| 中间对象 | 内容 | 大小 | MD5 |
|---------|------|------|-----|
| `results/limma_fit.rds` | 大鼠 limma 拟合（含 d56 对比 t 统计量，图 S7 的 GSEA 排序依据） | 6,461,995 B | `f9a26206684fc436e2b47390e98452cf` |
| `results/scRNA_GSE159638_seurat.rds` | 单细胞 Seurat 对象（15,731 基因 × 30,958 细胞，谱系 pseudobulk 的来源） | 386,418,105 B | `9d697e3107254dbe0fa21a95986cfc8a` |
| `results/lineage_pseudobulk_data.rds` | 谱系 pseudobulk 汇总（15,731 基因 × 25 混样，图 S7B 谱系偏倚直接输入） | 1,756,255 B | `31adb7db83573fcd2d0eaa0e0763affa` |

> 说明：审核意见指出旧版清单在"关键中间输入"列混入了结果 CSV（如 `gsea_results.csv`、`leading_edge_late_orthologs.csv`），而脚本实际 `readRDS`/`read.csv` 的是表达矩阵或模型对象，现已按脚本真实读取路径更正。上述三个中间对象体积较大（尤其 Seurat 对象 ~386 MB），投稿包**不随稿附送**，仅记录哈希供审稿方核对；若需从中间结果起跑复现，可向作者索取或按第 5 节步骤索引从原始输入重建。

**锁文件与冻结输入**（随稿附于 `submission/manuscript/`）：
- `environment.lock` — R 4.5.3 及 16 个核心 R 包版本锁定。
- `input_hashes.md5` — 8 个关键输入文件的 MD5 哈希与实际大小。
- `frozen_inputs/gene_sets.tsv` — 冻结的 KEGG Phagocytosis/Lysosome/TNF 基因集（2026-12-05 下载，db_version 2026/12/04）。注：`module` 字段（phagosome/lysosome/inflammation）为分析所用的分组键；`pathway_name` 字段保留下载时 KEGG 的原始通路名 "Phagocytosis"，而 KEGG 官方现已将该通路（rno04145/mmu04145）更名为 "Phagosome"，正文统一采用现行官方名（见方法 2.2）。
- `frozen_inputs/rat_mouse_symbol_map.tsv` — 冻结的早期 530 对 gene-symbol 匹配映射（历史存档）。
- `frozen_inputs/rat_mouse_symbol_map_v2.tsv` — 冻结的 559 对下游对齐映射（由主映射派生的三列版本，含组合 module 标签；现行分析已直接读主映射 `rat_mouse_ensembl_ortholog_map_final.tsv`）。
- `frozen_inputs/rat_mouse_ensembl_ortholog_map_final.tsv` — 冻结的 559 对版本化 Ensembl ID 正交映射（现行主映射）。

> 说明：最小复现包依赖上游步骤（step3a RMA、step4 limma、step5 mouse DE）产出的中间结果表；从原始 CEL / count 矩阵端到端重跑需额外补齐 `step3a_*`、`step4_limma.R`、`step5_mouse_de.R` 等脚本，此处仅锁定「排序→富集→共有基因」这一核心推理链的复现路径。

---

## 8. 从投稿包根目录一键重画 Fig2 / FigS7（含 S7D）

投稿包根目录随附入口脚本 **`reproduce_fig2_figS7.sh`**，可从投稿包根目录直接运行：

```bash
cd submission/
bash reproduce_fig2_figS7.sh            # 重算 step21 + 重绘 step21b 面板
bash reproduce_fig2_figS7.sh --compose  # 追加拼版 FigS7 合成图
```

**入口脚本做什么**：① 检查并列出 5 个未随稿外部输入；② 在临时运行目录 `.repro_run/` 内按「脚本内原名 → 投稿包表名」对应关系建立映射——**只读输入用软链接、会被 `write.csv()` 写回的结果表用物理复制**（独立工作副本，确保重算输出不沿链接写回投稿包 `tables/` 原文件）；③ 依次运行 `step21`（重算共有基因/去重叠）与 `step21b`（重绘 Fig2A–C、FigS7A–D）；④ `--compose` 时真正拼版 Fig2（A–D 整图，`step19b_compose_fig2_only.R`）与 FigS7（A/B/C，`step14c_compose_figS7.R`）。

**5 个未随稿外部输入（需作者提供或按原始数据重建）及获取路径**：

| 外部输入 | 获取方式 |
|---------|---------|
| `results/limma_fit.rds`（6.46 MB，MD5 `f9a262…`） | 由 `step3a_*`（RMA）+ `step4_limma.R`（limma）生成；可向作者索取 |
| `results/lineage_pseudobulk_data.rds`（1.76 MB，MD5 `31adb7…`） | 由 `step8_umap.R`（Seurat）+ `step13_lineage_pseudobulk.R` 生成；可向作者索取 |
| `data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv` | STTT 2022 小鼠 bulk RNA-seq 表达矩阵（figshare DOI `10.6084/m9.figshare.17702045.v2`） |
| `data_raw/STTT_mouse_bulk/sci_bulkrna_samples.csv` | 同上 figshare DOI 的样本注释（时间点标签） |
| `results/figures/fig04d_gsea_quad.png`（605 KB，MD5 `1e965f…`） | Fig2D 经典 GSEA 四联图，由 `step8_gsea_three_panel.R` 生成；仅 `--compose` 拼 Fig2 整图时需要，可向作者索取 |

将上述文件放到投稿包根目录对应相对路径（如 `submission/results/limma_fit.rds`）后再运行入口脚本即可。

**交付面板说明**：`step21b` 直接输出 Fig2A（`figS_new_upset.png`）、Fig2B（`figS_new_dumbbell.png`）、Fig2C 代表基因热图（`figS_new_fc_heatmap.png`，29 个代表基因，规则 = 每模块 \|d56 log2FC\| top10 + 两模块共有基因）、FigS7A/B/C（`fig25/26/27_*.png`）以及 **FigS7D 完整 96 基因热图**（`figS7D_full_fc_heatmap.png/pdf`，独立文件）。Fig2 整图拼版（含 D 的经典 GSEA 四联图）由新增的 `step19b_compose_fig2_only.R` 完成（只拼 Fig2，不依赖未随稿的 Fig1 面板），`--compose` 时自动调用并产出 `main_fig2_shared_genes.png/pdf`（A–D 整图）；FigS7 的 A/B/C 拼版由 `step14c_compose_figS7.R` 完成（入口脚本 `--compose` 自动调用）。
