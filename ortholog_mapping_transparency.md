# 跨物种同源映射与候选筛选透明链条

本文档透明化候选基因纳入排除链条、时间配对规则与敏感性检验（定稿前第 2 条修正版）。

## 1. 同源映射方法

### 1.1 版本化 Ensembl ID 正交映射（现行主映射）

为回应审稿人关于"同源映射应采用版本化 Ensembl ID 而非 gene symbol 字符串匹配"的意见，本项目的同源映射已从 symbol 大小写归一化匹配**升级为基于 Ensembl Compara 正交关系（ortholog）的版本化稳定 ID 映射**。

- **数据源**：Ensembl Compara release-116 预计算 ortholog TSV（`Compara.116.protein_default.homologies.tsv.gz`，大鼠 `rattus_norvegicus` 与小鼠 `mus_musculus` 基因组特异文件，含版本化 `gene_stable_id`，如 `ENSRNOG...v.6`、`ENSMUSG...v.13`）。
- **映射规则**：
  1. **ortholog_one2one**（一对一）：直接采用，保留版本化 ID 与 orthology 类型。
  2. **ortholog_one2many**（一对多，因基因复制/多拷贝）：从候选小鼠基因中选 symbol 与大鼠一致的对应物（如大鼠 `Lyz2` → 小鼠 `Lyz2` 而非 `Lyz1`）。
  3. **Ensembl 错配/遗漏纠正（symbol_corrected）**：对 Ensembl 基因树明确错配（如大鼠 `Atp6v0b` 被错配到小鼠 `Dph2`，而小鼠实际存在同名 `Atp6v0b`）或遗漏（如大鼠 `Ctsl` 无小鼠 ortholog 记录但小鼠存在 `Ctsl`）的基因，用 symbol 一致性纠正，并明确标注 `mapping_quality = symbol_corrected`。
- **映射规模**：**559 对**（523 one2one + 23 one2many_symbol_matched + 13 symbol_corrected）。
- **主分析子集（"严格一对一" = 经校订的双向唯一配对）**：共有基因与方向一致性的主分析取 `orthology_type` ∈ {`ortholog_one2one`, `symbol_corrected`} 且**大鼠侧、小鼠侧基因符号均唯一**的子集，共 **532 对 = 520 对 `ortholog_one2one` + 12 对 `symbol_corrected`**。筛选细节：小鼠侧唯一剔除了 `Potef-ps1→Actg1`（假基因误配）与 `Dctn3l1→Dctn3`（错配）两条冗余（故 `symbol_corrected` 由 13 对降为 12 对，`Dctn3→Dctn3` 保留、其 one2one 错配条剔除）；大鼠侧唯一为稳健性校验（当前数据中该子集大鼠侧已唯一，不改变 532 对结果，但可防止将来更换映射表时引入"同一大鼠基因被多小鼠基因映射"的重复配对）。扩展映射（全 559 对）作敏感性。
- **产出文件**：
  - `metadata/ortholog/rat_mouse_ensembl_ortholog_map_final.tsv` — 完整映射（含版本化 ID、orthology 类型、mapping_quality、assembly 版本）。
  - `metadata/ortholog/rat_mouse_symbol_map_v2.tsv` — 下游分析用的对齐格式（`rat_symbol`/`mouse_symbol`/`module` 三列）。
- **与旧 symbol 映射的一致性**：新映射（559 对）与旧 symbol 匹配（530 对）在 `rat_symbol → mouse_symbol` 的实质配对上**高度一致**（520 对完全相同；仅 2 对改变，均为正式种间命名差异 `Tuba1a→Tuba1b`、`Cd209f→Cd209g`；核心候选基因 Cd68/Cd36/Lyz2/Msr1/Cybb/Ctsb/Ctsl/Ctsd/Ctsa/Clec7a 等全部一致）。因此**下游分析（方向一致性 372 对、共有 leading-edge 96 个基因）的结果不受映射升级影响**，仅方法学严谨性与可追溯性提升。
- **遗留边界**：少数大鼠 symbol（`Gnptg`/`Atp6v0a2`/`Atp6v1f`/`Colec11`/`Creb3l2`/`Kxd1`/`Tuba1b`，共 7 个）在 Ensembl 中已废弃或改名，且个别基因（`Vamp7`）在小鼠基因组无同名注释；这些基因为 KEGG 旧 symbol，不影响核心结论。

### 1.2 早期 symbol 匹配映射（历史存档，供追溯）

- **映射方式（已弃用）**：gene symbol 首字母归一化（`.capitalize()`）后直接匹配大鼠（GSE45006，GPL1355）与小鼠（STTT 2022）基因，得到 **530 对** 一对一映射。
- **口径说明**：该映射为 symbol 匹配的共有基因，非 Ensembl Compara 有版本的一对一正交同源 ID。现已升级为上文 1.1 的版本化 Ensembl ID 正交映射；本小节保留作历史追溯。
- **模块标注（旧）**：phagosome 164 对、lysosome 249 对、inflammation 117 对（合计 530）。

## 2. 过滤链条（两条并列，非单一减法链）

| 分析 | 链条 | 说明 |
|------|------|------|
| **跨物种方向一致性** | 530 → **374** | 全模块（含 inflammation）中两物种均有 DE 数据（log2FC）的对数；每个时间配对下 n=374 |
| **候选基因综合排序** | 530 → **413** → **278** | 413 = phagosome + lysosome 两模块数（164+249）；278 = 其中两物种均有 DE、可评分的基因数 |

> 更正说明：inflammation 的 117 对为**与 phagosome/lysosome 并列的第三模块**，并非"从 374 对中剔除 117 得到 278"。早期版本将"374（含 inflammation 的两物种 DE 交集）"与"413（phagosome+lysosome 模块数）"混为一谈、并误写作"530→374→278（剔除 117）"，现予更正。

## 3. 时间配对规则（五配对）

- **精确配对**（4 个，用于主要一致性结论）：
  - 大鼠 d1 ↔ 小鼠 1d
  - 大鼠 d3 ↔ 小鼠 3d
  - 大鼠 d7 ↔ 小鼠 7d
  - 大鼠 d14 ↔ 小鼠 14d
- **晚期近似配对**（1 个）：
  - 大鼠 d56 ↔ 小鼠 42d（两物种各自的最终采样点，跨物种时间尺度近似，非严格对齐）

**修复说明**：原脚本曾将大鼠 d56 同时配到小鼠 28d 和 42d（导致 n_pairs=6、与一致性表的 5 配对矛盾）。现已统一为 d56↔42d 单一晚期配对，n_pairs=5。一致性表晚期行标签由"28-56d"更正为"56d↔42d"。

## 4. 逐基因可追溯与显著性分项口径

候选排序表（candidate_ranking.csv）现包含 `pair_details` 列，逐基因、逐配对记录两个 log2FC 的方向判定（conc/disc/zero/NA），可追溯每个基因的 n_concordant/n_discordant/n_pairs 来源。

**显著性分项口径（定稿前第 1 条修正）**：综合得分的显著性分项（0.20 权重）统一使用**双方各 5 个跨物种配对对应的时间点**——大鼠 5 个对比（d1/d3/d7/d14/d56）、小鼠 5 个时间点（1d/3d/7d/14d/42d，**排除 28d**，因 28d 不属于 5 配对）。`n_sig_rat`/`n_sig_mouse` 即上述各 5 时间点中 adjP<0.05 的计数，最大值为 5（不再出现 6）。效应量分项（0.15 权重）同样仅用这 5+5 个配对时间点的 log2FC（慢性期权重 1.5）。这一修正使显著性/效应量分项与方向一致性、慢性期一致性两个分项（均基于 5 配对）**口径自洽**，消除了此前 `n_sig_mouse` 取自小鼠单队列 6 时间点（1d/3d/7d/14d/28d/42d）导致的可取值 6 的口径冲突。

四分项（方向一致性 0.40、慢性期一致性 0.25、显著性 0.20、效应量 0.15）与总分的完整透明表见 `results/tables/candidate_ranking_components.csv`。

## 5. 敏感性检验

为验证优先候选不依赖具体的晚期配对选择或权重方案，进行两组扰动：

| 扰动 | 扰动范围 | Top20 重叠 | Top5 变化 |
|------|---------|-----------|----------|
| 晚期方向配对 d56↔42d 改为 d56↔28d | **仅方向/慢性期一致性分项**（显著性、效应量分项仍用含 d42 的固定 5 时间点） | 20/20 | 无变化（Msr1/Cd68/Lyz2/Clec7a/Cybb） |
| 慢性期权重 1.5 改为等权 1.0 | 效应量分项（全部分项权重） | 19/20 | **前四基因集合相同**（等权方案中 Cybb 第 5 与 Cd36 第 6 互换名次：等权下 Cd36 第 5、Cybb 第 6） |

**结论与命名**：
- 第一种扰动只替换了方向配对，故 20/20 重叠支持的是**「方向配对扰动下的排序稳定性」**，**不能**解读为「整套评分对晚期时间点选择稳健」；若要验证后者，需另补一个「四项评分同步将 d42 替换为 28d」的方案（本项目未做，已在正文与方法中如实说明）。
- 第二种扰动（等权）真正改变了效应量分项的权重计算，19/20 重叠支持的是「权重方案」层面的稳健性。
- 前四基因集合（Msr1、Cd68、Lyz2、Clec7a）对方向配对选择与权重方案稳健；第 5 名在等权方案下由 Cybb 换为 Cd36，故表述为"前四基因集合相同"而非"Top5 完全不变"。主方案（慢性期权重 1.5）与口径统一后的排序中，Top5 为 Msr1、Cd68、Lyz2、Clec7a、Cybb（其中 Cd68/Lyz2 名次较早期 6 时间点口径互换）。

完整敏感性数据见 `results/tables/ranking_sensitivity.csv`。
