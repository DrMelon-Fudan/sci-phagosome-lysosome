# lineage_pseudobulk_wilcox.csv — 弃用说明

## 状态：已弃用，仅供审查追溯

本表（`lineage_pseudobulk_wilcox.csv`）记录的是早期用 **Wilcoxon 秩和检验**对候选基因在"驻留/浸润"两个谱系门控组间做的同时间点差异比较。

## 弃用原因

1. **方法已更换**：正文表 3 及图 S6（fig24）的同时间点谱系比较现已全部改用 **DESeq2**（`lineage_pseudobulk_deseq2.csv`），以对数化归一化表达建模、校正测序深度与离散度，统计口径更严格。
2. **分析单位表述已收紧**：方法中不再使用"各混样彼此独立"的 Wilcoxon 前提假设，改为"以 sampleID 为分析单位，混样间的动物来源与独立性无法核实"。
3. **分类命名已统一**：两个门控组现称"驻留髓系门控组（Fate_Map 1/3）／浸润髓系门控组（Fate_Map 2）"，而非旧的"Resident MG / Infiltrating MDM"。

## 结论以哪个为准

- **同时间点谱系比较的显著性**：以 `lineage_pseudobulk_deseq2.csv` 为准。
- 本表保留仅供审查者追溯方法演进的完整记录，**不构成正文结论依据**。

## 表结构（供追溯参考）

| 列 | 含义 |
|----|------|
| stage | 伤后时间点（D1/D3/D10/D21 等） |
| gene | 候选基因 symbol |
| median_MG / median_MDM | 两组门控的中位 CPM |
| fold_MDM_MG | MDM/MG 中位比值 |
| wilcox_p | Wilcoxon 秩和检验 p 值（**已弃用**） |
