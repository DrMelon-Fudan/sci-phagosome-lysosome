#!/usr/bin/env bash
# ============================================================================
# 重画入口：Fig 2 与 Fig S7（含 S7D 完整热图）
# ----------------------------------------------------------------------------
# 从仓库根目录运行： bash reproduce_fig2_figS7.sh [--compose]
#
# 本仓库已按分析脚本期望的相对路径组织（metadata/、results/tables/、scripts/），
# 脚本可直接读取。仅 5 个「未随仓库分发的派生输入」需作者提供（见第 1 步清单），
# 其余 frozen_inputs 与结果表均已随仓库提交。
#
# 运行前请先安装依赖（见 environment.lock 与 README「依赖」一节）。
# ============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"   # 仓库根目录
echo "== 仓库根目录: $HERE"

# ---------- 0. 外部输入检查（未随仓库，需作者提供或按原始数据重建） ----------
echo ""
echo "== 第 1 步：检查 5 个未随仓库分发的派生输入 =="
missing=0
check_ext() {
  local p="$1"; local desc="$2"
  if [ ! -f "$HERE/$p" ]; then
    echo "  [缺失] $p"
    echo "          → $desc"
    missing=1
  else
    echo "  [OK]   $p"
  fi
}
check_ext "results/limma_fit.rds" "大鼠 limma 拟合对象（含 d56 对比 t 统计量）。来源：GSE45006 RMA + limma（见 Methods step3a/step4）；MD5 f9a26206684fc436e2b47390e98452cf（6,461,995 B）。可向作者索取，或按 methods_snippets 用 GSE45006 CEL 文件重建。"
check_ext "results/lineage_pseudobulk_data.rds" "谱系 pseudobulk 汇总（15,731 基因 × 25 混样）。来源：GSE159638 单细胞注释 + pseudobulk（step8/step13）；MD5 31adb7db83573fcd2d0eaa0e0763affa（1,756,255 B）。可向作者索取。"
check_ext "data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv" "小鼠 bulk RNA-seq 表达矩阵（STTT 2022，figshare DOI 10.6084/m9.figshare.17702045.v2）。"
check_ext "data_raw/STTT_mouse_bulk/sci_bulkrna_samples.csv" "小鼠 bulk 样本注释（时间点标签）。同上 figshare DOI。"
check_ext "results/figures/fig04d_gsea_quad.png" "经典 GSEA 四联图（Fig2D 面板）。来源：step8_gsea_three_panel.R；MD5 1e965fe2e3e0f10a3c65a38b439329d8（605,136 B）。仅 --compose 拼 Fig2 整图时需要；可向作者索取。"
if [ "$missing" = "1" ]; then
  echo ""
  echo "  请将上述缺失文件放到仓库根目录下对应相对路径（例如 results/limma_fit.rds），"
  echo "  然后重新运行本脚本。"
fi

# ---------- 1. 建立隔离运行目录，避免重算结果写回随仓库的结果表 ----------
echo ""
echo "== 第 2 步：建立隔离运行目录 =="
RUN="$HERE/.repro_run"
rm -rf "$RUN"
mkdir -p "$RUN/results/tables" "$RUN/results/figures" \
         "$RUN/metadata/ortholog" \
         "$RUN/data_raw/STTT_mouse_bulk" \
         "$RUN/results/main_figures" "$RUN/results/supplementary_figures"

# frozen_inputs（只读）→ 软链接
ln -sf "$HERE/metadata/gene_sets.tsv" "$RUN/metadata/gene_sets.tsv"
ln -sf "$HERE/metadata/ortholog/rat_mouse_ensembl_ortholog_map_final.tsv" \
       "$RUN/metadata/ortholog/rat_mouse_ensembl_ortholog_map_final.tsv"
echo "  [link] metadata/gene_sets.tsv"
echo "  [link] metadata/ortholog/rat_mouse_ensembl_ortholog_map_final.tsv"

# 结果表：按「脚本内原名 → 仓库表名」对应关系【物理复制】到独立工作副本。
# 这些表会被 step21 / step21b 的 write.csv() 覆盖，复制可确保不写回仓库原文件。
copy_tbl() {
  local script_name="$1"; local repo_name="$2"
  local src="$HERE/results/tables/$repo_name"
  local dst="$RUN/results/tables/$script_name"
  if [ -f "$src" ]; then
    cp "$src" "$dst"
    echo "  [copy] results/tables/$repo_name -> $script_name"
  else
    echo "  [skip] 仓库缺 results/tables/$repo_name（脚本 $script_name 无对应）"
  fi
}
copy_tbl "leading_edge_shared_v2.csv"      "leading_edge_shared_v2.csv"
copy_tbl "leading_edge_jaccard_v2.csv"     "leading_edge_jaccard.csv"
copy_tbl "dedup_reGSEA_v2.csv"             "gene_set_independence.csv"
copy_tbl "direction_concordance_v2.csv"    "direction_concordance_measurable_bg.csv"
copy_tbl "gsea_results.csv"                "gsea_results.csv"
copy_tbl "STTT_mouse_gsea_results.csv"     "STTT_mouse_gsea_results.csv"

# 外部输入（只读；若已就位，用软链接接进来）
for p in results/limma_fit.rds results/lineage_pseudobulk_data.rds \
         data_raw/STTT_mouse_bulk/sci_bulkrna_expression.csv \
         data_raw/STTT_mouse_bulk/sci_bulkrna_samples.csv \
         results/figures/fig04d_gsea_quad.png; do
  if [ -f "$HERE/$p" ]; then
    mkdir -p "$RUN/$(dirname "$p")"
    ln -sf "$HERE/$p" "$RUN/$p"
    echo "  [link] $p"
  fi
done

# ---------- 2. 运行分析脚本 ----------
echo ""
echo "== 第 3 步：运行 step21（重算）+ step21b（重绘） =="
SCRIPTS="$HERE/scripts"
cd "$RUN"

# theme_spec 随 scripts/ 目录；脚本 source 时在当前目录或 scripts/ 目录查找，
# 这里直接复制一份到运行目录根与 scripts/，确保可 source
cp "$SCRIPTS/theme_spec.R" "$RUN/theme_spec.R"
mkdir -p "$RUN/scripts"
cp "$SCRIPTS/theme_spec.R" "$RUN/scripts/theme_spec.R"

echo "  -> 运行 step21_unified_shared_gene_analysis.R"
Rscript "$SCRIPTS/step21_unified_shared_gene_analysis.R"

echo "  -> 运行 step21b_redraw_fig2_figS7.R"
Rscript "$SCRIPTS/step21b_redraw_fig2_figS7.R"

echo ""
echo "== 面板已生成到 .repro_run/results/figures/ =="
ls "$RUN/results/figures/" | grep -E 'figS_new|fig25|fig26|fig27|figS7D' || true

# ---------- 3. 可选：拼版合成图 ----------
if [ "${1:-}" = "--compose" ]; then
  echo ""
  echo "== 第 4 步：拼版 Fig2（A-D 整图，step19b_compose_fig2_only）与 FigS7（A/B/C，step14c） =="
  echo "  -> 拼版 Fig2（A/B/C 由 step21b 生成，D 用外部输入 fig04d_gsea_quad.png）"
  Rscript "$SCRIPTS/step19b_compose_fig2_only.R"
  echo "  -> 拼版 FigS7（A/B/C；S7D 完整热图由 step21b 直接输出为独立文件）"
  Rscript "$SCRIPTS/step14c_compose_figS7.R"
  echo ""
  echo "== 合成图输出 =="
  ls "$RUN/results/main_figures/main_fig2_shared_genes."* 2>/dev/null || \
    echo "  (Fig2 整图未生成：请确认 fig04d_gsea_quad.png 已就位)"
  ls "$RUN/results/supplementary_figures/figS7_leading_edge."* 2>/dev/null || \
    echo "  (figS7 拼版未生成，请检查上一步面板是否存在)"
  echo "  FigS7D 完整热图: $RUN/results/figures/figS7D_full_fc_heatmap.png"
else
  echo ""
  echo "== 第 4 步（可选）：拼版合成图 =="
  echo "  如需合成图（Fig2 A-D 整图 + FigS7 A/B/C），请运行： bash reproduce_fig2_figS7.sh --compose"
  echo "  注：拼 Fig2 整图需额外外部输入 results/figures/fig04d_gsea_quad.png（见第 1 步清单）。"
fi

echo ""
echo "== 全部完成 =="
echo "  面板 PNG/PDF 在 $RUN/results/figures/ 下；"
echo "  拼版合成图在 $RUN/results/{main,supplementary}_figures/ 下（仅 --compose 时）。"
echo "  重算结果表写回 $RUN/results/tables/（独立工作副本，未触碰仓库 results/tables/ 原文件）。"
