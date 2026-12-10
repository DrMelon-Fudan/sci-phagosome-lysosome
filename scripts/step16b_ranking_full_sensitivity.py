#!/usr/bin/env python3
# 定稿前第 1 条补充：完整"四项评分同步替换 d42→28d"敏感性方案
# 背景：step16 的"敏感性1(d56->28d)"仅替换了方向/慢性期配对（pairs_28d），
#       而显著性分项与效应量分项仍用含 42d 的固定 MOUSE_TP(1d/3d/7d/14d/42d)。
#       本脚本补齐"四项评分同步替换"：MOUSE_TP 的 42d → 28d，使方向、慢性期、
#       显著性、效应量四分项均改用 28d 版本，检验整套评分对晚期时间点选择(42d vs 28d)的稳健性。
# 输出：results/tables/ranking_sensitivity_full.csv
#   gene, main_rank, main_score, full28d_rank, full28d_score
# 并打印 Top20/Top5 重叠与具体排序。
import csv
from collections import defaultdict, Counter

# ---------- 读取同源映射 ----------
orthologs = []
with open('metadata/ortholog/rat_mouse_symbol_map.tsv') as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        orthologs.append((row['rat_symbol'], row['mouse_symbol'], row['module']))

# ---------- 读取差异结果 ----------
rat_de = defaultdict(dict)
with open('results/tables/limma_de_results.csv') as f:
    for row in csv.DictReader(f):
        rat_de[row['gene']][row['contrast']] = {
            'log2FC': float(row['log2FC']), 'adjP': float(row['adjP'])}

mouse_de = defaultdict(dict)
with open('results/tables/STTT_mouse_de_results.csv') as f:
    for row in csv.DictReader(f):
        c = row['contrast'].replace('-uninjured', '')
        mouse_de[row['gene']][c] = {
            'log2FC': float(row['log2FC']), 'adjP': float(row['adjP'])}

RAT_TP = ['d1-sham', 'd3-sham', 'd7-sham', 'd14-sham', 'd56-sham']
MOUSE_TP_42 = ['1d', '3d', '7d', '14d', '42d']   # 主口径
MOUSE_TP_28 = ['1d', '3d', '7d', '14d', '28d']   # 完整扰动口径

PRIMARY_PAIRS_42 = [
    ('d1-sham', '1d', 1), ('d3-sham', '3d', 3), ('d7-sham', '7d', 7),
    ('d14-sham', '14d', 14), ('d56-sham', '42d', 42)]
PRIMARY_PAIRS_28 = [
    ('d1-sham', '1d', 1), ('d3-sham', '3d', 3), ('d7-sham', '7d', 7),
    ('d14-sham', '14d', 14), ('d56-sham', '28d', 28)]

def day_weight(day):
    return 1.5 if day >= 7 else 1.0

def compute_scores(pairs, mouse_tp):
    """完整方案：显著性/效应量也用传入的 mouse_tp（与 pairs 的晚期时间点一致）。"""
    results = []
    for rat_g, mouse_g, module in orthologs:
        if module not in ('phagosome', 'lysosome'):
            continue
        if rat_g not in rat_de or mouse_g not in mouse_de:
            continue
        concordant = 0; discordant = 0; total_pairs = 0
        chronic_concordant = 0; chronic_total = 0
        for rat_c, mouse_c, day in pairs:
            r_fc = rat_de[rat_g].get(rat_c, {}).get('log2FC')
            m_fc = mouse_de[mouse_g].get(mouse_c, {}).get('log2FC')
            if r_fc is None or m_fc is None:
                continue
            total_pairs += 1
            if day >= 7:
                chronic_total += 1
            if (r_fc * m_fc) > 0:
                concordant += 1
                if day >= 7: chronic_concordant += 1
            elif (r_fc * m_fc) < 0:
                discordant += 1

        weighted_fc_sum = 0.0; fc_weight_sum = 0.0
        n_sig_rat = 0; n_tp_rat = 0
        n_sig_mouse = 0; n_tp_mouse = 0
        for rat_c in RAT_TP:
            fc = rat_de[rat_g].get(rat_c, {}).get('log2FC')
            if fc is None:
                continue
            day = int(rat_c.split('-')[0].replace('d', ''))
            weighted_fc_sum += abs(fc) * day_weight(day); fc_weight_sum += day_weight(day)
            n_tp_rat += 1
            if rat_de[rat_g][rat_c]['adjP'] < 0.05: n_sig_rat += 1
        for mouse_c in mouse_tp:
            fc = mouse_de[mouse_g].get(mouse_c, {}).get('log2FC')
            if fc is None:
                continue
            day = int(mouse_c.replace('d', ''))
            weighted_fc_sum += abs(fc) * day_weight(day); fc_weight_sum += day_weight(day)
            n_tp_mouse += 1
            if mouse_de[mouse_g][mouse_c]['adjP'] < 0.05: n_sig_mouse += 1

        mean_abs_fc = weighted_fc_sum / fc_weight_sum if fc_weight_sum > 0 else 0.0
        conc_rate = concordant / total_pairs if total_pairs > 0 else 0.0
        chronic_rate = chronic_concordant / chronic_total if chronic_total > 0 else 0.0
        sig_score = (n_sig_rat / max(n_tp_rat, 1) + n_sig_mouse / max(n_tp_mouse, 1)) / 2
        results.append({
            'module': module, 'rat_symbol': rat_g, 'mouse_symbol': mouse_g,
            'concordance_rate': conc_rate, 'chronic_conc_rate': chronic_rate,
            'n_sig_rat': n_sig_rat, 'n_sig_mouse': n_sig_mouse,
            'n_tp_rat': n_tp_rat, 'n_tp_mouse': n_tp_mouse,
            'sig_score': sig_score, 'mean_abs_fc': mean_abs_fc,
        })
    if results:
        fcs = [r['mean_abs_fc'] for r in results]
        fc_min, fc_max = min(fcs), max(fcs)
        for r in results:
            r['fc_norm'] = (r['mean_abs_fc'] - fc_min) / (fc_max - fc_min) if fc_max > fc_min else 0.5
            r['score'] = (0.40 * r['concordance_rate'] + 0.25 * r['chronic_conc_rate']
                          + 0.20 * r['sig_score'] + 0.15 * r['fc_norm'])
    return results

# 主口径（42d）与完整扰动口径（28d），四项评分同步
main = compute_scores(PRIMARY_PAIRS_42, MOUSE_TP_42)
main.sort(key=lambda x: x['score'], reverse=True)
full28 = compute_scores(PRIMARY_PAIRS_28, MOUSE_TP_28)
full28.sort(key=lambda x: x['score'], reverse=True)

# 重叠统计
main_top20 = set(r['rat_symbol'] for r in main[:20])
main_top10 = set(r['rat_symbol'] for r in main[:10])
main_top5  = set(r['rat_symbol'] for r in main[:5])
f28_top20 = set(r['rat_symbol'] for r in full28[:20])
f28_top10 = set(r['rat_symbol'] for r in full28[:10])
f28_top5  = set(r['rat_symbol'] for r in full28[:5])

print(f"[完整扰动] 可评分基因数: {len(main)}")
print(f"[完整扰动] 主(42d) vs 完整28d  Top5 重叠:  {len(main_top5 & f28_top5)}/5")
print(f"[完整扰动] 主(42d) vs 完整28d  Top10 重叠: {len(main_top10 & f28_top10)}/10")
print(f"[完整扰动] 主(42d) vs 完整28d  Top20 重叠: {len(main_top20 & f28_top20)}/20")
print(f"\n主(42d) Top10:  {[r['rat_symbol'] for r in main[:10]]}")
print(f"完整28d Top10:  {[r['rat_symbol'] for r in full28[:10]]}")
print(f"\n主(42d) Top5:   {[r['rat_symbol'] for r in main[:5]]}")
print(f"完整28d Top5:   {[r['rat_symbol'] for r in full28[:5]]}")

# 输出完整敏感性表
rank_main = {r['rat_symbol']: i for i, r in enumerate(main, 1)}
rank_f28 = {r['rat_symbol']: i for i, r in enumerate(full28, 1)}
with open('results/tables/ranking_sensitivity_full.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['gene', 'main_rank', 'main_score', 'full28d_rank', 'full28d_score',
                'main_conc', 'full28d_conc', 'main_sig', 'full28d_sig'])
    for r in main:
        g = r['rat_symbol']
        fr = full28[rank_f28[g] - 1]
        w.writerow([g, rank_main[g], round(r['score'], 4),
                    rank_f28[g], round(fr['score'], 4),
                    round(r['concordance_rate'], 4), round(fr['concordance_rate'], 4),
                    round(r['sig_score'], 4), round(fr['sig_score'], 4)])

print("\n已保存 results/tables/ranking_sensitivity_full.csv")
