#!/usr/bin/env python3
# 定稿前第 1 条：综合分数显著性分项口径对齐 + 四分项/总分/两敏感性方案同源导出
# 问题：原 step12 中 n_sig_rat/n_sig_mouse 从各自单队列全时间点统计（大鼠5、小鼠6），
#       与"5 个跨物种时间配对"的口径不一致，导致 n_sig_mouse 可取 6（81 个基因）。
# 修正：显著性分项对齐到 5 个配对对应的时间点（双方各 5 个时间点）：
#       大鼠 d1/d3/d7/d14/d56（5 对比）；小鼠 1d/3d/7d/14d/42d（5 时间点，排除 28d）。
#       效应量分项同样仅用这 5+5 个配对时间点的 log2FC（慢性期权重 1.5）。
# 输出：
#   results/tables/candidate_ranking.csv              （主结果，四分项+总分，口径统一）
#   results/tables/candidate_ranking_components.csv   （四分项+总分透明表）
#   results/tables/ranking_sensitivity.csv            （两敏感性方案：d56->28d、等权）
import csv
from collections import defaultdict, Counter

# ---------- 读取同源映射 ----------
orthologs = []  # (rat_symbol, mouse_symbol, module)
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

# ---------- 时间点口径（统一为 5 配对对应时间点） ----------
# 大鼠 5 个对比；小鼠 5 个配对时间点（排除 28d，因 28d 不属于 5 配对）
RAT_TP = ['d1-sham', 'd3-sham', 'd7-sham', 'd14-sham', 'd56-sham']
MOUSE_TP = ['1d', '3d', '7d', '14d', '42d']          # 5 个配对时间点，排除 28d

# 主配对（5 个跨物种配对）
PRIMARY_PAIRS = [
    ('d1-sham', '1d', 1),
    ('d3-sham', '3d', 3),
    ('d7-sham', '7d', 7),
    ('d14-sham', '14d', 14),
    ('d56-sham', '42d', 42),   # 晚期单一配对
]

def day_weight(day):
    return 1.5 if day >= 7 else 1.0

def compute_scores(pairs, equal_weight=False):
    """给定配对列表与权重方案，计算每个基因四分项与总分。
    显著性分项始终用 RAT_TP + MOUSE_TP（各 5 时间点），与配对列表解耦。"""
    results = []
    for rat_g, mouse_g, module in orthologs:
        if module not in ('phagosome', 'lysosome'):
            continue
        if rat_g not in rat_de or mouse_g not in mouse_de:
            continue
        concordant = 0; discordant = 0; total_pairs = 0
        chronic_concordant = 0; chronic_total = 0
        pair_details = []
        for rat_c, mouse_c, day in pairs:
            r_fc = rat_de[rat_g].get(rat_c, {}).get('log2FC')
            m_fc = mouse_de[mouse_g].get(mouse_c, {}).get('log2FC')
            if r_fc is None or m_fc is None:
                pair_details.append((rat_c, mouse_c, 'NA'))
                continue
            total_pairs += 1
            if day >= 7:
                chronic_total += 1
            if (r_fc * m_fc) > 0:
                concordant += 1
                if day >= 7: chronic_concordant += 1
                pair_details.append((rat_c, mouse_c, 'conc'))
            elif (r_fc * m_fc) < 0:
                discordant += 1
                pair_details.append((rat_c, mouse_c, 'disc'))
            else:
                pair_details.append((rat_c, mouse_c, 'zero'))

        # 效应量 + 显著性：统一用 RAT_TP + MOUSE_TP（各 5 时间点）
        weighted_fc_sum = 0.0; fc_weight_sum = 0.0
        n_sig_rat = 0; n_tp_rat = 0
        n_sig_mouse = 0; n_tp_mouse = 0
        for rat_c in RAT_TP:
            fc = rat_de[rat_g].get(rat_c, {}).get('log2FC')
            if fc is None:
                continue
            day = int(rat_c.split('-')[0].replace('d', ''))
            w = 1.0 if equal_weight else day_weight(day)
            weighted_fc_sum += abs(fc) * w; fc_weight_sum += w
            n_tp_rat += 1
            if rat_de[rat_g][rat_c]['adjP'] < 0.05: n_sig_rat += 1
        for mouse_c in MOUSE_TP:
            fc = mouse_de[mouse_g].get(mouse_c, {}).get('log2FC')
            if fc is None:
                continue
            day = int(mouse_c.replace('d', ''))
            w = 1.0 if equal_weight else day_weight(day)
            weighted_fc_sum += abs(fc) * w; fc_weight_sum += w
            n_tp_mouse += 1
            if mouse_de[mouse_g][mouse_c]['adjP'] < 0.05: n_sig_mouse += 1

        mean_abs_fc = weighted_fc_sum / fc_weight_sum if fc_weight_sum > 0 else 0.0
        conc_rate = concordant / total_pairs if total_pairs > 0 else 0.0
        chronic_rate = chronic_concordant / chronic_total if chronic_total > 0 else 0.0
        sig_score = (n_sig_rat / max(n_tp_rat, 1) + n_sig_mouse / max(n_tp_mouse, 1)) / 2
        results.append({
            'module': module, 'rat_symbol': rat_g, 'mouse_symbol': mouse_g,
            'concordance_rate': conc_rate, 'chronic_conc_rate': chronic_rate,
            'n_concordant': concordant, 'n_discordant': discordant,
            'n_pairs': total_pairs, 'mean_abs_fc': mean_abs_fc,
            'n_sig_rat': n_sig_rat, 'n_sig_mouse': n_sig_mouse,
            'n_tp_rat': n_tp_rat, 'n_tp_mouse': n_tp_mouse,
            'sig_score': sig_score, 'pair_details': pair_details,
        })
    # min-max 标准化效应量（全体内）
    if results:
        fcs = [r['mean_abs_fc'] for r in results]
        fc_min, fc_max = min(fcs), max(fcs)
        for r in results:
            r['fc_norm'] = (r['mean_abs_fc'] - fc_min) / (fc_max - fc_min) if fc_max > fc_min else 0.5
            r['score'] = (0.40 * r['concordance_rate'] + 0.25 * r['chronic_conc_rate']
                          + 0.20 * r['sig_score'] + 0.15 * r['fc_norm'])
    return results

# ---------- 主结果（口径统一：显著性/效应量均用各 5 配对时间点） ----------
results = compute_scores(PRIMARY_PAIRS)
print(f"[链条] 可评分同源基因(phagosome+lysosome): {len(results)}")
print(f"[检查] n_pairs 分布: {dict(Counter(r['n_pairs'] for r in results))}")
print(f"[检查] n_sig_rat 分布: {dict(Counter(r['n_sig_rat'] for r in results))}")
print(f"[检查] n_sig_mouse 分布: {dict(Counter(r['n_sig_mouse'] for r in results))}")
results.sort(key=lambda x: x['score'], reverse=True)

# 主结果表（保持原有列，口径统一）
out_cols = ['rank', 'module', 'rat_symbol', 'mouse_symbol', 'score',
            'concordance_rate', 'chronic_conc_rate', 'n_concordant', 'n_discordant', 'n_pairs',
            'mean_abs_fc', 'n_sig_rat', 'n_sig_mouse', 'pair_details']
with open('results/tables/candidate_ranking.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(out_cols)
    for i, r in enumerate(results, 1):
        w.writerow([i, r['module'], r['rat_symbol'], r['mouse_symbol'],
                    round(r['score'], 4), round(r['concordance_rate'], 4),
                    round(r['chronic_conc_rate'], 4), r['n_concordant'], r['n_discordant'],
                    r['n_pairs'], round(r['mean_abs_fc'], 4), r['n_sig_rat'], r['n_sig_mouse'],
                    ';'.join(f"{a}vs{b}:{c}" for a, b, c in r['pair_details'])])

# 四分项 + 总分透明表
comp_cols = ['rank', 'rat_symbol', 'mouse_symbol', 'module',
             'score', 'comp_direction(0.40)', 'comp_chronic(0.25)',
             'comp_sig(0.20)', 'comp_effect(0.15)',
             'concordance_rate', 'chronic_conc_rate', 'sig_score', 'fc_norm',
             'n_sig_rat', 'n_sig_mouse', 'n_tp_rat', 'n_tp_mouse']
with open('results/tables/candidate_ranking_components.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(comp_cols)
    for i, r in enumerate(results, 1):
        w.writerow([i, r['rat_symbol'], r['mouse_symbol'], r['module'],
                    round(r['score'], 4),
                    round(0.40 * r['concordance_rate'], 4),
                    round(0.25 * r['chronic_conc_rate'], 4),
                    round(0.20 * r['sig_score'], 4),
                    round(0.15 * r['fc_norm'], 4),
                    round(r['concordance_rate'], 4), round(r['chronic_conc_rate'], 4),
                    round(r['sig_score'], 4), round(r['fc_norm'], 4),
                    r['n_sig_rat'], r['n_sig_mouse'], r['n_tp_rat'], r['n_tp_mouse']])

# ---------- 敏感性1：晚期改 d56->28d ----------
pairs_28d = PRIMARY_PAIRS[:-1] + [('d56-sham', '28d', 28)]
res_28d = compute_scores(pairs_28d)
res_28d.sort(key=lambda x: x['score'], reverse=True)

# ---------- 敏感性2：等权（去慢性期权重，day_weight 恒 1.0） ----------
res_equal = compute_scores(PRIMARY_PAIRS, equal_weight=True)
res_equal.sort(key=lambda x: x['score'], reverse=True)

# ---------- 输出敏感性结果 ----------
main_top20 = set(r['rat_symbol'] for r in results[:20])
s1_top20 = set(r['rat_symbol'] for r in res_28d[:20])
s2_top20 = set(r['rat_symbol'] for r in res_equal[:20])
main_top5 = set(r['rat_symbol'] for r in results[:5])
s1_top5 = set(r['rat_symbol'] for r in res_28d[:5])
s2_top5 = set(r['rat_symbol'] for r in res_equal[:5])
print(f"\n[敏感性] 主 vs 晚期28d Top20 重叠: {len(main_top20 & s1_top20)}/20")
print(f"[敏感性] 主 vs 等权 Top20 重叠: {len(main_top20 & s2_top20)}/20")
print(f"[敏感性] Top5: 主={sorted(main_top5)}")
print(f"[敏感性] Top5: 28d={sorted(s1_top5)}  等权={sorted(s2_top5)}")

rank_map = {r['rat_symbol']: i for i, r in enumerate(results, 1)}
rank_28d_map = {r['rat_symbol']: i for i, r in enumerate(res_28d, 1)}
rank_eq_map = {r['rat_symbol']: i for i, r in enumerate(res_equal, 1)}
with open('results/tables/ranking_sensitivity.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['gene', 'main_rank', 'main_score', 'rank_28d', 'score_28d',
                'rank_equal', 'score_equal'])
    for r in results:
        g = r['rat_symbol']
        w.writerow([g, rank_map[g], round(r['score'], 4),
                    rank_28d_map[g], round(res_28d[rank_28d_map[g] - 1]['score'], 4),
                    rank_eq_map[g], round(res_equal[rank_eq_map[g] - 1]['score'], 4)])

print("\n已保存 candidate_ranking.csv + candidate_ranking_components.csv + ranking_sensitivity.csv")
print("\n========== 主结果 Top10（口径统一后） ==========")
for r in results[:10]:
    print(f"{r['rat_symbol']:10s} {r['module']:10s} score={r['score']:.4f} "
          f"conc={r['concordance_rate']:.2f} chronic={r['chronic_conc_rate']:.2f} "
          f"sig={r['sig_score']:.3f}({r['n_sig_rat']}/{r['n_sig_mouse']}) fc={r['mean_abs_fc']:.2f}")
