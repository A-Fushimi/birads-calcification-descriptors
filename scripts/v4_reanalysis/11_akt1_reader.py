#!/usr/bin/env python3
"""11_akt1_reader.py — 2本柱（A案、2026-11-23 決裁）の第2の柱：読影者の点状判定と AKT1 E17K の関係を記述する。
v3 で既に出ていた結果（Cliff δ・q・並べ替えの family-wise p）を、診断の形（感度・特異度など）と
ほかのドライバー変異・粒子数との関係で書き出す。記述的な追加で、新しい検定の族は作らない（Fisher の p は
v3 の Table 5 と同じ値になることを確かめる）。入力は v4_manuscript の結果ファイル（読むだけ）。出力は results/。"""
import os, csv
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, beta

HERE = os.path.dirname(os.path.abspath(__file__))
V = os.path.join(HERE, '..', 'v4_manuscript'); OUT = os.path.join(HERE, 'results')
m = pd.read_csv(os.path.join(V, 'analysis_master.csv')); m['k'] = m.case_id.str.split('_').str[0]
v = pd.read_csv(os.path.join(V, 'variant_reannotation.csv'))
hc = v[v.high_conf_oncogenic.astype(str).isin(['True', '1'])]
punct = (m.read_morph == '円形/点状').astype(int); akt = m.akt1_e17k.astype(int)

def cp(x, n):  # Clopper–Pearson 95%
    lo = 0.0 if x == 0 else beta.ppf(0.025, x, n - x + 1)
    hi = 1.0 if x == n else beta.ppf(0.975, x + 1, n - x)
    return lo, hi

tp = int(((punct == 1) & (akt == 1)).sum()); fn = int(((punct == 0) & (akt == 1)).sum())
fp = int(((punct == 1) & (akt == 0)).sum()); tn = int(((punct == 0) & (akt == 0)).sum())
p = fisher_exact([[tp, fn], [fp, tn]])[1]
rows = []
for name, x, n in [('sensitivity', tp, tp + fn), ('specificity', tn, tn + fp), ('ppv', tp, tp + fp), ('npv', tn, tn + fn)]:
    lo, hi = cp(x, n); rows.append(dict(measure=name, x=x, n=n, value=x / n, ci_lo=lo, ci_hi=hi))
cal = dict(r for r in csv.reader(open(os.path.join(V, 'permutation_calibration.csv'))) if len(r) == 2 and r[0] != 'quantity')
rows += [dict(measure='fisher_p', value=p), dict(measure='family_wise_p_permutation', value=float(cal['family_wise_p_of_observed_min'])),
         dict(measure='observed_min_p_v3', value=float(cal['observed_min_p']))]
pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A5_akt1_reader_diagnostic.csv'), index=False)

# ほかのドライバー変異と読影
mp = {'円形/点状': 'punctate', '微細多形性': 'fine pleomorphic', '淡く不明瞭': 'amorphous'}
dr = []
for g in ['AKT1', 'PIK3CA', 'SF3B1', 'KRAS']:
    ids = set(hc[hc.Gene == g].case)
    sub = m[m.k.isin(ids)]
    for _, r in sub.iterrows():
        dr.append(dict(gene=g, variant=hc[(hc.Gene == g) & (hc.case == r.k)]['HGVS.p'].iloc[0], lesion=f'L{int(r.case_num):02d}',
                       reader_morphology=mp[r.read_morph], co_driver=';'.join(sorted(set(hc[hc.case == r.k].Gene) - {g})) or ''))
pd.DataFrame(dr).to_csv(os.path.join(OUT, 'A5_driver_reader_calls.csv'), index=False)

# 点状と判定された病変の中で、AKT1 の有無と粒子数・広がり
pp = m[punct == 1]
cmp_ = []
for col, lab in [('mag_cl_n_particles', 'index-cluster particles'), ('mag_cl_n_particles_shape', 'shape-eligible particles')]:
    a = pp[pp.akt1_e17k == 1][col].dropna(); b = pp[pp.akt1_e17k == 0][col].dropna()
    cmp_.append(dict(feature=lab, akt1_n=len(a), akt1_median=a.median(), wt_n=len(b), wt_median=b.median()))
pd.DataFrame(cmp_).to_csv(os.path.join(OUT, 'A5_punctate_by_akt1_particles.csv'), index=False)
print(pd.DataFrame(rows).round(4).to_string()); print(pd.DataFrame(dr).to_string()); print(pd.DataFrame(cmp_).to_string())
