#!/usr/bin/env python3
"""
40_reliability_vs_particle_count.py — 形の指標を安定して測るには何粒子必要か

39_ で判明したこと：病変内の粒子を半分に割ると、
  ・コントラスト・CNR・サイズ・鮮鋭度 は再現する（r_xx 0.76–0.92）
  ・伸長・単形性・サイズCV・サイズ多様度 は再現しない（r_xx 0.06–0.47）
つまり形・多形性の指標は、**組織の重なりの有無以前に**、病変の粒子集団から
安定に推定できていない。粒子ごとのばらつきが病変間の差より大きいためである。

本スクリプトは「では何粒子あれば安定するのか」を実測する。
各病変から互いに素な k 粒子ずつを2組取り、病変間で順位相関を取って
Spearman–Brown 補正した再現性 r_xx(k) を k を変えて描く。

臨床的含意：必要 k が実際の病変あたり粒子数（②の index cluster で中央値32、③で23）を
上回るなら、その指標は現行の撮影条件では原理的に測れない。

出力: reliability_vs_k.csv / .md
"""
import os, csv, math
from collections import defaultdict
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
# --- packaged-copy path resolution: fall back to ../results for inputs ---
def _pkg_path(fn, _here=None):
    import os
    here = _here or os.path.dirname(os.path.abspath(__file__))
    p = os.path.join(here, fn)
    if os.path.exists(p):
        return p
    alt = os.path.abspath(os.path.join(here, '..', 'results', fn))
    return alt if os.path.exists(alt) else p

RNG = np.random.default_rng(20260815)
KS = [5, 10, 20, 40, 80]
N_REP = 200
MIN_LESIONS = 12

FEATURES = [
    ('size_med', '粒子サイズ 中央値', 'size'),
    ('contrast_med', 'コントラスト 中央値', 'contrast'),
    ('cnr_med', 'CNR 中央値', 'contrast'),
    ('sharp_med', '辺縁鮮鋭度 中央値', 'edge'),
    ('solid_med', 'solidity 中央値', 'shape'),
    ('elong_med', '伸長 中央値', 'shape'),
    ('elong_cv', '伸長 CV', 'shape'),
    ('size_cv', 'サイズ CV', 'heterogeneity'),
    ('monomorphism_index', '単形性指数', 'shape'),
]


def calc(vals_size, vals_elong, vals, key):
    if key == 'monomorphism_index':
        s = np.asarray(vals_size, float)
        e = np.asarray(vals_elong, float)
        s, e = s[np.isfinite(s)], e[np.isfinite(e)]
        if len(s) < 3 or len(e) < 3 or np.median(s) == 0 or np.median(e) == 0:
            return np.nan
        return 2.0 / (2.0 + s.std(ddof=1) / np.median(s) + e.std(ddof=1) / np.median(e))
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    if len(v) < 3:
        return np.nan
    if key.endswith('_cv'):
        m = np.median(v)
        return float(v.std(ddof=1) / m) if m else np.nan
    return float(np.median(v))


COLS = {'size_med': 'size', 'contrast_med': 'contrast', 'cnr_med': 'cnr',
        'sharp_med': 'sharp', 'solid_med': 'solid', 'elong_med': 'elong',
        'elong_cv': 'elong', 'size_cv': 'size', 'monomorphism_index': None}


def load(tag, cluster_only):
    per = defaultdict(list)
    with open(_pkg_path('particle_morphometry_particles.csv')) as f:
        for r in csv.DictReader(f):
            cat = r['category'][0]
            want = {'mag': '②', 'spec': '③', 'pre': '①'}[tag]
            if cat != want:
                continue
            if cluster_only and r.get('in_cluster') != '1':
                continue
            if r.get('shape_ok') != '1':
                continue
            case = int(''.join(ch for ch in r['case'].split('_')[0] if ch.isdigit()))
            try:
                per[case].append(dict(size=float(r['iw_size_mm']), elong=float(r['elongation']),
                                      solid=float(r['solidity']),
                                      sharp=float(r['sharpness_per_mm']),
                                      contrast=float(r['contrast']), cnr=float(r['cnr'])))
            except (KeyError, ValueError):
                continue
    return per


def reliability_at_k(per, key, k):
    col = COLS[key]
    rs = []
    for _ in range(N_REP):
        h1, h2 = [], []
        for case, parts in per.items():
            if len(parts) < 2 * k:
                continue
            idx = RNG.permutation(len(parts))
            a, b = idx[:k], idx[k:2 * k]
            def f(sel):
                s = [parts[i]['size'] for i in sel]
                e = [parts[i]['elong'] for i in sel]
                v = None if col is None else [parts[i][col] for i in sel]
                return calc(s, e, v, key)
            f1, f2 = f(a), f(b)
            if np.isfinite(f1) and np.isfinite(f2):
                h1.append(f1)
                h2.append(f2)
        if len(h1) >= MIN_LESIONS:
            r = stats.spearmanr(h1, h2)[0]
            if np.isfinite(r):
                rs.append(r)
    if not rs:
        return np.nan, 0
    r_hh = float(np.median(rs))
    r_xx = 2 * r_hh / (1 + r_hh) if r_hh > -1 else np.nan
    return float(np.clip(r_xx, 0, 1)), len(h1)


def main():
    datasets = [('mag', True, '②拡大MG（index cluster）'),
                ('mag', False, '②拡大MG（全候補：粒子数を稼ぐため）'),
                ('spec', False, '③検体MG')]
    rows = []
    for tag, cl, label in datasets:
        per = load(tag, cl)
        counts = sorted(len(v) for v in per.values())
        med = int(np.median(counts)) if counts else 0
        for key, fname, family in FEATURES:
            for k in KS:
                r_xx, n_les = reliability_at_k(per, key, k)
                if n_les < MIN_LESIONS:
                    continue
                rows.append(dict(dataset=label, median_particles=med, family=family,
                                 feature=key, label=fname, k=k, n_lesions=n_les,
                                 r_xx=r_xx))

    out = _pkg_path('reliability_vs_k.csv')
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    lines = ['# 特徴量を安定して測るのに必要な粒子数', '',
             '各病変から互いに素な k 粒子を2組取り、病変間の順位相関から Spearman–Brown 補正した'
             '再現性 r_xx(k) を推定した（200反復）。r_xx ≥ 0.8 を「安定」の目安とする。', '']
    cur = None
    for r in rows:
        if r['dataset'] != cur:
            cur = r['dataset']
            lines += ['', f"## {cur}（病変あたり粒子数 中央値 {r['median_particles']}）", '',
                      '| 系統 | 特徴量 | ' + ' | '.join(f'k={k}' for k in KS) + ' |',
                      '|---|---|' + '---:|' * len(KS)]
    # 表を特徴量ごとに組み直す
    lines = lines[:4]
    for tag_label in dict.fromkeys(r['dataset'] for r in rows):
        sub = [r for r in rows if r['dataset'] == tag_label]
        med = sub[0]['median_particles']
        lines += ['', f'## {tag_label}（病変あたり粒子数 中央値 {med}）', '',
                  '| 系統 | 特徴量 | ' + ' | '.join(f'k={k}' for k in KS) + ' |',
                  '|---|---|' + '---:|' * len(KS)]
        for key, fname, family in FEATURES:
            cells = []
            for k in KS:
                m = [r for r in sub if r['feature'] == key and r['k'] == k]
                cells.append(f"{m[0]['r_xx']:.2f}" if m else '—')
            lines.append(f'| {family} | {fname} | ' + ' | '.join(cells) + ' |')

    lines += ['', '## 読み方', '',
              '・r_xx ≥ 0.8 に達する k が、その特徴量を安定に測るのに必要な粒子数である。',
              '・実際の病変あたり粒子数（②の index cluster で中央値32、③で23）を上回る k が必要な指標は、'
              '現行の撮影条件では**原理的に測定できない**。',
              '・組織の重なりが無い③検体MGでも同じ傾向であれば、問題は重なりではなく'
              '**粒子集団の内在的なばらつき**にある。']

    md = _pkg_path('reliability_vs_k.md')
    open(md, 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print(f'\nwrote {os.path.basename(md)} / {os.path.basename(out)}')


if __name__ == '__main__':
    main()
