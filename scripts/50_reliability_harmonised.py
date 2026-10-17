#!/usr/bin/env python3
"""
50_reliability_harmonised.py — 監査指摘への対応：再現性解析を揃え直し、母集団依存を直接検証する

指摘1（粒子数の表記）：分割半+Spearman–Brown は「各半分 k 個」から
  **合計 2k 個の測定の再現性**を推定している。x軸は 2k と表記すべき。
  さらに k を上げると対象病変が入れ替わるため、比較が同一母集団でない。
  → 本スクリプトでは (a) 合計粒子数で表記し、(b) 全 k で同一の病変集合（最大 k の条件を満たす病変）に固定する。

指摘2（推定量が同一でない）：39_ は contrast/CNR を全粒子から、48_ は shape_ok 粒子のみから算出していた。
  contrast で足切りしてから contrast の再現性を測るのは選択バイアス。
  → 本スクリプトでは **contrast/CNR は全粒子、形状指標は shape_ok 粒子**の規則を両データセットで統一する。

指摘5（母集団依存が事後説明）：伸長の再現性が公開データで高い理由を「母集団が不均質だから」と
  説明していたが未検証だった。
  → CBIS を (i) 全4クラス (ii) pleomorphic のみ (iii) punctate+pleomorphic のみ に層別して再計算する。
    均質な部分集合で伸長の再現性が下がれば、母集団依存の説明は支持される。

出力: reliability_harmonised.csv / .md
"""
import os, csv, math
from collections import defaultdict
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
RNG = np.random.default_rng(20260816)
N_SPLIT = 100
MIN_TOTAL = 10          # 分割半に必要な最小粒子数（各半5個）
KS_TOTAL = [10, 20, 40, 80]   # 合計粒子数（各半 5/10/20/40）

FEATURES = [
    ('contrast_med', 'Contrast (median)', 'contrast', False),
    ('cnr_med', 'CNR (median)', 'contrast', False),
    ('size_med', 'Particle size (median)', 'size', True),
    ('sharp_med', 'Edge sharpness', 'edge', True),
    ('solid_med', 'Solidity (median)', 'shape', True),
    ('elong_med', 'Elongation (median)', 'shape', True),
    ('elong_cv', 'Elongation CV', 'shape', True),
    ('size_cv', 'Size CV', 'heterogeneity', True),
    ('monomorphism_index', 'Monomorphism index', 'shape', True),
]
COL = {'contrast_med': 'contrast', 'cnr_med': 'cnr', 'size_med': 'size', 'sharp_med': 'sharp',
       'solid_med': 'solid', 'elong_med': 'elong', 'elong_cv': 'elong', 'size_cv': 'size',
       'monomorphism_index': None}


def calc(sizes, elongs, vals, key):
    if key == 'monomorphism_index':
        s = np.asarray(sizes, float); e = np.asarray(elongs, float)
        s, e = s[np.isfinite(s)], e[np.isfinite(e)]
        if len(s) < 3 or len(e) < 3 or np.median(s) == 0 or np.median(e) == 0:
            return np.nan
        return 2.0 / (2.0 + s.std(ddof=1) / np.median(s) + e.std(ddof=1) / np.median(e))
    v = np.asarray(vals, float); v = v[np.isfinite(v)]
    if len(v) < 3:
        return np.nan
    if key.endswith('_cv'):
        m = np.median(v)
        return float(v.std(ddof=1) / m) if m else np.nan
    return float(np.median(v))


def load_cbis():
    per = defaultdict(list)
    meta = {}
    # 第3回監査対応：同一病変の CC/MLO 二重計上を避けるため、病変あたり1ビューに絞った粒子表を使う
    _pf = os.path.join(HERE, 'cbis_particles_lesion.csv')
    if not os.path.exists(_pf):
        _pf = os.path.join(HERE, '..', 'results', 'cbis_particles_lesion.csv')
    with open(_pf) as f:
        for r in csv.DictReader(f):
            try:
                p = dict(size=float(r['iw_size_mm']), elong=float(r['elongation']),
                         solid=float(r['solidity']), sharp=float(r['sharpness_per_mm']),
                         contrast=float(r['contrast']), cnr=float(r['cnr']),
                         shape_ok=r.get('shape_ok') == '1')
            except (KeyError, ValueError):
                continue
            per[r['lesion']].append(p)
            meta[r['lesion']] = r['calc_type'].strip().upper()
    return per, meta


def load_inst(tag):
    """自施設。tag='mag' は index cluster 限定、'spec' は全粒子。"""
    per = defaultdict(list)
    with open(os.path.join(HERE, 'particle_morphometry_particles.csv')) as f:
        for r in csv.DictReader(f):
            cat = r['category'][0]
            want = '②' if tag == 'mag' else '③'
            if cat != want:
                continue
            if tag == 'mag' and r.get('in_cluster') != '1':
                continue
            try:
                per[r['case']].append(dict(
                    size=float(r['iw_size_mm']), elong=float(r['elongation']),
                    solid=float(r['solidity']), sharp=float(r['sharpness_per_mm']),
                    contrast=float(r['contrast']), cnr=float(r['cnr']),
                    shape_ok=r.get('shape_ok') == '1'))
            except (KeyError, ValueError):
                continue
    return per


def reliability(per, key, need_shape, k_half=None, fixed_set=None):
    """分割半→Spearman–Brown。need_shape の特徴量のみ shape_ok で絞る。"""
    col = COL[key]
    keys = fixed_set if fixed_set is not None else list(per)
    rs, n_les = [], 0
    for _ in range(N_SPLIT):
        h1, h2 = [], []
        for lid in keys:
            parts = [p for p in per[lid] if (p['shape_ok'] or not need_shape)]
            n = len(parts)
            kk = k_half if k_half is not None else n // 2
            if n < 2 * kk or kk < 3:
                continue
            idx = RNG.permutation(n)
            a, b = idx[:kk], idx[kk:2 * kk]

            def f(sel):
                s = [parts[i]['size'] for i in sel]
                e = [parts[i]['elong'] for i in sel]
                v = None if col is None else [parts[i][col] for i in sel]
                return calc(s, e, v, key)
            f1, f2 = f(a), f(b)
            if np.isfinite(f1) and np.isfinite(f2):
                h1.append(f1); h2.append(f2)
        if len(h1) >= 12:
            r = stats.spearmanr(h1, h2)[0]
            if np.isfinite(r):
                rs.append(r)
            n_les = len(h1)
    if not rs:
        return np.nan, np.nan, np.nan, 0
    r_hh = np.array(rs)
    sb = 2 * r_hh / (1 + r_hh)
    sb = np.clip(sb, 0, 1)
    return float(np.median(sb)), float(np.percentile(sb, 2.5)), float(np.percentile(sb, 97.5)), n_les


def eligible(per, need_shape, min_total):
    return [k for k, v in per.items()
            if sum(1 for p in v if (p['shape_ok'] or not need_shape)) >= min_total]


def main():
    cbis, meta = load_cbis()
    inst_mag = load_inst('mag')
    inst_spec = load_inst('spec')
    print(f'CBIS lesions {len(cbis)}; institutional magnification {len(inst_mag)}, '
          f'specimen {len(inst_spec)}', flush=True)

    strata = {
        'CBIS every labelled lesion': list(cbis),
        'CBIS all four descriptor classes': [k for k in cbis if meta[k] in
                                             ('PUNCTATE', 'AMORPHOUS', 'PLEOMORPHIC',
                                              'FINE_LINEAR_BRANCHING')],
        'CBIS pleomorphic only': [k for k in cbis if meta[k] == 'PLEOMORPHIC'],
        'CBIS punctate + pleomorphic': [k for k in cbis if meta[k] in ('PUNCTATE', 'PLEOMORPHIC')],
    }

    rows = []
    for key, label, fam, need_shape in FEATURES:
        # 自施設（規則を統一：contrast/CNR は全粒子）
        for tag, per, name in [('mag', inst_mag, 'Institutional, magnification'),
                               ('spec', inst_spec, 'Institutional, specimen')]:
            el = eligible(per, need_shape, MIN_TOTAL)
            m, lo, hi, n = reliability(per, key, need_shape, fixed_set=el)
            rows.append(dict(dataset=name, stratum='all', feature=key, label=label, family=fam,
                             n_lesions=n, r_xx=m, ci_lo=lo, ci_hi=hi))
        # CBIS（層別）
        for sname, ids in strata.items():
            sub = {k: cbis[k] for k in ids}
            el = eligible(sub, need_shape, MIN_TOTAL)
            if len(el) < 30:
                continue
            m, lo, hi, n = reliability(sub, key, need_shape, fixed_set=el)
            rows.append(dict(dataset='CBIS-DDSM', stratum=sname.replace('CBIS ', ''),
                             feature=key, label=label, family=fam,
                             n_lesions=n, r_xx=m, ci_lo=lo, ci_hi=hi))
        print(f'  {label:24s} done', flush=True)

    # 粒子数依存（合計粒子数で表記、同一病変集合に固定）
    krows = []
    for key, label, fam, need_shape in FEATURES:
        for tag, per, name in [('mag', inst_mag, 'Institutional, magnification'),
                               ('cbis', cbis, 'CBIS-DDSM')]:
            fixed = eligible(per, need_shape, max(KS_TOTAL))
            if len(fixed) < 20:
                fixed = eligible(per, need_shape, 40)
            if len(fixed) < 20:
                continue
            for total in KS_TOTAL:
                m, lo, hi, n = reliability(per, key, need_shape, k_half=total // 2,
                                           fixed_set=fixed)
                if n:
                    krows.append(dict(dataset=name, feature=key, label=label,
                                      total_particles=total, n_lesions=n, r_xx=m))
    with open(os.path.join(HERE, 'reliability_harmonised.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    with open(os.path.join(HERE, 'reliability_vs_total_particles.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(krows[0].keys()))
        w.writeheader(); w.writerows(krows)

    # ---- レポート ----
    L = ['# Reliability with harmonised inclusion rules, and a direct test of population dependence',
         '',
         'Inclusion rule now identical across datasets: contrast and CNR are computed from **all** '
         'detected particles; shape and size features from particles whose contrast exceeds three '
         'times the local noise. Reliability is the median Spearman–Brown-corrected split-half '
         'correlation over 100 random splits, with the 2.5–97.5th percentile across splits.', '',
         '| Feature | Family | ' + ' | '.join(sorted({r['dataset'] + ' / ' + r['stratum'] for r in rows})) + ' |']
    cols = sorted({(r['dataset'], r['stratum']) for r in rows})
    L = L[:4] + ['| Feature | Family | ' + ' | '.join(f'{d} ({s})' for d, s in cols) + ' |',
                 '|---|---|' + '---:|' * len(cols)]
    for key, label, fam, _ in FEATURES:
        cells = []
        for d, s in cols:
            m = [r for r in rows if r['feature'] == key and r['dataset'] == d and r['stratum'] == s]
            cells.append(f"{m[0]['r_xx']:.2f}" if m and np.isfinite(m[0]['r_xx']) else '—')
        L.append(f'| {label} | {fam} | ' + ' | '.join(cells) + ' |')

    L += ['', '## Reliability as a function of total particles used (fixed lesion set)', '',
          '| Dataset | Feature | ' + ' | '.join(f'{k} particles' for k in KS_TOTAL) + ' |',
          '|---|---|' + '---:|' * len(KS_TOTAL)]
    for d in ['Institutional, magnification', 'CBIS-DDSM']:
        for key, label, fam, _ in FEATURES:
            cells = []
            for total in KS_TOTAL:
                m = [r for r in krows if r['dataset'] == d and r['feature'] == key
                     and r['total_particles'] == total]
                cells.append(f"{m[0]['r_xx']:.2f}" if m else '—')
            if any(c != '—' for c in cells):
                L.append(f'| {d} | {label} | ' + ' | '.join(cells) + ' |')

    open(os.path.join(HERE, 'reliability_harmonised.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
