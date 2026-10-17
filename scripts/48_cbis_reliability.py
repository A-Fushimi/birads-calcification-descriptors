#!/usr/bin/env python3
"""
48_cbis_reliability.py — 再現性の所見を公開データ約1,600病変で再現する

自施設36例で得た「コントラスト・サイズ・鮮鋭度は再現するが、形・多形性は再現しない」を、
CBIS-DDSM の同一パイプラインで検証する。撮影様式（デジタイズフィルム vs FFDM）も
装置も母集団も異なるので、ここで同じ順序が出れば測定物理に由来する現象と言える。

出力: cbis_reliability.csv / .md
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
N_SPLIT = 100
MIN_PARTICLES = 10
KS = [5, 10, 20, 40]

FEATURES = [
    ('contrast_med', 'Contrast (median)', 'contrast'),
    ('cnr_med', 'CNR (median)', 'contrast'),
    ('size_med', 'Particle size (median)', 'size'),
    ('sharp_med', 'Edge sharpness', 'edge'),
    ('solid_med', 'Solidity (median)', 'shape'),
    ('elong_med', 'Elongation (median)', 'shape'),
    ('elong_cv', 'Elongation CV', 'shape'),
    ('size_cv', 'Size CV', 'heterogeneity'),
    ('monomorphism_index', 'Monomorphism index', 'shape'),
]
COL = {'contrast_med': 'contrast', 'cnr_med': 'cnr', 'size_med': 'size',
       'sharp_med': 'sharp', 'solid_med': 'solid', 'elong_med': 'elong',
       'elong_cv': 'elong', 'size_cv': 'size', 'monomorphism_index': None}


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


def load():
    per = defaultdict(list)
    with open(_pkg_path('cbis_particles.csv')) as f:
        for r in csv.DictReader(f):
            if r.get('shape_ok') != '1':
                continue
            try:
                per[r['lesion']].append(dict(
                    size=float(r['iw_size_mm']), elong=float(r['elongation']),
                    solid=float(r['solidity']), sharp=float(r['sharpness_per_mm']),
                    contrast=float(r['contrast']), cnr=float(r['cnr'])))
            except (KeyError, ValueError):
                continue
    return {k: v for k, v in per.items() if len(v) >= MIN_PARTICLES}


def reliability(per, key, k=None):
    col = COL[key]
    rs = []
    for _ in range(N_SPLIT):
        h1, h2 = [], []
        for parts in per.values():
            n = len(parts)
            kk = k if k is not None else n // 2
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
        if len(h1) >= 30:
            r = stats.spearmanr(h1, h2)[0]
            if np.isfinite(r):
                rs.append(r)
    if not rs:
        return np.nan, 0
    r_hh = float(np.median(rs))
    return float(np.clip(2 * r_hh / (1 + r_hh), 0, 1)), len(h1)


def main():
    per = load()
    counts = sorted(len(v) for v in per.values())
    print(f'lesions with >={MIN_PARTICLES} shape-measurable particles: {len(per)} '
          f'(median {int(np.median(counts))} particles)', flush=True)

    rows = []
    for key, label, fam in FEATURES:
        r_half, n_les = reliability(per, key)
        rk = {}
        for k in KS:
            rk[k] = reliability(per, key, k)[0]
        rows.append(dict(feature=key, label=label, family=fam, n_lesions=n_les,
                         r_xx_half=r_half, **{f'r_xx_k{k}': rk[k] for k in KS}))
        print(f'  {label:24s} half={r_half:.3f}  ' +
              '  '.join(f'k{k}={rk[k]:.2f}' for k in KS), flush=True)

    with open(_pkg_path('cbis_reliability.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    lines = ['# Split-half reliability in CBIS-DDSM', '',
             f'{len(per)} lesions with at least {MIN_PARTICLES} shape-measurable particles '
             f'(median {int(np.median(counts))} particles per lesion). '
             'Same pipeline and same estimator as the institutional cohort.', '',
             '| Family | Feature | n lesions | r_xx (half) | ' +
             ' | '.join(f'k={k}' for k in KS) + ' |',
             '|---|---|---:|---:|' + '---:|' * len(KS)]
    for r in sorted(rows, key=lambda x: -x['r_xx_half']):
        lines.append(f"| {r['family']} | {r['label']} | {r['n_lesions']} | "
                     f"{r['r_xx_half']:.3f} | " +
                     ' | '.join(f"{r[f'r_xx_k{k}']:.2f}" for k in KS) + ' |')
    open(_pkg_path('cbis_reliability.md'), 'w').write('\n'.join(lines) + '\n')
    print('\nwrote cbis_reliability.md / .csv')


if __name__ == '__main__':
    main()
