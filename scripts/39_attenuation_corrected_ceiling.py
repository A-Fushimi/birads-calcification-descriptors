#!/usr/bin/env python3
"""
39_attenuation_corrected_ceiling.py — 測定の上限を「サンプリング雑音」と分離して求める

問題
  ②index cluster（粒子中央値32個）と③検体MG（同23個）の一致度は、
  (a) 乳腺の重なりによる情報の消失 と (b) 粒子数が少ないことによる推定の不安定さ
  の両方で下がる。両者を分けないと「形は測れない」と言い切れない。

方法（古典的な減衰補正）
  1. 各病変の粒子を無作為に半分ずつに分け、各半分で特徴量を算出する。
     病変間で「前半 vs 後半」の順位相関 r_hh を取り、Spearman–Brown で
     r_xx = 2·r_hh/(1+r_hh) を求める＝その撮影条件におけるその特徴量の**再現性**。
  2. 観測された②↔③相関を ρ_obs / sqrt(r_xx(②)·r_xx(③)) で補正する
     ＝サンプリング雑音を取り除いた**真の一致度の推定値**（測定の上限）。

  再現性そのものも重要な結果である：r_xx が低い特徴量は、
  たとえ重なりが無くても病変内の粒子集団から安定に推定できないことを意味する。

出力: measurement_ceiling.csv / .md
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
N_SPLIT = 200          # 分割半の反復回数
MIN_PARTICLES = 10     # 半分に割って各5個以上を確保

FEATURES = [
    ('size_med', '粒子サイズ 中央値', 'size'),
    ('size_cv', '粒子サイズ CV', 'heterogeneity'),
    ('size_entropy', 'サイズ多様度', 'heterogeneity'),
    ('elong_med', '伸長 中央値', 'shape'),
    ('elong_cv', '伸長 CV', 'shape'),
    ('solid_med', 'solidity 中央値', 'shape'),
    ('monomorphism_index', '単形性指数', 'shape'),
    ('sharp_med', '辺縁鮮鋭度', 'edge'),
    ('contrast_med', 'コントラスト（局所背景差）', 'contrast'),
    ('cnr_med', 'CNR', 'contrast'),
]

PARTICLE_KEY = {'size_med': 'iw_size_mm', 'size_cv': 'iw_size_mm', 'size_entropy': 'iw_size_mm',
                'elong_med': 'elongation', 'elong_cv': 'elongation',
                'solid_med': 'solidity', 'monomorphism_index': None,
                'sharp_med': 'sharpness_per_mm', 'contrast_med': 'contrast', 'cnr_med': 'cnr'}


def feature_from(vals_size, vals_elong, vals, key):
    """粒子値の配列から病変レベル特徴量を再計算する（30_ の aggregate と同一定義）。"""
    v = np.asarray([x for x in vals if np.isfinite(x)], float) if vals is not None else None
    if key == 'monomorphism_index':
        s = np.asarray([x for x in vals_size if np.isfinite(x)], float)
        e = np.asarray([x for x in vals_elong if np.isfinite(x)], float)
        if len(s) < 3 or len(e) < 3:
            return np.nan
        cs = s.std(ddof=1) / np.median(s) if np.median(s) else np.nan
        ce = e.std(ddof=1) / np.median(e) if np.median(e) else np.nan
        return 2.0 / (2.0 + cs + ce) if np.isfinite(cs) and np.isfinite(ce) else np.nan
    if v is None or len(v) < 3:
        return np.nan
    if key.endswith('_med'):
        return float(np.median(v))
    if key.endswith('_cv'):
        m = np.median(v)
        return float(v.std(ddof=1) / m) if m else np.nan
    if key == 'size_entropy':
        vv = v[v > 0]
        if len(vv) < 5:
            return np.nan
        h, _ = np.histogram(np.log(vv), bins=12)
        p = h[h > 0] / h.sum()
        return float(-(p * np.log(p)).sum() / np.log(12))
    return np.nan


def load_particles():
    """症例 × 撮影種別 → 粒子リスト（②は index cluster 限定、③は全粒子）。"""
    per = defaultdict(list)
    with open(_pkg_path('particle_morphometry_particles.csv')) as f:
        for r in csv.DictReader(f):
            cat = r['category'][0]
            if cat not in ('②', '③'):
                continue
            tag = 'mag' if cat == '②' else 'spec'
            if tag == 'mag' and r.get('in_cluster') != '1':
                continue
            case = ''.join(ch for ch in r['case'].split('_')[0] if ch.isdigit())
            try:
                p = dict(size=float(r['iw_size_mm']), elong=float(r['elongation']),
                         solid=float(r['solidity']), sharp=float(r['sharpness_per_mm']),
                         contrast=float(r['contrast']), cnr=float(r['cnr']),
                         shape_ok=r.get('shape_ok') == '1')
            except (KeyError, ValueError):
                continue
            per[(int(case), tag)].append(p)
    return per


def series(parts, key):
    pk = PARTICLE_KEY[key]
    m = {'iw_size_mm': 'size', 'elongation': 'elong', 'solidity': 'solid',
         'sharpness_per_mm': 'sharp', 'contrast': 'contrast', 'cnr': 'cnr'}
    need_shape = key in ('elong_med', 'elong_cv', 'solid_med', 'monomorphism_index',
                         'sharp_med', 'size_med', 'size_cv', 'size_entropy')
    use = [p for p in parts if (p['shape_ok'] or not need_shape)]
    if pk is None:
        return ([p['size'] for p in use], [p['elong'] for p in use], None)
    return ([p['size'] for p in use], [p['elong'] for p in use], [p[m[pk]] for p in use])


def split_half_reliability(per, tag, key):
    """病変内で粒子を半分に割り、病変間の順位相関から再現性 r_xx を推定する。"""
    cases = [c for (c, t) in per if t == tag]
    rs = []
    for _ in range(N_SPLIT):
        h1, h2 = [], []
        for c in cases:
            parts = per[(c, tag)]
            s, e, v = series(parts, key)
            n = len(s)
            if n < MIN_PARTICLES:
                continue
            idx = RNG.permutation(n)
            a, b = idx[:n // 2], idx[n // 2:]
            f1 = feature_from([s[i] for i in a], [e[i] for i in a],
                              None if v is None else [v[i] for i in a], key)
            f2 = feature_from([s[i] for i in b], [e[i] for i in b],
                              None if v is None else [v[i] for i in b], key)
            if np.isfinite(f1) and np.isfinite(f2):
                h1.append(f1)
                h2.append(f2)
        if len(h1) >= 10:
            r = stats.spearmanr(h1, h2)[0]
            if np.isfinite(r):
                rs.append(r)
    if not rs:
        return np.nan, np.nan, 0
    r_hh = float(np.median(rs))
    r_xx = 2 * r_hh / (1 + r_hh) if r_hh > -1 else np.nan
    return r_hh, min(max(r_xx, 0.0), 1.0), len(h1)


def main():
    per = load_particles()
    master = {int(r['case_num']): r for r in
              csv.DictReader(open(_pkg_path('analysis_master.csv')))}

    def obs_rho(key):
        xs, ys = [], []
        for c in sorted(master):
            pm_, ps_ = per.get((c, 'mag')), per.get((c, 'spec'))
            if not pm_ or not ps_ or len(pm_) < MIN_PARTICLES or len(ps_) < MIN_PARTICLES:
                continue
            s1, e1, v1 = series(pm_, key)
            s2, e2, v2 = series(ps_, key)
            f1 = feature_from(s1, e1, v1, key)
            f2 = feature_from(s2, e2, v2, key)
            if np.isfinite(f1) and np.isfinite(f2):
                xs.append(f1)
                ys.append(f2)
        if len(xs) < 10:
            return np.nan, np.nan, 0
        r, p = stats.spearmanr(xs, ys)
        return float(r), float(p), len(xs)

    rows = []
    for key, label, family in FEATURES:
        rhh_m, rxx_m, n_m = split_half_reliability(per, 'mag', key)
        rhh_s, rxx_s, n_s = split_half_reliability(per, 'spec', key)
        rho, p, n = obs_rho(key)
        denom = math.sqrt(rxx_m * rxx_s) if (np.isfinite(rxx_m) and np.isfinite(rxx_s)
                                             and rxx_m > 0 and rxx_s > 0) else np.nan
        rho_true = rho / denom if (np.isfinite(denom) and denom > 0) else np.nan
        if np.isfinite(rho_true):
            rho_true = float(np.clip(rho_true, -1, 1))
        rows.append(dict(family=family, feature=key, label=label, n=n,
                         rxx_mag=rxx_m, rxx_spec=rxx_s,
                         rho_obs=rho, p_obs=p, rho_corrected=rho_true))

    out = _pkg_path('measurement_ceiling.csv')
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    lines = ['# 石灰化粒子計測の上限：再現性で補正した②↔③一致度', '',
             '`r_xx` = 病変内で粒子を半分に割ったときの再現性（Spearman–Brown補正、200反復）。',
             '低い値はその撮影条件でその特徴量が安定に推定できないことを意味する。',
             '`ρ補正` = 観測ρ ÷ √(r_xx(②)·r_xx(③))＝サンプリング雑音を除いた一致度の推定値。', '',
             '| 系統 | 特徴量 | n | r_xx ② | r_xx ③ | ρ観測 | p | **ρ補正** |',
             '|---|---|---:|---:|---:|---:|---:|---:|']
    for r in rows:
        f = lambda v: ('—' if not np.isfinite(v) else f'{v:+.3f}')
        g = lambda v: ('—' if not np.isfinite(v) else f'{v:.3f}')
        lines.append(f"| {r['family']} | {r['label']} | {r['n']} | {g(r['rxx_mag'])} | "
                     f"{g(r['rxx_spec'])} | {f(r['rho_obs'])} | {r['p_obs']:.3f} | "
                     f"**{f(r['rho_corrected'])}** |")
    md = _pkg_path('measurement_ceiling.md')
    open(md, 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print(f'\nwrote {os.path.basename(md)} / {os.path.basename(out)}')


if __name__ == '__main__':
    main()
