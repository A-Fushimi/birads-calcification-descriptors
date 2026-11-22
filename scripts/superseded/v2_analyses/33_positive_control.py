#!/usr/bin/env python3
"""
33_positive_control.py — 画像指標が病理を捉えているかの検証（陰性所見の解釈に必須）

遺伝子型との関連が出なかったことを「石灰化像に遺伝子型の情報が無い」と言うためには、
まず「この画像指標は生物学を捉えられる」ことを示さねばならない。示せなければ
「指標がノイズだっただけ」で終わる。既知の放射線・病理対応で検証する。

事前に方向のある期待:
  P1 石灰化クラスタの広がり ↔ 病理の進展径      （最も確立した対応）
  P2 コントラスト・粒子サイズ ↔ 面疱壊死         （壊死性石灰化は粗大・高濃度）
  P3 コントラスト・粒子サイズ ↔ 核グレード       （高グレード＝粗大・多形性）
  P4 読影カテゴリ ↔ 壊死・グレード               （読影者側の妥当性）
  P5 CBIS Composite-LR（悪性らしさ）↔ グレード・壊死
"""
import os, csv, math, itertools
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



def cliffs_delta(a, b):
    gt = sum(x > y for x, y in itertools.product(a, b))
    lt = sum(x < y for x, y in itertools.product(a, b))
    return (gt - lt) / (len(a) * len(b))


def num(rows, k):
    out = []
    for r in rows:
        try:
            out.append(float(r[k]))
        except (KeyError, TypeError, ValueError):
            out.append(np.nan)
    return np.array(out)


def spear(rows, x, y, label):
    a, b = num(rows, x), num(rows, y)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 8:
        return None
    rho, p = stats.spearmanr(a[ok], b[ok])
    return dict(test='spearman', label=label, x=x, y=y, n=int(ok.sum()),
                stat=float(rho), p=float(p))


def mw(rows, x, group_key, label, pos='1'):
    v = num(rows, x)
    g = np.array([str(r.get(group_key, '')) for r in rows])
    ok = np.isfinite(v) & np.isin(g, [pos, '0'])
    if ok.sum() < 8:
        return None
    a, b = v[ok & (g == pos)], v[ok & (g == '0')]
    if len(a) < 3 or len(b) < 3:
        return None
    return dict(test='mannwhitney', label=label, x=x, y=group_key,
                n=int(ok.sum()), n_pos=len(a), n_neg=len(b),
                med_pos=float(np.median(a)), med_neg=float(np.median(b)),
                stat=cliffs_delta(a, b),
                p=float(stats.mannwhitneyu(a, b, alternative='two-sided').pvalue))


def grade_trend(rows, x, label):
    """グレード（low<int<high）に対する順序相関。"""
    gmap = {'low': 1, 'intermediate': 2, 'high': 3}
    v = num(rows, x)
    g = np.array([gmap.get(r.get('grade_any', ''), np.nan) for r in rows], float)
    ok = np.isfinite(v) & np.isfinite(g)
    if ok.sum() < 8:
        return None
    rho, p = stats.spearmanr(v[ok], g[ok])
    return dict(test='grade_trend', label=label, x=x, y='grade_any',
                n=int(ok.sum()), stat=float(rho), p=float(p))


# 正: index cluster に限定した広がり。cl_ 無しは「クラスタ選別前の全候補」で
# 乳房全体に散在する良性石灰化を含むため、病変の広がりの指標としては誤り。
EXTENT = ['pre_cl_cluster_spread_mm', 'pre_cl_cluster_bbox_mm2', 'pre_cl_n_particles',
          'mag_cl_cluster_spread_mm', 'spec_cl_cluster_spread_mm', 'n_mask_pix',
          'pre_cluster_spread_mm']   # 最後の1つは誤った旧指標（比較のため残置）
INTENSITY = ['mag_contrast_med', 'mag_cnr_med', 'mag_v7_contrast_globalref',
             'mag_v7_ratio_globalref', 'mag_v7_imax_med', 'mag_v7_tissue_ref',
             'spec_contrast_med', 'spec_cnr_med']
SIZE_SHAPE = ['mag_size_med', 'mag_diam_med', 'mag_size_cv', 'mag_elong_med',
              'mag_monomorphism_index', 'mag_sharp_med', 'spec_size_med']
SCORES = ['d8_composite_lr', 'f16_composite_lr', 'd8_PC1']


def main():
    rows = list(csv.DictReader(open(_pkg_path('analysis_master.csv'))))
    res = []

    print('===== P1  石灰化の広がり ↔ 病理の進展径 (size_mm) =====')
    for x in EXTENT:
        r = spear(rows, x, 'size_mm', 'P1_extent_vs_size')
        if r:
            res.append(r)
            print(f'  {x:28s} rho={r["stat"]:+.3f}  p={r["p"]:.4f}  n={r["n"]}')

    print('\n===== P2  画像 ↔ 面疱壊死（記載あり=1 / 記載なしは除外） =====')
    for x in INTENSITY + SIZE_SHAPE:
        r = mw(rows, x, 'necrosis_documented', 'P2_vs_necrosis')
        if r:
            res.append(r)
            print(f'  {x:28s} 壊死+ {r["med_pos"]:9.4f} vs − {r["med_neg"]:9.4f}  '
                  f'δ={r["stat"]:+.3f}  p={r["p"]:.4f}  (n={r["n_pos"]}/{r["n_neg"]})')

    print('\n===== P3  画像 ↔ 核グレード（low<int<high, n=25） =====')
    for x in INTENSITY + SIZE_SHAPE + EXTENT:
        r = grade_trend(rows, x, 'P3_vs_grade')
        if r:
            res.append(r)
            print(f'  {x:28s} rho={r["stat"]:+.3f}  p={r["p"]:.4f}  n={r["n"]}')

    print('\n===== P4  読影カテゴリ ↔ 病理 =====')
    gmap = {'low': 1, 'intermediate': 2, 'high': 3}
    dens = num(rows, 'read_density_ord')
    g = np.array([gmap.get(r.get('grade_any', ''), np.nan) for r in rows], float)
    ok = np.isfinite(dens) & np.isfinite(g)
    rho, p = stats.spearmanr(dens[ok], g[ok])
    print(f'  読影の濃さ ↔ グレード          rho={rho:+.3f}  p={p:.4f}  n={ok.sum()}')
    res.append(dict(test='spearman', label='P4', x='read_density_ord', y='grade_any',
                    n=int(ok.sum()), stat=float(rho), p=float(p)))
    nec = np.array([str(r.get('necrosis_documented', '')) for r in rows])
    ok2 = np.isfinite(dens) & np.isin(nec, ['1', '0'])
    a, b = dens[ok2 & (nec == '1')], dens[ok2 & (nec == '0')]
    if len(a) >= 3 and len(b) >= 3:
        print(f'  読影の濃さ ↔ 壊死             壊死+ {np.median(a):.1f} vs − {np.median(b):.1f}  '
              f'δ={cliffs_delta(a, b):+.3f}  p={stats.mannwhitneyu(a, b, alternative="two-sided").pvalue:.4f}')
    for cat in ['read_morph', 'read_dist']:
        groups = {}
        for r, gg in zip(rows, g):
            if np.isfinite(gg):
                groups.setdefault(r[cat], []).append(gg)
        groups = {k: v for k, v in groups.items() if len(v) >= 3}
        if len(groups) >= 2:
            p = stats.kruskal(*groups.values()).pvalue
            print(f'  {cat} ↔ グレード  p={p:.4f}  ' +
                  '  '.join(f'{k}(n={len(v)}):{np.median(v):.1f}' for k, v in groups.items()))

    print('\n===== P5  CBIS Composite-LR ↔ 病理 =====')
    for x in SCORES:
        r1 = grade_trend(rows, x, 'P5_score_vs_grade')
        r2 = mw(rows, x, 'necrosis_documented', 'P5_score_vs_necrosis')
        r3 = spear(rows, x, 'size_mm', 'P5_score_vs_size')
        for r in (r1, r2, r3):
            if r:
                res.append(r)
        def f(r, kind):
            if not r:
                return f'{kind} n/a'
            return f'{kind} {r["stat"]:+.3f} (p={r["p"]:.3f})'
        print(f'  {x:20s} ' + ' | '.join([f(r1, 'grade rho'), f(r2, 'necrosis δ'), f(r3, 'size rho')]))

    print('\n===== 参考: upstaging (n=6) =====')
    for x in ['size_mm', 'mag_cluster_spread_mm', 'mag_n_particles',
              'mag_v7_contrast_globalref', 'ki67', 'd8_composite_lr']:
        r = mw(rows, x, 'upstaged', 'upstaging')
        if r:
            res.append(r)
            print(f'  {x:28s} up+ {r["med_pos"]:9.3f} vs − {r["med_neg"]:9.3f}  '
                  f'δ={r["stat"]:+.3f}  p={r["p"]:.4f}')

    out = _pkg_path('positive_control_results.csv')
    keys = []
    for r in res:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(res)
    print(f'\nwrote positive_control_results.csv: {len(res)} rows')


if __name__ == '__main__':
    main()
