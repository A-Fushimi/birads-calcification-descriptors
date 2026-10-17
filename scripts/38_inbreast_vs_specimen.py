#!/usr/bin/env python3
"""
38_inbreast_vs_specimen.py — 乳腺内マンモグラフィは石灰化粒子の何を測れているか

同一病変の同一石灰化を、
  ②拡大MG   … 乳腺内。周囲組織が重なる
  ③検体MG   … 生検で摘出したコア。重なりなし＝粒子の実測に最も近い
の2条件で撮っている。両者の一致度が、**乳腺内撮影で測定可能な量の上限**を与える。

比較の対応関係
  ③に写るのは生検で採取されたコアの石灰化＝②の index cluster に相当する。
  したがって②側は index cluster に限定した集計（cl_ 接頭辞）を用いる。

出力
  inbreast_vs_specimen.csv / .md
  ・Spearman ρ とブートストラップ95%CI
  ・症例入替えによる帰無分布（同一症例でない②と③を対応づけたときのρ）
  ・感度分析：粒子数≥10、解像度一致、Bland-Altman（標準化後）
"""
import os, csv, itertools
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

FEATURES = [
    ('size_med', '粒子サイズ 中央値', 'size'),
    ('diam_med', 'FWHM径 中央値', 'size'),
    ('size_cv', '粒子サイズ CV', 'heterogeneity'),
    ('size_entropy', 'サイズ多様度（エントロピー）', 'heterogeneity'),
    ('size_p90_p50', 'サイズ p90/p50', 'heterogeneity'),
    ('elong_med', '伸長 中央値', 'shape'),
    ('elong_cv', '伸長 CV', 'shape'),
    ('solid_med', 'solidity 中央値', 'shape'),
    ('monomorphism_index', '単形性指数', 'shape'),
    ('sharp_med', '辺縁鮮鋭度', 'edge'),
    ('contrast_med', 'コントラスト（局所背景差）', 'contrast'),
    ('cnr_med', 'CNR', 'contrast'),
    ('n_particles', '粒子数', 'count'),
]


def val(r, k):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return np.nan


def boot_rho(a, b, n_boot=5000):
    n = len(a)
    out = []
    for _ in range(n_boot):
        idx = RNG.integers(0, n, n)
        if len(set(idx)) < 4:
            continue
        r = stats.spearmanr(a[idx], b[idx])[0]
        if np.isfinite(r):
            out.append(r)
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def perm_null(a, b, n_perm=5000):
    """症例対応を壊したときのρの分布（帰無）。"""
    out = []
    for _ in range(n_perm):
        r = stats.spearmanr(a, RNG.permutation(b))[0]
        if np.isfinite(r):
            out.append(r)
    return np.array(out)


def analyse(rows, mag_prefix, tag, min_particles=5):
    res = []
    for key, label, family in FEATURES:
        a = np.array([val(r, f'{mag_prefix}{key}') for r in rows])
        b = np.array([val(r, f'spec_{key}') for r in rows])
        na = np.array([val(r, f'{mag_prefix}n_particles') for r in rows])
        nb = np.array([val(r, 'spec_n_particles') for r in rows])
        ok = np.isfinite(a) & np.isfinite(b) & (na >= min_particles) & (nb >= min_particles)
        if ok.sum() < 10:
            continue
        x, y = a[ok], b[ok]
        rho, p = stats.spearmanr(x, y)
        lo, hi = boot_rho(x, y)
        null = perm_null(x, y)
        p_perm = float((np.abs(null) >= abs(rho)).mean())
        # Bland-Altman（順位標準化後）
        rx, ry = stats.zscore(stats.rankdata(x)), stats.zscore(stats.rankdata(y))
        bias = float(np.mean(rx - ry))
        loa = float(1.96 * np.std(rx - ry, ddof=1))
        res.append(dict(analysis=tag, family=family, feature=key, label=label, n=int(ok.sum()),
                        rho=float(rho), ci_lo=lo, ci_hi=hi, p=float(p), p_perm=p_perm,
                        null_sd=float(null.std()), ba_bias=bias, ba_loa=loa))
    return res


def main():
    rows = list(csv.DictReader(open(_pkg_path('analysis_master.csv'))))

    blocks = []
    # 主解析：②の index cluster vs ③
    blocks += analyse(rows, 'mag_cl_', '主解析（②index cluster vs ③）', min_particles=5)
    # 感度1：粒子数 ≥10
    blocks += analyse(rows, 'mag_cl_', '感度1（両側で粒子数≥10）', min_particles=10)
    # 感度2：②を全候補で測った場合（クラスタ限定しない）
    blocks += analyse(rows, 'mag_', '感度2（②全候補 vs ③）', min_particles=5)
    # 感度3：③の解像度を 0.1mm に揃える（0.0555 の8例を除外）
    sub = [r for r in rows if abs(val(r, 'spec_px_mm') - 0.1) < 0.01]
    blocks += analyse(sub, 'mag_cl_', f'感度3（③解像度0.1mm限定 n={len(sub)}）', min_particles=5)

    out = _pkg_path('inbreast_vs_specimen.csv')
    keys = list(blocks[0].keys())
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(blocks)

    lines = ['# 乳腺内マンモグラフィは石灰化粒子の何を測れているか', '',
             '同一病変の同一石灰化を「②拡大MG（乳腺内・重なりあり）」と'
             '「③検体MG（摘出コア・重なりなし）」で測り、順位相関で一致度を評価した。',
             'ρ が 0 に近い特徴量は、**乳腺内撮影では測定できていない**ことを意味する。',
             'p_perm は症例対応を壊した帰無分布（5000回）に対する両側 p。', '']
    cur = None
    for r in blocks:
        if r['analysis'] != cur:
            cur = r['analysis']
            lines += ['', f'## {cur}', '',
                      '| 系統 | 特徴量 | n | ρ | 95%CI | p | p(perm) |',
                      '|---|---|---:|---:|---|---:|---:|']
        lines.append(f"| {r['family']} | {r['label']} | {r['n']} | {r['rho']:+.3f} | "
                     f"[{r['ci_lo']:+.2f}, {r['ci_hi']:+.2f}] | {r['p']:.4f} | {r['p_perm']:.4f} |")

    md = _pkg_path('inbreast_vs_specimen.md')
    open(md, 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print(f'\nwrote {os.path.basename(md)} / {os.path.basename(out)}')


if __name__ == '__main__':
    main()
