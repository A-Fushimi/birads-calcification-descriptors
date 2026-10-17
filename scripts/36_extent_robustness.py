#!/usr/bin/env python3
"""
36_extent_robustness.py — ①生検前MG「石灰化クラスタの広がり」所見の頑健性検証

Table 3 で唯一ポジティブコントロールに合格した指標（病理進展径と ρ=0.38）が、
AKT1 E17K 群で小さいという結果（δ=−0.56, p=0.033／純度≥10%限定で δ=−0.89, p=0.010）。
主結果の候補になりうるので、対抗仮説を潰す。

  C1 定義依存か           … 広がりの定義を5通りに変えて再検定
  C2 検出感度の副産物か   … 淡い病変ほど粒子が検出されず広がりが小さく出る可能性。
                            コントラスト・粒子数で調整した偏順位相関
  C3 撮影・視野の交絡か   … view / 患側 / 装置 / 陽極 / kVp / 圧迫厚 / 乳腺背景
  C4 特定症例依存か       … leave-one-out
  C5 病理進展径との不一致 … 石灰化の広がり vs 病理の進展範囲の比（石灰化被覆率）
"""
import os, csv, glob, math, itertools
from collections import defaultdict
import numpy as np
import pydicom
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

ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
ROI_DIR = os.path.join(ROOT, 'ROI_annotation')
# Per-lesion genotype labels are institutional data and are NOT distributed
# (see README, "Data availability"). Supply them locally as a plain-text file with one
# case number per line, via the AKT1_CASES_FILE environment variable or ../private/akt1_e17k_cases.txt.
def _private_case_numbers(fn='akt1_e17k_cases.txt'):
    p = os.environ.get('AKT1_CASES_FILE') or os.path.join(
        os.path.dirname(os.path.abspath(__file__)), '..', 'private', fn)
    with open(p) as f:
        return {int(x) for x in f.read().split()}
AKT1 = _private_case_numbers()


def cliffs_delta(a, b):
    gt = sum(x > y for x, y in itertools.product(a, b))
    lt = sum(x < y for x, y in itertools.product(a, b))
    return (gt - lt) / (len(a) * len(b))


def report(name, vals, akt, note=''):
    v = np.asarray(vals, float)
    ok = np.isfinite(v)
    a, b = v[ok & akt], v[ok & ~akt]
    if len(a) < 3 or len(b) < 5:
        print(f'  {name:34s} n不足')
        return
    p = stats.mannwhitneyu(a, b, alternative='two-sided').pvalue
    print(f'  {name:34s} AKT1 {np.median(a):8.2f} vs {np.median(b):8.2f}  '
          f'δ={cliffs_delta(a, b):+.3f}  p={p:.4f}  (n={len(a)}/{len(b)}) {note}')


# ---------- C1: 広がりの定義を変える ----------
def extent_variants():
    px = {}
    with open(_pkg_path('particle_morphometry_lesion.csv')) as f:
        for r in csv.DictReader(f):
            px[(r['case'], r['file'])] = float(r['px_mm'])
    pts = defaultdict(list)
    with open(_pkg_path('particle_morphometry_particles.csv')) as f:
        for r in csv.DictReader(f):
            if not r['category'].startswith('①'):
                continue
            pts[(r['case'], r['file'])].append((float(r['cy']), float(r['cx'])))

    out = {}
    for k, v in pts.items():
        if len(v) < 5:
            continue
        s = px[k]
        xy = np.array(v) * s
        d = np.hypot(xy[:, None, 0] - xy[None, :, 0], xy[:, None, 1] - xy[None, :, 1])
        cov = np.cov((xy - xy.mean(0)).T)
        ev = np.sort(np.linalg.eigvalsh(cov))[::-1]
        iu = np.triu_indices(len(xy), 1)
        # 最小全域木（Prim）
        n = len(xy)
        inT = np.zeros(n, bool)
        inT[0] = True
        best = d[0].copy()
        mst = 0.0
        for _ in range(n - 1):
            best[inT] = np.inf
            j = int(np.argmin(best))
            mst += best[j]
            inT[j] = True
            best = np.minimum(best, d[j])
        try:
            from scipy.spatial import ConvexHull
            hull = ConvexHull(xy).volume if n >= 3 else np.nan
        except Exception:
            hull = np.nan
        case = int(''.join(ch for ch in k[0].split('_')[0] if ch.isdigit()))
        out[case] = dict(sd_major=math.sqrt(max(ev[0], 0)),
                         max_pairwise=float(d[iu].max()),
                         p90_pairwise=float(np.percentile(d[iu], 90)),
                         hull_mm2=float(hull),
                         mst_mm=float(mst),
                         n_pts=n)
    return out


# ---------- C3: 撮影パラメータ ----------
def acquisition():
    out = {}
    for d in sorted(glob.glob(os.path.join(ROI_DIR, 'case*_*'))):
        if not os.path.isdir(d):
            continue
        case = int(''.join(ch for ch in os.path.basename(d).split('_')[0] if ch.isdigit()))
        for f in glob.glob(os.path.join(d, '①*.dcm')):
            ds = pydicom.dcmread(f, stop_before_pixels=True)
            out[case] = dict(
                view=str(ds.get('ViewPosition', '')),
                lat=str(ds.get('ImageLaterality', '')),
                kvp=float(ds.get('KVP', np.nan) or np.nan),
                thickness=float(ds.get('BodyPartThickness', np.nan) or np.nan),
                force=float(ds.get('CompressionForce', np.nan) or np.nan),
                anode=str(ds.get('AnodeTargetMaterial', '')),
                model=str(ds.get('ManufacturerModelName', '')),
            )
    return out


def main():
    master = {int(r['case_num']): r for r in
              csv.DictReader(open(_pkg_path('analysis_master.csv')))}
    cases = sorted(master)
    akt = np.array([c in AKT1 for c in cases])

    def col(key, src=None):
        src = src or master
        out = []
        for c in cases:
            try:
                out.append(float((src.get(c) or {})[key]))
            except (KeyError, TypeError, ValueError):
                out.append(np.nan)
        return np.array(out)

    ev = extent_variants()
    acq = acquisition()

    print('===== C1  広がりの定義を変えても同じか（①生検前MG） =====')
    report('sd_major（Table 3 で使用）', col('sd_major', ev), akt)
    for k, label in [('max_pairwise', '最大粒子間距離'), ('p90_pairwise', '粒子間距離 p90'),
                     ('hull_mm2', '凸包面積 mm²'), ('mst_mm', '最小全域木長 mm'),
                     ('n_pts', '検出粒子数')]:
        report(label, col(k, ev), akt)

    print('\n===== C2  検出感度の副産物か（淡い→粒子が拾えない→広がり小） =====')
    x = col('sd_major', ev)
    for adj_key, adj_label in [('pre_contrast_med', '①コントラスト(局所)'),
                               ('pre_cnr_med', '①CNR'),
                               ('pre_n_particles', '①粒子数')]:
        z = col(adj_key)
        ok = np.isfinite(x) & np.isfinite(z)
        rho_xz = stats.spearmanr(x[ok], z[ok])[0]
        g = akt[ok].astype(float)
        # 偏順位相関: 遺伝子型と広がり、調整変数 z を除いた後
        def rank(v): return stats.rankdata(v)
        rx, rz, rg = rank(x[ok]), rank(z[ok]), rank(g)
        def resid(a, b): return a - np.polyval(np.polyfit(b, a, 1), b)
        pr = stats.pearsonr(resid(rx, rz), resid(rg, rz))
        print(f'  {adj_label:22s} 広がりとの相関 rho={rho_xz:+.3f} | '
              f'調整後の遺伝子型との偏相関 r={pr[0]:+.3f} p={pr[1]:.4f}')

    print('\n===== C3  撮影・視野の交絡 =====')
    for k, label in [('kvp', 'kVp'), ('thickness', '圧迫厚 mm'), ('force', '圧迫圧')]:
        report(label, col(k, acq), akt)
    for k, label in [('view', 'view'), ('lat', '患側'), ('anode', '陽極'), ('model', '装置')]:
        va = [acq.get(c, {}).get(k, '') for c in cases]
        from collections import Counter
        print(f'  {label:12s} AKT1 {dict(Counter(v for v, a in zip(va, akt) if a))} | '
              f'他 {dict(Counter(v for v, a in zip(va, akt) if not a))}')
    report('①の乳腺背景輝度 tissue_ref', col('pre_v7_tissue_ref'), akt)

    print('\n===== C4  leave-one-out（AKT1 6例を1例ずつ除外） =====')
    x = col('sd_major', ev)
    ok = np.isfinite(x)
    base = stats.mannwhitneyu(x[ok & akt], x[ok & ~akt], alternative='two-sided').pvalue
    print(f'  全例                     p={base:.4f}')
    akt_idx = [i for i, c in enumerate(cases) if c in AKT1]
    for i in akt_idx:
        m = np.ones(len(cases), bool)
        m[i] = False
        mm = m & ok
        p = stats.mannwhitneyu(x[mm & akt], x[mm & ~akt], alternative='two-sided').pvalue
        print(f'  case{cases[i]:02d} 除外            p={p:.4f}')
    print('  --- 陰性群からも1例ずつ除外したときの最大p ---')
    worst, wc = 0, None
    for i, c in enumerate(cases):
        if c in AKT1:
            continue
        m = np.ones(len(cases), bool)
        m[i] = False
        mm = m & ok
        p = stats.mannwhitneyu(x[mm & akt], x[mm & ~akt], alternative='two-sided').pvalue
        if p > worst:
            worst, wc = p, c
    print(f'  最悪ケース case{wc:02d} 除外    p={worst:.4f}')

    print('\n===== C5  石灰化の広がり vs 病理の進展範囲 =====')
    size = col('size_mm')
    spread = col('sd_major', ev)
    # 石灰化被覆率: 石灰化クラスタの最大径相当 / 病理進展径
    maxpw = col('max_pairwise', ev)
    cover = maxpw / size
    report('石灰化被覆率（最大粒子間距離/進展径）', cover, akt)
    ok = np.isfinite(cover)
    print(f'  被覆率 中央値 全体 {np.nanmedian(cover):.2f}'
          f'（AKT1 {np.nanmedian(cover[akt]):.2f} vs 他 {np.nanmedian(cover[~akt]):.2f}）')
    ok2 = np.isfinite(spread) & np.isfinite(size)
    print(f'  ①広がり vs 病理進展径  rho={stats.spearmanr(spread[ok2], size[ok2])[0]:+.3f} '
          f'p={stats.spearmanr(spread[ok2], size[ok2])[1]:.4f}')

    # 補足S3「Which particles define the lesion」の rho の出典（55番が読む）
    rows = []
    for label, x in [('index_cluster', col('pre_cl_cluster_spread_mm')),
                     ('all_candidates', spread)]:
        ok3 = np.isfinite(x) & np.isfinite(size)
        r = stats.spearmanr(x[ok3], size[ok3])
        rows.append(dict(particle_set=label, n=int(ok3.sum()),
                         rho=f'{r[0]:.6f}', p=f'{r[1]:.6f}'))
        print(f'  {label:16s} 広がり vs 病理進展径  rho={r[0]:+.3f} p={r[1]:.4f} (n={ok3.sum()})')
    with open(os.path.join(HERE, 'extent_vs_pathology_rho.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['particle_set', 'n', 'rho', 'p'])
        w.writeheader()
        w.writerows(rows)


if __name__ == '__main__':
    main()
