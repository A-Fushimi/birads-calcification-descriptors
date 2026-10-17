#!/usr/bin/env python3
"""
31_morphometry_vs_genotype.py — 粒子形態指標 × AKT1 E17K の検定（読影者代用の本体）

事前規定（結果を見る前に固定した仮説と方向）:
  人の盲検読影で AKT1 E17K 6例は全例 円形/点状・「濃い」ゼロ であった。
  これを物理量で再現できるかを、方向を決めた片側検定で確認する。
    H1-a 単形性 monomorphism_index が高い   （punctate = 大きさ・形が揃う）
    H1-b 辺縁鮮鋭度 sharp_med が高い        （punctate = 辺縁明瞭 / amorphous = ぼやける）
    H1-c コントラスト cnr_med が低い        （faint = 淡い）
  主基質 = ②拡大MG（粒子数が多く解像度が均一）、確認 = ③検体MG。
  多重性は主要3指標に BH-FDR。副次指標は探索的として補正なしで併記。

技術交絡チェック: px_mm / view / 粒子数 / 検出保持率 と遺伝子型の関連も出力する。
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

# Per-lesion genotype labels are institutional data and are NOT distributed
# (see README, "Data availability"). Supply them locally as a plain-text file with one
# case number per line, via the AKT1_CASES_FILE environment variable or ../private/akt1_e17k_cases.txt.
def _private_case_numbers(fn='akt1_e17k_cases.txt'):
    p = os.environ.get('AKT1_CASES_FILE') or os.path.join(
        os.path.dirname(os.path.abspath(__file__)), '..', 'private', fn)
    with open(p) as f:
        return {int(x) for x in f.read().split()}
AKT1_CASES = {f'case{n:02d}' for n in _private_case_numbers()}

PRIMARY = [('monomorphism_index', 'greater'), ('sharp_med', 'greater'), ('cnr_med', 'less')]
SECONDARY = [('monomorphism_size', 'greater'), ('monomorphism_shape', 'greater'),
             ('size_cv', 'less'), ('elong_cv', 'less'), ('size_entropy', 'less'),
             ('size_p90_p50', 'less'), ('elong_med', 'greater'), ('solid_med', 'greater'),
             ('contrast_med', 'less'), ('size_med', 'two-sided'), ('diam_med', 'two-sided'),
             ('sharp_cv', 'less'), ('nnd_med', 'two-sided'), ('nnd_cv', 'two-sided'),
             ('cluster_elongation', 'two-sided'), ('particle_density_per_mm2', 'two-sided'),
             ('n_particles', 'two-sided')]


def cliffs_delta(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    gt = sum((x > y) for x, y in itertools.product(a, b))
    lt = sum((x < y) for x, y in itertools.product(a, b))
    return (gt - lt) / (len(a) * len(b))


def delta_ci(a, b, n_boot=5000, seed=0):
    rng = np.random.default_rng(seed)
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = [cliffs_delta(rng.choice(a, len(a), True), rng.choice(b, len(b), True))
         for _ in range(n_boot)]
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))


def bh(pvals):
    p = np.asarray(pvals, float)
    order = np.argsort(p)
    n = len(p)
    adj = np.empty(n)
    prev = 1.0
    for rank, i in enumerate(order[::-1]):
        k = n - rank
        prev = min(prev, p[i] * n / k)
        adj[i] = prev
    return adj


def load(category):
    rows = []
    with open(_pkg_path('particle_morphometry_lesion.csv')) as f:
        for r in csv.DictReader(f):
            if not r['category'].startswith(category):
                continue
            r['case_num'] = r['case'].split('_')[0]
            r['akt1'] = r['case_num'] in AKT1_CASES
            rows.append(r)
    return rows


def num(rows, key):
    out = []
    for r in rows:
        v = r.get(key, '')
        try:
            x = float(v)
        except (TypeError, ValueError):
            x = np.nan
        out.append(x)
    return np.array(out, float)


def test_block(rows, specs, label):
    res = []
    for key, side in specs:
        v = num(rows, key)
        ok = np.isfinite(v)
        a = v[ok & np.array([r['akt1'] for r in rows])]
        b = v[ok & np.array([not r['akt1'] for r in rows])]
        if len(a) < 3 or len(b) < 5:
            continue
        alt = {'greater': 'greater', 'less': 'less', 'two-sided': 'two-sided'}[side]
        p = stats.mannwhitneyu(a, b, alternative=alt).pvalue
        d = cliffs_delta(a, b)
        lo, hi = delta_ci(a, b)
        res.append(dict(block=label, metric=key, direction=side,
                        n_akt1=len(a), n_other=len(b),
                        med_akt1=float(np.median(a)), med_other=float(np.median(b)),
                        delta=d, delta_lo=lo, delta_hi=hi, p=p))
    return res


def main():
    all_res = []
    for cat, tag in [('②', '②拡大MG'), ('③', '③検体MG')]:
        rows = [r for r in load(cat) if float(r.get('n_particles') or 0) >= 5]
        print(f'\n===== {tag}  n={len(rows)} lesions '
              f'(AKT1 {sum(r["akt1"] for r in rows)}) =====')

        prim = test_block(rows, PRIMARY, f'{tag}/primary')
        if prim:
            q = bh([r['p'] for r in prim])
            for r, qq in zip(prim, q):
                r['p_fdr'] = float(qq)
        sec = test_block(rows, SECONDARY, f'{tag}/secondary')
        for r in sec:
            r['p_fdr'] = ''
        all_res += prim + sec

        print('-- 事前規定の主要3指標 (BH-FDR) --')
        for r in prim:
            print(f"  {r['metric']:22s} {r['direction']:9s} "
                  f"AKT1 {r['med_akt1']:8.3f} vs {r['med_other']:8.3f}  "
                  f"δ={r['delta']:+.3f} [{r['delta_lo']:+.2f},{r['delta_hi']:+.2f}]  "
                  f"p={r['p']:.4f}  q={r['p_fdr']:.3f}")
        print('-- 副次（探索的・未補正） --')
        for r in sorted(sec, key=lambda x: x['p'])[:8]:
            print(f"  {r['metric']:22s} {r['direction']:9s} "
                  f"AKT1 {r['med_akt1']:8.3f} vs {r['med_other']:8.3f}  "
                  f"δ={r['delta']:+.3f}  p={r['p']:.4f}")

        # 技術交絡
        print('-- 技術交絡チェック --')
        for key in ['px_mm', 'n_seeds', 'n_particles']:
            v = num(rows, key)
            a = v[np.array([r['akt1'] for r in rows])]
            b = v[np.array([not r['akt1'] for r in rows])]
            p = stats.mannwhitneyu(a, b, alternative='two-sided').pvalue
            print(f'  {key:12s} AKT1 med {np.median(a):.4f} vs {np.median(b):.4f}  p={p:.3f}')
        keep = num(rows, 'n_particles') / np.maximum(num(rows, 'n_seeds'), 1)
        a = keep[np.array([r['akt1'] for r in rows])]
        b = keep[np.array([not r['akt1'] for r in rows])]
        print(f'  retention    AKT1 med {np.median(a):.3f} vs {np.median(b):.3f}  '
              f'p={stats.mannwhitneyu(a, b, alternative="two-sided").pvalue:.3f}')
        views = {}
        for r in rows:
            views.setdefault('AKT1' if r['akt1'] else 'other', []).append(r['view'])
        for k, v in views.items():
            print(f'  view {k}: ' + ', '.join(f'{x}={v.count(x)}' for x in sorted(set(v))))

    out = _pkg_path('morphometry_vs_genotype.csv')
    keys = list(all_res[0].keys())
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(all_res)
    print(f'\nwrote {os.path.basename(out)}: {len(all_res)} rows')


if __name__ == '__main__':
    main()
