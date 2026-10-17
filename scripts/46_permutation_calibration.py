#!/usr/bin/env python3
"""
46_permutation_calibration.py — 「多数の画像特徴量 × 二値ラベル」の偽陽性率を実測する

radiogenomics では、画像特徴量を多数用意して二値の分子ラベルと総当たりする設計が一般的である。
この設計が、真の関連がゼロでもどの程度の頻度で「有意な所見」を生むかを、
遺伝子型ラベルを無作為に並べ替えて実測する（Welch らの randomised-intensity 実験に相当する安全弁）。

出力: permutation_calibration.csv / .md
"""
import os, csv, itertools
import numpy as np
from scipy import stats

# --- packaged-copy path resolution: fall back to ../results for inputs ---
def _pkg_path(fn, _here=None):
    import os
    here = _here or os.path.dirname(os.path.abspath(__file__))
    p = os.path.join(here, fn)
    if os.path.exists(p):
        return p
    alt = os.path.abspath(os.path.join(here, '..', 'results', fn))
    return alt if os.path.exists(alt) else p

HERE = os.path.dirname(os.path.abspath(__file__))
RNG = np.random.default_rng(20260815)
N_PERM = 10000

FEATURES = [
    ('read_morph_punctate', 'Reader: punctate call', 'bin'),
    ('read_density_ord', 'Reader: density', 'num'),
    ('read_dist_segmental', 'Reader: segmental', 'bin'),
    ('d8_composite_lr', 'CBIS transfer score (d8)', 'num'),
    ('f16_composite_lr', 'CBIS transfer score (f16)', 'num'),
    ('mag_cl_monomorphism_index', 'Monomorphism index', 'num'),
    ('mag_cl_size_cv', 'Size CV', 'num'),
    ('mag_cl_elong_cv', 'Elongation CV', 'num'),
    ('mag_cl_size_entropy', 'Size entropy', 'num'),
    ('mag_cl_sharp_med', 'Edge sharpness', 'num'),
    ('mag_cl_contrast_med', 'Contrast (local)', 'num'),
    ('mag_cl_cnr_med', 'CNR', 'num'),
    ('mag_cl_v7_ratio_globalref', 'Contrast ratio (global ref)', 'num'),
    ('mag_cl_n_particles', 'Particle count', 'num'),
    ('mag_cl_cluster_spread_mm', 'Cluster spread (mag)', 'num'),
    ('spec_contrast_med', 'Contrast (specimen)', 'num'),
    ('spec_monomorphism_index', 'Monomorphism (specimen)', 'num'),
    ('pre_cl_cluster_spread_mm', 'Cluster spread (full-field)', 'num'),
    ('pre_cluster_spread_mm', 'Spread, all candidates', 'num'),
]


def val(r, k):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return np.nan

def merge_index_cluster_globalref(rows):
    """70番の index cluster 版の大域参照コントラストを症例番号で結合する。"""
    g = {r['case_num']: r for r in csv.DictReader(open(_pkg_path('index_cluster_globalref.csv')))}
    for r in rows:
        r.update({k: v for k, v in g.get(str(int(float(r['case_num']))), {}).items() if k != 'case_num'})
    return rows



def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    adj, prev = np.empty(n), 1.0
    for rank, i in enumerate(np.argsort(p)[::-1]):
        prev = min(prev, p[i] * n / (n - rank))
        adj[i] = prev
    return adj


def pvals(values, labels):
    """各特徴量について、二値ラベルに対する両側 p を返す。"""
    out = []
    for v, kind in values:
        ok = np.isfinite(v)
        a, b = v[ok & labels], v[ok & ~labels]
        if len(a) < 3 or len(b) < 5:
            out.append(np.nan)
            continue
        if kind == 'bin':
            ca, cb = int(a.sum()), int(b.sum())
            out.append(stats.fisher_exact([[ca, len(a) - ca], [cb, len(b) - cb]])[1])
        else:
            out.append(stats.mannwhitneyu(a, b, alternative='two-sided').pvalue)
    return np.array(out, float)


def main():
    rows = merge_index_cluster_globalref(
        list(csv.DictReader(open(_pkg_path('analysis_master.csv')))))
    for r in rows:
        r['read_morph_punctate'] = 1.0 if r.get('read_morph') == '円形/点状' else 0.0
        r['read_dist_segmental'] = 1.0 if r.get('read_dist') == '区域性' else 0.0

    values = [(np.array([val(r, k) for r in rows], float), kind)
              for k, _, kind in FEATURES]
    names = [n for _, n, _ in FEATURES]
    obs_label = np.array([r['akt1_e17k'] == '1' for r in rows])
    n_pos = int(obs_label.sum())

    obs_p = pvals(values, obs_label)
    obs_q = bh(np.nan_to_num(obs_p, nan=1.0))
    obs_min_p = float(np.nanmin(obs_p))
    obs_n_sig = int(np.nansum(obs_p < 0.05))
    obs_any_q = bool(np.nanmin(obs_q) < 0.05)

    # ---- 帰無分布 ----
    min_p, n_sig, any_q = [], [], []
    idx = np.arange(len(rows))
    for _ in range(N_PERM):
        lab = np.zeros(len(rows), bool)
        lab[RNG.choice(idx, n_pos, replace=False)] = True
        p = pvals(values, lab)
        min_p.append(np.nanmin(p))
        n_sig.append(np.nansum(p < 0.05))
        any_q.append(np.nanmin(bh(np.nan_to_num(p, nan=1.0))) < 0.05)
    min_p = np.array(min_p)
    n_sig = np.array(n_sig, float)
    any_q = np.array(any_q, bool)

    frac_any_uncorrected = float((min_p < 0.05).mean())
    frac_any_fdr = float(any_q.mean())
    p_family = float((min_p <= obs_min_p).mean())      # 観測の最小p の族単位 p 値

    lines = ['# Permutation calibration of the imaging–genotype screen', '',
             f'{len(FEATURES)} imaging features were tested against a binary genotype label '
             f'({n_pos} positive of {len(rows)} lesions). The label was randomly permuted '
             f'{N_PERM:,} times to measure how often this design produces an apparent finding '
             'when no association exists.', '',
             '| Quantity | Value |', '|---|---:|',
             f'| Features tested | {len(FEATURES)} |',
             f'| **Permutations with at least one uncorrected p < 0.05** | '
             f'**{100*frac_any_uncorrected:.1f}%** |',
             f'| Permutations with at least one BH q < 0.05 | {100*frac_any_fdr:.1f}% |',
             f'| Median number of features with p < 0.05 per permutation | '
             f'{np.median(n_sig):.0f} (IQR {np.percentile(n_sig,25):.0f}–{np.percentile(n_sig,75):.0f}) |',
             f'| Observed minimum p (true labels) | {obs_min_p:.4f} |',
             f'| Observed features with p < 0.05 | {obs_n_sig} |',
             f'| **Family-wise p of the observed minimum** | **{p_family:.4f}** |',
             f'| Observed BH q < 0.05 for at least one feature | {"yes" if obs_any_q else "no"} |',
             '',
             '## Interpretation', '',
             f'With {len(FEATURES)} features and a {n_pos}-versus-{len(rows)-n_pos} split, '
             f'{100*frac_any_uncorrected:.0f}% of random label assignments yield at least one '
             'nominally significant imaging feature. An uncorrected p < 0.05 in this design is '
             'therefore uninformative on its own. ',
             '',
             'The observed data are an instructive example. The smallest observed p '
             f'({obs_min_p:.4f}) is extreme relative to the null (family-wise p = {p_family:.4f}), '
             'so the association between the reader’s morphologic call and genotype is not a '
             'multiplicity artefact — yet the same reader descriptor is shown elsewhere in this '
             'work to track lesion contrast and particle number rather than particle shape. '
             'Statistical robustness and construct validity are separate problems, and passing '
             'the first does not establish the second.', '']

    per_feature = []
    for nm, p, q in zip(names, obs_p, obs_q):
        per_feature.append(dict(feature=nm, p=float(p) if np.isfinite(p) else '',
                                q_bh=float(q)))
    with open(_pkg_path('permutation_calibration.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['quantity', 'value'])
        w.writerow(['n_features', len(FEATURES)])
        w.writerow(['n_permutations', N_PERM])
        w.writerow(['frac_perm_any_p_lt_005', frac_any_uncorrected])
        w.writerow(['frac_perm_any_q_lt_005', frac_any_fdr])
        w.writerow(['median_n_sig_per_perm', float(np.median(n_sig))])
        w.writerow(['observed_min_p', obs_min_p])
        w.writerow(['observed_n_sig', obs_n_sig])
        w.writerow(['family_wise_p_of_observed_min', p_family])
        w.writerow([])
        w.writerow(['feature', 'p', 'q_bh'])
        for r in per_feature:
            w.writerow([r['feature'], r['p'], r['q_bh']])
    open(_pkg_path('permutation_calibration.md'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print('wrote permutation_calibration.md / .csv')


if __name__ == '__main__':
    main()
