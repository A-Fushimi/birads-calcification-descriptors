#!/usr/bin/env python3
"""
71_reader_correlates.py — 盲検読影者の形態判定（微細多形性 vs 円形/点状）と濃さの評価が、
どの画像特徴に対応するか（図5a・本文 Results「The physical correlate of a reader's call」）

特徴は本文の主定義にそろえる：拡大撮影の index cluster（mag_cl_*）、コントラストは局所背景差。
以前は図を描く 42番の中で全候補（mag_*）と大域参照コントラストから直接計算しており、
結果ファイルにも残っていなかった（2026-10-18 監査）。

AUC は P(微細多形性 > 円形/点状)。CI は症例ブートストラップ2000回（乱数の種は旧図と同じ）。
濃さ（1 淡い–3 濃い）は全36例で Spearman 相関。

出力: reader_feature_auc.csv
"""
import os, csv
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))

FEATURES = [
    ('mag_cl_contrast_med', 'Contrast', 'contrast'),
    ('mag_cl_n_particles', 'Particle count', 'count'),
    ('mag_cl_size_cv', 'Size CV', 'shape'),
    ('mag_cl_elong_med', 'Elongation', 'shape'),
    ('mag_cl_monomorphism_index', 'Monomorphism', 'shape'),
    ('mag_cl_solid_med', 'Solidity', 'shape'),
]


def val(r, k):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return np.nan


def main():
    rows = list(csv.DictReader(open(os.path.join(HERE, 'analysis_master.csv'))))
    A = [r for r in rows if r.get('read_morph') == '微細多形性']
    B = [r for r in rows if r.get('read_morph') == '円形/点状']
    rng = np.random.default_rng(20260816)
    dens = np.array([val(r, 'read_density_ord') for r in rows])
    out = []
    for key, label, family in FEATURES:
        a = np.array([val(r, key) for r in A]); b = np.array([val(r, key) for r in B])
        a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        auc = stats.mannwhitneyu(a, b).statistic / (len(a) * len(b))
        p = stats.mannwhitneyu(a, b, alternative='two-sided').pvalue
        bs = []
        for _ in range(2000):
            aa = rng.choice(a, len(a), replace=True); bb = rng.choice(b, len(b), replace=True)
            bs.append(stats.mannwhitneyu(aa, bb).statistic / (len(aa) * len(bb)))
        x = np.array([val(r, key) for r in rows])
        ok = np.isfinite(x) & np.isfinite(dens)
        rho, prho = stats.spearmanr(x[ok], dens[ok])
        out.append(dict(feature=key, label=label, family=family,
                        n_pleomorphic=len(a), n_punctate=len(b),
                        auc=auc, ci_lo=float(np.percentile(bs, 2.5)), ci_hi=float(np.percentile(bs, 97.5)),
                        p=p, density_n=int(ok.sum()), density_rho=rho, density_p=prho))
    fn = os.path.join(HERE, 'reader_feature_auc.csv')
    with open(fn, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    for r in out:
        print(f"{r['label']:15s} AUC {r['auc']:.3f} [{r['ci_lo']:.2f}, {r['ci_hi']:.2f}] p={r['p']:.3f} "
              f"(n={r['n_pleomorphic']}/{r['n_punctate']}) | density rho={r['density_rho']:+.3f} p={r['density_p']:.3f}")
    print(f'wrote {os.path.basename(fn)}')


if __name__ == '__main__':
    main()
