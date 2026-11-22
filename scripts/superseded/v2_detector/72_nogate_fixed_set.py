#!/usr/bin/env python3
"""
72_nogate_fixed_set.py — 補足S9c：形状ゲートの有無で、**両方の検出器で採用される病変だけ**に
そろえて拡大撮影の信頼性を比べる

57番は検出器ごとに採用病変が1例ずれる。ここでは両方の採用集合の共通部分に固定し、
57番と同じ手続き（50番の reliability()、同じ20シード、ペア差の2.5–97.5パーセンタイル）で計算する。
以前は S9c の値が 55番に直接書き込まれていて、出典ファイルがなかった（2026-10-18 監査）。

出力: nogate_fixed_set.csv
"""
import os, csv, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def _load_module(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


rel = _load_module('rel', '50_reliability_harmonised.py')
ng = _load_module('ng', '57_nogate_reliability.py')

FEATURES = [('solid_med', 'Solidity (median)'), ('elong_med', 'Elongation (median)'),
            ('elong_cv', 'Elongation CV'), ('size_cv', 'Size CV'),
            ('monomorphism_index', 'Monomorphism index')]
SEEDS = list(range(20260816, 20260836))


def main():
    v7 = ng.load('particle_morphometry_particles.csv', 'mag')
    nog = ng.load('particle_morphometry_particles_nogate.csv', 'mag')
    common = sorted(set(rel.eligible(v7, True, rel.MIN_TOTAL)) & set(rel.eligible(nog, True, rel.MIN_TOTAL)))
    out = []
    for key, label in FEATURES:
        a, b = [], []
        for sd in SEEDS:
            rel.RNG = np.random.default_rng(sd)
            a.append(rel.reliability(v7, key, True, fixed_set=common)[0])
            rel.RNG = np.random.default_rng(sd)
            b.append(rel.reliability(nog, key, True, fixed_set=common)[0])
        a, b = np.array(a, float), np.array(b, float)
        d = b - a
        out.append(dict(feature=label, n_lesions=len(common), r_xx_v7=a.mean(), r_xx_nogate=b.mean(),
                        diff_mean=d.mean(), diff_lo=np.percentile(d, 2.5), diff_hi=np.percentile(d, 97.5)))
        print(f'{label:22s} {a.mean():.2f} -> {b.mean():.2f}  {d.mean():+.2f} '
              f'({np.percentile(d, 2.5):+.2f}, {np.percentile(d, 97.5):+.2f})  n={len(common)}')
    with open(os.path.join(HERE, 'nogate_fixed_set.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print('wrote nogate_fixed_set.csv')


if __name__ == '__main__':
    main()
