#!/usr/bin/env python3
"""
53_particle_count_confound.py — punctate の陰性は「粒子が少なくて形が測れないだけ」か？

懸念：形状指標は SN 十分な粒子でのみ算出する。punctate は病変あたりの粒子が少ないので
      形状推定が構造的にノイジーになり、「形状差なし」が人工物になっている可能性がある。
      しかも陽性対照の FLB は形状適格粒子が中央値36個と、punctate の12.5個の約3倍ある。

3つの検証：
  A. 形状適格率がクラス間で違うか（コントラスト足切りが punctate を選択的に削っているか）
  B. 粒子数を揃えても punctate vs pleomorphic の形状差は出ないか（層別）
  C. **決定的**：FLB を punctate と同じ低粒子域に制限しても、形状は依然 pleomorphic と分離するか
     → 分離するなら「粒子が少ないから測れない」では punctate の陰性を説明できない

出力: particle_count_confound.csv / .md
"""
import os, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
N_BOOT = N_PERM = 2000
SHAPE = [('elong_med', 'Elongation (median)'), ('elong_cv', 'Elongation CV'),
         ('solid_med', 'Solidity (median)'), ('monomorphism_index', 'Monomorphism index'),
         ('size_cv', 'Size CV')]


def _pkg(name):
    p = os.path.join(HERE, name)
    return p if os.path.exists(p) else os.path.join(HERE, '..', 'results', name)


def val(r, k):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return np.nan


def auc(y, x):
    pos, neg = x[y == 1], x[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    v = np.concatenate([pos, neg])
    order = np.argsort(v)
    r = np.empty(len(v), float)
    r[order] = np.arange(1, len(v) + 1)
    sv = v[order]
    i = 0
    rs = r[order]
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        if j > i:
            rs[i:j + 1] = rs[i:j + 1].mean()
        i = j + 1
    r[order] = rs
    return (r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def test(a, b, ga, gb):
    """患者単位ブートストラップCI＋患者単位並べ替えp。41番と同一手続き。"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    ga, gb = np.asarray(ga, object), np.asarray(gb, object)
    ma, mb = np.isfinite(a), np.isfinite(b)
    a, ga, b, gb = a[ma], ga[ma], b[mb], gb[mb]
    if len(a) < 10 or len(b) < 10:
        return None
    x = np.concatenate([a, b])
    y = np.concatenate([np.ones(len(a)), np.zeros(len(b))])
    g = np.concatenate([ga, gb])
    A = float(auc(y, x))
    uniq = np.unique(g)
    idx = {u: np.where(g == u)[0] for u in uniq}
    rng = np.random.default_rng(20260816)
    boots = []
    for _ in range(N_BOOT):
        pick = rng.choice(uniq, size=len(uniq), replace=True)
        ii = np.concatenate([idx[u] for u in pick])
        v = auc(y[ii], x[ii])
        if np.isfinite(v):
            boots.append(v)
    lo, hi = (np.percentile(boots, 2.5), np.percentile(boots, 97.5)) if boots else (np.nan, np.nan)
    labs = np.array([y[idx[u]].mean() for u in uniq])
    null = []
    for _ in range(N_PERM):
        perm = rng.permutation(labs)
        yy = np.empty(len(y))
        for u, lv in zip(uniq, perm):
            yy[idx[u]] = (rng.random(len(idx[u])) < lv) if 0 < lv < 1 else lv
        v = auc(yy, x)
        if np.isfinite(v):
            null.append(abs(v - 0.5))
    p = (1 + sum(n >= abs(A - 0.5) for n in null)) / (1 + len(null)) if null else np.nan
    return dict(auc=A, ci_lo=float(lo), ci_hi=float(hi), p=float(p),
                n_a=int(len(a)), n_b=int(len(b)))


def main():
    rows = list(csv.DictReader(open(_pkg('cbis_lesion_morphometry.csv'))))
    by = {c: [r for r in rows if r['calc_type'].strip().upper() == c]
          for c in ('PUNCTATE', 'PLEOMORPHIC', 'FINE_LINEAR_BRANCHING')}
    res, L = [], ['# Particle-count sensitivity analysis', '']

    # ---- A. 形状適格率 ----
    L += ['## A. Does the contrast filter remove particles selectively by class?', '',
          '| Class | Lesions | Median particles | Median shape-eligible | '
          'Median eligible fraction |', '|---|---:|---:|---:|---:|']
    for c, lab in (('PUNCTATE', 'punctate'), ('PLEOMORPHIC', 'pleomorphic'),
                   ('FINE_LINEAR_BRANCHING', 'fine-linear-branching')):
        na = np.array([val(r, 'n_particles') for r in by[c]])
        ns = np.array([val(r, 'n_particles_shape') for r in by[c]])
        fr = ns[na > 0] / na[na > 0]
        L.append(f'| {lab} | {len(by[c])} | {np.nanmedian(na):.1f} | {np.nanmedian(ns):.1f} '
                 f'| {np.nanmedian(fr):.2f} |')
    L += ['', 'If the eligible fraction is equivalent across classes, the signal-to-noise filter '
          'is not removing punctate particles preferentially; the difference in absolute count '
          'then reflects how many particles the lesions contain, not how faint they are.', '']

    # ---- B/C. 粒子数を揃えた比較 ----
    BANDS = [(5, 15, 'Shape-eligible particles 5-15 (the punctate-equivalent range)'),
             (15, 30, 'Shape-eligible particles 15-30'),
             (30, 10**9, 'Shape-eligible particles 30 or more')]
    for A_cls, A_lab in (('PUNCTATE', 'punctate'), ('FINE_LINEAR_BRANCHING', 'fine-linear-branching')):
        L += [f'## {"B" if A_cls == "PUNCTATE" else "C"}. '
              f'{A_lab} versus pleomorphic, stratified by shape-eligible particle count', '']
        for lo, hi, name in BANDS:
            sub = {c: [r for r in by[c] if lo <= val(r, 'n_particles_shape') < hi]
                   for c in (A_cls, 'PLEOMORPHIC')}
            L += [f'### {name}', '',
                  '| Feature | AUC | 95% CI | p | n |', '|---|---:|---|---:|---|']
            for key, lab in SHAPE:
                t = test([val(r, key) for r in sub[A_cls]],
                         [val(r, key) for r in sub['PLEOMORPHIC']],
                         [r['patient_id'] for r in sub[A_cls]],
                         [r['patient_id'] for r in sub['PLEOMORPHIC']])
                if not t:
                    L.append(f'| {lab} | - | too few lesions | - | '
                             f'{len(sub[A_cls])}/{len(sub["PLEOMORPHIC"])} |')
                    continue
                res.append(dict(comparison=f'{A_lab} vs pleomorphic', stratum=name,
                                feature=key, label=lab, **t))
                L.append(f'| {lab} | {t["auc"]:.3f} | [{t["ci_lo"]:.2f}, {t["ci_hi"]:.2f}] '
                         f'| {t["p"]:.4f} | {t["n_a"]}/{t["n_b"]} |')
            L.append('')

    with open(os.path.join(HERE, 'particle_count_confound.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(res[0].keys()))
        w.writeheader()
        w.writerows(res)
    open(os.path.join(HERE, 'particle_count_confound.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
