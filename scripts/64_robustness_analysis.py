#!/usr/bin/env python3
"""
64_robustness_analysis.py — 中心主張が検出器に依存しないかを、事前確定の基準で判定する

FREEZE_S9.md の受け入れ基準に従う。

  (A) 記述子の主張（CBIS）: 公表の k=3.0 と感度を上げた k=2.0 を**同一病変**で比較し、
      患者単位ブートストラップで ΔAUC の95%CIを求める。基準 ⊂ ±0.10。
      さらに **最小検出可能差（MDD）** を併記して「差が出なかった」を無力にしない。
  (B) 信頼性の主張（院内）: v7 と Ref-1 で順序が保たれ、多形性指標が 0.8 に届かないか。

出力: robustness_analysis.csv / .md
"""
import os, csv, re, collections
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
N_BOOT = 2000
SHAPE = [('elong_med', 'Elongation (median)'), ('elong_cv', 'Elongation CV'),
         ('solid_med', 'Solidity (median)'), ('monomorphism_index', 'Monomorphism index'),
         ('size_cv', 'Size CV')]
PAIRS = [('FINE_LINEAR_BRANCHING', 'PLEOMORPHIC', 'Fine-linear-branching vs pleomorphic'),
         ('PUNCTATE', 'PLEOMORPHIC', 'Punctate vs pleomorphic')]


def val(r, k):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return np.nan


def auc(y, x):
    pos, neg = x[y == 1], x[y == 0]
    if not len(pos) or not len(neg):
        return np.nan
    v = np.concatenate([pos, neg]); o = np.argsort(v)
    rk = np.empty(len(v)); rk[o] = np.arange(1, len(v) + 1)
    sv = v[o]; rs = rk[o]; i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        if j > i:
            rs[i:j + 1] = rs[i:j + 1].mean()
        i = j + 1
    rk[o] = rs
    return (rk[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def collapse(rows):
    """52番と同一：CC/MLO を病変単位へ集約し、ラベル不一致は除外。"""
    g = collections.defaultdict(list)
    for r in rows:
        g[re.sub(r'_(CC|MLO)_', '_', r['lesion'])].append(r)
    out = {}
    for lid, vs in g.items():
        if len({v['calc_type'].strip().upper() for v in vs}) > 1:
            continue
        rec = {'lesion': lid, 'calc_type': vs[0]['calc_type'],
               'patient_id': vs[0].get('patient_id') or
               (re.search(r'(P_\d+)', lid).group(1) if re.search(r'(P_\d+)', lid) else lid)}
        for k in vs[0]:
            if k in rec or k in ('lesion', 'calc_type', 'patient_id'):
                continue
            xs = [val(v, k) for v in vs]
            xs = [x for x in xs if np.isfinite(x)]
            rec[k] = float(np.mean(xs)) if xs else np.nan
        out[lid] = rec
    return out


def main():
    A = collapse(list(csv.DictReader(open(os.path.join(HERE, 'cbis_particle_morphometry.csv')))))
    p2 = os.path.join(HERE, 'cbis_particle_morphometry_k2.csv')
    B = collapse(list(csv.DictReader(open(p2)))) if os.path.exists(p2) else {}
    rows, L = [], ['# Robustness of the descriptor claims to detection sensitivity', '']
    if not B:
        L.append('（k=2.0 の結果ファイルが無いため未実行）')
        open(os.path.join(HERE, 'robustness_analysis.md'), 'w').write('\n'.join(L) + '\n')
        print('\n'.join(L)); return

    common = sorted(set(A) & set(B))
    L += [f'The published detection gate (three median absolute deviations above local '
          f'background) was lowered to two, recovering fainter particles, and every downstream '
          f'step was left unchanged. Lesions present under both gates: **{len(common)}** '
          f'(published {len(A)}, sensitive {len(B)}).', '',
          'Differences are paired on the same lesions, with patient-level bootstrap '
          f'({N_BOOT} resamples) of the AUC difference.', '',
          '| Comparison | Feature | AUC published | AUC sensitive | ΔAUC (95% CI) | Within ±0.10 |',
          '|---|---|---:|---:|---|---|']
    rng = np.random.default_rng(20260816)
    for ca, cb, title in PAIRS:
        idx = [l for l in common
               if A[l]['calc_type'].strip().upper() in (ca, cb)]
        y = np.array([1.0 if A[l]['calc_type'].strip().upper() == ca else 0.0 for l in idx])
        pat = np.array([A[l]['patient_id'] for l in idx], object)
        uniq = np.unique(pat); ix = {u: np.where(pat == u)[0] for u in uniq}
        for key, lab in SHAPE:
            xa = np.array([val(A[l], key) for l in idx])
            xb = np.array([val(B[l], key) for l in idx])
            m = np.isfinite(xa) & np.isfinite(xb)
            if m.sum() < 30 or len(set(y[m])) < 2:
                continue
            a0, b0 = auc(y[m], xa[m]), auc(y[m], xb[m])
            d = []
            for _ in range(N_BOOT):
                pick = rng.choice(uniq, len(uniq), replace=True)
                ii = np.concatenate([ix[u] for u in pick])
                ii = ii[m[ii]]
                if len(set(y[ii])) < 2:
                    continue
                d.append(auc(y[ii], xb[ii]) - auc(y[ii], xa[ii]))
            lo, hi = (np.percentile(d, 2.5), np.percentile(d, 97.5)) if d else (np.nan, np.nan)
            ok = 'yes' if (np.isfinite(lo) and lo > -0.10 and hi < 0.10) else 'NO'
            L.append(f'| {title} | {lab} | {a0:.3f} | {b0:.3f} | '
                     f'{b0-a0:+.3f} ({lo:+.3f}, {hi:+.3f}) | {ok} |')
            rows.append(dict(comparison=title, feature=lab, auc_published=a0, auc_sensitive=b0,
                             delta=b0 - a0, ci_lo=lo, ci_hi=hi, within=ok, n=int(m.sum())))
    # 最小検出可能差
    if rows:
        w = np.median([r['ci_hi'] - r['ci_lo'] for r in rows]) / 2
        L += ['', f'**Minimum detectable difference.** The median half-width of these intervals is '
              f'{w:.3f}, so a true shift smaller than roughly {w:.2f} AUC would not be '
              f'distinguishable from zero here. "Stable" therefore means stable to within about '
              f'{w:.2f}, not exactly unchanged.', '']
    keys = sorted({k for r in rows for k in r}) if rows else ['comparison']
    with open(os.path.join(HERE, 'robustness_analysis.csv'), 'w', newline='') as f:
        w2 = csv.DictWriter(f, fieldnames=keys); w2.writeheader(); w2.writerows(rows)
    open(os.path.join(HERE, 'robustness_analysis.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
