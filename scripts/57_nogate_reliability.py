#!/usr/bin/env python3
"""
57_nogate_reliability.py — 形状ゲートを外した粒子で院内信頼性を測り直す

50_reliability_harmonised.py の手続きを**一切変えず**、入力粒子ファイルだけを
  particle_morphometry_particles.csv        （v7：形状ゲートあり）
  particle_morphometry_particles_nogate.csv （nogate：形状ゲートなし）
の2通りで走らせて比較する。分割半の回数・乱数種・採否規則・特徴量定義はすべて 50番と共通。

検証したい主張（方向性仕様書 §4）：
  ・信頼性の順序（contrast > size/edge > 多形性指標）が検出器を変えても保たれるか
  ・伸長の信頼性（母集団依存の勾配の起点、院内 0.32）が形状ゲートに押し下げられていたか
  ・多形性指標が nogate の粒子数でも実用域（0.8）に届かないか（主張レベル検証）

出力: nogate_reliability.csv / .md
"""
import os, csv, importlib.util
from collections import defaultdict
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# 50番をモジュールとして読み込み、reliability() をそのまま使う（手続きの同一性を保証）
spec = importlib.util.spec_from_file_location(
    'rel', os.path.join(HERE, '50_reliability_harmonised.py'))
rel = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rel)


def load(fname, tag):
    """50番の load_inst と同一のロジック。ファイル名だけ差し替える。"""
    per = defaultdict(list)
    path = os.path.join(HERE, fname)
    if not os.path.exists(path):
        return per
    with open(path) as f:
        for r in csv.DictReader(f):
            cat = r['category'][0]
            want = '②' if tag == 'mag' else '③'
            if cat != want:
                continue
            if tag == 'mag' and r.get('in_cluster') != '1':
                continue
            try:
                per[r['case']].append(dict(
                    size=float(r['iw_size_mm']), elong=float(r['elongation']),
                    solid=float(r['solidity']), sharp=float(r['sharpness_per_mm']),
                    contrast=float(r['contrast']), cnr=float(r['cnr']),
                    shape_ok=r.get('shape_ok') == '1'))
            except (KeyError, ValueError):
                continue
    return per


def main():
    SETS = [('v7 (shape gate on)', 'particle_morphometry_particles.csv'),
            ('no shape gate', 'particle_morphometry_particles_nogate.csv'),
            ('Ref-1', 'particle_morphometry_particles_ref.csv')]
    res, L = [], ['# Detector sensitivity analysis: institutional reliability with and without '
                  'the detector shape criteria', '',
                  'The in-house detector rejects candidates with eccentricity >= 0.85 or '
                  'solidity < 0.75. Those two criteria were disabled and detection repeated; '
                  'every other step — the fused top-hat/blobness score, the per-image 97th '
                  'percentile threshold, the size band, the tissue mask, the cluster rule and the '
                  'full-width-at-half-maximum measurement — was left unchanged, so the comparison '
                  'isolates the shape criteria.', '']

    # ---- 粒子数 ----
    L += ['## Particles retained', '', '| Acquisition | Detector | Lesions | Median particles |',
          '|---|---|---:|---:|']
    for tag, lab in (('mag', 'Magnification'), ('spec', 'Specimen')):
        for name, fn in SETS:
            per = load(fn, tag)
            el = rel.eligible(per, True, rel.MIN_TOTAL)
            n = [len(per[k]) for k in el]
            if n:
                L.append(f'| {lab} | {name} | {len(n)} | {np.median(n):.0f} |')
    L.append('')

    # ---- 信頼性（シードを揃えたペア比較）----
    # 50番の RNG はモジュール全体で共有されるため、呼び出し順で分割が変わり
    # r_xx が ±0.05 程度ゆらぐ。検出器ごとに**同一シード**で計算し、
    # 20 シードにわたる差の分布で判定する。
    SEEDS = list(range(20260816, 20260836))
    L += ['## Split-half reliability (Spearman-Brown corrected, 100 splits per seed, '
          '20 seeds)', '',
          'The split-half estimate itself varies with the random partition, so each detector was '
          'evaluated on the **same 20 random seeds** and the paired difference summarised. '
          'Values are the mean over seeds; the interval is the 2.5-97.5th percentile of the '
          'paired difference (no gate minus v7).', '',
          '| Feature | Family | Acquisition | v7 | No gate | Difference (95% range) | Ref-1 |',
          '|---|---|---|---:|---:|---|---:|']
    for key, lab, fam, need_shape in rel.FEATURES:
        for tag, tlab in (('mag', 'Magnification'), ('spec', 'Specimen')):
            vals = {name: [] for name, _ in SETS}
            n_les = {}
            for sd in SEEDS:
                for name, fn in SETS:
                    per = load(fn, tag)
                    try:
                        rel.RNG = np.random.default_rng(sd)
                        el = rel.eligible(per, need_shape, rel.MIN_TOTAL)
                        m, lo, hi, n = rel.reliability(per, key, need_shape, fixed_set=el)
                    except Exception:
                        m, n = float('nan'), 0
                    vals[name].append(m)
                    n_les[name] = n
            a = np.array(vals[SETS[0][0]], float)
            b = np.array(vals[SETS[1][0]], float)
            c = np.array(vals[SETS[2][0]], float) if len(SETS) > 2 else np.full_like(a, np.nan)
            ok = np.isfinite(a) & np.isfinite(b)
            if not ok.any():
                continue
            d = b[ok] - a[ok]
            okc = np.isfinite(a) & np.isfinite(c)
            dc = (c[okc] - a[okc]) if okc.any() else np.array([np.nan])
            res.append(dict(feature=lab, family=fam, acquisition=tag,
                            r_xx_v7=float(a[ok].mean()), r_xx_nogate=float(b[ok].mean()),
                            r_xx_ref=float(c[okc].mean()) if okc.any() else float('nan'),
                            diff_mean=float(d.mean()),
                            diff_lo=float(np.percentile(d, 2.5)),
                            diff_hi=float(np.percentile(d, 97.5)),
                            diff_ref_mean=float(np.mean(dc)),
                            n_lesions_v7=n_les[SETS[0][0]],
                            n_lesions_nogate=n_les[SETS[1][0]],
                            n_lesions_ref=n_les.get(SETS[2][0], 0) if len(SETS) > 2 else 0,
                            n_seeds=int(ok.sum())))
            cref = f'{c[okc].mean():.2f}' if okc.any() else '-'
            L.append(f'| {lab} | {fam} | {tlab} | {a[ok].mean():.2f} | {b[ok].mean():.2f} | '
                     f'{d.mean():+.2f} ({np.percentile(d,2.5):+.2f}, '
                     f'{np.percentile(d,97.5):+.2f}) | {cref} |')
    L.append('')

    # ---- 主張レベルの判定 ----
    def get(lab, tag, which):
        for r in res:
            if r['feature'] == lab and r['acquisition'] == tag:
                return {'v7': r['r_xx_v7'], 'ng': r['r_xx_nogate'],
                        'ref': r.get('r_xx_ref', float('nan'))}[which]
        return float('nan')

    L += ['## Assessment against the pre-specified criteria', '']
    order_feats = [f[1] for f in rel.FEATURES]
    for tag, lab in (('mag', 'Magnification'), ('spec', 'Specimen')):
        a = [(f, get(f, tag, 'v7')) for f in order_feats]
        b = [(f, get(f, tag, 'ng')) for f in order_feats]
        ra = [f for f, v in sorted([x for x in a if np.isfinite(x[1])], key=lambda t: -t[1])]
        rb = [f for f, v in sorted([x for x in b if np.isfinite(x[1])], key=lambda t: -t[1])]
        same = 'preserved' if ra[:3] == rb[:3] else 'CHANGED'
        L.append(f'- **{lab}**: top-three ordering {same}. '
                 f'v7 {" > ".join(ra[:3])}; no gate {" > ".join(rb[:3])}')
    for tag, lab in (('mag', 'Magnification'), ('spec', 'Specimen')):
        r_ = [(f, get(f, tag, 'ref')) for f in order_feats]
        rr = [f for f, v in sorted([x for x in r_ if np.isfinite(x[1])], key=lambda t: -t[1])]
        if rr:
            L.append(f'- **{lab}, Ref-1**: ' + ' > '.join(rr[:3]))
    pleo = ['Monomorphism index', 'Size CV', 'Elongation CV']
    wref = max([get(f, 'mag', 'ref') for f in pleo if np.isfinite(get(f, 'mag', 'ref'))],
               default=float('nan'))
    L.append(f'- **Pleomorphism indices under Ref-1** reach at most r_xx = {wref:.2f} '
             f'on magnification views.')
    worst = max([get(f, 'mag', 'ng') for f in pleo if np.isfinite(get(f, 'mag', 'ng'))],
                default=float('nan'))
    L.append(f'- **Pleomorphism indices without the shape gate** reach at most '
             f'r_xx = {worst:.2f} on magnification views, still far below a usable 0.8.')
    e_v7, e_ng = get('Elongation (median)', 'mag', 'v7'), get('Elongation (median)', 'mag', 'ng')
    L.append(f'- **Elongation** changes from {e_v7:.2f} to {e_ng:.2f} when the shape criteria '
             f'are disabled (difference {e_ng - e_v7:+.2f}).')
    L.append('')

    with open(os.path.join(HERE, 'nogate_reliability.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(res[0].keys()))
        w.writeheader(); w.writerows(res)
    open(os.path.join(HERE, 'nogate_reliability.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
