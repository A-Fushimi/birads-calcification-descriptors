#!/usr/bin/env python3
"""
41_cbis_descriptor_semantics.py — BI-RADS 形態記述子は物理的に何に対応するか（外部検証）

自施設36例で「読影者の形態判定はコントラストと粒子数に対応し、粒子形状とは無関係」だった。
これを放射線科医がラベルを付けた公開データ CBIS-DDSM で検証する。

第3回外部監査の指摘への対応：
  ・CBIS の ROI は「病変×撮影方向」なので、52番で病変単位に集約したファイルを使う
  ・患者が複数病変を持ちうるため、CI は**患者単位ブートストラップ**、
    p は**患者単位ラベル並べ替え**で求める（Hanley–McNeil と Mann–Whitney は
    観測が独立という前提を必要とし、ここでは成り立たない）

問い：記述子クラス（punctate / amorphous / pleomorphic / fine-linear-branching）を分けるのは
      粒子の**形**か、それとも**コントラスト・サイズ・粒子数**か。

粒子数が交絡しうる（amorphous は病変が小さい傾向）ため、粒子数の層別解析も行う。

出力: cbis_descriptor_semantics.csv / .md
"""
import os, csv, itertools, math
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
RNG = np.random.default_rng(20260815)

FAMILIES = {
    'shape': [('elong_med', '伸長 中央値'), ('elong_cv', '伸長 CV'),
              ('solid_med', 'solidity 中央値'), ('monomorphism_index', '単形性指数')],
    'heterogeneity': [('size_cv', 'サイズ CV'), ('size_entropy', 'サイズ多様度'),
                      ('size_p90_p50', 'サイズ p90/p50')],
    'size': [('size_med', '粒子サイズ 中央値'), ('diam_med', 'FWHM径 中央値')],
    'contrast': [('contrast_med', 'コントラスト 中央値'), ('cnr_med', 'CNR 中央値'),
                 ('contrast_cv', 'コントラスト CV')],
    'edge': [('sharp_med', '辺縁鮮鋭度')],
    'count_extent': [('n_particles', '粒子数'), ('cluster_spread_mm', 'クラスタ広がり'),
                     ('particle_density_per_mm2', '粒子密度')],
}
CLASSES = ['PUNCTATE', 'AMORPHOUS', 'PLEOMORPHIC', 'FINE_LINEAR_BRANCHING']


def val(r, k):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return np.nan


N_BOOT = 2000
N_PERM = 2000


def _auc(y, x):
    pos, neg = x[y == 1], x[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    order = np.argsort(np.concatenate([pos, neg]))
    ranks = np.empty(len(order), float)
    ranks[order] = np.arange(1, len(order) + 1)
    vals = np.concatenate([pos, neg])[order]
    i = 0
    r_sorted = ranks[order]
    while i < len(vals):                       # 同順位の平均化
        j = i
        while j + 1 < len(vals) and vals[j + 1] == vals[i]:
            j += 1
        if j > i:
            r_sorted[i:j + 1] = r_sorted[i:j + 1].mean()
        i = j + 1
    ranks[order] = r_sorted
    return (ranks[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def auc_test(a, b, ga=None, gb=None):
    """AUC と、患者単位のブートストラップCI・並べ替えp値。

    ga/gb は各観測の患者ID。同一患者の複数病変が独立でないことを扱う。"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    ga = np.asarray(ga if ga is not None else np.arange(len(a)), object)
    gb = np.asarray(gb if gb is not None else np.arange(len(b)), object)
    ma, mb = np.isfinite(a), np.isfinite(b)
    a, ga, b, gb = a[ma], ga[ma], b[mb], gb[mb]
    if len(a) < 15 or len(b) < 15:
        return None
    x = np.concatenate([a, b])
    y = np.concatenate([np.ones(len(a)), np.zeros(len(b))])
    g = np.concatenate([ga, gb])
    auc = float(_auc(y, x))

    uniq = np.unique(g)
    idx_by_g = {u: np.where(g == u)[0] for u in uniq}
    rng = np.random.default_rng(20260816)

    boots = []
    for _ in range(N_BOOT):                    # 患者ごと復元抽出
        pick = rng.choice(uniq, size=len(uniq), replace=True)
        ii = np.concatenate([idx_by_g[u] for u in pick])
        v = _auc(y[ii], x[ii])
        if np.isfinite(v):
            boots.append(v)
    lo, hi = (float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))) \
        if boots else (np.nan, np.nan)

    # 患者単位でクラスラベルを並べ替える（患者内のラベルはまとめて動かす）
    g_label = {u: y[idx_by_g[u]].mean() for u in uniq}
    labs = np.array([g_label[u] for u in uniq])
    null = []
    for _ in range(N_PERM):
        perm = rng.permutation(labs)
        yy = np.empty(len(y))
        for u, lv in zip(uniq, perm):
            yy[idx_by_g[u]] = rng.random(len(idx_by_g[u])) < lv if 0 < lv < 1 else lv
        v = _auc(yy, x)
        if np.isfinite(v):
            null.append(abs(v - 0.5))
    p = (1 + sum(n >= abs(auc - 0.5) for n in null)) / (1 + len(null)) if null else np.nan
    return dict(auc=auc, ci_lo=lo, ci_hi=hi, p=float(p),
                n_a=int(len(a)), n_b=int(len(b)),
                n_patients=int(len(uniq)))


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    adj, prev = np.empty(n), 1.0
    for rank, i in enumerate(np.argsort(p)[::-1]):
        prev = min(prev, p[i] * n / (n - rank))
        adj[i] = prev
    return adj


def main():
    src = os.path.join(HERE, 'cbis_lesion_morphometry.csv')
    if not os.path.exists(src):
        src = os.path.join(HERE, '..', 'results', 'cbis_lesion_morphometry.csv')
    rows = [r for r in csv.DictReader(open(src))
            if r['calc_type'].strip().upper() in CLASSES]
    print(f'解析対象 {len(rows)} 病変 / '
          f'{len({r["patient_id"] for r in rows})} 患者（ビュー集約済み）')
    by = {c: [r for r in rows if r['calc_type'].strip().upper() == c] for c in CLASSES}
    for c in CLASSES:
        print(f'  {c}: {len(by[c])}')

    res = []
    pairs = [('PUNCTATE', 'PLEOMORPHIC'), ('AMORPHOUS', 'PLEOMORPHIC'),
             ('PUNCTATE', 'AMORPHOUS'), ('FINE_LINEAR_BRANCHING', 'PLEOMORPHIC')]
    for A, B in pairs:
        for fam, feats in FAMILIES.items():
            for key, label in feats:
                t = auc_test([val(r, key) for r in by[A]], [val(r, key) for r in by[B]],
                             [r['patient_id'] for r in by[A]],
                             [r['patient_id'] for r in by[B]])
                if t:
                    res.append(dict(comparison=f'{A} vs {B}', family=fam, feature=key,
                                    label=label, **t))
    for r, q in zip(res, bh([x['p'] for x in res])):
        r['q_bh'] = float(q)

    # 粒子数で層別（交絡の確認）
    strat = []
    npart = np.array([val(r, 'n_particles') for r in rows])
    qs = np.nanpercentile(npart, [33, 67])
    for lo, hi, name in [(-1, qs[0], f'粒子数 <{qs[0]:.0f}'),
                         (qs[0], qs[1], f'粒子数 {qs[0]:.0f}-{qs[1]:.0f}'),
                         (qs[1], 1e9, f'粒子数 >{qs[1]:.0f}')]:
        sub = {c: [r for r in by[c] if lo < val(r, 'n_particles') <= hi] for c in CLASSES}
        for fam, feats in FAMILIES.items():
            for key, label in feats:
                t = auc_test([val(r, key) for r in sub['PUNCTATE']],
                             [val(r, key) for r in sub['PLEOMORPHIC']],
                             [r['patient_id'] for r in sub['PUNCTATE']],
                             [r['patient_id'] for r in sub['PLEOMORPHIC']])
                if t:
                    strat.append(dict(stratum=name, family=fam, feature=key, label=label, **t))

    with open(os.path.join(HERE, 'cbis_descriptor_semantics.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(res[0].keys()))
        w.writeheader()
        w.writerows(res)

    lines = ['# BI-RADS 形態記述子は物理的に何に対応するか（CBIS-DDSM 外部検証）', '',
             f'放射線科医がラベルを付けた公開データ {len(rows)} 病変'
             f'／{len({r["patient_id"] for r in rows})} 患者'
             f'（PUNCTATE {len(by["PUNCTATE"])}・AMORPHOUS {len(by["AMORPHOUS"])}・'
             f'PLEOMORPHIC {len(by["PLEOMORPHIC"])}・FINE_LINEAR_BRANCHING {len(by["FINE_LINEAR_BRANCHING"])}）に、'
             '自施設36例と**同一の粒子計測パイプライン**を適用した。',
             'AUC=0.5 は分離しないことを意味する。q は全比較に対する BH-FDR。',
             'CI は患者単位ブートストラップ（2,000回）、p は患者単位ラベル並べ替え（2,000回）。'
             '同一病変の CC/MLO は集約済み、同一患者の複数病変はクラスタとして扱っている。', '']
    cur = None
    for r in sorted(res, key=lambda x: (pairs.index(tuple(x['comparison'].split(' vs '))),
                                        -abs(x['auc'] - 0.5))):
        if r['comparison'] != cur:
            cur = r['comparison']
            lines += ['', f'## {cur}', '',
                      '| 系統 | 特徴量 | AUC | 95%CI | p | q |', '|---|---|---:|---|---:|---:|']
        lines.append(f"| {r['family']} | {r['label']} | {r['auc']:.3f} | "
                     f"[{r['ci_lo']:.2f}, {r['ci_hi']:.2f}] | {r['p']:.2e} | {r['q_bh']:.3f} |")

    lines += ['', '## 粒子数で層別した PUNCTATE vs PLEOMORPHIC（交絡の確認）', '',
              '| 層 | 系統 | 特徴量 | AUC | p |', '|---|---|---|---:|---:|']
    for r in sorted(strat, key=lambda x: (x['stratum'], -abs(x['auc'] - 0.5)))[:24]:
        lines.append(f"| {r['stratum']} | {r['family']} | {r['label']} | "
                     f"{r['auc']:.3f} | {r['p']:.3f} |")

    md = os.path.join(HERE, 'cbis_descriptor_semantics.md')
    open(md, 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print(f'\nwrote {os.path.basename(md)}')


if __name__ == '__main__':
    main()
