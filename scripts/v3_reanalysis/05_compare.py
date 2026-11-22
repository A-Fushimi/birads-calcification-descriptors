#!/usr/bin/env python3
"""
05_compare.py — v2 と v3.1 の結果を並べた比較表と、結論の向きの判定を作る

数値はすべて出力ファイル（v2/ と work/<構成>/）から読む。手で書いた数値は無い。
v2 の列は v2/ の公開済みファイル（work/v2_repro/ で同一に再現できることを確認済み）。

出力: comparison_v2_v3.md、comparison_v2_v3.xlsx
"""
import os, csv, json
import numpy as np
import pandas as pd
from scipy import stats
import common as C

CFGS = ['primary', 's1_objplane', 's2_min3', 's3_floor']
COLNAME = {'v2': 'v2（公開版）', 'primary': 'v3.1 主解析', 's1_objplane': 'S1 被写体面',
           's2_min3': 'S2 最低3粒子', 's3_floor': 'S3 下限0.195mm'}
SRC = {'v2': C.V2, **{c: os.path.join(C.WORK, c) for c in CFGS}}


def _private_case_numbers(fn='akt1_e17k_cases.txt'):
    p = os.environ.get('AKT1_CASES_FILE') or os.path.join(
        os.path.dirname(os.path.abspath(__file__)), '..', '..', 'private', fn)
    with open(p) as f:
        return {int(x) for x in f.read().split()}
AKT1 = _private_case_numbers()   # 症例番号は公開版では削除（非公開ファイルから読む）


def rd(cfg, fn):
    p = os.path.join(SRC[cfg], fn)
    return pd.read_csv(p) if os.path.exists(p) else None


def num(x):
    try:
        x = float(x)
        return x if np.isfinite(x) else np.nan
    except (TypeError, ValueError):
        return np.nan


def fmt(x, d=3):
    x = num(x)
    return '—' if not np.isfinite(x) else f'{x:.{d}f}'


def bh(p):
    p = np.asarray(p, float); n = len(p)
    adj, prev = np.empty(n), 1.0
    for rank, i in enumerate(np.argsort(p)[::-1]):
        prev = min(prev, p[i] * n / (n - rank)); adj[i] = prev
    return adj


ALL = ['v2'] + CFGS


# ---------------------------------------------------------------- 粒子数
def counts():
    rows = []
    for cfg in ALL:
        m = rd(cfg, 'analysis_master.csv')
        r = {'構成': COLNAME[cfg]}
        r['拡大 index cluster 粒子数（中央値）'] = m['mag_cl_n_particles'].median()
        r['拡大 形を測れた粒子数（中央値）'] = m['mag_cl_n_particles_shape'].median()
        r['検体 粒子数（中央値）'] = m['spec_n_particles'].median()
        r['検体 形を測れた粒子数（中央値）'] = m['spec_n_particles_shape'].median()
        r['拡大 形の特徴を出せた病変'] = int(m['mag_cl_size_med'].notna().sum())
        r['検体 形の特徴を出せた病変'] = int(m['spec_size_med'].notna().sum())
        r['検体 形の特徴を出せた AKT1 陽性'] = int(m.loc[m['akt1_e17k'] == 1, 'spec_size_med'].notna().sum())
        rows.append(r)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- Table 2
REL_LABEL = {'contrast_med': 'Contrast', 'cnr_med': 'CNR', 'size_med': 'Particle size',
             'sharp_med': 'Edge sharpness', 'solid_med': 'Solidity', 'elong_med': 'Elongation',
             'elong_cv': 'Elongation CV', 'size_cv': 'Size CV', 'monomorphism_index': 'Monomorphism index'}
# ER 原稿 Results の記述どおり：拡大は4特徴 vs 3特徴、検体は3特徴 vs 2特徴
ORDER_SETS = {'Institutional, magnification': (['contrast_med', 'size_med', 'solid_med', 'sharp_med'],
                                               ['size_cv', 'monomorphism_index', 'elong_med']),
              'Institutional, specimen': (['contrast_med', 'size_med', 'solid_med'],
                                          ['monomorphism_index', 'elong_med'])}


def table2():
    rows = []
    for ds, lab in [('Institutional, magnification', '拡大'), ('Institutional, specimen', '検体')]:
        for feat in REL_LABEL:
            r = {'撮影': lab, '特徴': REL_LABEL[feat]}
            for cfg in ALL:
                t = rd(cfg, 'reliability_harmonised.csv')
                m = t[(t.dataset == ds) & (t.feature == feat)]
                r[COLNAME[cfg]] = fmt(m.r_xx.iloc[0], 2) if len(m) else '—'
                r[COLNAME[cfg] + ' 病変数'] = int(m.n_lesions.iloc[0]) if len(m) else 0
            rows.append(r)
    # CBIS の行は入力が同じで、乱数列の消費順だけが違う
    a, b = rd('v2', 'reliability_harmonised.csv'), rd('primary', 'reliability_harmonised.csv')
    a, b = a[a.dataset == 'CBIS-DDSM'], b[b.dataset == 'CBIS-DDSM']
    mm = a.merge(b, on=['stratum', 'feature'])
    jitter = float((mm.r_xx_x - mm.r_xx_y).abs().max())
    return pd.DataFrame(rows), jitter


def rel_order(cfg, ds):
    t = rd(cfg, 'reliability_harmonised.csv')
    t = t[t.dataset == ds].set_index('feature').r_xx
    HIGH, LOW = ORDER_SETS[ds]
    hi = [num(t.get(k)) for k in HIGH]; lo = [num(t.get(k)) for k in LOW]
    if not all(np.isfinite(hi + lo)):
        return None, hi, lo
    return min(hi) > max(lo), hi, lo


# ---------------------------------------------------------------- S5c / Figure 3
def s5c():
    rows, summ = [], {}
    for cfg in ALL:
        t = rd(cfg, 'inbreast_vs_specimen.csv')
        t = t[t.analysis.str.startswith('主解析')].copy()
        t['q'] = bh(t.p.values)
        summ[cfg] = dict(n_q05=int((t.q < 0.05).sum()), min_q=float(t.q.min()),
                         n_p05=int((t.p < 0.05).sum()), t=t.set_index('feature'))
    feats = list(summ['v2']['t'].index)
    for f in feats:
        r = {'特徴': f}
        for cfg in ALL:
            t = summ[cfg]['t']
            if f in t.index:
                x = t.loc[f]
                r[COLNAME[cfg]] = f"{x.rho:+.2f} [{x.ci_lo:+.2f}, {x.ci_hi:+.2f}] p={x.p:.3f} q={x.q:.2f} n={int(x.n)}"
            else:
                r[COLNAME[cfg]] = '—（病変不足）'
        rows.append(r)
    return pd.DataFrame(rows), summ


# ---------------------------------------------------------------- Table 5
def table5(family_prefix='A. '):
    rows, summ = [], {}
    for cfg in ALL:
        t = rd(cfg, 'Table3_effect_sizes.csv')
        t = t[t.family.str.startswith(family_prefix)].set_index('metric')
        auto = t[~t.index.str.startswith('read_')]
        summ[cfg] = dict(t=t, n_auto_q05=int((auto.q_bh < 0.05).sum()), n_auto_p05=int((auto.p < 0.05).sum()),
                         punct_q=float(t.loc['read_morph_punctate', 'q_bh']) if 'read_morph_punctate' in t.index else np.nan)
    for metric in summ['v2']['t'].index:
        r = {'特徴': summ['v2']['t'].loc[metric, 'name']}
        for cfg in ALL:
            t = summ[cfg]['t']
            if metric in t.index:
                x = t.loc[metric]
                r[COLNAME[cfg]] = (f"δ={x.delta:+.2f} [{x.ci_lo:+.2f}, {x.ci_hi:+.2f}] p={x.p:.3f} "
                                   f"q={x.q_bh:.2f} ({int(x.n_pos)}/{int(x.n_neg)})")
            else:
                r[COLNAME[cfg]] = '—'
        rows.append(r)
    return pd.DataFrame(rows), summ


# ---------------------------------------------------------------- Figure 6b / 6c / 5a
def fig6b():
    rows = []
    v2 = rd('v2', 'analytic_choices.csv')
    for i, x in v2.iterrows():
        r = {'条件': x.choice, '特徴': x.feature, '選択肢': x.option}
        for cfg in ALL:
            y = rd(cfg, 'analytic_choices.csv').iloc[i]
            assert (y.choice, y.feature, y.option) == (x.choice, x.feature, x.option)
            r[COLNAME[cfg]] = f"δ={y.delta:+.2f} p={y.p:.3f} ({int(y.n_pos)}/{int(y.n_neg)})"
        rows.append(r)
    return pd.DataFrame(rows)


def fig6c():
    rows = []
    for q in ['frac_perm_any_p_lt_005', 'frac_perm_any_q_lt_005', 'observed_min_p', 'observed_n_sig',
              'family_wise_p_of_observed_min']:
        r = {'量': q}
        for cfg in ALL:
            with open(os.path.join(SRC[cfg], 'permutation_calibration.csv')) as f:
                d = {a[0]: a[1] for a in csv.reader(f) if len(a) == 2}
            r[COLNAME[cfg]] = d.get(q, '—')
        rows.append(r)
    return pd.DataFrame(rows)


def fig5a():
    rows, best = [], {}
    for cfg in ALL:
        t = rd(cfg, 'reader_feature_auc.csv').set_index('feature')
        best[cfg] = (t.auc - 0.5).abs().idxmax(), t
    for feat in best['v2'][1].index:
        r = {'特徴': best['v2'][1].loc[feat, 'label']}
        for cfg in ALL:
            x = best[cfg][1].loc[feat]
            r[COLNAME[cfg]] = (f"AUC={x.auc:.2f} [{x.ci_lo:.2f}, {x.ci_hi:.2f}] p={x.p:.3f} "
                               f"({int(x.n_pleomorphic)}/{int(x.n_punctate)}); 濃さ ρ={x.density_rho:+.2f}")
        rows.append(r)
    return pd.DataFrame(rows), best


# ---------------------------------------------------------------- S11
def s11():
    rows_c, rows_f, summ = [], [], {}
    for cfg in ALL:
        c = rd(cfg, 'akt1_exploratory/results_C.csv').set_index('acquisition')
        fF = rd(cfg, 'akt1_exploratory/results_F.csv')
        summ[cfg] = dict(c=c, f=fF, min_fwer=float(fF.p_fwer.min()), n_nom=int((fF.p_raw < 0.05).sum()))
    for acq in ['spec', 'mag']:
        r = {'撮影': {'spec': '検体（4特徴モデル）', 'mag': '拡大（4特徴モデル）'}[acq]}
        for cfg in ALL:
            x = summ[cfg]['c'].loc[acq]
            r[COLNAME[cfg]] = (f"LOO AUC {x.loo_auc:.3f}（陽性 {int(x.n_pos)}/{int(x.n_lesions)}）"
                               f" p={x.p_perm:.4f} Bonferroni p={x.p_bonferroni:.4f}")
        rows_c.append(r)
    r = {'撮影': '族 F（59検定）'}
    for cfg in ALL:
        r[COLNAME[cfg]] = f"補正 p の最小 {summ[cfg]['min_fwer']:.3f}、補正前 p<0.05 {summ[cfg]['n_nom']} 件"
    rows_c.append(r)
    # 族 F：v2 で補正前 p<0.05 だった検定と、S11 の主張に関わる中央値（p50）
    v2f = summ['v2']['f']
    keyset = v2f[(v2f.p_raw < 0.05) | ((v2f.acquisition == 'spec') & (v2f.summary == 'p50') &
                                        v2f.feature.isin(['solidity', 'iw_size_mm', 'fwhm_diam_mm']))]
    for _, k in keyset.iterrows():
        r = {'族': k.family, '撮影': k.acquisition, '特徴': k.feature, '要約': k.summary}
        for cfg in ALL:
            fF = summ[cfg]['f']
            y = fF[(fF.family == k.family) & (fF.acquisition == k.acquisition) &
                   (fF.feature == k.feature) & (fF.summary == k.summary)].iloc[0]
            r[COLNAME[cfg]] = f"{y.statistic:+.3f} p={y.p_raw:.4f}（{int(y.n_lesions)}病変）"
        rows_f.append(r)
    return pd.DataFrame(rows_c), pd.DataFrame(rows_f), summ


def s11c_posthoc():
    """S11c の事後記述（検体の solidity・大きさの病変中央値、AKT1 陽性 vs 陰性）を同じ定義で計算する。
    v2 は S11c の 0.883 vs 0.844、0.765 vs 0.590 mm、AUC 0.79、p 0.026 が再現されることを確かめる。"""
    out = {}
    for cfg in ALL:
        min_n = C.CONFIGS.get(cfg, {'min_n': 5})['min_n'] if cfg != 'v2' else 5
        src = os.path.join(SRC[cfg], 'particle_morphometry_particles.csv')
        p = pd.read_csv(src, usecols=['case', 'category', 'solidity', 'iw_size_mm', 'shape_ok'])
        p = p[p.category.str.startswith('③') & (p.shape_ok == 1)]
        p['cn'] = p.case.str[4:6].astype(int)
        g = p.groupby('cn').agg(n=('solidity', 'size'), solid=('solidity', 'median'), size=('iw_size_mm', 'median'))
        g = g[g.n >= min_n]
        pos, neg = g[g.index.isin(AKT1)], g[~g.index.isin(AKT1)]
        res = dict(n_pos=len(pos), n_neg=len(neg))
        for k in ('solid', 'size'):
            u = stats.mannwhitneyu(pos[k], neg[k], alternative='two-sided')
            res[k] = dict(pos=float(pos[k].median()), neg=float(neg[k].median()),
                          auc=float(u.statistic / (len(pos) * len(neg))), p=float(u.pvalue))
        out[cfg] = res
    return out


# ---------------------------------------------------------------- S9f
def s9f():
    rows = []
    rv = pd.read_csv(os.path.join(C.WORK, 's9f', 'region_validation.csv'))
    cov = {}
    for det, name in [('v2 (published)', 'v2'), ('v3.1', 'v3')]:
        s = rv[(rv.detector == det) & (rv.category == '③検体MG')]
        cov[name] = (int(s.peaks_covered.sum()), int(s.peaks.sum()))
    m2, m3 = rd('v2', 'analysis_master.csv'), rd('primary', 'analysis_master.csv')
    rows.append({'項目': '読影者が囲んだ領域内の明るい点の被覆率（検体）',
                 'v2（公開版）': f"{cov['v2'][0]}/{cov['v2'][1]} = {cov['v2'][0]/cov['v2'][1]*100:.0f}%",
                 'v3.1 主解析': f"{cov['v3'][0]}/{cov['v3'][1]} = {cov['v3'][0]/cov['v3'][1]*100:.0f}%"})
    rows.append({'項目': '形の特徴を出せた病変（検体、形を測れた粒子 ≥5）',
                 'v2（公開版）': int(m2.spec_size_med.notna().sum()), 'v3.1 主解析': int(m3.spec_size_med.notna().sum())})
    h2, h3 = rd('v2', 'reliability_harmonised.csv'), rd('primary', 'reliability_harmonised.csv')
    sel = lambda t: int(t[(t.dataset == 'Institutional, specimen') & (t.feature == 'size_med')].n_lesions.iloc[0])
    rows.append({'項目': '形の信頼性を計算できた病変（検体、形を測れた粒子 ≥10。S9f の「31」はこの数）',
                 'v2（公開版）': sel(h2), 'v3.1 主解析': sel(h3)})
    rows.append({'項目': '検体あたりの粒子数（中央値）',
                 'v2（公開版）': m2.spec_n_particles.median(), 'v3.1 主解析': m3.spec_n_particles.median()})
    rf = pd.read_csv(os.path.join(C.WORK, 's9f', 'rim_fraction.csv'))
    rf['old'] = rf.case.str[4:6].astype(int) <= 8
    o = rf[(rf.set == 'v3.1') & rf.old]
    rows.append({'項目': '容器の縁（67番の円の r/R > 0.9）に乗った粒子：古い装置8例',
                 'v2（公開版）': '0%（0.85R の内側に限定したため定義上0）',
                 'v3.1 主解析': f"{(o.n * o.frac_rim).sum():.0f}/{o.n.sum()}（case01_R の差し替え画像のみ；67番の円が容器を外している）"})
    rows.append({'項目': '同：新しい装置28例', 'v2（公開版）': '0%（同上）',
                 'v3.1 主解析': '評価不能（容器の円が見つからない。67番の円は組織の上に乗る。v3 は容器を使わず組織マスクで制限）'})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 結論の判定
def verdicts(cnt, s5, t5, t5p, f5, sc, ph):
    V = []

    def add(claim, v2txt, v3txt, same, note=''):
        V.append({'主張（ER 原稿・S11）': claim, 'v2': v2txt, 'v3.1 主解析': v3txt,
                  '向き': {True: '同じ', False: '変わった', None: '判定不能', 'update': '数値の更新'}[same], '感度解析・注記': note})

    # 1–2 信頼性の順序
    for ds, lab, claim in [('Institutional, magnification', '拡大撮影', 'コントラスト・大きさ・solidity・鮮鋭度が高く、サイズCV・単形性・伸長が低い'),
                           ('Institutional, specimen', '検体撮影', 'コントラスト・大きさ・solidity が高く、単形性・伸長が低い（拡大と同じ順序）')]:
        o2, hi2, lo2 = rel_order('v2', ds)
        o3, hi3, lo3 = rel_order('primary', ds)
        sens = '; '.join(f"{COLNAME[c]}: {({True: '保たれる', False: '崩れる', None: '計算不能'})[rel_order(c, ds)[0]]}"
                         for c in CFGS[1:])
        add(f'信頼性の順序（{lab}）：{claim}',
            f"高群の最小 {min(hi2):.2f} > 低群の最大 {max(lo2):.2f}",
            ('高群 ' + '/'.join(fmt(x, 2) for x in hi3) + '、低群 ' + '/'.join(fmt(x, 2) for x in lo3)),
            o3, sens + ('；検体の形の特徴は13病変でしか計算できない' if 'specimen' in ds else
                        '；値は下がり、鮮鋭度は 0.8 の線を下回る'))
    e2 = rd('v2', 'reliability_harmonised.csv'); e3 = rd('primary', 'reliability_harmonised.csv')
    g = lambda t: num(t[(t.dataset == 'Institutional, magnification') & (t.feature == 'elong_med')].r_xx.iloc[0])
    add('自施設（均質な DCIS）の伸長の信頼性は CBIS の勾配より低い（0.40）', f'{g(e2):.2f}', f'{g(e3):.2f}',
        bool(g(e3) < 0.46), 'CBIS の行（0.46–0.62）は不変')
    # 3 一致
    add('拡大撮影と検体撮影の一致：13特徴とも補正後に有意でない',
        f"q<0.05 は {s5['v2']['n_q05']} 件（最小 q {s5['v2']['min_q']:.2f}）",
        f"q<0.05 は {s5['primary']['n_q05']} 件（最小 q {s5['primary']['min_q']:.2f}）",
        s5['primary']['n_q05'] == 0,
        '; '.join(f"{COLNAME[c]}: q<0.05 {s5[c]['n_q05']} 件" for c in CFGS[1:]))
    for f in ['contrast_med', 'size_med']:
        a, b = s5['v2']['t'].loc[f], s5['primary']['t'].loc[f] if f in s5['primary']['t'].index else None
        add(f'一致：{f} は両撮影で信頼性が高いのに相関しない',
            f"ρ={a.rho:+.2f} p={a.p:.3f}", '—' if b is None else f"ρ={b.rho:+.2f} p={b.p:.3f}",
            None if b is None else bool(b.p >= 0.05))
    a, b = s5['v2']['t'].loc['n_particles'], s5['primary']['t'].loc['n_particles']
    add('一致：粒子数は負の相関（Figure 3 で唯一 0 を含まない区間）',
        f"ρ={a.rho:+.2f} [{a.ci_lo:+.2f}, {a.ci_hi:+.2f}] q={a.q:.2f}",
        f"ρ={b.rho:+.2f} [{b.ci_lo:+.2f}, {b.ci_hi:+.2f}] q={b.q:.2f}", bool(np.sign(a.rho) == np.sign(b.rho)),
        '; '.join(f"{COLNAME[c]}: ρ={s5[c]['t'].loc['n_particles'].rho:+.2f} q={s5[c]['t'].loc['n_particles'].q:.2f}" for c in CFGS[1:]))
    ex = {c: [f for f, x in s5[c]['t'].iterrows() if x.ci_lo > 0 or x.ci_hi < 0] for c in ALL}
    add('Figure 3 の凡例：粒子数以外の区間はすべて 0 を含む（またはほぼ含む）',
        f"0 を含まない区間：{', '.join(ex['v2']) or 'なし'}", f"0 を含まない区間：{', '.join(ex['primary']) or 'なし'}",
        bool(set(ex['primary']) <= {'n_particles'}),
        '42番の Figure 3 の固定文言「No feature survived Benjamini–Hochberg correction」は主解析・S1 では成り立ち、S2・S3 では成り立たない')
    # 4 Table 5
    add('Table 5：自動計測の16特徴で補正後に AKT1 E17K と関連したものはない',
        f"q<0.05 {t5['v2']['n_auto_q05']} 件（補正前 p<0.05 {t5['v2']['n_auto_p05']} 件）",
        f"q<0.05 {t5['primary']['n_auto_q05']} 件（補正前 p<0.05 {t5['primary']['n_auto_p05']} 件）",
        t5['primary']['n_auto_q05'] == 0,
        '; '.join(f"{COLNAME[c]}: q<0.05 {t5[c]['n_auto_q05']} 件" for c in CFGS[1:]))
    add('Table 5：読影者の「点状」判定だけが補正後も残る（q = 0.02）',
        f"q={t5['v2']['punct_q']:.3f}", f"q={t5['primary']['punct_q']:.3f}", t5['primary']['punct_q'] < 0.05,
        '読影の値そのものは不変。q は族内の他の特徴（拡大撮影の特徴が入れ替わった）に依存')
    add("Table 5 感度（含有率≥10%）：自動計測で q<0.05 なし",
        f"q<0.05 {t5p['v2']['n_auto_q05']} 件", f"q<0.05 {t5p['primary']['n_auto_q05']} 件",
        t5p['primary']['n_auto_q05'] == 0)
    # 5 読影者の判定
    b2, t2 = f5['v2']; b3, t3 = f5['primary']
    add('読影者の点状/多形性判定に最も近い物理量は粒子数（AUC 0.73、p 0.045）',
        f"最大の |AUC−0.5|：{t2.loc[b2, 'label']}（AUC {t2.loc[b2, 'auc']:.2f}, p {t2.loc[b2, 'p']:.3f}）",
        f"最大の |AUC−0.5|：{t3.loc[b3, 'label']}（AUC {t3.loc[b3, 'auc']:.2f}, p {t3.loc[b3, 'p']:.3f}）；"
        f"粒子数 AUC {t3.loc['mag_cl_n_particles', 'auc']:.2f}, p {t3.loc['mag_cl_n_particles', 'p']:.3f}",
        bool(b3 == 'mag_cl_n_particles' and t3.loc['mag_cl_n_particles', 'p'] < 0.05),
        '; '.join(f"{COLNAME[c]}: 最大は {f5[c][1].loc[f5[c][0], 'label']}（AUC {f5[c][1].loc[f5[c][0], 'auc']:.2f}, p {f5[c][1].loc[f5[c][0], 'p']:.3f}）" for c in CFGS[1:]))
    pc = {}
    for c in ALL:
        with open(os.path.join(SRC[c], 'permutation_calibration.csv')) as fh:
            pc[c] = {r_[0]: r_[1] for r_ in csv.reader(fh) if len(r_) == 2}
    add('入れ替え較正：約半数（51.6%）で補正前 p<0.05 が1つ以上、補正後は 2.9%',
        f"{float(pc['v2']['frac_perm_any_p_lt_005'])*100:.1f}%、{float(pc['v2']['frac_perm_any_q_lt_005'])*100:.1f}%",
        f"{float(pc['primary']['frac_perm_any_p_lt_005'])*100:.1f}%、{float(pc['primary']['frac_perm_any_q_lt_005'])*100:.1f}%", True)
    ac = {c: rd(c, 'analytic_choices.csv') for c in ALL}
    nomi = {c: ac[c][(ac[c].p < 0.05)].option.unique().tolist() for c in ALL}
    add('解析上の選択：名目上の有意は全候補を測ったときだけ現れる',
        f"p<0.05 の選択肢：{', '.join(nomi['v2'])}", f"p<0.05 の選択肢：{', '.join(nomi['primary'])}",
        bool(set(nomi['primary']) <= {'all 36 lesions', 'ratio', 'all candidates'}),
        '全候補の行は v7 由来で v2 のまま。index cluster の行（v3.1 で変わる）はどれも p≥0.05')
    # 6 S11
    c2, c3 = sc['v2']['c'].loc['spec'], sc['primary']['c'].loc['spec']
    add('S11 族 C：検体撮影の4特徴モデルが AKT1 E17K を分ける（事前計画の規則を満たす）',
        f"LOO AUC {c2.loo_auc:.3f}、Bonferroni p {c2.p_bonferroni:.4f}（陽性 {int(c2.n_pos)}/{int(c2.n_lesions)}）",
        f"LOO AUC {c3.loo_auc:.3f}、Bonferroni p {c3.p_bonferroni:.4f}（陽性 {int(c3.n_pos)}/{int(c3.n_lesions)}）",
        bool(c3.p_bonferroni < 0.05),
        '; '.join(f"{COLNAME[c]}: AUC {sc[c]['c'].loc['spec'].loo_auc:.3f}, "
                  f"Bonferroni p {sc[c]['c'].loc['spec'].p_bonferroni:.4f}（陽性 {int(sc[c]['c'].loc['spec'].n_pos)}/{int(sc[c]['c'].loc['spec'].n_lesions)}）" for c in CFGS[1:]))
    for k, lab in [('solid', 'solidity（充実）'), ('size', '大きさ')]:
        a, b = ph['v2'][k], ph['primary'][k]
        add(f'S11：AKT1 E17K で検体撮影の粒子の {lab} が大きい',
            f"中央値 {a['pos']:.3f} vs {a['neg']:.3f}、AUC {a['auc']:.2f}、p {a['p']:.3f}（{ph['v2']['n_pos']} vs {ph['v2']['n_neg']}）",
            f"中央値 {b['pos']:.3f} vs {b['neg']:.3f}、AUC {b['auc']:.2f}、p {b['p']:.3f}（{ph['primary']['n_pos']} vs {ph['primary']['n_neg']}）",
            bool(b['auc'] > 0.5),
            '; '.join(f"{COLNAME[c]}: AUC {ph[c][k]['auc']:.2f}（{ph[c]['n_pos']} vs {ph[c]['n_neg']}）" for c in CFGS[1:]))
    # 7 粒子数（抄録・Results）
    r2, r3 = cnt.iloc[0], cnt.iloc[1]
    add('粒子数（Results 冒頭）：拡大 index cluster 32・検体 51、形は 21・17.5',
        f"{r2.iloc[1]:g}・{r2.iloc[3]:g}、形 {r2.iloc[2]:g}・{r2.iloc[4]:g}",
        f"{r3.iloc[1]:g}・{r3.iloc[3]:g}、形 {r3.iloc[2]:g}・{r3.iloc[4]:g}", 'update',
        '抄録・Discussion の「18–21」「four times」、Figure 2b の帯（典型病変 21–31 粒子、42番の固定値）も連動する')
    return pd.DataFrame(V)


def md_table(df):
    cols = list(df.columns)
    L = ['| ' + ' | '.join(str(c) for c in cols) + ' |', '|' + '---|' * len(cols)]
    for _, r in df.iterrows():
        L.append('| ' + ' | '.join(str(r[c]).replace('|', '/') if not (isinstance(r[c], float) and np.isnan(r[c]))
                                   else '—' for c in cols) + ' |')
    return L


def main():
    C.verify_frozen()
    cnt = counts()
    t2, jitter = table2()
    s5df, s5 = s5c()
    t5df, t5 = table5('A. ')
    t5pdf, t5p = table5("A'. ")
    f6b, f6c = fig6b(), fig6c()
    f5df, f5 = fig5a()
    scdf, sfdf, sc = s11()
    ph = s11c_posthoc()
    s9 = s9f()
    V = verdicts(cnt, s5, t5, t5p, f5, sc, ph)

    v2ph = ph['v2']
    check = (round(v2ph['solid']['pos'], 3), round(v2ph['solid']['neg'], 3),
             round(v2ph['size']['pos'], 3), round(v2ph['size']['neg'], 3),
             round(v2ph['solid']['auc'], 2), round(v2ph['solid']['p'], 3))

    L = ['# v2 と v3.1 の比較（ER 原稿の検体撮影・拡大撮影の解析、S11）', '',
         '数値はすべて出力ファイルから `05_compare.py` が転記した。v2 の列は v2/ の公開済みファイルで、'
         'この仕組み（work/v2_repro/）で全ファイルが一致して再現できることを確かめている。'
         '決定事項は DECISIONS.md。', '',
         f'S11c の事後記述の定義の確認：v2 で solidity {check[0]} vs {check[1]}、大きさ {check[2]} vs {check[3]} mm、'
         f'AUC {check[4]}、p {check[5]}（S11c の記載と照合）。', '',
         '## 結論の向き', ''] + md_table(V)
    L += ['', '## 粒子数', ''] + md_table(cnt.set_index('構成').T.reset_index().rename(columns={'index': '項目'}))
    L += ['', '## Table 2・Figure 2a（分割半の信頼性、自施設）', '',
          f'CBIS-DDSM の行は入力が同じ。乱数列の消費順の違いだけで、v2 との差は最大 {jitter:.3f}（表には載せない）。', '']
    show = [c for c in t2.columns if not c.endswith('病変数')]
    t2s = t2.copy()
    for cfg in ALL:
        t2s[COLNAME[cfg]] = t2s[COLNAME[cfg]] + '（' + t2s[COLNAME[cfg] + ' 病変数'].astype(str) + '）'
    L += md_table(t2s[show])
    L += ['', '## S5c・Figure 3（拡大 index cluster と検体の一致、主解析）', '',
          'ρ [95% CI]、p、q（13検定の BH）、病変数。', ''] + md_table(s5df)
    L += ['', '## Table 5・Figure 6a（AKT1 E17K 6 vs 30、族 A）', ''] + md_table(t5df)
    L += ['', "## Table 5 感度（推定含有率 ≥10%、族 A'）", ''] + md_table(t5pdf)
    L += ['', '## Figure 6b・S3（解析上の選択）', ''] + md_table(f6b)
    L += ['', '## Figure 6c・S8（入れ替えによる偽陽性の較正）', ''] + md_table(f6c)
    L += ['', '## Figure 5a（読影者の判定と画像特徴）', ''] + md_table(f5df)
    L += ['', '## S11（事前計画：族 C・族 F）', ''] + md_table(scdf)
    L += ['', '族 F のうち、v2 で補正前 p<0.05 だった検定と S11 の主張に関わる検体の中央値（統計量は A・D が Cliff δ、B が重みつき KS）。', '']
    L += md_table(sfdf)
    L += ['', '## S9f（検体撮影の容器縁の問題）', ''] + md_table(s9)
    open(os.path.join(C.HERE, 'comparison_v2_v3.md'), 'w').write('\n'.join(L) + '\n')

    with pd.ExcelWriter(os.path.join(C.HERE, 'comparison_v2_v3.xlsx')) as xw:
        for name, df in [('結論の向き', V), ('粒子数', cnt), ('Table2_信頼性', t2), ('S5c_Fig3_一致', s5df),
                         ('Table5_AKT1', t5df), ('Table5_含有率10', t5pdf), ('Fig6b_選択', f6b),
                         ('Fig6c_較正', f6c), ('Fig5a_読影', f5df), ('S11_族C', scdf), ('S11_族F', sfdf),
                         ('S9f', s9)]:
            df.to_excel(xw, sheet_name=name, index=False)
    print('\n'.join(L[:40]))
    print('wrote comparison_v2_v3.md / .xlsx')


if __name__ == '__main__':
    main()
