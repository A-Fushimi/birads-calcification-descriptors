#!/usr/bin/env python3
"""10_v4_analyses.py — v4 追加解析 A1〜A3（計画は実行前に固定。補足 S11）

v1.1（2026-11-23、解析計画の逸脱記録 #1〜#4）：粒子数の単位を再現性曲線と同じ「粒子数最大の1ビュー」に統一、
コントラスト系の到達判定は全粒子数、しきい値は丸めない、CSV は全精度、A3 の中央値は特徴量が有限の病変で数える、
層別再現性と曲線の差の説明（A3b）を追加。

A1 病変あたりの形状粒子数と、必要数に届く病変の割合
A2 r_xx 0.8 に要る粒子数（点推定は v3 曲線から、区間は病変ブートストラップ）と、Spearman–Brown 予言の検証
A3 記述子の分離に対する減衰補正

入力は公開リポジトリの ../../results/（CBIS-DDSM のみ、読むだけ）。出力はこのフォルダの results/。
公開版で変えたのは入力の場所と、院内の粒子ファイルがない場合に A1 の自施設2行を飛ばすことだけ。
"""
import os, csv, hashlib, datetime
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
V3 = os.path.join(HERE, '..', '..', 'results')
OUT = os.path.join(HERE, 'results')
os.makedirs(OUT, exist_ok=True)
SEED = 20261123
RNG = np.random.default_rng(SEED)
B = 1000
N_SPLIT = 50
KS_TOTAL = [10, 20, 40, 80]
TARGET = 0.8

FEATURES = [  # key, label, need_shape, column
    ('contrast_med', 'Contrast (median)', False, 'contrast'),
    ('cnr_med', 'CNR (median)', False, 'cnr'),
    ('size_med', 'Particle size (median)', True, 'size'),
    ('sharp_med', 'Edge sharpness', True, 'sharp'),
    ('solid_med', 'Solidity (median)', True, 'solid'),
    ('elong_med', 'Elongation (median)', True, 'elong'),
    ('elong_cv', 'Elongation CV', True, 'elong'),
    ('size_cv', 'Size CV', True, 'size'),
    ('monomorphism_index', 'Monomorphism index', True, None),
]
A3_FEATURES = ['size_med', 'sharp_med', 'solid_med', 'elong_med', 'elong_cv', 'size_cv', 'monomorphism_index']
DESC4 = ('PUNCTATE', 'AMORPHOUS', 'PLEOMORPHIC', 'FINE_LINEAR_BRANCHING')


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]


def sb_req(r, n0, target=TARGET):
    return n0 * target * (1 - r) / (r * (1 - target)) if 0 < r < 1 else np.nan


def sb_predict(r, k):
    return k * r / (1 + (k - 1) * r)


# ---------- 粒子の読み込み（50番と同じ規則） ----------
def load_cbis():
    per, meta = defaultdict(list), {}
    with open(os.path.join(V3, 'cbis_particles_lesion.csv')) as f:
        for r in csv.DictReader(f):
            try:
                p = dict(size=float(r['iw_size_mm']), elong=float(r['elongation']),
                         solid=float(r['solidity']), sharp=float(r['sharpness_per_mm']),
                         contrast=float(r['contrast']), cnr=float(r['cnr']),
                         shape_ok=r.get('shape_ok') == '1')
            except (KeyError, ValueError):
                continue
            per[r['lesion']].append(p)
            meta[r['lesion']] = r['calc_type'].strip().upper()
    return per, meta


def calc_vec(S, E, V, key):
    """S, E, V: (n_split, k) arrays → (n_split,) feature values（50番の calc と同じ定義）"""
    if key == 'monomorphism_index':
        ms, me = np.median(S, 1), np.median(E, 1)
        out = 2.0 / (2.0 + S.std(1, ddof=1) / ms + E.std(1, ddof=1) / me)
        out[(ms == 0) | (me == 0)] = np.nan
        return out
    if key.endswith('_cv'):
        m = np.median(V, 1)
        out = V.std(1, ddof=1) / m
        out[m == 0] = np.nan
        return out
    return np.median(V, 1)


def half_values(per, fixed, key, need_shape, col, k_half, n_split):
    """各病変について n_split 回の分割半の特徴量 → h1, h2: (n_split, n_lesion)"""
    h1 = np.full((n_split, len(fixed)), np.nan)
    h2 = np.full((n_split, len(fixed)), np.nan)
    for j, lid in enumerate(fixed):
        parts = [p for p in per[lid] if (p['shape_ok'] or not need_shape)]
        n = len(parts)
        if n < 2 * k_half:
            continue
        size = np.array([p['size'] for p in parts]); elong = np.array([p['elong'] for p in parts])
        val = None if col is None else np.array([p[col] for p in parts])
        idx = np.argsort(RNG.random((n_split, n)), axis=1)
        a, b = idx[:, :k_half], idx[:, k_half:2 * k_half]
        for H, sel in ((h1, a), (h2, b)):
            H[:, j] = calc_vec(size[sel], elong[sel], None if val is None else val[sel], key)
    return h1, h2


def spearman_rows(X, Y):
    """行ごとの Spearman（NaN 列は行ごとに除外しない：全行共通で有限な列だけ使う）"""
    ok = np.all(np.isfinite(X), 0) & np.all(np.isfinite(Y), 0)
    X, Y = X[:, ok], Y[:, ok]
    rx = stats.rankdata(X, axis=1); ry = stats.rankdata(Y, axis=1)
    rx -= rx.mean(1, keepdims=True); ry -= ry.mean(1, keepdims=True)
    return (rx * ry).sum(1) / np.sqrt((rx ** 2).sum(1) * (ry ** 2).sum(1))


def rxx_from_halves(h1, h2):
    r = spearman_rows(h1, h2)
    sb = np.clip(2 * r / (1 + r), 0, 1)
    return float(np.nanmedian(sb))


def main():
    log = [f'# v4 追加解析の実行記録', '', f'- 実行：{datetime.datetime.now():%Y-%m-%d %H:%M}',
           f'- スクリプト sha256（先頭16桁）：{sha(__file__)}', f'- 乱数の種：{SEED}、B = {B}、分割 {N_SPLIT} 回/標本', '- 入力：']
    for fn in ['reliability_vs_total_particles.csv', 'cbis_reliability_by_stratum.csv', 'cbis_descriptor_semantics.csv',
               'cbis_lesion_morphometry.csv', 'cbis_particles_lesion.csv']:
        log.append(f'  - `{fn}` {sha(os.path.join(V3, fn))}')

    curve = pd.read_csv(os.path.join(V3, 'reliability_vs_total_particles.csv'))
    curve = curve[curve.dataset == 'CBIS-DDSM']
    R = {f: g.set_index('total_particles').r_xx for f, g in curve.groupby('feature')}

    # ---------- A2 ----------
    per, meta = load_cbis()
    a2, a2chk = [], []
    for key, label, need_shape, col in FEATURES:
        fixed = sorted(k for k, v in per.items() if sum(1 for p in v if (p['shape_ok'] or not need_shape)) >= max(KS_TOTAL))
        H = {}
        for total in KS_TOTAL:
            H[total] = half_values(per, fixed, key, need_shape, col, total // 2, N_SPLIT)
        full = {t: rxx_from_halves(*H[t]) for t in KS_TOTAL}
        boot = defaultdict(list)
        n = len(fixed)
        for _ in range(B):
            ii = RNG.integers(0, n, n)
            rb = {t: rxx_from_halves(H[t][0][:, ii], H[t][1][:, ii]) for t in KS_TOTAL}
            boot['n80'].append(sb_req(rb[80], 80)); boot['n40'].append(sb_req(rb[40], 40))
            boot['r80'].append(rb[80]); boot['diff'].append(sb_predict(rb[10], 8) - rb[80])
        pc = lambda v, q: float(np.nanpercentile(v, q))
        r80, r40, r10 = R[key][80], R[key][40], R[key][10]
        a2.append(dict(feature=key, label=label, n_lesions_fixed=n, r80_v3=r80, n_req_exact=sb_req(r80, 80),
                       n_req_from_r80=round(sb_req(r80, 80)), n_req_from_r40=round(sb_req(r40, 40)),
                       n_req_ci_lo=round(pc(boot['n80'], 2.5)), n_req_ci_hi=round(pc(boot['n80'], 97.5)),
                       n_req_boot_median=round(pc(boot['n80'], 50)), r80_recomputed=round(full[80], 3)))
        a2chk.append(dict(feature=key, label=label, r10_v3=round(r10, 3), r80_observed_v3=round(r80, 3),
                          r80_predicted_from_r10=round(sb_predict(r10, 8), 3),
                          predicted_minus_observed=round(sb_predict(r10, 8) - r80, 3),
                          diff_ci_lo=round(pc(boot['diff'], 2.5), 3), diff_ci_hi=round(pc(boot['diff'], 97.5), 3)))
        print(f'A2 {label:24s} N_req {a2[-1]["n_req_from_r80"]} [{a2[-1]["n_req_ci_lo"]}, {a2[-1]["n_req_ci_hi"]}]', flush=True)
    a2 = pd.DataFrame(a2); a2.to_csv(os.path.join(OUT, 'A2_required_particles_ci.csv'), index=False)
    pd.DataFrame(a2chk).to_csv(os.path.join(OUT, 'A2_prophecy_check.csv'), index=False)

    # ---------- A1 ----------
    les = pd.read_csv(os.path.join(V3, 'cbis_lesion_morphometry.csv'))
    # v1.1：再現性曲線（cbis_particles_lesion.csv、病変ごとに粒子数最大の1ビュー）と同じ単位で数える
    sv = {}
    for vid, parts in per.items():
        lid = vid.replace('_CC_', '_').replace('_MLO_', '_')
        sv[lid] = (sum(1 for q in parts if q['shape_ok']), len(parts))
    les['n_shape_sv'] = les.lesion.map(lambda x: sv[x][0])
    les['n_all_sv'] = les.lesion.map(lambda x: sv[x][1])
    assert les.n_shape_sv.notna().all()
    rows = []

    def add(ds, grp, s):
        s = pd.Series(s).dropna()
        r = dict(dataset=ds, group=grp, n_lesions=len(s), median=s.median(), q1=s.quantile(.25), q3=s.quantile(.75))
        for t in [5, 10, 20, 40, 80]:
            r[f'n_ge_{t}'] = int((s >= t).sum()); r[f'share_ge_{t}'] = round(float((s >= t).mean()), 3)
        rows.append(r)
    add('CBIS-DDSM', 'all lesions', les.n_shape_sv)
    k4 = les[les.calc_type.isin(DESC4)]
    add('CBIS-DDSM', 'four descriptor classes', k4.n_shape_sv)
    for t, g in k4.groupby('calc_type'):
        add('CBIS-DDSM', t, g.n_shape_sv)
    if os.path.exists(os.path.join(V3, 'particle_morphometry_particles.csv')):   # institutional particles: not distributed
        pp = pd.read_csv(os.path.join(V3, 'particle_morphometry_particles.csv'))
        pp['cat'] = pp.category.str[0]
        mag = pp[(pp.cat == '②') & (pp.in_cluster == 1)]
        spec = pp[pp.cat == '③']
        cases = sorted(pp.case.unique())
        add('Institutional', 'magnification (index cluster)', mag[mag.shape_ok == 1].groupby('case').size().reindex(cases, fill_value=0))
        add('Institutional', 'specimen', spec[spec.shape_ok == 1].groupby('case').size().reindex(cases, fill_value=0))
    a1 = pd.DataFrame(rows); a1.to_csv(os.path.join(OUT, 'A1_particle_availability.csv'), index=False)

    reach = []
    need_shape = {k: ns for k, _, ns, _ in FEATURES}
    for _, r in a2.iterrows():
        need = r.n_req_exact   # v1.1：丸めない
        col = 'n_shape_sv' if need_shape[r.feature] else 'n_all_sv'   # v1.1：コントラスト系は全粒子
        reach.append(dict(feature=r.feature, label=r.label, n_required_exact=need, count_column=col,
                          cbis_4class_n_reaching=int((k4[col] >= need).sum()), cbis_4class_n=len(k4),
                          cbis_4class_share_reaching=float((k4[col] >= need).mean()),
                          cbis_punctate_reaching=int((k4[k4.calc_type == 'PUNCTATE'][col] >= need).sum()),
                          cbis_pleomorphic_reaching=int((k4[k4.calc_type == 'PLEOMORPHIC'][col] >= need).sum())))
    pd.DataFrame(reach).to_csv(os.path.join(OUT, 'A1_reach_required.csv'), index=False)

    # ---------- A3 ----------
    sem = pd.read_csv(os.path.join(V3, 'cbis_descriptor_semantics.csv'))
    strat = pd.read_csv(os.path.join(V3, 'cbis_reliability_by_stratum.csv'))
    strat = strat[strat.dataset == 'CBIS-DDSM']
    comps = {'PUNCTATE vs PLEOMORPHIC': ('PUNCTATE', 'punctate + pleomorphic'),
             'FINE_LINEAR_BRANCHING vs PLEOMORPHIC': ('FINE_LINEAR_BRANCHING', 'all four descriptor classes'),
             'AMORPHOUS vs PLEOMORPHIC': ('AMORPHOUS', 'all four descriptor classes')}

    def dis(auc, r):
        d = np.sqrt(2) * stats.norm.ppf(np.clip(auc, 1e-6, 1 - 1e-6))
        return float(stats.norm.cdf(d / np.sqrt(r) / np.sqrt(2)))
    a3 = []
    for comp, (cls, sname) in comps.items():
        sub = k4[k4.calc_type.isin([cls, 'PLEOMORPHIC'])]
        # v1.1：形の特徴量が有限の病変（AUC に入った病変）の1ビュー粒子数の中央値
        n_med = float(sub[sub.monomorphism_index.notna()].n_shape_sv.median())
        for f in A3_FEATURES:
            s = sem[(sem.comparison == comp) & (sem.feature == f)]
            if s.empty:
                continue
            s = s.iloc[0]
            r_primary = sb_predict(R[f][80], n_med / 80)
            r_sens = float(strat[(strat.stratum == sname) & (strat.feature == f)].r_xx.iloc[0])
            row = dict(comparison=comp, feature=f, n_a=int(s.n_a), n_b=int(s.n_b), median_shape_particles=n_med,
                       auc_obs=s.auc, ci_lo_obs=s.ci_lo, ci_hi_obs=s.ci_hi,
                       r_primary=r_primary, r_sensitivity=r_sens)
            for tag, r in (('primary', r_primary), ('sens', r_sens)):
                row[f'auc_true_{tag}'] = dis(s.auc, r)
                row[f'ci_lo_true_{tag}'] = dis(s.ci_lo, r)
                row[f'ci_hi_true_{tag}'] = dis(s.ci_hi, r)
            a3.append(row)
    a3 = pd.DataFrame(a3); a3.to_csv(os.path.join(OUT, 'A3_disattenuation.csv'), index=False)
    # v1.1 A3b：層別の再現性（各病変の全粒子、10粒子以上）が曲線の予測より高い理由の確認
    pp_ = k4[k4.calc_type.isin(['PUNCTATE', 'PLEOMORPHIC'])]
    b3 = []
    for key, label, need_shape, col in FEATURES:
        c_ = 'n_shape_sv' if need_shape else 'n_all_sv'
        nm = float(pp_[pp_[c_] >= 10][c_].median())
        b3.append(dict(feature=key, label=label, stratum='punctate + pleomorphic', n_lesions_ge10=int((pp_[c_] >= 10).sum()),
                       median_particles_ge10=nm, r_curve_at_median=sb_predict(R[key][80], nm / 80),
                       r_stratum=float(strat[(strat.stratum == 'punctate + pleomorphic') & (strat.feature == key)].r_xx.iloc[0])))
    pd.DataFrame(b3).to_csv(os.path.join(OUT, 'A3b_stratum_vs_curve.csv'), index=False)
    # v1.2 A4（2026-11-23、結果を見た後に追加・記述的）：粒子1個の再現性（病変間の分散の割合）を
    # 10粒子の値から Spearman–Brown 式で逆算する。CV・単形性指数は粒子1個では定義できないので除く。
    a4 = []
    for key, label, need_shape, col in FEATURES:
        if key in ('elong_cv', 'size_cv', 'monomorphism_index'):
            continue
        r10 = R[key][10]
        a4.append(dict(feature=key, label=label, r10=r10, r1_single_particle=r10 / (10 - 9 * r10),
                       r1_from_r80=R[key][80] / (80 - 79 * R[key][80])))
    pd.DataFrame(a4).to_csv(os.path.join(OUT, 'A4_single_particle.csv'), index=False)
    pvp = a3[a3.comparison == 'PUNCTATE vs PLEOMORPHIC']
    inside = bool(((pvp.ci_lo_true_primary > 0.30) & (pvp.ci_hi_true_primary < 0.70)).all())
    log += ['', '## 事前規則の判定（A3）',
            f'- P vs P の7特徴量すべてで主の補正後 95%CI が 0.30〜0.70 に収まる：**{inside}**',
            f'- 補正後の区間の範囲：{pvp.ci_lo_true_primary.min()}〜{pvp.ci_hi_true_primary.max()}']
    flb = a3[a3.comparison.str.startswith('FINE')]
    log.append(f'- FLB vs PLEO：補正で 0.5 から遠ざかる特徴量 {int((abs(flb.auc_true_primary - .5) >= abs(flb.auc_obs - .5)).sum())}/{len(flb)}')
    open(os.path.join(OUT, 'v4_analyses_log.md'), 'w').write('\n'.join(log) + '\n')
    print('\n'.join(log))


if __name__ == '__main__':
    main()
