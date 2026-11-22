#!/usr/bin/env python3
"""
00_setup.py — v3 版原稿の入力（結果ファイル）をこのフォルダに揃える

  自施設の結果   … ../v3_reanalysis/work/primary/（凍結 v3.1 粒子・主解析。DECISIONS.md）
  S9 の領域検証  … ../v3_reanalysis/work/s9f/region_validation.csv/.md
  変わらない結果 … ../v2/（CBIS-DDSM、変異、粒子数交絡、検出感度など）
  信頼性（Table 2・S5）… 自施設の行は v3.1、CBIS の行は v2 の公開値。50番は自施設の計算で乱数列の消費が
                    変わり、入力が同じ CBIS の行が最大 0.016 揺れるため、CBIS は v2 の値をそのまま使う
  S4 撮影条件    … 54番を編集せずに実行。case01_R の検体画像だけ v3.1 と同じ正しい画像
                    （環境変数 CASE01_R_SPECIMEN、公開版ではパスを伏せる）のヘッダを読む

使い方: python3 00_setup.py
"""
import os, sys, shutil, csv
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PART3 = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(PART3, 'v3_reanalysis'))
import common as C                                   # noqa: E402

PRIMARY = os.path.join(C.WORK, 'primary')
FROM_PRIMARY = ['analysis_master.csv', 'analysis_master_coverage.md', 'particle_morphometry_particles.csv',
                'particle_morphometry_lesion.csv', 'inbreast_vs_specimen.csv', 'inbreast_vs_specimen.md',
                'Table3_effect_sizes.csv', 'Table3_effect_sizes.md', 'analytic_choices.csv',
                'permutation_calibration.csv', 'permutation_calibration.md', 'reader_feature_auc.csv',
                'index_cluster_globalref.csv']
FROM_S9F = ['region_validation.csv', 'region_validation.md']
FROM_V2 = ['cbis_descriptor_semantics.csv', 'cbis_descriptor_semantics.md', 'cbis_lesion_morphometry.csv',
           'cbis_particle_morphometry.csv', 'cbis_particles_lesion.csv', 'cbis_collapse_views.md',
           'descriptor_multivariable_v2.csv', 'descriptor_multivariable_v2.md',
           'particle_count_confound.csv', 'particle_count_confound.md',
           'robustness_analysis.csv', 'robustness_analysis.md', 'extent_vs_pathology_rho.csv',
           'variant_reannotation.csv', 'table2_tier1to3_variants.csv',
           'Table1_clinicopathological.csv', 'Table1_clinicopathological.md',
           'reliability_vs_total_particles.csv']        # CBIS のみ（v3 でも自施設の行は無い）
CASE01_SPEC = os.path.join(C.ROOT, os.environ.get('CASE01_R_SPECIMEN',
                                                 os.path.join('private', 'case01_R_specimen.dcm')))


def copy(src_dir, names):
    for n in names:
        s = os.path.join(src_dir, n)
        if not os.path.exists(s):
            raise SystemExit(f'入力が無い: {s}')
        shutil.copyfile(s, os.path.join(HERE, n))


def merge_reliability():
    v3 = pd.read_csv(os.path.join(PRIMARY, 'reliability_harmonised.csv'))
    v2 = pd.read_csv(os.path.join(C.V2, 'reliability_harmonised.csv'))
    inst = v3[v3.dataset.str.startswith('Institutional')]
    cbis = v2[v2.dataset == 'CBIS-DDSM']
    out = pd.concat([inst, cbis])
    # v2 と同じ行順（特徴ごとに 自施設2行 → CBIS 層）にそろえる
    order = {k: i for i, k in enumerate(v2.feature.drop_duplicates())}
    ds = {'Institutional, magnification': 0, 'Institutional, specimen': 1, 'CBIS-DDSM': 2}
    st = {k: i for i, k in enumerate(v2.stratum.drop_duplicates())}
    out = out.assign(_f=out.feature.map(order), _d=out.dataset.map(ds), _s=out.stratum.map(st))
    out = out.sort_values(['_f', '_d', '_s']).drop(columns=['_f', '_d', '_s'])
    out.to_csv(os.path.join(HERE, 'reliability_harmonised.csv'), index=False)
    print(f'reliability_harmonised.csv：自施設 {len(inst)} 行（v3.1）＋ CBIS {len(cbis)} 行（v2）')


def acquisition():
    import pydicom
    orig = pydicom.dcmread
    target = os.path.join('case01_R', '③検体MG_CC_R.dcm')

    def dcmread(f, *a, **k):
        return orig(CASE01_SPEC if str(f).endswith(target) else f, *a, **k)
    pydicom.dcmread = dcmread
    try:
        C.load_v2('54_acquisition_parameters.py', here=HERE).main()
    finally:
        pydicom.dcmread = orig


def add_fullfield_particles():
    """全視野（①）は作り直していないので、v2 の①の粒子を足す（Figure 1b が使う。解析の値は変わらない）。"""
    p = os.path.join(HERE, 'particle_morphometry_particles.csv')
    v3 = pd.read_csv(p)
    v2 = pd.read_csv(os.path.join(C.V2, 'particle_morphometry_particles.csv'))
    pre = v2[v2.category.str.startswith('①')]
    pd.concat([pre, v3], ignore_index=True).to_csv(p, index=False)
    print(f'particle_morphometry_particles.csv：①（v2）{len(pre)} ＋ ②③（v3.1）{len(v3)}')


def bh(p):
    import numpy as np
    p = np.asarray(p, float); n = len(p); adj, prev = np.empty(n), 1.0
    for rank, i in enumerate(np.argsort(p)[::-1]):
        prev = min(prev, p[i] * n / (n - rank)); adj[i] = prev
    return adj


def sensitivity_summary():
    """S9d：解析の規則を変えた3構成と主解析の主要な結果を1表にする（数値は各構成の出力から）。"""
    rows = []
    for cfg, label in [('primary', 'Main analysis'), ('s1_objplane', 'Object-plane calibration'),
                       ('s2_min3', 'Minimum 3 particles per lesion'),
                       ('s3_floor', 'Specimen size floor, FWHM >= 0.195 mm')]:
        d = os.path.join(C.WORK, cfg)
        ag = pd.read_csv(os.path.join(d, 'inbreast_vs_specimen.csv'))
        ag = ag[ag.analysis.str.startswith('主解析')].copy(); ag['q'] = bh(ag.p.values)
        t5 = pd.read_csv(os.path.join(d, 'Table3_effect_sizes.csv'))
        t5 = t5[t5.family.str.startswith('A. ')]
        auto = t5[~t5.metric.str.startswith('read_')]
        rd_ = pd.read_csv(os.path.join(d, 'reader_feature_auc.csv')).set_index('feature').loc['mag_cl_n_particles']
        rel = pd.read_csv(os.path.join(d, 'reliability_harmonised.csv'))
        rs = rel[(rel.dataset == 'Institutional, specimen') & (rel.feature == 'size_med')]
        rows.append(dict(config=label,
                         agreement_q_lt_005=', '.join(ag[ag.q < 0.05].feature) or 'none',
                         agreement_min_q=round(float(ag.q.min()), 2),
                         table5_automated_q_lt_005=int((auto.q_bh < 0.05).sum()),
                         reader_count_auc=round(float(rd_.auc), 2), reader_count_p=round(float(rd_.p), 3),
                         specimen_shape_reliability_lesions=int(rs.n_lesions.iloc[0]) if len(rs) else 0))
    pd.DataFrame(rows).to_csv(os.path.join(HERE, 'sensitivity_summary.csv'), index=False)
    print('sensitivity_summary.csv：', len(rows), '構成')


def reader_roi_check():
    """読影者の判定（微細多形性 vs 円形/点状）と、index cluster（＝読影者の輪郭＋1 mm）の広さ・粒子数の関係。"""
    from scipy import stats
    m = pd.read_csv(os.path.join(HERE, 'analysis_master.csv'))
    a, b = m[m.read_morph == '微細多形性'], m[m.read_morph == '円形/点状']
    m = m.assign(n_per_roi=m.mag_cl_n_particles / m.mag_manual_roi_area_mm2)
    rows = []
    for k in ('mag_manual_roi_area_mm2', 'mag_cl_n_particles', 'n_per_roi', 'mag_cl_particle_density_per_mm2'):
        x, y = m.loc[a.index, k].dropna(), m.loc[b.index, k].dropna()
        u = stats.mannwhitneyu(x, y, alternative='two-sided')
        rows.append(dict(quantity=k, auc_pleomorphic_vs_punctate=u.statistic / (len(x) * len(y)), p=u.pvalue,
                         n_pleomorphic=len(x), n_punctate=len(y)))
    ok = m.mag_manual_roi_area_mm2.notna() & m.mag_cl_n_particles.notna()
    r = stats.spearmanr(m.mag_cl_n_particles[ok], m.mag_manual_roi_area_mm2[ok])
    rows.append(dict(quantity='spearman_count_vs_roi_area', auc_pleomorphic_vs_punctate=r.statistic, p=r.pvalue,
                     n_pleomorphic=int(ok.sum()), n_punctate=''))
    pd.DataFrame(rows).to_csv(os.path.join(HERE, 'reader_roi_check.csv'), index=False)


def akt1_prevalence():
    """本文の AKT1 E17K 頻度と正確な95%信頼区間（Clopper-Pearson）。"""
    from scipy.stats import beta
    m = pd.read_csv(os.path.join(HERE, 'analysis_master.csv'))
    k, n = int(m.akt1_e17k.sum()), len(m)
    lo, hi = beta.ppf(0.025, k, n - k + 1), beta.ppf(0.975, k + 1, n - k)
    pd.DataFrame([dict(n_pos=k, n=n, pct=round(100 * k / n, 1), ci_lo_pct=round(100 * lo, 1),
                       ci_hi_pct=round(100 * hi, 1), method='Clopper-Pearson exact')]
                 ).to_csv(os.path.join(HERE, 'akt1_prevalence.csv'), index=False)


def main():
    C.verify_frozen()
    copy(PRIMARY, FROM_PRIMARY)
    add_fullfield_particles()
    copy(os.path.join(C.WORK, 's9f'), FROM_S9F)
    copy(C.V3X, ['core_width_check.csv', 'specimen_v3_by_case.csv', 'mag_v3_by_case.csv'])
    sensitivity_summary()
    akt1_prevalence()
    reader_roi_check()
    copy(C.V2, FROM_V2)
    merge_reliability()
    acquisition()
    print('入力を揃えた →', HERE)


if __name__ == '__main__':
    main()
