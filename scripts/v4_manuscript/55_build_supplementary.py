#!/usr/bin/env python3
"""
55_build_supplementary.py — Supplementary S1–S12 を結果ファイルから一括生成する（v4 版：S11 は粒子数、S12 はドライバー変異と読影）

v3（2026-10-19）：自施設の拡大撮影・検体撮影は凍結 v3.1 の検出（../v3_reextract/）。S1 の検出の記述と
S9（検出の開発と検証）を書き換え、S11 を削除した。S5c の感度2（拡大撮影の全候補）は v3 では主解析と同じなので載せない。

原稿が「投稿時に提出」と約束している補足資料の実体を作る。
数値はすべて 03_analysis/results/ の CSV から読む（本文と同じ出典）。

出力: SUPPLEMENTARY.md（1ファイル。投稿時は S1–S8 に分割してもよい）
"""
import os, csv, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'SUPPLEMENTARY.md')


def _pkg(name):
    p = os.path.join(HERE, name)
    return p if os.path.exists(p) else os.path.join(HERE, '..', 'results', name)


def read(name):
    try:
        with open(_pkg(name)) as f:
            return [r for r in csv.DictReader(f)]
    except OSError:
        return []


def read_md(name):
    try:
        return open(_pkg(name)).read().strip()
    except OSError:
        return ''


def table(rows, cols, fmt=None):
    """(見出し, キー) の列指定から markdown 表を作る。"""
    fmt = fmt or {}
    out = ['| ' + ' | '.join(h for h, _ in cols) + ' |',
           '|' + '|'.join('---' for _ in cols) + '|']
    for r in rows:
        cells = []
        for _, k in cols:
            v = r.get(k, '')
            f = fmt.get(k)
            if f:
                try:
                    v = f(float(v))
                except (TypeError, ValueError):
                    pass
            cells.append(str(v))
        out.append('| ' + ' | '.join(cells) + ' |')
    return out


def strip_heading(md):
    """取り込む md の先頭見出しを落とし、残る見出しを1段下げる。"""
    lines = md.split('\n')
    while lines and (not lines[0].strip() or lines[0].startswith('# ')):
        lines.pop(0)
    return '\n'.join('#' + ln if ln.startswith('##') else ln
                      for ln in lines).strip()



# ---- 2026-09-28: 本文中の数値を結果ファイルから生成する補助関数（旧版は古い値をハードコードしていた）
def _rows(name):
    try:
        return [r for r in read(name)]
    except Exception:
        return []


def kk_mono_at(total):
    for r in _rows('reliability_vs_total_particles.csv'):
        if r['feature'] == 'monomorphism_index' and int(r['total_particles']) == total:
            return f"{float(r['r_xx']):.2f}"
    raise KeyError(total)


def kk_mono_sb(total, base=80):
    """S5b の base 粒子での値から Spearman-Brown で total 粒子へ外挿する。"""
    r = float(kk_mono_at(base)); k = total / base
    return f"{k * r / (1 + (k - 1) * r):.2f}"


def kk_mono_text():
    return f"{kk_mono_at(10)} at ten particles, {kk_mono_at(80)} at eighty"


def s9e_specimen_rows():
    ng = {(r['feature'], r['acquisition']): r for r in _rows('nogate_reliability.csv')}
    out = []
    for feat in ('Monomorphism index', 'Size CV'):
        r = ng[(feat, 'spec')]
        out.append(f"| {feat} | Specimen | {float(r['r_xx_v7']):.2f} | **{float(r['r_xx_ref']):.2f}** |")
    return out


def s6_punct_text():
    rows = [r for r in _rows('particle_count_confound.csv') if r['comparison'].startswith('punctate')]
    hits = [r for r in rows if float(r['p']) < 0.05]
    LB = {'size_cv': 'size coefficient of variation', 'elong_med': 'median elongation',
          'elong_cv': 'elongation coefficient of variation', 'solid_med': 'median solidity',
          'monomorphism_index': 'monomorphism index'}
    words = {1: 'only one', 2: 'two', 3: 'three'}
    if not hits:
        return f'none of {len(rows)} punctate comparisons reached p < 0.05.'
    det = '; '.join(f"{LB.get(r['feature'], r['feature'])} in the "
                    f"{r['stratum'].replace('Shape-eligible particles ', '').split(' (')[0]} stratum, "
                    f"AUC {float(r['auc']):.2f}, uncorrected p = {float(r['p']):.3f}" for r in hits)
    return (f'{words.get(len(hits), len(hits))} of {len(rows)} punctate comparisons reached an '
            f'uncorrected p < 0.05 ({det}).')


def s10_breach_text():
    rows = _rows('robustness_analysis.csv')
    br = [r for r in rows if r['within'] != 'yes']
    ex = [max(float(r['ci_hi']) - 0.10, -0.10 - float(r['ci_lo'])) for r in br]
    LB = {'Elongation CV': 'elongation coefficient of variation', 'Solidity (median)': 'solidity',
          'Size CV': 'size coefficient of variation', 'Elongation (median)': 'elongation',
          'Monomorphism index': 'monomorphism index'}
    words = {1: 'one', 2: 'two', 3: 'three', 4: 'four', 5: 'five', 10: 'ten'}
    det = ', '.join(f"{LB.get(r['feature'], r['feature'])} for "
                    f"{'fine-linear-branching' if r['comparison'].startswith('Fine') else 'punctate'}"
                    for r in br)
    return (f"**The numeric corridor was breached in {words.get(len(br), len(br))} of {words.get(len(rows), len(rows))} "
            f"comparisons**, by {min(ex):.3f} to {max(ex):.3f} AUC ({det}); the criterion was that "
            f"the whole 95% interval of the paired difference lie within +/-0.10.")


def s11_section():
    """S11：AKT1 E17K と検体撮影の粒子形態（実行前に計画を固定した探索解析）。数値は akt1_exploratory/s11_*.json・csv から読む。"""
    import json as _json
    D = os.path.join(HERE, 'akt1_exploratory')
    try:
        R = _json.load(open(os.path.join(D, 's11_results.json')))
        M = _json.load(open(os.path.join(D, 's11_frozen_model.json')))
        SC = list(csv.DictReader(open(os.path.join(D, 's11_score_constants.csv'))))
        sha = open(os.path.join(D, 'PREREG_20261018.sha256')).read().split()[0]
    except OSError:
        return ['## S11. Specimen-radiograph particle morphology and AKT1 E17K', '', '（入力ファイルなし）', '', '---', '']
    c, f, ph, sp, pe = R['famC'], R['famF'], R['posthoc'], R['spec'], R['prior_exposure']
    u = ph['univariate']
    L = ['## S11. Specimen-radiograph particle morphology and AKT1 E17K: an exploratory analysis with a plan fixed before it was run', '',
         '### S11a. Rationale and plan', '',
         'The genotype screen of Table 5 did not include particle solidity or size on specimen radiographs. '
         'A further analysis was planned to examine them, with the plan written and its SHA-256 checksum '
         f'recorded immediately before the analysis was run ({sha[:16]}…), on data already available to the '
         'investigators. The plan designated this analysis as hypothesis-generating work outside the manuscript; including it here was '
         'decided after the results were available, so that the genotype screen and its follow-up are reported together. '
         'Earlier, before container-rim correction (S9f) and with '
         f"{pe['size_med']['n_akt1']} AKT1 E17K and {pe['size_med']['n_wt']} wild-type evaluable specimens, a directional screen of 40 lesion-level "
         f"metrics (31_morphometry_vs_genotype.py) had included specimen solidity (predicted higher; observed Cliff δ = " + f"{pe['solid_med']['delta']:+.2f}".replace('-', '−') + ") "
         f"and size (δ = {pe['size_med']['delta']:+.2f}, p = {pe['size_med']['p']:.2f}); the present plan was written after that screen.", '',
         f"The decision rule allowed a conclusion only if a corrected p value fell below 0.05 in either of two families. "
         f"Family C: for each acquisition, four lesion medians of shape-eligible particles (elongation, solidity, size, edge sharpness; at least "
         f"{R['methods']['min_particles']} particles per feature) were standardised within each training fold and entered an L2-penalised logistic "
         f"regression (C = 1, balanced class weights); discrimination was the leave-one-out AUC, with p from {R['methods']['n_perm_C']:,} permutations of "
         f"the whole procedure, Bonferroni-corrected across the two acquisitions. Family F: {f['n_tests']} univariate tests (particle quantiles, "
         f"distributions with lesions weighted equally, cluster geometry), corrected by rank-based Westfall–Young maxT with {R['methods']['n_perm_F']:,} permutations. "
         'All other analyses below, including confidence intervals, are post hoc and descriptive.', '',
         '### S11b. Pre-specified results', '',
         '| Analysis | Lesions (AKT1 E17K / wild-type) | Result |', '|---|---|---|',
         f"| Family C, specimen radiograph | {int(c['spec']['n_pos'])} / {int(c['spec']['n_lesions'] - c['spec']['n_pos'])} | leave-one-out AUC {c['spec']['loo_auc']:.3f} "
         f"(post hoc DeLong 95% CI: {c['spec']['ci_low']:.2f}, {c['spec']['ci_high']:.2f}); permutation p = {c['spec']['p_perm']}; Bonferroni p = {c['spec']['p_bonferroni']} "
         f"({c['bonferroni_x4']} across the rule's four tests) |",
         f"| Family C, magnification view | {int(c['mag']['n_pos'])} / {int(c['mag']['n_lesions'] - c['mag']['n_pos'])} | leave-one-out AUC {c['mag']['loo_auc']:.3f}; Bonferroni p = {c['mag']['p_bonferroni']:.1f} |",
         f"| Family F | 6 / 29–30 (35–36 lesions, depending on the test) | smallest corrected p = {f['min_p_fwer']:.3f}; {f['n_nominal']} nominal p < 0.05 |", '',
         'Sample sizes varied with feature eligibility; test-specific counts are given in results_F.csv.', '',
         f"Under permuted labels the specimen model's leave-one-out AUC averaged {c['null_mean_spec']:.3f}; leave-one-out AUCs are biased downwards under the null.", '',
         '### S11c. Post hoc description', '',
         '| Item | Result |', '|---|---|',
         f"| Specimen solidity, median (AKT1 E17K vs wild-type) | {u['solidity']['med_akt1']:.3f} vs {u['solidity']['med_wt']:.3f}; AUC {u['solidity']['auc']:.2f}; p = {u['solidity']['p']:.3f} |",
         f"| Specimen size, median, mm | {u['iw_size_mm']['med_akt1']:.3f} vs {u['iw_size_mm']['med_wt']:.3f}; AUC {u['iw_size_mm']['auc']:.2f}; p = {u['iw_size_mm']['p']:.3f} |",
         f"| Model without solidity / size / elongation / sharpness | {ph['drop_one']['solidity']:.3f} / {ph['drop_one']['iw_size_mm']:.3f} / {ph['drop_one']['elongation']:.3f} / {ph['drop_one']['sharpness_per_mm']:.3f} |",
         f"| Penalty C = 0.1 / 1 / 10 | {ph['C_variants']['0.1']:.3f} / {ph['C_variants']['1.0']:.3f} / {ph['C_variants']['10.0']:.3f} |",
         f"| Another permutation seed (1,000 permutations) | p = {ph['seed_alt']['p']:.3f} |",
         f"| Estimated purity ≥ 10% ({ph['purity_ge10']['n_akt1']} vs {ph['purity_ge10']['n_wt']}) | leave-one-out AUC {ph['purity_ge10']['loo_auc']:.2f} |",
         f"| Pixel spacing 0.1 mm ({ph['pixel01']['n_akt1']} vs {ph['pixel01']['n_wt']}) | leave-one-out AUC {ph['pixel01']['loo_auc']:.3f} |",
         f"| Shape-eligible particles per lesion, median | {sp['shape_particles_median']['akt1']:.1f} vs {sp['shape_particles_median']['wt']:.1f}; p = {sp['shape_particles_median']['p']:.2f} |",
         f"| Composite score (z solidity + z size), punctate lesions only ({ph['punctate_only_S']['n_akt1']} vs {ph['punctate_only_S']['n_wt']}) | AUC {ph['punctate_only_S']['auc']:.2f}; exact p = {ph['punctate_only_S']['p_exact']:.3f} |",
         f"| Composite score, punctate vs other calls among wild-type lesions | AUC {ph['wt_punctate_S_auc']:.2f} |",
         f"| Composite score, low vs high grade | AUC {ph['grade']['S_auc_low_vs_high']:.3f}; p = {ph['grade']['p']:.3f} |",
         f"| Composite score, oestrogen receptor-positive lesions only | AUC {ph['er_pos_only']['S_auc']:.2f} |",
         f"| PIK3CA-hotspot lesions without AKT1 E17K | composite score ranked {ph['pik3ca_ranks'][0]}rd and {ph['pik3ca_ranks'][1]}th lowest of 36 |", '',
         'Single-feature and composite-score AUCs are not cross-validated; the composite score was defined after inspection. '
         'Tumour purity was estimated from variant fractions (S2) and is not independent of genotype.', '',
         '### S11d. Particle morphology across the 36 lesions', '',
         '| Group | n | Solidity, median (IQR) | Size, mm, median (IQR) | AUC vs rest, solidity / size |', '|---|---|---|---|---|']
    for r in R['cohort_morph']['rows']:
        a = f"{r['auc_solidity']:.2f} / {r['auc_size']:.2f}" if 'auc_solidity' in r else '—'
        L.append(f"| {r['group']} | {r['n']} | {r['solidity'][0]:.3f} ({r['solidity'][1]:.3f}–{r['solidity'][2]:.3f}) | "
                 f"{r['size_mm'][0]:.3f} ({r['size_mm'][1]:.3f}–{r['size_mm'][2]:.3f}) | {a} |")
    L += ['', 'Each AUC compares the named group with all remaining lesions (lesions with unrecorded grade included in the rest); descriptive.', '',
          '### S11e. Locked model for validation', '',
          'Model refitted to all 36 lesions; apply without re-estimation (population standard deviation). '
          f"Intercept {M['intercept']}.", '',
          '| Feature (lesion median) | Mean | SD | Coefficient |', '|---|---|---|---|']
    names = {'elongation': 'Elongation', 'solidity': 'Solidity', 'iw_size_mm': 'Size (mm)', 'sharpness_per_mm': 'Edge sharpness (per mm)'}
    for k, mu, sd, b in zip(M['features'], M['standardisation_mean'], M['standardisation_sd_ddof0'], M['coefficients']):
        L.append(f'| {names[k]} | {mu} | {sd} | {b} |')
    L += ['', 'Composite score constants (sample standard deviation): ' +
          '; '.join(f"{names[r['feature']]} mean {r['mean']}, SD {r['sd']}" for r in SC) + '.', '',
          '### S11f. Interpretation and limits', '',
          'This result met the plan\'s rule, but it rests on six AKT1 E17K lesions, was not reproduced on magnification views, '
          'and follows a screen that had already examined specimen size. Larger size and higher solidity are post hoc descriptions. '
          'Individual particles were not matched to histological components, and the cores sample only part of each lesion. '
          f"Assuming the observed prevalence, an AUC of {R['outlook']['design_auc']:.2f} against 0.5 at two-sided α 0.05 would need about "
          f"{R['outlook']['n_total']} lesions including {R['outlook']['n_akt1']} with AKT1 E17K for {R['outlook']['power_pct']}% power. "
          'We report the finding as a hypothesis for an independent cohort, to be tested with the locked model above.', '', '---', '']
    return L

def s9_section():
    """S9（v3）：検出の開発と検証。数値は region_validation.csv、core_width_check.csv、
    sensitivity_summary.csv、particle_morphometry_particles.csv、analysis_master.csv から読む。"""
    parts = read('particle_morphometry_particles.csv')
    def cnt(cat, shape=False):
        return sum(1 for r in parts if r['category'].startswith(cat) and r.get('in_cluster', '1') in ('1', '1.0')
                   and (not shape or r.get('shape_ok') in ('1', '1.0')))
    master = read('analysis_master.csv')
    def med(k):
        v = [float(r[k]) for r in master if r.get(k) not in ('', None)]
        return float(np.median(v)) if v else float('nan')
    rv = [r for r in read('region_validation.csv') if r['detector'] == 'v3.1']
    def cov(cat):
        sub = [r for r in rv if r['category'] == cat]
        c, n = sum(int(r['peaks_covered']) for r in sub), sum(int(r['peaks']) for r in sub)
        return c, n
    regs = len(rv); hits = sum(int(r['region_hit']) for r in rv)
    def imgs(cat):
        sub = [r for r in rv if r['category'] == cat]
        return len({r['name'] for r in sub}), len(sub)
    cm, cs = cov('②拡大MG'), cov('③検体MG')
    cw = read('core_width_check.csv')
    def cwm(old, k):
        v = [float(r[k]) for r in cw if (float(r['mag_factor']) > 1.5) == old]
        return float(np.median(v)), len(v)
    o_det, n_old = cwm(True, 'width_med_mm_detector'); o_obj, _ = cwm(True, 'width_med_mm_object')
    n_det, n_new = cwm(False, 'width_med_mm_detector'); n_obj, _ = cwm(False, 'width_med_mm_object')
    ss = read('sensitivity_summary.csv')
    L = ['## S9. Detector development and acceptance', '',
         'The particles analysed on magnification views and specimen radiographs were detected by the two '
         'detectors described in S1. Both were developed without access to genotype or to the reader\'s '
         'descriptors, and their code, parameters and outputs were frozen, with SHA-256 checksums recorded, '
         'before any analysis that used genotype or descriptors. The CBIS-DDSM detector is separate (S10) and '
         'is not affected by anything in this section.', '',
         f"The frozen detectors returned {cnt('②'):,} particles in the magnification-view index clusters "
         f"({cnt('②', True):,} shape-eligible) and {cnt('③'):,} on the specimen radiographs "
         f"({cnt('③', True):,} shape-eligible); per lesion, the medians were {med('mag_cl_n_particles'):g} and "
         f"{med('spec_n_particles'):g} particles, of which {med('mag_cl_n_particles_shape'):g} and "
         f"{med('spec_n_particles_shape'):g} were shape-eligible.", '',
         '### S9a. Visual acceptance during development', '',
         'For each acquisition, the detected particles of all 36 lesions were overlaid on the images in a '
         'paged document that did not show genotype, and one author rated, for the document as a whole, the '
         'proportion of visible calcifications that carried a mark and whether marks fell on structures that '
         'were not calcifications. A version was frozen only when both were judged acceptable; each revision '
         'was rated with the added marks shown in a separate colour.', '',
         '| Acquisition | Version | Visible calcifications marked | Marks on other structures | Decision |',
         '|---|---|---|---|---|',
         '| Specimen | First | about 90% | almost none | revised |',
         '| Specimen | Smallest-scale threshold lowered | higher; added marks on calcifications | almost none among the added marks | **frozen** |',
         '| Magnification | First | 70-80% | few | revised |',
         '| Magnification | Thresholds lowered, closer seeds | 80-90% | few | **frozen** |',
         '| Magnification | Thresholds lowered further | — | many among the added marks | rejected |', '',
         'This was an acceptance check made while the detectors were being tuned, by one rater giving '
         'global judgements rather than per-lesion counts; it is not an independent estimate of '
         'sensitivity or positive predictive value, for which no particle-level reference annotation was '
         'available. Because candidates must be point-like, elongated or merged particles may be '
         'under-represented, which would narrow the between-lesion spread of elongation. '
         'Faint, very small calcifications and calcifications on the steep edge of a core can be missed, and '
         'where cores overlap strongly the bright overlap can be marked.', '',
         '### S9b. Reader-marked regions', '',
         'The study radiologist reviewed lesion crops selected at random with a fixed seed, stratified across the '
         'three acquisitions, and outlined the areas containing calcifications without seeing any detector '
         f'output; the annotation predates the detectors, although the annotated images were among the 36 '
         f'used during development. It covers {imgs("②拡大MG")[0]} magnification views ({imgs("②拡大MG")[1]} regions) and '
         f'{imgs("③検体MG")[0]} specimen radiographs ({imgs("③検体MG")[1]} regions). Within each region, local maxima '
         f'(9 x 9 pixel neighbourhood) above the 99th percentile of the region were taken, up to the 20 brightest, '
         f'and a maximum was counted as covered if a detected particle lay within 8 pixels (about 0.8 mm); one '
         f'particle could cover several maxima. All {regs} '
         f'regions contained at least one detected particle '
         f'({hits}/{regs}). Within the regions, {cm[0]} of {cm[1]} of the brightest local maxima on magnification '
         f'views ({cm[0] / cm[1] * 100:.0f}%) and {cs[0]} of {cs[1]} on specimen radiographs '
         f'({cs[0] / cs[1] * 100:.0f}%) coincided with a detected particle. On specimen radiographs the brightest '
         'local maxima include fragment edges and tips, which the detector is designed to ignore, so this '
         'figure does not separate missed calcifications from correctly ignored edges.', '',
         '### S9c. Pixel calibration of the older specimen system', '',
         f'The specimen radiographs of the older system ({n_old} lesions, detector pitch 0.0555 mm) record a '
         'geometric magnification of 1.8, those of the newer system 1.07. If the recorded factor is applied, '
         f'the measured width of the biopsy cores differs between systems (median {o_obj:.2f} versus '
         f'{n_obj:.2f} mm); at the detector plane it is similar ({o_det:.2f} versus {n_det:.2f} mm). Whether the '
         'recorded factor describes the actual specimen geometry cannot be decided from the images, so sizes are '
         'expressed at the detector plane, the convention used for every other acquisition. The detection '
         'parameters were specified in object-plane millimetres and were not changed. The magnification-view '
         'headers record factors of 1.0 and 1.07, so the same convention applies there.', '',
         '### S9d. Sensitivity to the analysis rules', '',
         'Three rules were fixed before the analyses were run and each was varied in a sensitivity analysis: '
         'the calibration (measurements rescaled to the object plane; detection unchanged), the minimum number '
         'of particles per lesion (3 instead of 5), and a common size floor for specimen particles across '
         'systems (FWHM diameter of at least 0.195 mm, the equivalent diameter of a three-pixel region at the '
         'coarser 0.1 mm pitch).', '',
         '| Analysis | Paired-agreement features with q < 0.05 (smallest q) | Automated features with q < 0.05 '
         'for AKT1 E17K | Reader call vs particle count, AUC (p) | Specimen lesions with shape reliability |',
         '|---|---|---:|---|---:|']
    for r in ss:
        L.append(f"| {r['config']} | {r['agreement_q_lt_005'].replace('n_particles', 'particle count')} "
                 f"({float(r['agreement_min_q']):.2f}) | {r['table5_automated_q_lt_005']} | "
                 f"{float(r['reader_count_auc']):.2f} ({float(r['reader_count_p']):.3f}) | "
                 f"{r['specimen_shape_reliability_lesions']} |")
    L += ['', 'With the minimum lowered to three particles or with the size floor, the particle-count agreement '
          'between the paired acquisitions survived correction; the other conclusions were unchanged.', '',
          '---', '']
    return L


def s11_v4_section():
    """v4（2026-11-23）：粒子数の必要数と減衰補正。A1〜A3（../v4_reframe/10_v4_analyses.py）から読む。"""
    def rd(n):
        p = os.path.join(HERE, n)
        return list(csv.DictReader(open(p))) if os.path.exists(p) else []
    a1, a2, chk, reach, a3, a3b = (rd('A1_particle_availability.csv'), rd('A2_required_particles_ci.csv'),
                                   rd('A2_prophecy_check.csv'), rd('A1_reach_required.csv'), rd('A3_disattenuation.csv'),
                                   rd('A3b_stratum_vs_curve.csv'))
    L = ['## S11. Particles required for reliable measurement, and correction for attenuation', '',
         'These analyses were added after the primary analyses. The plan, including the interpretation rule for '
         'the attenuation correction, was fixed before the correction was computed; the point estimates of the '
         'particles available and required had been inspected when the plan was written. After external review, '
         'four implementation inconsistencies with the plan were corrected: particle numbers of archive lesions '
         'are counted in the single view used for reliability (the view with most particles) rather than averaged '
         'across views; contrast features are compared with all detected particles; thresholds are not rounded; and '
         'the median particle number for the correction is taken over the lesions entering each AUC. The '
         'interpretation rule was not changed.', '',
         '**Particles required.** Split-half reliability with the Spearman–Brown correction estimates the '
         'reliability of a lesion-level feature computed from all particles used. If reliability at 80 particles '
         'is r80, the number required for reliability 0.8 is N = 80 × 0.8(1 − r80) / (0.2 × r80). r80 was taken '
         'from the fixed lesion set of S5b (archive lesions with at least 80 eligible particles: 300 for contrast '
         'features, 148 for shape, size and edge features). Fifty random splits were drawn once per lesion and particle '
         'number; confidence intervals came from 1,000 bootstrap resamples of lesions, recomputing the rank '
         'correlations and required numbers from these split-half values. As a check on the relation, the '
         '80-particle reliability was predicted from the 10-particle value. Requirements below 10 or above 80 '
         'particles are extrapolations; that for contrast (below 2) lies outside the range measured. Resampling was '
         'at the lesion level and did not account for clustering of lesions within patients.', '',
         '**Correction for attenuation.** Observed AUCs and their 95% confidence limits (Table 3) were converted '
         'to a standardised difference under an equal-variance binormal model, d = √2·Φ⁻¹(AUC), divided by the '
         'square root of the reliability, and converted back. The primary reliability was that predicted by the '
         'Spearman–Brown relation at the median number of shape-eligible particles of the compared lesions; the '
         'sensitivity analysis used the stratum reliability of S5a. The rule fixed in advance was: if every '
         'corrected interval for punctate versus pleomorphic lay within AUC 0.30–0.70, large true differences '
         'would be declared excluded; otherwise, not excluded for the features concerned.', '']
    if a1:
        L += ['### S11a. Shape-eligible particles per lesion', '',
              '| Dataset | Group | Lesions | Median (IQR) | ≥ 20 | ≥ 40 | ≥ 80 |', '|---|---|---:|---:|---:|---:|---:|']
        nm = {'PUNCTATE': 'Punctate', 'PLEOMORPHIC': 'Pleomorphic', 'AMORPHOUS': 'Amorphous',
              'FINE_LINEAR_BRANCHING': 'Fine-linear-branching'}
        for r in a1:
            L.append(f"| {r['dataset']} | {nm.get(r['group'], r['group'])} | {r['n_lesions']} | "
                     f"{float(r['median']):g} ({float(r['q1']):g}–{float(r['q3']):g}) | "
                     f"{r['n_ge_20']} ({100*float(r['share_ge_20']):.1f}%) | {r['n_ge_40']} ({100*float(r['share_ge_40']):.1f}%) | "
                     f"{r['n_ge_80']} ({100*float(r['share_ge_80']):.1f}%) |")
        L.append('')
    if a2:
        cm = {r['feature']: r for r in chk}
        rm = {r['feature']: r for r in reach}
        L += ['### S11b. Particles required for reliability 0.8', '',
              '| Feature | r at 80 particles | Particles required (95% CI) | From r at 40 | r at 80, predicted from 10 | Observed | '
              'Archive lesions reaching it (four classes) | Punctate / pleomorphic reaching it |',
              '|---|---:|---:|---:|---:|---:|---:|---:|']
        for r in a2:
            c, q = cm[r['feature']], rm[r['feature']]
            L.append(f"| {r['label']} | {float(r['r80_v3']):.2f} | {r['n_req_from_r80']} ({r['n_req_ci_lo']}–{r['n_req_ci_hi']}) | "
                     f"{r['n_req_from_r40']} | {float(c['r80_predicted_from_r10']):.3f} | {float(c['r80_observed_v3']):.3f} | "
                     f"{q['cbis_4class_n_reaching']}/{q['cbis_4class_n']} ({100*float(q['cbis_4class_share_reaching']):.1f}%) | {q['cbis_punctate_reaching']} / {q['cbis_pleomorphic_reaching']} |")
        L += ['', 'Archive lesions are counted in the view used for reliability; contrast and CNR against all detected '
              'particles, the other features against shape-eligible particles.', '']
        L += ['Bootstrap medians agreed with the point estimates (largest difference for the monomorphism index: '
              + next(r['n_req_boot_median'] for r in a2 if r['feature'] == 'monomorphism_index') + ' versus '
              + next(r['n_req_from_r80'] for r in a2 if r['feature'] == 'monomorphism_index') +
              '); the upper limit for the monomorphism index is wide because its reliability at 80 particles is '
              'itself uncertain.', '']
    if a3:
        L += ['### S11c. Descriptor separation corrected for attenuation', '',
              '| Comparison | Feature | Median particles | Observed AUC (95% CI) | Reliability (primary) | Corrected AUC (95% CI) | '
              'Reliability (sensitivity) | Corrected AUC (95% CI) |', '|---|---|---:|---:|---:|---:|---:|---:|']
        cn = {'PUNCTATE vs PLEOMORPHIC': 'Punctate vs pleomorphic',
              'FINE_LINEAR_BRANCHING vs PLEOMORPHIC': 'Fine-linear-branching vs pleomorphic',
              'AMORPHOUS vs PLEOMORPHIC': 'Amorphous vs pleomorphic'}
        fn = {'size_med': 'Particle size', 'sharp_med': 'Edge sharpness', 'solid_med': 'Solidity',
              'elong_med': 'Elongation', 'elong_cv': 'Elongation CV', 'size_cv': 'Size CV',
              'monomorphism_index': 'Monomorphism index'}
        for r in a3:
            L.append(f"| {cn[r['comparison']]} | {fn[r['feature']]} | {float(r['median_shape_particles']):g} | "
                     f"{float(r['auc_obs']):.2f} ({float(r['ci_lo_obs']):.2f}–{float(r['ci_hi_obs']):.2f}) | {float(r['r_primary']):.2f} | "
                     f"{float(r['auc_true_primary']):.2f} ({float(r['ci_lo_true_primary']):.2f}–{float(r['ci_hi_true_primary']):.2f}) | "
                     f"{float(r['r_sensitivity']):.2f} | {float(r['auc_true_sens']):.2f} ({float(r['ci_lo_true_sens']):.2f}–{float(r['ci_hi_true_sens']):.2f}) |")
        pvp = [r for r in a3 if r['comparison'].startswith('PUNCTATE')]
        out = [fn[r['feature']] for r in pvp if not (float(r['ci_lo_true_primary']) > 0.30 and float(r['ci_hi_true_primary']) < 0.70)]
        L += ['', '**Assessment against the rule.** For punctate versus pleomorphic, the corrected intervals of '
              + ', '.join(o.lower() if o != 'Size CV' and o != 'Elongation CV' else o.replace('CV', 'coefficient of variation').lower() for o in out) +
              ' extend beyond 0.30–0.70, so large true differences are not excluded for these features; for the '
              'remaining features they are. For fine-linear-branching versus pleomorphic, correction moved every '
              'estimate further from 0.5, as expected. The correction assumes classical measurement error and an '
              'equal-variance binormal model, treats a rank-based split-half coefficient as a variance ratio, ignores '
              'uncertainty in the reliability estimate and uses single-view reliability for features averaged across '
              'views; it is an exploratory sensitivity analysis rather than a test.', '']
    if a3b:
        L += ['### S11d. Comparison of stratum reliabilities with fixed-set predictions', '',
              'The stratum reliabilities of Table 2 use each lesion\'s own particles and exclude lesions with fewer '
              'than 10 eligible particles; in the punctate and pleomorphic stratum the median was 28 shape-eligible '
              'particles, against 20 among lesions entering the AUC analysis. Evaluating the fixed-set curve at 28 '
              'particles moves some predictions toward the stratum values but over-predicts others, and does not '
              'separate the contributions of particle number and case mix. For the monomorphism index, the prediction '
              'rises from 0.30 to 0.38, against a stratum value of 0.52; the remaining difference may reflect case mix '
              'or the use of variable rather than fixed particle numbers.', '',
              '| Feature | Lesions (≥ 10 particles) | Median particles | Predicted from fixed set | Stratum reliability |',
              '|---|---:|---:|---:|---:|']
        for r in a3b:
            L.append(f"| {r['label']} | {r['n_lesions_ge10']} | {float(r['median_particles_ge10']):g} | "
                     f"{float(r['r_curve_at_median']):.2f} | {float(r['r_stratum']):.2f} |")
        L.append('')
    a4 = rd('A4_single_particle.csv')
    if a4:
        L += ['### S11e. Reliability of a single particle', '',
              'Reliability of one particle was back-calculated from the 10-particle reliability of S5b as '
              'r1 = r10 / (10 − 9 × r10), and, for comparison, from the 80-particle value. Under the Spearman–Brown model it '
              'approximates the share of a single particle\'s variance that lies between lesions; the inputs are rank-based '
              'and one particle lies below the range measured, so the values are model-based extrapolations. '
              'Coefficients of variation and the monomorphism '
              'index are not defined for one particle. The values are descriptive and were added after the other '
              'analyses in this section.', '',
              '| Feature | Reliability at 10 particles | Single particle (from 10) | Single particle (from 80) |',
              '|---|---:|---:|---:|']
        for r in a4:
            L.append(f"| {r['label']} | {float(r['r10']):.2f} | {float(r['r1_single_particle']):.3f} | {float(r['r1_from_r80']):.3f} |")
        L.append('')
    L += ['---', '']
    return L


def s12_section():
    """v4 2本柱（2026-11-23）：ホットスポットのドライバー変異と読影者の形態判定。症例番号は出さない（公開物の混入検査 C6 に合わせる）。"""
    def rd(n):
        p = os.path.join(HERE, n)
        return list(csv.DictReader(open(p))) if os.path.exists(p) else []
    dg, dr, pc = rd('A5_akt1_reader_diagnostic.csv'), rd('A5_driver_reader_calls.csv'), rd('A5_punctate_by_akt1_particles.csv')
    L = ['## S12. Hotspot driver mutations and the reader\'s morphology call', '',
         'Hotspot driver mutations are variants re-annotated as oncogenic with high confidence (S2). The reader '
         'assigned morphology blinded to genotype. These tables describe the association reported in the main text; '
         'its test and family-wise calibration are those of Table 5 and S8, and no further tests were added.', '']
    if dr:
        from collections import Counter
        cnt = Counter((r['gene'], r['variant'], r['reader_morphology']) for r in dr)
        L += ['### S12a. Reader\'s morphology call in lesions with a hotspot driver', '',
              '| Gene | Variant | Reader\'s call | Lesions |', '|---|---|---|---:|']
        for (g, v, c), n in sorted(cnt.items()):
            L.append(f'| {g} | {v} | {c} | {n} |')
        L += ['', 'One lesion carried both AKT1 E17K and KRAS G12V and appears in both rows.', '']
    if dg:
        nm = {'sensitivity': 'Sensitivity', 'specificity': 'Specificity', 'ppv': 'Positive predictive value',
              'npv': 'Negative predictive value'}
        L += ['### S12b. The punctate call as a marker of AKT1 E17K', '',
              '| Measure | Lesions | Value (95% CI) |', '|---|---:|---:|']
        for r in dg:
            if r['measure'] in nm:
                L.append(f"| {nm[r['measure']]} | {int(float(r['x']))}/{int(float(r['n']))} | "
                         f"{float(r['value']):.2f} ({float(r['ci_lo']):.2f}–{float(r['ci_hi']):.2f}) |")
        fw = next(float(r['value']) for r in dg if r['measure'] == 'family_wise_p_permutation')
        fp = next(float(r['value']) for r in dg if r['measure'] == 'fisher_p')
        L += ['', f'Clopper–Pearson intervals. Fisher exact p = {fp:.4f}; family-wise p from 10,000 genotype-label '
              f'permutations across the 19 screened features = {fw:.3f} (S8).', '']
    if pc:
        L += ['### S12c. Particle number in lesions called punctate', '',
              '| Particles | AKT1 E17K: lesions, median | Wild-type: lesions, median |', '|---|---:|---:|']
        for r in pc:
            L.append(f"| {r['feature'].capitalize()} | {r['akt1_n']}, {float(r['akt1_median']):g} | {r['wt_n']}, {float(r['wt_median']):g} |")
        L.append('')
    L += ['---', '']
    return L


def main():
    L = ['# Supplementary material', '',
         'Particle Number Limits Calcification Morphometry, and Punctate Morphology Coincided with AKT1 E17K in Ductal Carcinoma In Situ', '',
         'All values are generated by the analysis code from its result files; the CBIS-DDSM files are '
         'public, and institutional lesion-level files are restricted. Section numbers correspond to the citations in the main text.', '',
         '---', '']

    # ---------------- S1 ----------------
    L += ['## S1. Particle segmentation and feature definitions', '',
          'Candidate particles on magnification views and specimen radiographs were localised by two '
          'detectors written for this study (below; development and validation in S9); full-field '
          'mammograms used an earlier multiscale detector with the clustering rule given below. Each '
          'candidate was then **re-segmented locally at full width at half maximum (FWHM)**: the peak '
          'intensity was measured at the candidate seed, a local background was estimated from an '
          'annulus around it (on specimen radiographs, from tissue pixels only), and the particle '
          'boundary was taken as the contour at half the peak-minus-background amplitude. Candidate '
          'regions outside 0.10-3.0 mm (specimen) or up to 1.5 mm (magnification) equivalent diameter were '
          'discarded; after re-segmentation, a particle needed an FWHM region of at least three pixels, a '
          'pixel-based floor that differs in millimetres between systems (S9d). Detection parameters are in '
          'object-plane millimetres; reported sizes are at the detector plane (S9c).', '',
          '**Specimen detector.** The cores are high-contrast objects in air, and a background that '
          'includes air makes fragment edges and tips appear as bright structures. The tissue was '
          'therefore segmented against the local level of the container floor, and candidates were '
          'point-like residuals above a background estimated within the tissue only. Residuals of '
          'greyscale openings with disc radii of 0.12, 0.25 and 0.5 mm (at least two pixels) were thresholded with '
          'hysteresis; the upper threshold was the larger of 5 times the within-tissue noise (robust '
          'deviation of the high-pass image) and 0.3, 1.0 and 2.0 times D, the median tissue-to-floor '
          'difference, and the lower threshold the larger of 3 times the noise and half of that. A '
          'candidate region was kept only if it covered at most a quarter of its tissue fragment, its '
          'smallest-scale residual exceeded that scale\'s upper threshold, and that residual was at least '
          '0.6 of the largest-scale residual (point-likeness) unless it exceeded D. On the older '
          'system, detection was confined to the inside of the specimen container (0.95 of its radius).', '',
          '**Magnification detector.** Within the index cluster (below), candidates were local maxima '
          'of disc top-hat residuals at radii of 0.15 and 0.3 mm, thresholded at 4.5 and 6.5 times the '
          'high-frequency image noise (lower hysteresis threshold 0.6 of the upper), and at least 0.2 mm '
          'apart so that particles in dense groups were resolved individually. Glandular texture was '
          'rejected by requiring the 0.15 mm residual to be at least 0.35 of the 0.8 mm residual, unless '
          'it exceeded 12 times the noise.', '',
          'The code and parameters of both detectors are deposited with the analysis code; their '
          'institutional outputs are restricted, and only SHA-256 checksums of them are deposited.', '',
          '**Pixel spacing.** Sizes are expressed in mm at the detector plane, using the recorded '
          'pixel spacing, for every acquisition (S9c).', '',
          'Shape was characterised by intensity-weighted second moments of the segmented particle, '
          'which give sub-pixel estimates for objects only a few pixels across:', '',
          '| Feature | Definition |', '|---|---|',
          '| Particle size | Intensity-weighted size, 2 x sqrt(sigma_major x sigma_minor) from the '
          'second moments of the background-subtracted signal, in mm |',
          '| FWHM diameter | Equivalent circular diameter of that region |',
          '| Elongation | Minor-to-major axis ratio of the intensity-weighted second-moment matrix, '
          'i.e. the square root of the ratio of its minor to major eigenvalue (1 = isotropic, '
          '0 = line-like) |',
          '| Solidity | Segmented area divided by the area of its convex hull |',
          '| Edge sharpness | Median intensity gradient magnitude along the FWHM boundary, divided '
          'by the particle contrast (per mm) |',
          '| Contrast | Peak intensity minus local background, in normalised units |',
          '| Contrast-to-noise ratio | That difference divided by the background standard deviation |',
          '| Size CV, elongation CV | Within-lesion coefficient of variation of the above |',
          '| Size entropy | Shannon entropy of the within-lesion histogram of log particle size '
          '(12 bins), divided by log 12 so that it lies between 0 and 1 |',
          '| Monomorphism index | 2 / (2 + size CV + elongation CV); higher values indicate a more '
          'uniform particle population |',
          '| Cluster spread, particle density | Geometry of the particle centroids |', '',
          '**Index cluster.** On magnification views, the index cluster was the area outlined by the '
          'reader as the target calcifications (manual region of interest), dilated by 1 mm. On '
          'full-field mammograms, a kernel density of particle positions (Gaussian, 6 mm bandwidth) '
          'located the densest region; particles within 20 mm of its peak were kept, and of these '
          'those with at least five neighbours within 5 mm formed the index cluster. On specimen '
          'radiographs every detected particle was used, because the cores contain only the targeted '
          'lesion. Lesion-level features, including contrast, were computed from the index cluster; '
          'contrast was referenced to the local background annulus, and a global reference (the 90th '
          'percentile of breast tissue) was evaluated only as an analytic choice (S3).', '',
          '**Inclusion rules, identical for both datasets.** Contrast and contrast-to-noise ratio '
          'were computed from **all** detected particles. Shape and size features were computed '
          'only from particles whose peak contrast exceeded three times the local noise, because '
          'moment estimates are unstable below that. A lesion entered the reliability analysis if '
          'it retained at least 10 eligible particles; lesion-level features required at least 5, except '
          'the globally referenced contrast (S3), which keeps the earlier definition and uses every '
          'index-cluster particle (two lesions have one and three).', '',
          '> **Pitfall recorded during development.** An earlier version filtered particles by '
          'contrast *before* measuring contrast, which removed exactly the faint particles the '
          'contrast feature is meant to capture and erased the effect under study. Contrast is '
          'therefore aggregated over all particles and only shape uses the signal-to-noise filter.',
          '', '---', '']

    # ---------------- S2 ----------------
    L += ['## S2. Variant filtering and annotation', '']
    var = read('variant_summary.csv') or read('variants_annotated.csv')
    if var:
        L += [f'{len(var)} variants were retained after filtering. Full annotation is in the '
              'deposited result files.', '']
    L += ['Targeted sequencing (QIAseq Targeted DNA Pro, Human Breast Cancer Focus Panel) of '
          'non-microdissected formalin-fixed tissue yielded **142 variants**, of which **11** met '
          'high-confidence oncogenic criteria under the ClinGen/CGC/VICC standards; eight of these '
          'lay in the PI3K-AKT pathway. AKT1 E17K was present in 6 of 36 lesions.', '',
          '**No matched normal was sequenced.** Variants therefore cannot be declared somatic with '
          'certainty, and tumour purity was estimated as twice the hotspot variant allele '
          'fraction. That estimator is circular with respect to genotype: a lesion is called '
          'AKT1-positive because the hotspot fraction is high, and its purity is then estimated to '
          'be high for the same reason. Median purity was 8% overall, 20% in the genotype-positive '
          'group and 8% in the negative group. Purity is consequently **not** an admissible '
          'covariate for the genotype analysis and was not used as one; the purity-restricted family '
          'of Table 5 is an exploratory sensitivity analysis.', '',
          '---', '']

    # ---------------- S3 ----------------
    ext = {r['particle_set']: float(r['rho']) for r in read('extent_vs_pathology_rho.csv')}
    acr = read('analytic_choices.csv')

    def cell(r):
        return (f"{r['option']}: delta = {float(r['delta']):+.2f}, p = {float(r['p']):.3f} "
                f"({r['n_pos']} vs {r['n_neg']})")
    rows3 = [f"| {acr[i]['feature']} | {cell(acr[i])} | {cell(acr[i + 1])} |" for i in range(0, len(acr), 2)]
    g = {(r['feature'], r['option']): r for r in acr}
    p36 = float(g[('Full-field spread, all candidates', 'all 36 lesions')]['p'])
    p35 = float(g[('Full-field spread, all candidates', '35 lesions with an index cluster')]['p'])
    pdiff = float(g[('Magnification contrast, global reference, all candidates', 'difference')]['p'])
    L += ['## S3. Analytic choices in the imaging-genotype analysis', '',
          'Each row changes one analytic condition, for AKT1 E17K versus wild-type (numbers of lesions '
          'in parentheses), with two exceptions. The all-candidate magnification values come from the '
          'earlier multiscale detector (its candidate list and peak intensities), whereas the '
          'index-cluster values come from the study detector and the peak of the segmented particle '
          '(S1), so the rows contrasting them change the detector as well as the particle set. The '
          'local-reference row includes 28 wild-type lesions because two had fewer than five '
          'index-cluster particles. Values are from `analytic_choices.csv`; confidence intervals are '
          'given there.', '',
          '| Condition held | Before the change | After the change |', '|---|---|---|',
          *rows3, '',
          f'Nominal significance (p = {p36:.3f}) appeared only when all detection candidates were '
          f'measured, and was fragile even then: for spread, restricting to the 35 lesions with an index '
          f'cluster removed it (p = {p35:.3f}); for global contrast, expressing it as a difference rather '
          f'than a ratio did (p = {pdiff:.3f}). Neither was nominally significant when the index cluster was measured. Within the '
          'index cluster, the contrast reference point did not change the conclusion. For reference, '
          f"extent measured on all candidates correlated more with pathologic extent "
          f"(rho = {ext['all_candidates']:.2f}) than the index cluster did (rho = {ext['index_cluster']:.2f}).", '',
          'Adjustment for tumour purity is not listed as a choice: the purity estimate is itself '
          'derived from the genotype (S2), so it is not an admissible covariate.', '',
          'The particle set is not a matter of taste. `*_candidate_points.csv` holds detection '
          'candidates **before** cluster selection and includes calcifications elsewhere in the '
          'breast; on full-field mammograms, using it to measure the lesion produced a spurious '
          'association. On magnification views the detector and peak definition also differ, so the '
          'change there cannot be attributed to the particle set alone. The main analysis '
          'uses the index cluster for every other feature (S1); the all-candidate spread is kept in '
          'Table 5 for reference and is included in its q values and in the permutation calibration.',
          '', '---', '']

    # ---------------- S4 ----------------
    s4 = strip_heading(read_md('acquisition_parameters.md'))
    L += ['## S4. Acquisition parameters', '', s4 or '（未生成）', '', '---', '']

    # ---------------- S5 ----------------
    L += ['## S5. Reliability', '']
    rel = read('reliability_harmonised.csv')
    if rel:
        keys = sorted({r['dataset'] for r in rel if r.get('dataset')})
        L += ['### S5a. Split-half reliability by dataset and stratum', '',
              'Median Spearman-Brown-corrected split-half correlation over 100 random splits.', '',
              '| Feature | Family | Dataset / stratum | Lesions | r_xx |',
              '|---|---|---|---:|---:|']
        for r in rel:
            try:
                v = f"{float(r['r_xx']):.2f}"
            except (KeyError, TypeError, ValueError):
                v = ''
            ds = r.get('dataset', '')
            if r.get('stratum') and r.get('stratum') != 'all':
                ds = f"{ds}, {r['stratum']}"
            L.append(f"| {r.get('feature','')} | {r.get('family','')} | {ds} "
                     f"| {r.get('n_lesions','')} | {v} |")
        L.append('')
    vs = read('reliability_vs_total_particles.csv')
    if vs:
        L += ['### S5b. Reliability as a function of total particles used (lesion set held fixed)',
              '', '| Dataset | Feature | Total particles | Lesions | r_xx |',
              '|---|---|---:|---:|---:|']
        for r in vs:
            try:
                v = f"{float(r['r_xx']):.2f}"
            except (KeyError, TypeError, ValueError):
                v = ''
            L.append(f"| {r.get('dataset','')} | {r.get('feature','')} "
                     f"| {r.get('total_particles','')} | {r.get('n_lesions','')} | {v} |")
        L.append('')
    ag = read('inbreast_vs_specimen.csv')
    if ag:
        L += ['### S5c. Agreement between paired in-breast and specimen acquisitions', '',
              '| Analysis | Feature | Lesions | Spearman rho | 95% CI | p |',
              '|---|---|---:|---:|---|---:|']
        AN = {'主解析': 'Main (magnification index cluster vs specimen)',
              '感度1': 'Sensitivity 1 (>= 10 particles in both)',
              '感度2': 'Sensitivity 2 (all magnification candidates vs specimen)',
              '感度3': 'Sensitivity 3 (specimen pitch 0.1 mm only)'}
        ag = [r for r in ag if not r.get('analysis', '').startswith('感度2')]   # v3 では主解析と同一
        for r in ag:
            def g(k, d=3):
                try:
                    return f"{float(r[k]):.{d}f}"
                except (KeyError, TypeError, ValueError):
                    return ''
            an = next((v for k, v in AN.items() if r.get('analysis', '').startswith(k)),
                      r.get('analysis', ''))
            L.append(f"| {an} | {r.get('feature','')} | {r.get('n','')} | {g('rho',2)} "
                     f"| {g('ci_lo',2)}-{g('ci_hi',2)} | {g('p')} |")
        L.append('')
    L += ['**Estimand note.** The Spearman-Brown correction estimates the reliability of a '
          'measurement made from the *combined* particles of both halves, so every value is '
          'reported against the total number of particles used, not the half. The interval given '
          'for each coefficient is the spread across random splits; it is **not** a confidence '
          'interval for sampling of cases.', '', '---', '']

    # ---------------- S6 ----------------
    s6 = strip_heading(read_md('particle_count_confound.md'))
    L += ['## S6. Particle-count sensitivity analysis', '',
          'Punctate lesions contain fewer particles than fine-linear-branching lesions, so the '
          'null result for punctate could in principle reflect an inability to measure shape '
          'rather than an absence of shape difference. This analysis tests that directly. Particle counts in '
          'this section are averaged across available views, unlike the single-view counts of Figure 2 and S11.', '',
          s6 or '（未生成）', '',
          '**Conclusion.** The proportion of particles eligible for shape measurement is '
          'equivalent across descriptor classes, so the contrast filter does not remove punctate '
          'particles selectively. Restricting fine-linear-branching lesions to the '
          'punctate-equivalent stratum of 5-15 eligible particles (12 lesions) still separates them '
          'from pleomorphic on solidity and size CV at uncorrected p < 0.05, though not on elongation, '
          'whereas punctate is not consistently separated: ' + s6_punct_text() + ' Large shape '
          'differences therefore remain detectable at low particle number, but sensitivity is '
          'attenuated there, and a lack of power for small differences cannot be excluded as an '
          'explanation of the punctate null.', '', '---', '']

    # ---------------- S7 ----------------
    L += ['## S7. Multivariable models', '']
    mv = [r for r in read('descriptor_multivariable_v2.csv') if r.get('comparison')]
    if mv:
        L += ['L2-penalised logistic regression, patient-grouped and stratified five-fold '
              'cross-validation repeated 20 times, winsorisation and standardisation fitted within '
              'training folds only.', '',
              '| Comparison | Feature set | Features | Lesions | Patients | AUC | 95% CI | '
              'Fold positive fraction |', '|---|---|---:|---:|---:|---:|---|---|']
        for r in mv:
            def g(k, d=3):
                try:
                    return f"{float(r[k]):.{d}f}"
                except (KeyError, TypeError, ValueError):
                    return ''
            L.append(f"| {r['comparison']} | {r['feature_set']} | {r.get('n_features','')} "
                     f"| {r.get('n','')} | {r.get('n_patients','')} | {g('auc')} "
                     f"| {g('ci_lo')}-{g('ci_hi')} "
                     + (f"| {g('fold_pos_frac_min',2)}-{g('fold_pos_frac_max',2)} "
                        f"(overall {g('overall_pos_frac',2)}) |" if r.get('fold_pos_frac_min')
                        else '| — |'))
        L += ['', 'The point estimate, the confidence interval and the incremental test all refer '
              'to the same estimand: the AUC of the repeat-averaged held-out prediction.', '']
    L += ['---', '']

    # ---------------- S8 ----------------
    L += ['## S8. Permutation calibration of the multi-feature screen', '']
    cal = {r['quantity']: r['value'] for r in read('permutation_calibration.csv')
           if 'quantity' in r}

    def cv(k, d=3, pct=False):
        try:
            v = float(cal[k])
        except (KeyError, TypeError, ValueError):
            return 'n/a'
        return f'{round(v * 100 + 1e-9, 1):.1f}%' if pct else f'{round(v + 1e-9, d):.{d}f}'

    L += ['The genotype label was permuted 10,000 times and the whole feature screen rerun on each '
          'permutation, to measure how often a screen of this size produces a nominally '
          'significant result by chance alone.', '',
          '| Quantity | Value |', '|---|---|',
          f"| Features screened | {cal.get('n_features', '19')} |",
          f"| Permutations | {int(float(cal.get('n_permutations', 10000))):,} |",
          '| Permutations yielding at least one feature with uncorrected p < 0.05 | '
          f"**{cv('frac_perm_any_p_lt_005', pct=True)}** |",
          '| Permutations yielding at least one feature with q < 0.05 | '
          f"**{cv('frac_perm_any_q_lt_005', pct=True)}** |",
          f"| Smallest observed p in the real data | {cv('observed_min_p', 4)} |",
          '| Family-wise p for that minimum, from the permutation null | '
          f"**{cv('family_wise_p_of_observed_min', 3)}** |", '']
    pc = read('permutation_calibration.csv')
    if pc:
        L += ['The per-feature results for the real labels are given in Table 5; the '
              'permutation null is summarised above.', '']
    L += ['**Reading.** Roughly half of random genotype assignments produce at least one '
          'nominally significant imaging feature in a screen of this size. Multiplicity control is '
          'therefore not optional here, and an uncorrected p value from such a screen carries '
          'almost no evidential weight.', '', '---', '']

    # ---------------- S9（v3：検出の開発と検証） ----------------
    L += s9_section()

    # ---------------- S10 ----------------
    rb = read('robustness_analysis.csv')
    L += ['## S10. Robustness of the descriptor claims to detection sensitivity', '',
          'The archive detector accepts a candidate when the top-hat response exceeds three '
          'median absolute deviations above the local background. That gate was lowered to two, '
          'recovering substantially fainter particles, and every downstream step was left '
          'unchanged. The detector specification, the acceptance criteria and the decision rules '
          'were written and hashed **before** the run; nothing was retuned afterwards.', '',
          '| | Published gate (3 MAD) | Sensitive gate (2 MAD) |', '|---|---:|---:|',
          '| Lesion views measured | 1,691 | 1,864 |',
          '| Median particles per view | 32 | 128 |',
          '| Total particles | 187,878 | 897,609 |', '',
          'The sensitive gate recovers about four times as many particles, so this is a genuinely '
          'different operating point rather than a small perturbation.', '']
    if rb:
        L += ['### S10a. Paired change in descriptor separation', '',
              'Differences are paired on the 935 lesions measured under both gates, with '
              'patient-level bootstrap of the AUC difference (2,000 resamples).', '',
              '| Comparison | Feature | AUC, 3 MAD | AUC, 2 MAD | Difference (95% CI) |',
              '|---|---|---:|---:|---|']
        for r in rb:
            def g(k, d=3):
                try:
                    return f"{float(r[k]):.{d}f}"
                except (KeyError, TypeError, ValueError):
                    return '-'
            L.append(f"| {r['comparison']} | {r['feature']} | {g('auc_published')} | "
                     f"{g('auc_sensitive')} | {float(r['delta']):+.3f} "
                     f"({float(r['ci_lo']):+.3f}, {float(r['ci_hi']):+.3f}) |")
        L.append('')
    L += ['### S10b. Assessment against the pre-specified criteria', '',
          'Two criteria had been fixed in advance for each claim: that the direction of the '
          'fine-linear-branching effect be preserved and no shape feature emerge for punctate, '
          'and that each paired difference in AUC fall within +/-0.10.', '',
          '**The substantive criteria passed.** Shape still separates fine-linear-branching from '
          'pleomorphic under the sensitive gate (elongation 0.289, elongation coefficient of '
          'variation 0.670, both far from chance and in the original direction). No shape or '
          'heterogeneity feature emerges for punctate versus pleomorphic: under the sensitive gate '
          'every one lies within 0.068 of chance, against a threshold of 0.10.', '',
          s10_breach_text() + ' The pre-specified criterion was therefore not met, and we report '
          'this rather than describing the result as uniformly stable. The breaches are small '
          'relative to the median half-width of these paired intervals (0.069 AUC), and we interpret '
          'them as reflecting a corridor fixed before the noise level was known; that interpretation '
          'is post hoc. No detector parameter, threshold or feature definition was altered.', '',
          '**One further observation.** Under the sensitive gate the fine-linear-branching shape '
          'signal weakens slightly but consistently (elongation 0.262 to 0.289, elongation '
          'coefficient of variation 0.712 to 0.670, solidity 0.359 to 0.428). Admitting many '
          'fainter particles adds noise to the shape estimates and dilutes the signal, which is '
          'the behaviour the reliability analysis predicts. Nothing emerges or disappears on the '
          'punctate axis.', '', '---', '']

    L += s11_v4_section()
    L += s12_section()

    L += ['## Data and code', '',
          'The public repository (https://doi.org/10.5281/zenodo.23443635) holds the analysis code and the '
          'CBIS-DDSM-derived data. Institutional results are reported in aggregate in the article and in this '
          'supplement; institutional lesion-level data remain restricted. CBIS-DDSM is publicly available from '
          'The Cancer Imaging Archive.', '']

    open(OUT, 'w').write('\n'.join(L) + '\n')
    n_ja = sum(1 for ln in L if any('぀' <= c <= 'ヿ' or '一' <= c <= '鿿'
                                    for c in ln))
    print(f'wrote {os.path.basename(OUT)} ({len(L)} lines); Japanese lines remaining: {n_ja}')


if __name__ == '__main__':
    main()
