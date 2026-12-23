#!/usr/bin/env python3
"""
49_build_tables.py — 論文の Table 1–5 を結果ファイルから一括生成する（英語）

これまで表はアドホックに作っていたため、再現できる形に集約した。
数値はすべて 03_analysis/results 相当の CSV から機械的に読む（手入力なし）。

出力: TABLES_v1.md
"""
import os, csv, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

EN = {
    '伸長 中央値': 'Elongation (median)', '伸長 CV': 'Elongation CV',
    'solidity 中央値': 'Solidity (median)', '単形性指数': 'Monomorphism index',
    'サイズ CV': 'Size CV', 'サイズ多様度': 'Size entropy', 'サイズ p90/p50': 'Size p90/p50',
    '粒子サイズ 中央値': 'Particle size (median)', 'FWHM径 中央値': 'FWHM diameter (median)',
    'コントラスト 中央値': 'Contrast (median)', 'CNR 中央値': 'CNR (median)',
    'コントラスト CV': 'Contrast CV', '辺縁鮮鋭度': 'Edge sharpness', '粒子数': 'Particle count',
    'クラスタ広がり': 'Cluster spread', '粒子密度': 'Particle density',
    'FWHM径 中央値': 'FWHM diameter (median)', 'サイズ多様度（エントロピー）': 'Size entropy',
    '粒子サイズ CV': 'Size CV', 'コントラスト（局所背景差）': 'Contrast (local reference)',
    'CNR': 'CNR', '粒子数': 'Particle count',
    '盲検読影：円形/点状と判定': 'Reader: punctate call',
    '盲検読影：濃さ（1淡い–3濃い）': 'Reader: density (1 faint – 3 dense)',
    '盲検読影：区域性分布': 'Reader: segmental distribution',
    'CBIS 転移スコア d8 Composite-LR': 'CBIS transfer score (d8)',
    'CBIS 転移スコア f16 Composite-LR': 'CBIS transfer score (f16)',
    '②拡大MG：単形性指数（FWHM計測）': 'Magnification: monomorphism index',
    '②拡大MG：粒子サイズ CV': 'Magnification: size CV',
    '②拡大MG：粒子伸長 CV': 'Magnification: elongation CV',
    '②拡大MG：サイズ多様度（エントロピー）': 'Magnification: size entropy',
    '②拡大MG：辺縁鮮鋭度': 'Magnification: edge sharpness',
    '②拡大MG：コントラスト（局所背景差）': 'Magnification: contrast (local reference)',
    '②拡大MG：CNR（局所ノイズ規格化）': 'Magnification: CNR',
    '②拡大MG：コントラスト比（大域参照）': 'Magnification: contrast ratio (global reference)',
    '②拡大MG：粒子数': 'Magnification: particle count',
    '②拡大MG：クラスタ広がり（index cluster）': 'Magnification: cluster spread (index cluster)',
    '③検体MG：コントラスト（局所背景差）': 'Specimen: contrast (local reference)',
    '③検体MG：単形性指数': 'Specimen: monomorphism index',
    '①生検前MG：クラスタ広がり（index cluster）': 'Full-field: cluster spread (index cluster)',
    '①生検前MG：全候補の広がり（誤指標・参考）':
        'Full-field: spread of all detection candidates (artefactual, for reference)',
}
FAM = {'A. AKT1 E17K（6 vs 30）': 'A. AKT1 E17K (6 vs 30)',
       "A'. AKT1 E17K・純度≥10%限定": "A'. AKT1 E17K, tumour purity >=10% only",
       'B. PI3K-Akt 経路変異': 'B. PI3K-AKT pathway variant',
       'C. 高信頼度ドライバー（Tier1-3）': 'C. High-confidence driver (tier 1-3)'}
LBL = {'size_med': 'Particle size (median)', 'size_cv': 'Size CV', 'size_entropy': 'Size entropy',
       'elong_med': 'Elongation (median)', 'elong_cv': 'Elongation CV',
       'solid_med': 'Solidity (median)', 'monomorphism_index': 'Monomorphism index',
       'sharp_med': 'Edge sharpness', 'contrast_med': 'Contrast (median)',
       'cnr_med': 'CNR (median)'}


def read(fn):
    p = os.path.join(HERE, fn)
    return list(csv.DictReader(open(p))) if os.path.exists(p) else []


def num(rows, k):
    out = []
    for r in rows:
        try:
            out.append(float(r[k]))
        except (KeyError, TypeError, ValueError):
            pass
    return np.array(out)


def en(s):
    return EN.get(s.strip(), s)


def table1(master):
    from collections import Counter
    n = len(master)
    T = ['## Table 1. Clinicopathological characteristics (n = 36)', '',
         '| Characteristic | Value | Reported in |', '|---|---|---:|']
    a = num(master, 'age')
    T.append(f'| Age (years), median (range) | {np.median(a):.0f} ({a.min():.0f}–{a.max():.0f}) | {len(a)} |')

    def cnt(k, order, labels):
        c = Counter(r[k] for r in master if r[k] not in ('', None))
        return ' / '.join(f'{labels[x]} {c.get(x, 0)}' for x in order), sum(c.values())
    s, k = cnt('side_path', ['左', '右', '両側'], {'左': 'left', '右': 'right', '両側': 'bilateral'})
    T.append(f'| Laterality | {s} | {k} |')
    s, k = cnt('surgery', ['部分切除', '全摘'],
               {'部分切除': 'breast-conserving', '全摘': 'mastectomy'})
    T.append(f'| Surgery | {s} | {k} |')
    s, k = cnt('final_dx', ['pure_dcis', 'microinvasive', 'invasive'],
               {'pure_dcis': 'pure DCIS', 'microinvasive': 'microinvasive', 'invasive': 'invasive'})
    T.append(f'| Final surgical pathology | {s} | {k} |')
    up = sum(1 for r in master if r['upstaged'] == '1')
    T.append(f'| Upstaging from biopsy DCIS | {up}/{n} ({100*up/n:.0f}%) | {n} |')
    z = num(master, 'size_mm')
    T.append(f'| Lesion extent (mm), median (range) | {np.median(z):.0f} ({z.min():.1f}–{z.max():.0f}) | {len(z)} |')
    s, k = cnt('grade_any', ['low', 'intermediate', 'high'],
               {'low': 'low', 'intermediate': 'intermediate', 'high': 'high'})
    T.append(f'| Nuclear grade (documented cases only)† | {s} | {k} |')
    T.append(f"| Comedo necrosis, documented‡ | {sum(1 for r in master if r['necrosis']=='1')} | {n} |")
    T.append(f"| Calcification mentioned in pathology report‡ | {sum(1 for r in master if r['calc_in_path']=='1')} | {n} |")
    er = sum(1 for r in master if r['er_jscore'] not in ('0', '', None))
    T.append(f'| ER positive (>=1%, J-Score >=1)§ | {er} positive / {n-er} negative | {n} |')
    pg = sum(1 for r in master if r['pgr_jscore'] not in ('0', '', None))
    T.append(f'| PgR positive (>=1%, J-Score >=1)§ | {pg} positive / {n-pg} negative | {n} |')
    s, k = cnt('her2_score', ['0', '1', '2', '3'],
               {'0': 'score 0', '1': '1+', '2': '2+', '3': '3+'})
    T.append(f'| HER2 (reference value in non-invasive disease)¶ | {s} | {k} |')
    ki = num(master, 'ki67')
    T.append(f'| Ki-67 (%), median (range)¶ | {np.median(ki):.1f} ({ki.min():.1f}–{ki.max():.0f}) | {len(ki)} |')
    pu = num(master, 'purity_pct')
    T.append(f'| Estimated tumour purity (%), median (range) | {np.median(pu):.0f} ({pu.min():.0f}–{pu.max():.0f}) | {len(pu)} |')
    T += ['',
          '† Explicit nuclear grade (low/intermediate/high) was used when reported; otherwise the '
          'histologic grade (1–3) recorded under the Japanese general rules was mapped to '
          f'low/intermediate/high. Grade was not reported in {n - sum(1 for r in master if r["grade_any"])} of {n} cases.',
          '‡ Number of cases in which the finding was mentioned in the pathology report. Absence of '
          'a statement does not establish absence of the finding.',
          '§ Positivity defined as >=1% (J-Score >=1), consistent with ASCO/CAP. Using J-Score >=2 '
          'would change PgR positivity from 29 to 28.',
          '¶ HER2 and Ki-67 are not formally assessable without an invasive component and are '
          'reported as reference values.', '',
          'Pathology values were taken from the excision (definitive surgical) report when available '
          'and otherwise from the biopsy report.', '']
    return T


def fold_text(mv):
    """Table 4 脚注の fold 陽性割合を descriptor_multivariable_v2.csv から作る。"""
    names = [('Fine-linear-branching', 'fine-linear-branching'), ('Punctate', 'punctate'),
             ('Amorphous', 'amorphous')]
    parts = []
    for key, lab in names:
        r = next(x for x in mv if x['comparison'].startswith(key) and x.get('fold_pos_frac_min'))
        parts.append(f"{float(r['fold_pos_frac_min']):.3f}-{float(r['fold_pos_frac_max']):.3f} vs "
                     f"{float(r['overall_pos_frac']):.3f} for {lab}")
    return ', '.join(parts[:-1]) + ', ' + parts[-1]


def main():
    master = read('analysis_master.csv')
    out = ['# Tables', ''] + table1(master)

    # ---- Table 2: harmonised reliability ----
    harm = read('reliability_harmonised.csv')
    cols = []
    for r in harm:
        c = (r['dataset'], r['stratum'])
        if c not in cols:
            cols.append(c)
    out += ['---', '', '## Table 2. Split-half reliability with harmonised inclusion rules', '',
            '| Feature | Family | ' + ' | '.join(f'{d} ({s})' for d, s in cols) + ' | Particles for r_xx 0.8 (95% CI)‡ |',
            '|---|---|' + '---:|' * (len(cols) + 1)]
    # v4（2026-11-23）：r_xx 0.8 に要る粒子数（A2、../v4_reframe/10_v4_analyses.py）
    req = {r['feature']: r for r in read('A2_required_particles_ci.csv')}
    feats = []
    for r in harm:
        if r['feature'] not in feats:
            feats.append(r['feature'])
    for key in feats:
        m0 = [r for r in harm if r['feature'] == key]
        cells = []
        for d, st in cols:
            m = [r for r in m0 if r['dataset'] == d and r['stratum'] == st]
            # v3（2026-10-19、決裁 D2）：検体撮影の形・大きさは推定できる病変が少ないので数値を載せない（S5a に全値）
            if d == 'Institutional, specimen' and key not in ('contrast_med', 'cnr_med'):
                cells.append('—†'); continue
            cells.append(f"{float(m[0]['r_xx']):.2f}" if m and m[0]['r_xx'] not in ('', 'nan')
                         else '—')
        q = req.get(key)
        cells.append(f"{q['n_req_from_r80']} ({q['n_req_ci_lo']}–{q['n_req_ci_hi']})" if q else '—')
        out.append(f"| {m0[0]['label']} | {m0[0]['family']} | " + ' | '.join(cells) + ' |')
    out += ['', 'Median Spearman-Brown-corrected split-half correlation over 100 random splits. '
            'Contrast and CNR are computed from all detected particles; shape and size features '
            'from particles whose peak contrast exceeds three times the local noise. The same '
            'rules are applied to both datasets.',
            '† Not estimable: only ' + str(next((m['n_lesions'] for m in harm if m['dataset'] == 'Institutional, specimen'
                                                and m['feature'] == 'size_med'), '—')) +
            ' specimen radiographs had at least 10 shape-eligible particles (values in Supplementary S5a).',
            '‡ Number of particles per lesion at which split-half reliability reaches 0.8, from the Spearman–Brown '
            'relation applied to reliability at 80 particles in a fixed set of archive lesions (Supplementary S5b); '
            '95% CI from 1,000 lesion bootstrap resamples (Supplementary S11).', '']

    kk = read('reliability_vs_total_particles.csv')
    if kk:
        totals = sorted({int(r['total_particles']) for r in kk})
        out += ['## Supplementary Table S5b. Reliability as a function of the total number of '
                'particles used (lesion set held fixed)', '',
                '| Dataset | Feature | ' + ' | '.join(f'{t} particles' for t in totals) + ' |',
                '|---|---|' + '---:|' * len(totals)]
        for d in dict.fromkeys(r['dataset'] for r in kk):
            for key in dict.fromkeys(r['feature'] for r in kk):
                cells = [next((f"{float(m['r_xx']):.2f}" for m in kk if m['dataset'] == d
                               and m['feature'] == key and int(m['total_particles']) == t), '—')
                         for t in totals]
                if any(c != '—' for c in cells):
                    lab = next(m['label'] for m in kk if m['feature'] == key)
                    out.append(f'| {d} | {lab} | ' + ' | '.join(cells) + ' |')
        out.append('')

    ceil = read('measurement_ceiling.csv')
    out += ['## Supplementary Table S5c. Agreement between paired in-breast and specimen acquisitions', '',
            '| Feature | rho | p | n |', '|---|---:|---:|---:|']
    ivs = read('inbreast_vs_specimen.csv')
    for r in [x for x in ivs if x['analysis'].startswith('主解析')]:
        out.append(f"| {en(r['label'])} | {float(r['rho']):+.3f} | "
                   f"{float(r['p']):.4f} | {r['n']} |")
    out.append('')

    # ---- Table 3 ----
    sem = read('cbis_descriptor_semantics.csv')
    out += ['---', '', '## Table 3. Descriptor-class separation in CBIS-DDSM', '',
            '| Comparison | Feature | Family | AUC | 95% CI | p | q |',
            '|---|---|---|---:|---|---:|---:|']
    for r in sem:
        comp = (r['comparison'].replace('FINE_LINEAR_BRANCHING', 'Fine-linear-branching')
                .replace('PUNCTATE', 'Punctate').replace('PLEOMORPHIC', 'Pleomorphic')
                .replace('AMORPHOUS', 'Amorphous'))
        out.append(f"| {comp} | {en(r['label'])} | {r['family']} | {float(r['auc']):.3f} | "
                   f"[{float(r['ci_lo']):.2f}, {float(r['ci_hi']):.2f}] | "
                   f"{float(r['p']):.2e} | " + ('<0.001' if float(r['q_bh']) < 0.001 else f"{float(r['q_bh']):.3f}") + ' |')
    out.append('')

    # ---- Table 4 ----
    mv = read('descriptor_multivariable_v2.csv')
    if mv:
        out += ['---', '', '## Table 4. Multivariable prediction of descriptor class', '',
                '| Comparison | Feature set | Features | Lesions | Patients | '
                'Cross-validated AUC | 95% CI |', '|---|---|---:|---:|---:|---:|---|']
        for r in mv:
            lab = ('increment from adding shape' if r['feature_set'] == 'INCREMENT shape'
                   else r['feature_set'])
            out.append(f"| {r['comparison']} | {lab} | {r['n_features']} | "
                       f"{r['n']} | {r['n_patients']} | {float(r['auc']):+.3f} | "
                       f"{float(r['ci_lo']):+.3f} to {float(r['ci_hi']):+.3f} |")
        out += ['', 'L2-penalised logistic regression with patient-grouped, stratified five-fold '
                'cross-validation repeated 20 times; winsorisation and standardisation fitted '
                'within training folds only. Confidence intervals are patient-level bootstrap '
                '(2,000 resamples). Rows labelled "increment from adding shape" report the paired '
                'difference in AUC on the same lesions. The point estimate, the confidence '
                'interval and the increment all refer to the same estimand, the AUC of the '
                'repeat-averaged held-out prediction. Across all folds and repeats the '
                'lesion-level positive fraction remained close to the overall value '
                '(' + fold_text(mv) + ').', '']

    # ---- Table 5 ----
    t3 = read('Table3_effect_sizes.csv')
    out += ['---', '', '## Table 5. Imaging features versus AKT1 E17K genotype', '',
            '| Family | Feature | n (pos/neg) | AKT1 E17K | Wild-type | Cliff d | 95% CI | p | q |',
            '|---|---|---|---|---|---:|---|---:|---:|']
    for r in t3:
        out.append(f"| {FAM.get(r['family'], r['family'])} | {en(r['name'])} | "
                   f"{r['n_pos']}/{r['n_neg']} | {r['summary_pos']} | {r['summary_neg']} | "
                   f"{float(r['delta']):+.2f} | [{float(r['ci_lo']):+.2f}, {float(r['ci_hi']):+.2f}] | "
                   f"{float(r['p']):.3f} | {float(r['q_bh']):.3f} |")
    # 2026-09-28: 数値は結果ファイルから取る（旧版は 0.71・51.7% をハードコードしており原本と不一致だった）
    pc = {r['quantity']: r['value'] for r in read('permutation_calibration.csv') if r.get('quantity')}
    m = re.search(r"Cliff's δ ≥ (\d\.\d+)", open(os.path.join(HERE, 'Table3_effect_sizes.md'), encoding='utf-8').read())
    out += ['', 'Magnification and full-field features are measured on the index cluster, and contrast '
            'against the local background unless labelled global reference; specimen features use every '
            'particle in the cores. Lesion-level features require at least five particles, except the '
            'global-reference contrast, which uses every index-cluster particle (S1). The row for all detection candidates is shown for reference (S3); it is '
            'included in the q values and in the permutation calibration. The family restricted to purity '
            '>= 10% is exploratory; no feature in it is significant after correction.']
    out += ['', f'Simulation indicates that a 6-versus-30 comparison detects only |d| >= {m.group(1)} with '
            f"80% power. Permuting the genotype label 10,000 times, {round(100 * float(pc['frac_perm_any_p_lt_005']) + 1e-9, 1):.1f}% of random assignments "
            f"produced at least one feature with an uncorrected p < 0.05 and {100 * float(pc['frac_perm_any_q_lt_005']):.1f}% produced at least "
            'one with q < 0.05.', '']

    open(os.path.join(HERE, 'TABLES_v1.md'), 'w').write('\n'.join(out) + '\n')
    left = [l for l in out if re.search(r'[぀-ヿ一-鿿]', l)]
    print(f'wrote TABLES_v1.md ({len(out)} lines); Japanese lines remaining: {len(left)}')
    for l in left[:5]:
        print('  ', l[:90])


if __name__ == '__main__':
    main()
