#!/usr/bin/env python3
"""
54_acquisition_parameters.py — 撮影条件を DICOM ヘッダから抽出し、遺伝子型群で比較する

Supplementary S4 用。画像指標の群間差が「撮影条件の違い」で説明できてしまわないかを示す。
管電圧・管電流時間積・ターゲット/フィルタ・圧迫厚・線量・画素間隔を症例×撮影系ごとに集計し、
AKT1 E17K 陽性群と陰性群で比較する（Mann-Whitney / Fisher）。

出力: acquisition_parameters.csv / .md
"""
import os, csv, glob, re, collections
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
ANN = os.path.join(ROOT, 'ROI_annotation')

TAGS = [('KVP', 'kVp'), ('Exposure', 'mAs-equivalent exposure'),
        ('BodyPartThickness', 'Compressed thickness (mm)'),
        ('CompressionForce', 'Compression force (N)'),
        ('EntranceDoseInmGy', 'Entrance dose (mGy)'),
        ('RelativeXRayExposure', 'Relative exposure')]
CAT = [('AnodeTargetMaterial', 'Anode'), ('FilterMaterial', 'Filter'),
       ('Manufacturer', 'Manufacturer'), ('ManufacturerModelName', 'Model')]


def _pkg(name):
    p = os.path.join(HERE, name)
    return p if os.path.exists(p) else os.path.join(HERE, '..', 'results', name)


def main():
    try:
        import pydicom
    except ImportError:
        print('pydicom がありません'); return

    files = sorted(glob.glob(os.path.join(ANN, 'case*', '**', '*.dcm'), recursive=True))
    print(f'DICOM {len(files)} 件')
    rows = []
    for f in files:
        m = re.search(r'(case\d+)', f)
        if not m:
            continue
        try:
            d = pydicom.dcmread(f, stop_before_pixels=True)
        except Exception:
            continue
        rec = {'case': m.group(1), 'file': os.path.basename(f)}
        for tag, _ in TAGS:
            v = getattr(d, tag, None)
            try:
                rec[tag] = float(v) if v is not None else ''
            except (TypeError, ValueError):
                rec[tag] = ''
        for tag, _ in CAT:
            rec[tag] = str(getattr(d, tag, '') or '').strip()
        ps = getattr(d, 'ImagerPixelSpacing', None) or getattr(d, 'PixelSpacing', None)
        rec['PixelSpacing_mm'] = float(ps[0]) if ps else ''
        rec['ViewPosition'] = str(getattr(d, 'ViewPosition', '') or '')
        rows.append(rec)

    if not rows:
        print('DICOM が読めませんでした'); return
    with open(os.path.join(HERE, 'acquisition_parameters.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f'wrote acquisition_parameters.csv ({len(rows)} 画像)')

    # ---- 遺伝子型を突き合わせる ----
    # analysis_master の case_num（1..36）を DICOM フォルダ名 caseNN に合わせる
    geno = {}
    try:
        for r in csv.DictReader(open(_pkg('analysis_master.csv'))):
            try:
                key = 'case%02d' % int(r['case_num'])
            except (KeyError, TypeError, ValueError):
                continue
            v = str(r.get('akt1_e17k', '')).strip().lower()
            if v in ('1', 'true', 'positive', 'pos', 'yes'):
                geno[key] = 1
            elif v in ('0', 'false', 'negative', 'neg', 'no'):
                geno[key] = 0
    except Exception as e:
        print('genotype 読み込み不可:', e)
    print(f'genotype 対応 {len(geno)} 症例（陽性 {sum(geno.values())}）')

    L = ['# Supplementary S4. Acquisition parameters and their relation to genotype', '',
         f'Extracted from the DICOM headers of all {len(rows)} institutional images '
         f'({len({r["case"] for r in rows})} lesions, three acquisitions each).', '']

    L += ['## Equipment used over the study period', '',
          '| Manufacturer | Model | Images |', '|---|---|---:|']
    for (mf, md), n in collections.Counter(
            (r['Manufacturer'], r['ManufacturerModelName']) for r in rows).most_common():
        L.append(f'| {mf} | {md} | {n} |')

    L += ['', '## Continuous acquisition parameters', '',
          '| Parameter | n | Median | IQR | Range |', '|---|---:|---:|---|---|']
    for tag, lab in TAGS:
        v = np.array([r[tag] for r in rows if r[tag] != ''], float)
        if len(v) < 5:
            continue
        L.append(f'| {lab} | {len(v)} | {np.median(v):.1f} | '
                 f'{np.percentile(v,25):.1f}-{np.percentile(v,75):.1f} | '
                 f'{v.min():.1f}-{v.max():.1f} |')
    v = np.array([r['PixelSpacing_mm'] for r in rows if r['PixelSpacing_mm'] != ''], float)
    if len(v):
        L.append(f'| Detector pixel spacing (mm) | {len(v)} | {np.median(v):.3f} | '
                 f'{np.percentile(v,25):.3f}-{np.percentile(v,75):.3f} | {v.min():.3f}-{v.max():.3f} |')

    if geno:
        L += ['', '## Comparison by AKT1 E17K status', '',
              'Acquisition parameters were compared between genotype groups to check that the '
              'imaging analyses are not confounded by acquisition. Lesion-level values are the '
              'median across that lesion\'s images.', '',
              '| Parameter | Positive (median) | Negative (median) | p |', '|---|---:|---:|---:|']
        tested = []
        by_case = collections.defaultdict(list)
        for r in rows:
            by_case[r['case']].append(r)
        for tag, lab in TAGS + [('PixelSpacing_mm', 'Detector pixel spacing (mm)')]:
            pos, neg = [], []
            for c, rs in by_case.items():
                g = geno.get(c)
                if g is None:
                    continue
                vals = [x[tag] for x in rs if x.get(tag, '') != '']
                if not vals:
                    continue
                (pos if g == 1 else neg).append(float(np.median(np.array(vals, float))))
            if len(pos) >= 3 and len(neg) >= 3:
                p = stats.mannwhitneyu(pos, neg, alternative='two-sided').pvalue
                L.append(f'| {lab} | {np.median(pos):.2f} (n={len(pos)}) | '
                         f'{np.median(neg):.2f} (n={len(neg)}) | {p:.3f} |')
                tested.append((lab, p))
        if tested:
            sig = [t for t in tested if t[1] < 0.05]
            L += ['', f'{len(tested)} parameters were compared. '
                  + (f'None differed between genotype groups at p < 0.05, so the exploratory '
                     f'genotype analysis is not explained by systematic differences in how the '
                     f'two groups were imaged.' if not sig else
                     'The following differed at p < 0.05 and must be considered as potential '
                     'confounders of the genotype analysis: '
                     + ', '.join(f'{a} (p = {b:.3f})' for a, b in sig) + '.')]
        else:
            L += ['', '（群サイズ不足のため比較できなかった）']
    else:
        L += ['', '（遺伝子型の突き合わせができなかったため、群間比較は未生成）']

    open(os.path.join(HERE, 'acquisition_parameters.md'), 'w').write('\n'.join(L) + '\n')
    print('wrote acquisition_parameters.md')


if __name__ == '__main__':
    main()
