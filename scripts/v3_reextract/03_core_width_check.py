#!/usr/bin/env python3
"""03_core_width_check.py — 拡大率の補正の妥当性：組織片（コア）の幅を装置ごとに比べる

組織マスクの骨格上で距離変換の 2 倍（＝局所の幅）を取り、症例ごとの中央値と下位25%点を mm で出す
（新しい装置はコアの重なりで塊になりやすく、中央値が押し上げられるため、細い部分の下位25%点も見る）。
同じ針で採ったコアなら、補正後の被写体面の幅は装置によらず揃うはず。
出力: core_width_check.csv
"""
import csv, sys
from pathlib import Path
import numpy as np, pydicom
from scipy import ndimage as ndi
from skimage import morphology
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / 'ROI_annotation')); sys.path.insert(0, str(HERE))
import warnings; warnings.filterwarnings('ignore')
from auto_segment_v7 import load_dicom
import specimen_detector as sd
rows = []
for s in csv.DictReader(open(HERE / 'specimen_v3_by_case.csv')):
    f = ROOT / s['dicom_path']
    _, det, px_det, *_ = load_dicom(f)
    px, mag = sd.object_px_mm(pydicom.dcmread(str(f), stop_before_pixels=True), px_det)
    t = sd.tissue_mask(det, px)[0]
    dist = ndi.distance_transform_edt(t)
    sk = morphology.skeletonize(t)
    w = 2 * dist[sk]
    rows.append(dict(case=s['case'], mag_factor=mag, px_det=px_det, px_obj=round(px, 5),
                     width_med_mm_object=round(float(np.median(w)) * px, 3),
                     width_med_mm_detector=round(float(np.median(w)) * px_det, 3),
                     width_p25_mm_object=round(float(np.percentile(w, 25)) * px, 3),
                     width_p25_mm_detector=round(float(np.percentile(w, 25)) * px_det, 3)))
    print(rows[-1], flush=True)
with open(HERE / 'core_width_check.csv', 'w', newline='') as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
for lab, cond in (('古い装置', lambda r: r['mag_factor'] > 1.5), ('新しい装置', lambda r: r['mag_factor'] < 1.5)):
    for k in ('med', 'p25'):
        o = [r[f'width_{k}_mm_object'] for r in rows if cond(r)]; d = [r[f'width_{k}_mm_detector'] for r in rows if cond(r)]
        print(lab, k, len(o), '被写体面', round(float(np.median(o)), 2), '検出器面', round(float(np.median(d)), 2))
