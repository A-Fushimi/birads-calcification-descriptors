#!/usr/bin/env python3
"""
60_ref_run_cbis.py — CBIS-DDSM の検出ゲートを k=3.0 → 2.0 に振って再計測する

Step 0 の発見：CBIS 側（37番 detect_seeds）は既に形状ゲートを持たず、
ノイズ参照の絶対閾値（bg + 3.0·MAD）を使っている。すなわち Ref-1 の
D1/D2/D4 は既に満たされている。残る差分は D3（淡い粒子までの感度）だけなので、
CBIS の検証は k=3.0 → 2.0 の一点振りに絞る（FREEZE_S9.md の方針どおり）。

出力: cbis_particle_morphometry_k2.csv → cbis_lesion_morphometry_k2.csv（ビュー集約後）
既存の cbis_* ファイルは一切上書きしない。
"""
import os, sys, csv, glob, re, importlib.util
from collections import defaultdict
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('c37', os.path.join(HERE, '37_cbis_particle_morphometry.py'))
c37 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c37)
from skimage import feature, filters, morphology   # noqa: E402

K_NEW = 2.0


def detect_seeds_k(img, px_mm=c37.PX_MM_ASSUMED, max_sigma_mm=0.5, k=K_NEW):
    """37番 detect_seeds と同一。MAD 係数だけ k に置き換える。"""
    H, W = img.shape
    if H < 40 or W < 40:
        return []
    my, mx = int(H * c37.MARGIN_FRAC) + 2, int(W * c37.MARGIN_FRAC) + 2
    valid = np.zeros_like(img, bool); valid[my:H - my, mx:W - mx] = True
    if valid.sum() < 400:
        return []
    r_max = max(2, int(round(max_sigma_mm / px_mm)))
    th = morphology.white_tophat(img, morphology.disk(r_max))
    bg = float(np.median(th[valid]))
    mad = float(1.4826 * np.median(np.abs(th[valid] - bg))) or 1e-6
    coords = feature.peak_local_max(filters.gaussian(th, sigma=0.8, preserve_range=True),
                                    min_distance=max(2, int(round(0.08 / px_mm))),
                                    threshold_abs=bg + k * mad, exclude_border=False)
    return [(float(y), float(x)) for y, x in coords if valid[int(y), int(x)]]


def main():
    # ラベル辞書は 37番 main と同一の作り方（同じキー規則を保証する）
    labels = {}
    for fcsv in ['calc_case_description_train_set.csv', 'calc_case_description_test_set.csv']:
        split = 'train' if 'train' in fcsv else 'test'
        for r in csv.DictReader(open(os.path.join(c37.TCIA, fcsv))):
            key = (f"Calc-{'Training' if split == 'train' else 'Test'}_"
                   f"{r['patient_id']}_{r['left or right breast']}_{r['image view']}_"
                   f"{r['abnormality id']}")
            labels[key] = dict(split=split, calc_type=r['calc type'],
                               calc_distribution=r['calc distribution'],
                               pathology=r['pathology'], assessment=r['assessment'],
                               subtlety=r['subtlety'], breast_density=r['breast density'],
                               patient_id=r['patient_id'])
    dirs = sorted(glob.glob(os.path.join(c37.TCIA, 'DICOM', 'manifest-*', 'CBIS-DDSM', 'Calc-*')))
    print(f'lesion dirs: {len(dirs)}  labelled: {len(labels)}', flush=True)
    rows = []
    for i, d in enumerate(dirs):
        name = os.path.basename(d)
        lab = labels.get(name) if labels else None
        if lab is None:
            continue
        try:
            img = c37.load_crop(d)
            if img is None:
                continue
            seeds = detect_seeds_k(img)
            if len(seeds) < 5:
                continue
            parts = []
            for cy, cx in seeds:
                p = c37.pm.measure_particle(img, cy, cx, r_seed_px=3, px_mm=c37.PX_MM_ASSUMED)
                if p:
                    p['in_cluster'] = 1
                    parts.append(p)
            if len(parts) < c37.pm.MIN_PARTICLES_FOR_LESION:
                continue
            les = c37.pm.aggregate(parts, c37.PX_MM_ASSUMED)
            les['n_seeds'] = len(seeds); les['img_h'], les['img_w'] = img.shape
            les['lesion'] = name
            les.update(lab)
            rows.append(les)
        except Exception:
            continue
        if (i + 1) % 200 == 0:
            print(f'  {i+1}/{len(dirs)} … 取得 {len(rows)}', flush=True)
    if not rows:
        print('取得できなかった'); return
    keys = sorted({k for r in rows for k in r})
    out = os.path.join(HERE, 'cbis_particle_morphometry_k2.csv')
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print(f'wrote cbis_particle_morphometry_k2.csv ({len(rows)} ビュー)')


if __name__ == '__main__':
    main()
