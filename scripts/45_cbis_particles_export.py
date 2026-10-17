#!/usr/bin/env python3
"""
45_cbis_particles_export.py — CBIS-DDSM の粒子を1個ずつ保存する

37_ は病変レベルの集計しか保存していなかったため、再現性（split-half）解析が自施設36例に
限られていた。CBIS でも同じ再現性が出れば、論文の第1の柱が n=36 → n≈1,600 に広がる。

出力: cbis_particles.csv（病変ID＋粒子ごとの測定値）
"""
import os, sys, csv, glob, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# --- packaged-copy path resolution: fall back to ../results for inputs ---
def _pkg_path(fn, _here=None):
    import os
    here = _here or os.path.dirname(os.path.abspath(__file__))
    p = os.path.join(here, fn)
    if os.path.exists(p):
        return p
    alt = os.path.abspath(os.path.join(here, '..', 'results', fn))
    return alt if os.path.exists(alt) else p

spec = importlib.util.spec_from_file_location(
    'c37', os.path.join(HERE, '37_cbis_particle_morphometry.py'))
c37 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c37)
pm = c37.pm
TCIA = c37.TCIA

FIELDS = ['lesion', 'calc_type', 'calc_distribution', 'split',
          'iw_size_mm', 'fwhm_diam_mm', 'elongation', 'solidity',
          'contrast', 'cnr', 'sharpness_per_mm', 'shape_ok']


def main():
    labels = {}
    for f in ['calc_case_description_train_set.csv', 'calc_case_description_test_set.csv']:
        split = 'train' if 'train' in f else 'test'
        for r in csv.DictReader(open(os.path.join(TCIA, f))):
            key = (f"Calc-{'Training' if split == 'train' else 'Test'}_"
                   f"{r['patient_id']}_{r['left or right breast']}_{r['image view']}_"
                   f"{r['abnormality id']}")
            labels[key] = dict(split=split, calc_type=r['calc type'],
                               calc_distribution=r['calc distribution'])

    dirs = sorted(glob.glob(os.path.join(TCIA, 'DICOM', 'manifest-*', 'CBIS-DDSM', 'Calc-*')))
    out = _pkg_path('cbis_particles.csv')
    n_les, n_part = 0, 0
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for i, d in enumerate(dirs):
            name = os.path.basename(d)
            lab = labels.get(name)
            if lab is None:
                continue
            try:
                img = c37.load_crop(d)
                if img is None:
                    continue
                seeds = c37.detect_seeds(img)
                if len(seeds) < 5:
                    continue
                rows = []
                for cy, cx in seeds:
                    p = pm.measure_particle(img, cy, cx, r_seed_px=3, px_mm=c37.PX_MM_ASSUMED)
                    if p:
                        rows.append({k: p.get(k) for k in FIELDS if k in p})
                if len(rows) < pm.MIN_PARTICLES_FOR_LESION:
                    continue
                for r in rows:
                    r.update(lesion=name, **lab)
                    w.writerow(r)
                n_les += 1
                n_part += len(rows)
            except Exception:
                continue
            if (i + 1) % 200 == 0:
                print(f'  {i+1}/{len(dirs)}  lesions={n_les} particles={n_part}', flush=True)
    print(f'wrote cbis_particles.csv: {n_les} lesions, {n_part} particles')


if __name__ == '__main__':
    main()
