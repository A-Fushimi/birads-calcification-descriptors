#!/usr/bin/env python3
"""
03_s9f.py — S9f（検体撮影の容器縁の問題）の表を v3.1 で作り直す

S9f の4行のうち、
  容器の縁に乗った粒子の割合          … 67番の dish_interior で容器を求め、r/R > 0.9 の粒子の割合（67番と同じ定義）
  読影者が囲んだ領域内の明るい点の被覆率 … 66番を編集せずに実行（比べる粒子の集合 SETS だけ差し替え）
をここで出す。残る2行（形の特徴を出せた病変数、検体あたりの粒子数の中央値）は各構成の
analysis_master.csv から 05_compare.py で数える。

出力: work/s9f/rim_fraction.csv、work/s9f/region_validation.csv/.md
"""
import os, shutil
from pathlib import Path
import numpy as np
import common as C


def rim_fraction(m67, parts_by_img, img_path):
    rows = []
    for (case, file), pts in sorted(parts_by_img.items()):
        _, det, px_mm, *_ = m67.v7.load_dicom(Path(img_path(case, file)))
        _, dish = m67.dish_interior(det, px_mm)
        if dish is None:
            frac = np.nan
        else:
            cy, cx, R = dish
            frac = float(np.mean([np.hypot(y - cy, x - cx) / R > 0.9 for y, x in pts])) if pts else 0.0
        rows.append(dict(case=case, file=file, n=len(pts), frac_rim=frac))
    return rows


def group(rows, cat='③'):
    g = {}
    for r in rows:
        if r['category'].startswith(cat):
            g.setdefault((r['case'], r['file']), []).append((float(r['cy']), float(r['cx'])))
    return g


def main():
    C.verify_frozen()
    d = C.workdir('s9f')
    m67 = C.load_v2('67_specimen_dish_fix.py')

    v2p = C.read_csv(os.path.join(C.V2, 'particle_morphometry_particles.csv'))
    v3p = C.read_csv(os.path.join(C.V3X, 'particles_specimen_v3.csv'))
    v3path = {(r['case'], r['file']): os.path.join(C.ROOT, r['dicom_path']) for r in v3p}
    out = []
    for name, rows, path in [
            ('v2 (published, after rim correction)', v2p, lambda c, f: os.path.join(C.ROI_DIR, c, f)),
            ('v3.1', v3p, lambda c, f: v3path[(c, f)])]:
        for r in rim_fraction(m67, group(rows), path):
            r['set'] = name
            out.append(r)
            print(f"{name:40s} {r['case']} 粒子 {r['n']:4d} 縁 {r['frac_rim']*100:4.0f}%", flush=True)
    C.write_csv(os.path.join(d, 'rim_fraction.csv'), out, lead=('set',))

    # 66番：読影者が囲んだ領域での被覆率
    shutil.copyfile(os.path.join(C.V2, 'groundtruth_regions.csv'), os.path.join(d, 'groundtruth_regions.csv'))
    shutil.copyfile(os.path.join(C.V2, 'particle_morphometry_particles.csv'), os.path.join(d, 'v2_particles.csv'))
    v3all = C.read_csv(os.path.join(C.V3X, 'particles_mag_v3.csv')) + v3p
    C.write_csv(os.path.join(d, 'v3_particles.csv'), v3all)
    m66 = C.load_v2('66_region_validation.py', here=d,
                    SETS=[('v2 (published)', 'v2_particles.csv'), ('v3.1', 'v3_particles.csv')])
    m66.main()


if __name__ == '__main__':
    main()
