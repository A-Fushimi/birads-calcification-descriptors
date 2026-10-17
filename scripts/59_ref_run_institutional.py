#!/usr/bin/env python3
"""
59_ref_run_institutional.py — Ref-1 を院内108画像に適用し、30番で計測する

FREEZE_S9.md で凍結した 58_reference_detector.py をそのまま使う。
クラスタ選別は v7 と同一パラメータ（比較の交絡を避けるため）。
出力: particle_morphometry_particles_ref.csv（既存ファイルは上書きしない）
"""
import os, sys, csv, glob, importlib.util
from pathlib import Path
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ANN = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'ROI_annotation'))
sys.path.insert(0, ANN)
import auto_segment_v7 as v7                       # noqa: E402
import importlib
ref = importlib.import_module('58_reference_detector') if False else None
spec = importlib.util.spec_from_file_location('ref1', os.path.join(HERE, '58_reference_detector.py'))
ref = importlib.util.module_from_spec(spec); spec.loader.exec_module(ref)
spec2 = importlib.util.spec_from_file_location('pm', os.path.join(HERE, '30_particle_morphometry.py'))
pm = importlib.util.module_from_spec(spec2); spec2.loader.exec_module(pm)

CAT = {'①': '①生検前MG', '②': '②拡大MG', '③': '③検体MG'}

def main():
    rows, counts = [], []
    import pandas as pd
    for cdir in sorted(glob.glob(os.path.join(ANN, 'case*'))):
        case = os.path.basename(cdir)
        for f in sorted(glob.glob(os.path.join(cdir, '*.dcm'))):
            fn = os.path.basename(f); cat = CAT.get(fn[0])
            if cat is None: continue
            try:
                img, det, px_mm, view, lat, itype = v7.load_dicom(Path(f))
                # 組織マスクは VOI 画像から（v7 の anatomy_* と同じ入力）。検出は det で行う。
                seeds, tissue = ref.detect_ref1(det, px_mm, anat_img=img)
                if not seeds:
                    print(f'{case}/{fn[:12]:14s} seeds=0', flush=True); continue
                df = pd.DataFrame([{'cy': int(y), 'cx': int(x), 'eq_diameter_mm': d}
                                   for y, x, d in seeds])
                if cat == '①生検前MG':
                    dom, _ = v7.select_dominant_cluster(df, img.shape, px_mm, search_radius_mm=20.0, bw_mm=6.0)
                    cmask, _ = v7.apply_cluster_rule(dom, img.shape, px_mm, min_particles=5, cluster_r_mm=5)
                elif cat == '②拡大MG':
                    dom, _ = v7.select_dominant_cluster(df, img.shape, px_mm, search_radius_mm=15.0, bw_mm=5.0)
                    cmask, _ = v7.apply_cluster_rule(dom, img.shape, px_mm, min_particles=3, cluster_r_mm=7)
                else:
                    m = np.zeros(img.shape, bool)
                    for y, x, d in seeds:
                        m[max(0,int(y)-1):int(y)+2, max(0,int(x)-1):int(x)+2] = True
                    cmask = v7.particles_union_mask(m, img.shape, px_mm, close_mm=2.0)
                n_cl = 0
                for y, x, d in seeds:
                    mm = pm.measure_particle(det, y, x, d / px_mm / 2, px_mm)
                    if not mm: continue
                    mm['in_cluster'] = int(bool(cmask[min(int(y), cmask.shape[0]-1),
                                                       min(int(x), cmask.shape[1]-1)]))
                    n_cl += mm['in_cluster']
                    mm.update(case=case, category=cat, file=fn)
                    rows.append(mm)
                counts.append(dict(case=case, file=fn, category=cat, px_mm=px_mm,
                                   n_seeds=len(seeds), n_in_cluster=n_cl))
                print(f'{case}/{fn[:12]:14s} seeds={len(seeds):5d} cluster={n_cl:5d}', flush=True)
            except Exception as e:
                print(f'  !! {case}/{fn}: {e}', flush=True)
    keys = sorted({k for r in rows for k in r})
    with open(os.path.join(HERE, 'particle_morphometry_particles_ref.csv'), 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=keys); w.writeheader(); w.writerows(rows)
    with open(os.path.join(HERE, 'ref_counts_institutional.csv'), 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=list(counts[0].keys())); w.writeheader(); w.writerows(counts)
    print(f'\nwrote particle_morphometry_particles_ref.csv ({len(rows)} 粒子, {len(counts)} 画像)')

if __name__ == '__main__':
    main()
