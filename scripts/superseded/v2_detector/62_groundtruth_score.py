#!/usr/bin/env python3
"""
62_groundtruth_score.py — 先生の注釈を正解として、v7 と Ref-1 の感度を測る

groundtruth/annotate_<name>.csv（列 x,y・PNG座標系）を読み、
index.csv の (r0,c0) を足して元画像座標へ戻し、各検出器の種と照合する。
照合半径は 0.5 mm（粒子径の代表値の半分）。

**局所コントラストの三分位で層別**して感度を出す（淡い粒子を落としていないかが要点）。
注釈が1枚も無ければ何もせず終了する。

出力: groundtruth_sensitivity.csv / .md
"""
import os, sys, csv, glob, importlib.util
from pathlib import Path
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ANN = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'ROI_annotation'))
GT = os.path.join(HERE, 'groundtruth')
sys.path.insert(0, ANN)
from auto_segment_v7 import load_dicom            # noqa: E402
spec = importlib.util.spec_from_file_location('pm', os.path.join(HERE, '30_particle_morphometry.py'))
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)

MATCH_MM = 0.5


def seeds_from(fname, case, cat, file):
    out = []
    p = os.path.join(HERE, fname)
    if not os.path.exists(p):
        return out
    for r in csv.DictReader(open(p)):
        if r.get('case') == case and r.get('category') == cat and r.get('file') == file:
            try:
                out.append((float(r['cy']), float(r['cx'])))
            except (KeyError, ValueError):
                pass
    return out


def main():
    idx = list(csv.DictReader(open(os.path.join(GT, 'index.csv'))))
    rows = []
    for rec in idx:
        af = os.path.join(GT, f"annotate_{rec['name']}.csv")
        if not os.path.exists(af):
            continue
        ann = []
        for r in csv.DictReader(open(af)):
            try:
                ann.append((float(r['y']) + float(rec['r0']), float(r['x']) + float(rec['c0'])))
            except (KeyError, ValueError):
                pass
        if not ann:
            continue
        px_mm = float(rec['px_mm'])
        img, det, _, *_ = load_dicom(Path(os.path.join(ANN, rec['case'], rec['file'])))
        # 注釈点の局所コントラスト（層別に使う）
        cons = []
        for y, x in ann:
            m = pm.measure_particle(det, y, x, 3, px_mm)
            cons.append(m['contrast'] if m else np.nan)
        cons = np.array(cons, float)
        tert = np.nanpercentile(cons[np.isfinite(cons)], [33, 67]) if np.isfinite(cons).sum() > 5 \
            else [np.nan, np.nan]
        for det_name, fn in (('v7', 'particle_morphometry_particles.csv'),
                             ('Ref-1', 'particle_morphometry_particles_ref.csv'),
                             ('no shape gate', 'particle_morphometry_particles_nogate.csv')):
            S = seeds_from(fn, rec['case'], rec['category'], rec['file'])
            if not S:
                continue
            A = np.array(S)
            for (y, x), c in zip(ann, cons):
                d = np.hypot(A[:, 0] - y, A[:, 1] - x).min() * px_mm
                band = ('low' if c < tert[0] else 'high' if c > tert[1] else 'mid') \
                    if np.isfinite(c) and np.isfinite(tert[0]) else 'na'
                rows.append(dict(name=rec['name'], category=rec['category'], detector=det_name,
                                 contrast=c, band=band, hit=int(d <= MATCH_MM)))
    if not rows:
        print('注釈ファイル（groundtruth/annotate_*.csv）が見つからないため何もしませんでした。')
        return
    with open(os.path.join(HERE, 'groundtruth_sensitivity.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

    L = ['# Sensitivity against reader annotation', '',
         f'Reader-annotated calcifications were matched to detector seeds within {MATCH_MM} mm. '
         'Sensitivity is stratified by the local contrast of the annotated particle, because the '
         'concern is specifically that faint particles are lost.', '',
         '| Detector | Contrast tertile | Annotated | Detected | Sensitivity |',
         '|---|---|---:|---:|---:|']
    dets = sorted({r['detector'] for r in rows})
    for d in dets:
        for band in ('low', 'mid', 'high', 'na'):
            sub = [r for r in rows if r['detector'] == d and r['band'] == band]
            if not sub:
                continue
            h = sum(r['hit'] for r in sub)
            L.append(f'| {d} | {band} | {len(sub)} | {h} | {h/len(sub)*100:.0f}% |')
        sub = [r for r in rows if r['detector'] == d]
        h = sum(r['hit'] for r in sub)
        L.append(f'| **{d}** | **all** | **{len(sub)}** | **{h}** | **{h/len(sub)*100:.0f}%** |')
    open(os.path.join(HERE, 'groundtruth_sensitivity.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
