#!/usr/bin/env python3
"""
70_index_cluster_globalref.py — 大域参照コントラストを index cluster の粒子だけで計算し直す

32番の mag_v7_*_globalref は *_candidate_points.csv（クラスタ選択前の全候補）から計算しており、
index cluster 以外の石灰化を含む。本文の主定義（index cluster）にそろえるため、
particle_morphometry_particles.csv の in_cluster=1 の粒子と座標（cy, cx）が一致する候補点だけを使い、
同じ式（median(imax − tissue_p90_ref)、median(imax / tissue_p90_ref)）で計算する。

座標は画素単位で完全一致する（2026-10-18 確認：拡大撮影36病変すべて距離0）。
一致しない粒子があれば止める。

出力: index_cluster_globalref.csv（case_num, mag_cl_v7_n, mag_cl_v7_contrast_globalref,
      mag_cl_v7_ratio_globalref）
"""
import os, csv, re
from collections import defaultdict
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
ROI_DIR = os.path.join(ROOT, 'ROI_annotation')


def main():
    cl = defaultdict(set)
    with open(os.path.join(HERE, 'particle_morphometry_particles.csv')) as f:
        for r in csv.DictReader(f):
            if r['category'].startswith('②') and r['in_cluster'] == '1':
                cl[(r['case'], r['file'])].add((int(round(float(r['cy']))), int(round(float(r['cx'])))))

    out = []
    for (case, file), pts in sorted(cl.items()):
        cp = os.path.join(ROI_DIR, case, os.path.splitext(file)[0] + '_candidate_points.csv')
        rows = list(csv.DictReader(open(cp)))
        idx = {(int(float(x['cy'])), int(float(x['cx']))): x for x in rows}
        miss = [p for p in pts if p not in idx]
        if miss:
            raise SystemExit(f'{case}/{file}: index cluster の粒子 {len(miss)} 個が候補点と一致しない')
        sel = [idx[p] for p in pts]
        imax = np.array([float(x['intensity_max']) for x in sel])
        ref = float(rows[0]['tissue_p90_ref'])
        out.append(dict(case_num=int(re.sub(r'\D', '', case.split('_')[0])),
                        mag_cl_v7_n=len(sel),
                        mag_cl_v7_contrast_globalref=float(np.median(imax - ref)),
                        mag_cl_v7_ratio_globalref=float(np.median(imax / max(ref, 1e-6)))))

    fn = os.path.join(HERE, 'index_cluster_globalref.csv')
    with open(fn, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f'wrote {os.path.basename(fn)} ({len(out)} lesions)')


if __name__ == '__main__':
    main()
