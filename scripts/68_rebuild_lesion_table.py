#!/usr/bin/env python3
"""
68_rebuild_lesion_table.py — 検体MGを修正版に差し替えた病変単位テーブルを作り直す

30番は *_candidate_points.csv（v7 の生出力）から読むため、容器の縁を除外した
検体MG の粒子を反映できない。ここでは統合済みの粒子ファイル
particle_morphometry_particles.csv（検体MGは 67番の修正版）から、
30番と**同一の集計関数** pm.aggregate を使って病変単位テーブルを作り直す。

30番が付ける付随情報（px_mm, view, laterality, n_seeds, ROI面積など）は
既存の particle_morphometry_lesion.csv から引き継ぎ、特徴量だけ置き換える。

出力: particle_morphometry_lesion.csv（バックアップを作ってから上書き）
"""
import os, csv, shutil, importlib.util, collections
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('pm', os.path.join(HERE, '30_particle_morphometry.py'))
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)

LES = os.path.join(HERE, 'particle_morphometry_lesion.csv')
PART = os.path.join(HERE, 'particle_morphometry_particles.csv')


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def main():
    shutil.copy(LES, LES.replace('.csv', '_PREFIX_backup.csv'))
    old = list(csv.DictReader(open(LES)))
    by = {(r['case'], r['category'], r['file']): r for r in old}

    parts = collections.defaultdict(list)
    for r in csv.DictReader(open(PART)):
        k = (r['case'], r['category'], r['file'])
        d = {}
        for kk in ('iw_size_mm', 'fwhm_diam_mm', 'area_mm2', 'elongation', 'solidity',
                   'peak', 'bg', 'contrast', 'cnr', 'sharpness_per_mm'):
            d[kk] = f(r.get(kk))
        d['shape_ok'] = r.get('shape_ok') == '1'
        d['edge_touch'] = r.get('edge_touch') == '1'
        d['in_cluster'] = int(r.get('in_cluster', 0) or 0)
        d['cy'], d['cx'] = f(r.get('cy')), f(r.get('cx'))
        parts[k].append(d)

    out, n_new = [], 0
    for k, ps in sorted(parts.items()):
        base = dict(by.get(k, {}))
        px_mm = f(base.get('px_mm')) if base.get('px_mm') else np.nan
        if not np.isfinite(px_mm):
            continue
        if len(ps) < pm.MIN_PARTICLES_FOR_LESION:
            continue
        les = pm.aggregate(ps, px_mm)
        cl = [p for p in ps if p['in_cluster']]
        les['n_in_cluster'] = len(cl)
        if len(cl) >= pm.MIN_PARTICLES_FOR_LESION:
            for kk, v in pm.aggregate(cl, px_mm).items():
                les[f'cl_{kk}'] = v
        # 30番が付ける付随列は既存から引き継ぐ
        for kk in ('px_mm', 'view', 'laterality', 'image_type', 'n_seeds',
                   'manual_roi_area_mm2', 'tissue_area_mm2'):
            if kk in base:
                les[kk] = base[kk]
        les.update(case=k[0], category=k[1], file=k[2])
        out.append(les)
        if k[1][0] == '③':
            n_new += 1

    keys = []
    for r in out:
        for kk in r:
            if kk not in keys:
                keys.append(kk)
    lead = [kk for kk in ('case', 'category', 'file') if kk in keys]
    keys = lead + [kk for kk in keys if kk not in lead]
    with open(LES, 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=keys); w.writeheader(); w.writerows(out)
    print(f'wrote particle_morphometry_lesion.csv （{len(out)} 行、うち検体MG {n_new}）')
    print(f'  旧: {len(old)} 行')


if __name__ == '__main__':
    main()
