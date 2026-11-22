#!/usr/bin/env python3
"""
01_build.py — 構成ごとの入力（粒子・病変テーブル・大域参照コントラスト・解析マスタ）を作る

構成は common.CONFIGS（DECISIONS.md）。各構成で work/<構成>/ に次を書く：
  particle_morphometry_particles.csv  … v2 と同じ列。v3 は凍結粒子を校正・下限に従って換算
  particle_morphometry_lesion.csv     … 30番の aggregate で集計（68番と同じ手順）。①は v2 のまま
  index_cluster_globalref.csv         … 70番と同じ式（粒子の peak と v7 の tissue_p90_ref）
  analysis_master.csv                 … 32番を編集せずに実行（病変テーブルの読み込み元だけ差し替え）

使い方: python3 01_build.py [構成 ...]（省略時は全構成）
"""
import os, sys, csv, math, collections
import numpy as np
import common as C

PART_KEYS = ('iw_size_mm', 'fwhm_diam_mm', 'area_mm2', 'elongation', 'solidity',
             'peak', 'bg', 'contrast', 'cnr', 'sharpness_per_mm')
V2_PART_COLS = ['case', 'category', 'file', 'cy', 'cx', 'area_mm2', 'fwhm_diam_mm', 'iw_size_mm',
                'elongation', 'solidity', 'peak', 'bg', 'contrast', 'cnr', 'sharpness_per_mm',
                'edge_touch', 'shape_ok', 'in_cluster']


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def v3_particles(cfg):
    """凍結粒子を構成に従って換算する。返り値は v2 と同じ列＋px_mm・mag_factor。"""
    out, n_drop = [], 0
    for fn in ('particles_mag_v3.csv', 'particles_specimen_v3.csv'):
        for r in C.read_csv(os.path.join(C.V3X, fn)):
            px_obj, px_det, mf = f(r['px_mm']), f(r['px_mm_detector']), f(r['mag_factor'])
            if cfg['calib'] == 'detector':
                s, px = px_det / px_obj, px_det        # = mag_factor（丸めの差を避けて画素間隔の比で換算）
            else:
                s, px = 1.0, px_obj
            d = {k: r[k] for k in V2_PART_COLS}
            d['fwhm_diam_mm'] = f(r['fwhm_diam_mm']) * s
            d['iw_size_mm'] = f(r['iw_size_mm']) * s
            d['area_mm2'] = f(r['area_mm2']) * s * s
            d['sharpness_per_mm'] = f(r['sharpness_per_mm']) / s
            d['px_mm'] = px
            d['mag_factor'] = mf
            if cfg['floor_mm'] and r['category'].startswith('③') and d['fwhm_diam_mm'] < cfg['floor_mm']:
                n_drop += 1
                continue
            out.append(d)
    return out, n_drop


def by_case_extras():
    ex = {}
    for r in C.read_csv(os.path.join(C.V3X, 'mag_v3_by_case.csv')):
        ex[(r['case'], '②')] = dict(n_seeds=r['n_seeds'], manual_roi_area_mm2=r['roi_area_mm2'])
    for r in C.read_csv(os.path.join(C.V3X, 'specimen_v3_by_case.csv')):
        ex[(r['case'], '③')] = dict(n_seeds=r['n_seeds'], tissue_area_mm2=r['tissue_area_mm2'])
    return ex


def build_lesions(parts, px_of, pm, extras, v2_les):
    """68番と同じ：粒子を (case, category, file) で束ね、30番の aggregate で集計する。
    30番と同じく、最低粒子数に満たない病変も粒子数だけの行を残す。"""
    g = collections.defaultdict(list)
    for r in parts:
        if r['category'].startswith('①'):
            continue
        d = {kk: f(r.get(kk)) for kk in PART_KEYS}
        d['shape_ok'] = str(r.get('shape_ok')) == '1'
        d['edge_touch'] = str(r.get('edge_touch')) == '1'
        d['in_cluster'] = int(float(r.get('in_cluster', 0) or 0))
        d['cy'], d['cx'] = f(r.get('cy')), f(r.get('cx'))
        g[(r['case'], r['category'], r['file'])].append(d)
    out = []
    for k, ps in sorted(g.items()):
        px_mm = px_of(k)
        if not np.isfinite(px_mm):
            raise SystemExit(f'{k} の px_mm が無い')
        les = pm.aggregate(ps, px_mm)
        cl = [p for p in ps if p['in_cluster']]
        les['n_in_cluster'] = len(cl)
        if len(cl) >= pm.MIN_PARTICLES_FOR_LESION:
            for kk, v in pm.aggregate(cl, px_mm).items():
                les[f'cl_{kk}'] = v
        les['px_mm'] = px_mm
        les.update(extras.get((k[0], k[1][0]), {}))
        les.update(case=k[0], category=k[1], file=k[2])
        out.append(les)
    # ①生検前MG は作り直していないので v2 のまま
    out += [r for r in v2_les if r['category'].startswith('①')]
    return out


def globalref(parts):
    """70番と同じ式。v3 の粒子は v7 の候補点と座標が一致しないので、粒子の peak
    （計測窓の最大値。v7 の intensity_max は検出成分の最大値で、一部の粒子で値が違う）と、
    同じ画像の v7 の tissue_p90_ref を使う。v2 の粒子で両者を比べた差は比で最大 0.015。"""
    cl = collections.defaultdict(list)
    for r in parts:
        if r['category'].startswith('②') and str(r['in_cluster']) == '1':
            cl[(r['case'], r['file'])].append(f(r['peak']))
    out = []
    for (case, file), pk in sorted(cl.items()):
        cp = os.path.join(C.ROI_DIR, case, os.path.splitext(file)[0] + '_candidate_points.csv')
        ref = f(C.read_csv(cp)[0]['tissue_p90_ref'])
        pk = np.array(pk)
        out.append(dict(case_num=int(''.join(ch for ch in case.split('_')[0] if ch.isdigit())),
                        mag_cl_v7_n=len(pk),
                        mag_cl_v7_contrast_globalref=float(np.median(pk - ref)),
                        mag_cl_v7_ratio_globalref=float(np.median(pk / max(ref, 1e-6)))))
    return out


def build(cfg_name):
    cfg = C.CONFIGS[cfg_name]
    d = C.workdir(cfg_name)
    C.copy_unchanged(d)
    pm = C.load_v2('30_particle_morphometry.py')
    pm.MIN_PARTICLES_FOR_LESION = cfg['min_n']
    v2_les = C.read_csv(os.path.join(C.V2, 'particle_morphometry_lesion.csv'))

    if cfg['source'] == 'v2':
        parts = C.read_csv(os.path.join(C.V2, 'particle_morphometry_particles.csv'))
        n_drop = 0
        px = {(r['case'], r['category'], r['file']): f(r['px_mm']) for r in v2_les}
        px_of = lambda k: px.get(k, np.nan)
        extras = {}
        v2by = {(r['case'], r['category'], r['file']): r for r in v2_les}
        for k, r in v2by.items():
            extras[(k[0], k[1][0])] = {kk: r[kk] for kk in ('view', 'laterality', 'image_type', 'n_seeds',
                                                           'manual_roi_area_mm2', 'tissue_area_mm2') if kk in r}
    else:
        parts, n_drop = v3_particles(cfg)
        px = {}
        for r in parts:
            px.setdefault((r['case'], r['category'], r['file']), r['px_mm'])
        px_of = lambda k: px.get(k, np.nan)
        extras = by_case_extras()
    C.write_csv(os.path.join(d, 'particle_morphometry_particles.csv'), parts, lead=('case', 'category', 'file'))

    les = build_lesions(parts, px_of, pm, extras, v2_les)
    les_path = os.path.join(d, 'particle_morphometry_lesion.csv')
    C.write_csv(les_path, les, lead=('case', 'category', 'file'))

    if cfg['source'] == 'v2':
        C.load_v2('70_index_cluster_globalref.py', here=d).main()   # v2 は候補点と一致するので 70番そのもの
    else:
        C.write_csv(os.path.join(d, 'index_cluster_globalref.csv'), globalref(parts))

    m32 = C.load_v2('32_build_analysis_master.py', here=d, MORPH=les_path)
    m32.main()

    n_sp = sum(1 for r in parts if r['category'].startswith('③'))
    n_mg = sum(1 for r in parts if r['category'].startswith('②') and str(r['in_cluster']) == '1')
    print(f'[{cfg_name}] 粒子：検体 {n_sp}（下限で除外 {n_drop}）、拡大 index cluster {n_mg} → {d}')


def main():
    C.verify_frozen()
    for cfg in (sys.argv[1:] or list(C.CONFIGS)):
        build(cfg)


if __name__ == '__main__':
    main()
