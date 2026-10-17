#!/usr/bin/env python3
"""
56_v7_nogate.py — v7 検出器の「形状ゲート2行」だけを外して院内画像を再検出する

背景（Step 0 の発見C）：
  auto_segment_v7.detect_microcalcs_v7 は候補領域に対して
      if region.eccentricity >= 0.85: continue
      if region.solidity   <  0.75: continue
  という**ハードな形状ゲート**を持つ。細長い／不整形な粒子は検出段階で棄却される。
  これは原稿に未開示であり、院内側の形状指標（とくに伸長）の分散を切り詰め、
  信頼性を押し下げている可能性がある。

この実験の設計思想：
  検出器を作り直すと「設計が違う」という交絡が入る。ここでは **その2行だけ**を外し、
  他（多スケールtop-hat × Hessian blobness、percentile 97 閾値、面積帯、
  組織マスク、クラスタ選別、そして 30番の FWHM 計測）を完全に同一に保つ。
  これにより形状ゲートの効果だけを単離できる。

出力（既存ファイルは一切上書きしない）：
  particle_morphometry_particles_nogate.csv   粒子単位（30番と同一スキーマ）
  v7_nogate_counts.csv                        画像単位の粒子数比較
"""
import os, sys, csv, glob, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
ANN = os.path.join(ROOT, 'ROI_annotation')
sys.path.insert(0, ANN)

import auto_segment_v7 as v7                      # noqa: E402
from skimage import measure, morphology           # noqa: E402

# 計測は 30番をそのまま使う（計測器は凍結する）
spec = importlib.util.spec_from_file_location(
    'pm', os.path.join(HERE, '30_particle_morphometry.py'))
pm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pm)

CATEGORY_PREFIX = {'①': '①生検前MG', '②': '②拡大MG', '③': '③検体MG'}


def detect_nogate(img, tissue_mask, px_mm,
                  radii_mm=(0.1, 0.2, 0.4, 0.8),
                  sigmas_mm=(0.05, 0.1, 0.2, 0.4),
                  s_percentile=97.0):
    """detect_microcalcs_v7 と同一。ただし eccentricity / solidity のゲートを外す。

    v7 との差分はこの関数内の2つの continue を削除した点のみ。融合スコア、閾値、
    面積帯、返り値のスキーマはすべて v7 と一致させる。
    """
    radii_px = [max(1, int(round(r / px_mm))) for r in radii_mm]
    sigmas_px = [max(0.7, s / px_mm) for s in sigmas_mm]

    T = v7._multiscale_tophat(img, radii_px)
    H = np.max(np.stack([v7._hessian_blobness(img, s) for s in sigmas_px]), axis=0)
    S = T * H * tissue_mask

    if not np.any(S > 0):
        return np.zeros_like(img, dtype=bool), []

    pos = S[S > 0]
    s_thr = np.percentile(pos, s_percentile) if len(pos) >= 50 else pos.min()
    candidates = morphology.binary_opening((S >= s_thr) & tissue_mask,
                                           morphology.disk(1))

    r_min = max(int(v7.CALC_MIN_DIAMETER_MM / 2 / px_mm), 1)
    r_max = max(int(v7.CALC_MAX_DIAMETER_MM / 2 / px_mm), 3)
    min_area = max(int(np.pi * r_min ** 2), 2)
    max_area = int(np.pi * r_max ** 2)

    labeled = measure.label(candidates)
    parts, kept = [], np.zeros_like(candidates)
    for region in measure.regionprops(labeled, intensity_image=img):
        if not (min_area <= region.area <= max_area):
            continue
        # ---- v7 の形状ゲートはここで適用されない（本実験の唯一の差分）----
        y, x = region.centroid
        kept[labeled == region.label] = True
        parts.append({'cy': int(y), 'cx': int(x),
                      'eq_diameter_mm': float(region.equivalent_diameter * px_mm),
                      'solidity': float(region.solidity),
                      'eccentricity': float(region.eccentricity)})
    return kept, parts


def run_image(dcm_path, category):
    """1画像を v7 と同じ手順で処理する（検出だけ nogate 版）。"""
    img, img_det, px_mm, view, lat, itype = v7.load_dicom(dcm_path)

    if category == '①生検前MG':
        tissue, _ = v7.anatomy_screening_mg(img, px_mm, view, lat)
    elif category == '②拡大MG':
        tissue, _ = v7.anatomy_mag_mg(img, px_mm)
    else:
        tissue, _ = v7.anatomy_specimen_mg(img, px_mm, itype)

    mask, parts = detect_nogate(img_det, tissue, px_mm)
    if not parts:
        return None, [], px_mm

    import pandas as pd
    df = pd.DataFrame(parts)

    # クラスタ選別は v7 と同一パラメータ
    if category == '①生検前MG':
        dom, _ = v7.select_dominant_cluster(df, img.shape, px_mm,
                                            search_radius_mm=20.0, bw_mm=6.0)
        cmask, _ = v7.apply_cluster_rule(dom, img.shape, px_mm,
                                         min_particles=5, cluster_r_mm=5)
    elif category == '②拡大MG':
        dom, _ = v7.select_dominant_cluster(df, img.shape, px_mm,
                                            search_radius_mm=15.0, bw_mm=5.0)
        cmask, _ = v7.apply_cluster_rule(dom, img.shape, px_mm,
                                         min_particles=3, cluster_r_mm=7)
    else:
        cmask = v7.particles_union_mask(mask, img.shape, px_mm, close_mm=2.0)

    # 計測は 30番（凍結）
    out = []
    for p in parts:
        cy, cx = float(p['cy']), float(p['cx'])
        m = pm.measure_particle(img_det, cy, cx,
                                p['eq_diameter_mm'] / px_mm / 2, px_mm)
        if not m:
            continue
        m['in_cluster'] = int(bool(cmask[min(int(cy), cmask.shape[0] - 1),
                                         min(int(cx), cmask.shape[1] - 1)]))
        m['det_eccentricity'] = p['eccentricity']
        m['det_solidity'] = p['solidity']
        # v7 の形状ゲートなら棄却されていたか
        m['would_be_gated'] = int(p['eccentricity'] >= 0.85 or p['solidity'] < 0.75)
        out.append(m)
    return cmask, out, px_mm


def main():
    cases = sorted(glob.glob(os.path.join(ANN, 'case*')))
    rows, counts = [], []
    from pathlib import Path
    for cdir in cases:
        case = os.path.basename(cdir)
        for dcm in sorted(glob.glob(os.path.join(cdir, '*.dcm'))):
            fn = os.path.basename(dcm)
            cat = CATEGORY_PREFIX.get(fn[0])
            if cat is None:
                continue
            try:
                _, parts, px_mm = run_image(Path(dcm), cat)
            except Exception as e:
                print(f'  !! {case}/{fn}: {e}', flush=True)
                continue
            for m in parts:
                m.update(case=case, category=cat, file=fn)
                rows.append(m)
            n_all = len(parts)
            n_gated = sum(m['would_be_gated'] for m in parts)
            n_cl = sum(m['in_cluster'] for m in parts)
            n_cl_gated = sum(m['in_cluster'] and m['would_be_gated'] for m in parts)
            counts.append(dict(case=case, file=fn, category=cat, px_mm=px_mm,
                               n_nogate=n_all, n_would_be_gated=n_gated,
                               n_nogate_in_cluster=n_cl,
                               n_in_cluster_would_be_gated=n_cl_gated))
            print(f'{case}/{fn[:12]:14s} 検出 {n_all:4d}（うちv7なら棄却 {n_gated:3d}）'
                  f' index cluster {n_cl:4d}（棄却対象 {n_cl_gated:3d}）', flush=True)

    if not rows:
        print('粒子が得られなかった'); return
    keys = sorted({k for r in rows for k in r})
    with open(os.path.join(HERE, 'particle_morphometry_particles_nogate.csv'),
              'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    with open(os.path.join(HERE, 'v7_nogate_counts.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(counts[0].keys()))
        w.writeheader(); w.writerows(counts)
    print(f'\nwrote particle_morphometry_particles_nogate.csv ({len(rows)} 粒子)')
    print(f'wrote v7_nogate_counts.csv ({len(counts)} 画像)')


if __name__ == '__main__':
    main()
