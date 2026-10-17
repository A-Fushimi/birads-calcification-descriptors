#!/usr/bin/env python3
"""
67_specimen_dish_fix.py — 検体マンモグラフィの容器（シャーレ）の縁を除外して再検出する

発見した欠陥：
  検体撮影は組織片をシャーレ様の容器に入れて行う。容器の縁は細く明るい円環で、
  断片化すると検出器のサイズ帯（0.10–1.50 mm）にちょうど収まるため**縁が粒子として
  検出される**。一方、検体中の石灰化片は拡大されて大きく写り（等価直径の中央値は
  数 mm 規模）、上限 1.50 mm を超えて棄却される。
  結果として、36症例中11症例（31%）で粒子の過半が容器の縁にあり、
  全粒子の35%が縁に由来していた。形状指標の信頼性解析に入る16病変のうち4病変が該当。

対策（検体撮影にのみ適用）：
  1. 容器の内側だけを有効領域にする。容器＝最大の明るい連結領域として検出し、
     その外接円の半径を R として **r < 0.85R** に制限する（縁の円環を確実に外す）。
  2. サイズ上限を検体撮影用に引き上げる。投影マンモの 1.50 mm は接触撮影の想定であり、
     検体撮影では石灰化片がそのまま写るため上限が実態に合わない。
     ここでは **3.0 mm** とする（S1 の「3 mm 超は macrocalcification として除外」に合わせる）。

  ※ 検出のスコア・閾値（percentile 97）・計測（30番）は変更しない。
     変えるのは「どこを見るか（容器の内側）」と「どこまでを粒子とみなすか（サイズ上限）」だけ。

出力: particle_morphometry_particles_specfix.csv, specimen_dish_fix_audit.csv
"""
import os, sys, csv, glob, importlib.util
from pathlib import Path
import numpy as np
from skimage import measure, morphology

HERE = os.path.dirname(os.path.abspath(__file__))
ANN = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'ROI_annotation'))
sys.path.insert(0, ANN)
import auto_segment_v7 as v7                       # noqa: E402

spec = importlib.util.spec_from_file_location('pm', os.path.join(HERE, '30_particle_morphometry.py'))
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)

INNER_FRAC = 0.85          # 容器半径のこの割合より内側だけを使う
MAX_DIAM_MM_SPEC = 3.0     # 検体撮影のサイズ上限（投影マンモの 1.5 mm は不適合）


def dish_interior(det, px_mm):
    """容器の内側マスクと (中心, 半径) を返す。容器が見つからなければ全面を返す。"""
    body = morphology.remove_small_objects(det > np.percentile(det, 60), 5000)
    pr = measure.regionprops(measure.label(body))
    if not pr:
        return np.ones_like(det, bool), None
    big = max(pr, key=lambda r: r.area)
    cy, cx = big.centroid
    R = np.sqrt(big.area / np.pi)
    yy, xx = np.ogrid[:det.shape[0], :det.shape[1]]
    return ((yy - cy) ** 2 + (xx - cx) ** 2) <= (INNER_FRAC * R) ** 2, (cy, cx, R)


def detect_specimen(det, px_mm, interior):
    """v7 と同じスコア・閾値。有効領域を容器内側に限り、サイズ上限だけ引き上げる。"""
    radii_px = [max(1, int(round(r / px_mm))) for r in (0.1, 0.2, 0.4, 0.8)]
    sig_px = [max(0.7, s / px_mm) for s in (0.05, 0.1, 0.2, 0.4)]
    T = v7._multiscale_tophat(det, radii_px)
    H = np.max(np.stack([v7._hessian_blobness(det, s) for s in sig_px]), axis=0)
    S = T * H * interior
    if not np.any(S > 0):
        return []
    pos = S[S > 0]
    thr = np.percentile(pos, 97.0) if len(pos) >= 50 else pos.min()
    cand = morphology.binary_opening((S >= thr) & interior, morphology.disk(1))

    r_min = max(int(v7.CALC_MIN_DIAMETER_MM / 2 / px_mm), 1)
    r_max = max(int(MAX_DIAM_MM_SPEC / 2 / px_mm), 3)
    min_area, max_area = max(int(np.pi * r_min ** 2), 2), int(np.pi * r_max ** 2)
    out = []
    for reg in measure.regionprops(measure.label(cand), intensity_image=det):
        if not (min_area <= reg.area <= max_area):
            continue
        if reg.eccentricity >= 0.85 or reg.solidity < 0.75:   # v7 と同じ形状ゲート
            continue
        y, x = reg.centroid
        out.append((float(y), float(x), float(reg.equivalent_diameter * px_mm)))
    return out


def main():
    rows, audit = [], []
    for cdir in sorted(glob.glob(os.path.join(ANN, 'case*'))):
        case = os.path.basename(cdir)
        for f in sorted(glob.glob(os.path.join(cdir, '③*.dcm'))):
            fn = os.path.basename(f)
            try:
                img, det, px_mm, *_ = v7.load_dicom(Path(f))
                interior, dish = dish_interior(det, px_mm)
                seeds = detect_specimen(det, px_mm, interior)
                n_old = 0
                for y, x, d in seeds:
                    m = pm.measure_particle(det, y, x, d / px_mm / 2, px_mm)
                    if not m:
                        continue
                    m['in_cluster'] = 1          # 容器内側の全粒子を対象とする（v7 と同じ思想）
                    m.update(case=case, category='③検体MG', file=fn)
                    rows.append(m)
                if dish:
                    cy, cx, R = dish
                    rr = [np.hypot(y - cy, x - cx) / R for y, x, _ in seeds]
                    frac = float(np.mean([r > 0.9 for r in rr])) if rr else 0.0
                else:
                    frac = float('nan')
                audit.append(dict(case=case, file=fn, n_new=len(seeds),
                                  frac_rim_new=round(frac, 3),
                                  dish_R_mm=round(dish[2] * px_mm, 1) if dish else ''))
                print(f'{case:10s} 粒子 {len(seeds):5d}  縁の割合 {frac*100:4.0f}%', flush=True)
            except Exception as e:
                print(f'  !! {case}/{fn}: {e}', flush=True)
    if not rows:
        print('粒子が得られなかった'); return
    keys = sorted({k for r in rows for k in r})
    with open(os.path.join(HERE, 'particle_morphometry_particles_specfix.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    with open(os.path.join(HERE, 'specimen_dish_fix_audit.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(audit[0].keys())); w.writeheader(); w.writerows(audit)
    fr = [a['frac_rim_new'] for a in audit if np.isfinite(a['frac_rim_new'])]
    print(f'\nwrote particle_morphometry_particles_specfix.csv ({len(rows)} 粒子)')
    print(f'修正後の縁の割合: 中央値 {np.median(fr)*100:.0f}%  '
          f'（過半が縁の症例 {sum(1 for x in fr if x > 0.5)} / {len(fr)}）')


if __name__ == '__main__':
    main()
