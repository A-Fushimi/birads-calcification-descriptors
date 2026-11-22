#!/usr/bin/env python3
"""
69_nogate_specfix.py — 形状ゲート無しの検体検出を、容器縁修正のもとでやり直す

見つかった欠陥（codex 監査 2026-08-29、生データで確認）：
  S9b の Specimen 行は「v7（容器縁修正**済み**）」と「no gate（修正**前**）」を
  比べていた。粒子数の中央値は 51 対 26 で、差の大半は形状ゲートではなく
  容器縁修正の有無に由来する。したがってあの比較は形状ゲートを単離していない。
  （nogate ファイルの生成は 08-16 21:02、容器縁修正は 08-17 04:55）

対策：
  67番の検体用検出（容器内側 0.85R・サイズ上限 3.0 mm）から**形状ゲートの2行だけ**を
  外して再検出する。スコア・閾値・計測は 67番と同一。これで v7 と no gate の差は
  形状ゲートだけになる。

出力: particle_morphometry_particles_nogate_specfix.csv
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

sf = importlib.util.spec_from_file_location('sf', os.path.join(HERE, '67_specimen_dish_fix.py'))
S = importlib.util.module_from_spec(sf); sf.loader.exec_module(S)


def detect_specimen_nogate(det, px_mm, interior):
    """67番の detect_specimen と同一。形状ゲートの2行だけを外す。"""
    radii_px = [max(1, int(round(r / px_mm))) for r in (0.1, 0.2, 0.4, 0.8)]
    sig_px = [max(0.7, s / px_mm) for s in (0.05, 0.1, 0.2, 0.4)]
    T = v7._multiscale_tophat(det, radii_px)
    H = np.max(np.stack([v7._hessian_blobness(det, s) for s in sig_px]), axis=0)
    Sc = T * H * interior
    if not np.any(Sc > 0):
        return []
    pos = Sc[Sc > 0]
    thr = np.percentile(pos, 97.0) if len(pos) >= 50 else pos.min()
    cand = morphology.binary_opening((Sc >= thr) & interior, morphology.disk(1))
    r_min = max(int(v7.CALC_MIN_DIAMETER_MM / 2 / px_mm), 1)
    r_max = max(int(S.MAX_DIAM_MM_SPEC / 2 / px_mm), 3)
    min_area, max_area = max(int(np.pi * r_min ** 2), 2), int(np.pi * r_max ** 2)
    out = []
    for reg in measure.regionprops(measure.label(cand), intensity_image=det):
        if not (min_area <= reg.area <= max_area):
            continue
        # ← 67番にある形状ゲート（eccentricity>=0.85 / solidity<0.75）をここで外す
        gated = (reg.eccentricity >= 0.85 or reg.solidity < 0.75)
        y, x = reg.centroid
        out.append((float(y), float(x), float(reg.equivalent_diameter * px_mm), gated))
    return out


def main():
    rows = []
    for cdir in sorted(glob.glob(os.path.join(ANN, 'case*'))):
        case = os.path.basename(cdir)
        for f in sorted(glob.glob(os.path.join(cdir, '③*.dcm'))):
            fn = os.path.basename(f)
            try:
                img, det, px_mm, *_ = v7.load_dicom(Path(f))
                interior, _ = S.dish_interior(det, px_mm)
                seeds = detect_specimen_nogate(det, px_mm, interior)
                for y, x, d, gated in seeds:
                    m = pm.measure_particle(det, y, x, d / px_mm / 2, px_mm)
                    if not m:
                        continue
                    m['in_cluster'] = 1
                    m['would_be_gated'] = int(gated)
                    m.update(case=case, category='③検体MG', file=fn)
                    rows.append(m)
                print(f'{case:10s} 粒子 {len(seeds):5d}', flush=True)
            except Exception as e:
                print(f'  !! {case}/{fn}: {e}', flush=True)
    keys = sorted({k for r in rows for k in r})
    out = os.path.join(HERE, 'particle_morphometry_particles_nogate_specfix.csv')
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    print(f'\nwrote {os.path.basename(out)} ({len(rows)} 粒子)')


if __name__ == '__main__':
    main()
