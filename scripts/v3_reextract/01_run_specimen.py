#!/usr/bin/env python3
"""
01_run_specimen.py — 検体撮影（③）36例を v3 検出器で処理し、粒子 CSV と旧版との比較を書く

入力  : ROI_annotation/case*/③*.dcm（case01_R だけは下記の差し替え）
出力  : particles_specimen_v3.csv … 粒子単位（旧 particle_morphometry_particles.csv と同じ列＋追加列）
        specimen_v3_by_case.csv  … 症例ごとの粒子数（新・旧）と検出器の診断値
        run_log.txt               … 実行ログ

画像の差し替え（case01_R）：
  ROI_annotation/case01_R/③検体MG_CC_R.dcm は同じ検査の元の DICOM の3枚目（IM-…-0003）と同一で、
  組織片が写っていない（容器の外を撮った画像）。同じ検査の1・2枚目（IM-…-0001・0002）には組織片が写っており、
  組織片が重ならず見やすい 0002 を使う。

画素間隔：
  mm の列はすべて被写体面（検出器面の画素間隔 ÷ 拡大率）で計算する。古い装置は拡大撮影（拡大率 1.8、
  被写体面 約 0.031 mm）、新しい装置は 1.07（約 0.093 mm）。旧版（v2）は検出器面の値（0.0555 / 0.1 mm）を
  そのまま使っていた。検出器面の値は px_mm_detector、拡大率は mag_factor に残す。
"""
import csv, glob, json, os, sys, time, hashlib
from pathlib import Path
import numpy as np
import pydicom

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]                          # マンモトーム石灰化/
ANN = ROOT / 'ROI_annotation'
sys.path.insert(0, str(ANN)); sys.path.insert(0, str(HERE))
import warnings; warnings.filterwarnings('ignore')
from auto_segment_v7 import load_dicom          # noqa: E402
import specimen_detector as sd                  # noqa: E402

OVERRIDE = {
    'case01_R': ROOT / os.environ.get('CASE01_R_SPECIMEN', 'private/case01_R_specimen.dcm'),
}
OLD = ROOT / 'outputs' / 'part3' / 'v2' / 'particle_morphometry_particles.csv'
CAT = '③検体MG'


def dedupe(parts):
    """同じ粒子を2つの種から測ったものは、コントラストの高い方だけ残す。"""
    parts = sorted(parts, key=lambda p: -p['contrast'])
    kept = []
    for p in parts:
        r = p['fwhm_diam_mm'] / 2 / p['px_mm']
        if any(np.hypot(p['cy'] - q['cy'], p['cx'] - q['cx']) < max(r, q['fwhm_diam_mm'] / 2 / q['px_mm'], 1.5)
               for q in kept):
            continue
        kept.append(p)
    return kept


def main():
    old_n, old_ok = {}, {}
    for r in csv.DictReader(open(OLD)):
        if r['category'][0] == '③':
            old_n[r['case']] = old_n.get(r['case'], 0) + 1
            old_ok[r['case']] = old_ok.get(r['case'], 0) + int(r['shape_ok'])

    rows, summ = [], []
    log = open(HERE / 'run_log.txt', 'w')
    for cdir in sorted(glob.glob(str(ANN / 'case*'))):
        case = os.path.basename(cdir)
        f = Path(OVERRIDE.get(case) or sorted(glob.glob(os.path.join(cdir, '③*.dcm')))[0])
        t0 = time.time()
        _, det, px_det, *_ = load_dicom(f)
        px_mm, mag = sd.object_px_mm(pydicom.dcmread(str(f), stop_before_pixels=True), px_det)
        seeds, o = sd.detect(det, px_mm, return_maps=True)
        parts = []
        for y, x, d, snr, rels in seeds:
            m = sd.measure_particle(det, o['tissue'], y, x, d / px_mm / 2, px_mm)
            if not m:
                continue
            m.update(px_mm=px_mm, px_mm_detector=px_det, mag_factor=mag, snr=snr, **{f'rel_s{i + 1}': v for i, v in enumerate(rels)})
            parts.append(m)
        parts = dedupe(parts)
        rel = os.path.relpath(f, ROOT)
        for p in parts:
            p.update(case=case, category=CAT, file=f.name, dicom_path=rel, in_cluster=1)
            rows.append(p)
        n_ok = sum(p['shape_ok'] for p in parts)
        s = dict(case=case, dicom_path=rel, px_mm=round(px_mm, 6), px_mm_detector=round(px_det, 6), mag_factor=mag,
                 n_seeds=len(seeds), n_particles=len(parts), n_shape_ok=n_ok,
                 old_n_particles=old_n.get(case, 0), old_n_shape_ok=old_ok.get(case, 0),
                 tissue_area_mm2=round(float(o['tissue'].sum()) * px_mm ** 2, 1),
                 noise=round(o.get('noise', float('nan')), 5), D=round(o.get('D', float('nan')), 5),
                 overridden=int(case in OVERRIDE), sec=round(time.time() - t0, 1))
        summ.append(s)
        msg = (f"{case:9s} px {px_mm:.4f}  新 {len(parts):4d}（形 {n_ok:4d}）  旧 {s['old_n_particles']:4d}（形 {s['old_n_shape_ok']:4d}）"
               f"  組織 {s['tissue_area_mm2']:7.1f} mm²  {s['sec']:5.1f}s")
        print(msg, flush=True); log.write(msg + '\n'); log.flush()

    lead = ['case', 'category', 'file', 'cy', 'cx', 'fwhm_diam_mm', 'iw_size_mm', 'elongation', 'solidity',
            'sharpness_per_mm', 'contrast', 'cnr', 'shape_ok', 'area_mm2', 'peak', 'bg', 'edge_touch', 'in_cluster',
            'px_mm', 'px_mm_detector', 'mag_factor', 'snr', 'rel_s1', 'rel_s2', 'rel_s3', 'dicom_path']
    with open(HERE / 'particles_specimen_v3.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=lead); w.writeheader(); w.writerows(rows)
    with open(HERE / 'specimen_v3_by_case.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0])); w.writeheader(); w.writerows(summ)
    det_hash = hashlib.sha256(open(HERE / 'specimen_detector.py', 'rb').read()).hexdigest()
    meta = dict(detector_sha256=det_hash, params=sd.PARAMS, n_cases=len(summ), n_particles=len(rows),
                override={k: os.path.relpath(v, ROOT) for k, v in OVERRIDE.items()})
    (HERE / 'run_meta.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1))
    msg = f"\n合計 {len(rows)} 粒子 / {len(summ)} 例  detector sha256 {det_hash[:12]}"
    print(msg); log.write(msg + '\n'); log.close()


if __name__ == '__main__':
    main()
