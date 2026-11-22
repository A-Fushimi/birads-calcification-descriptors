#!/usr/bin/env python3
"""
05_run_mag.py — 拡大撮影（②）36例を v3 検出器（mag_detector.py）で処理し、粒子 CSV と旧版との比較を書く

範囲は手動 ROI（②*_manual_mask.nii.gz）＋ROI_MARGIN_MM。粒子はすべて index cluster（in_cluster = 1）。
計測は specimen_detector.measure_particle（30番と同じ定義。背景の制限なし、サイズ上限は mag_detector の MAX_DIAM_MM）。

出力: particles_mag_v3.csv（列は particles_specimen_v3.csv と同じ。rel_s1〜s3 は各スケールの残差/ノイズ）,
      mag_v3_by_case.csv（新旧の粒子数。旧は v2 の in_cluster = 1）, mag_run_meta.json, mag_run_log.txt
"""
import csv, glob, json, os, sys, time, hashlib
from pathlib import Path
import numpy as np
import nibabel as nib
import pydicom

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ANN = ROOT / 'ROI_annotation'
sys.path.insert(0, str(ANN)); sys.path.insert(0, str(HERE))
import warnings; warnings.filterwarnings('ignore')
from auto_segment_v7 import load_dicom          # noqa: E402
import specimen_detector as sd                  # noqa: E402
import mag_detector as md                       # noqa: E402

OLD = ROOT / 'outputs' / 'part3' / 'v2' / 'particle_morphometry_particles.csv'
CAT = '②拡大MG'


def dedupe(parts):
    """種の間隔（PEAK_SEP_MM）より近い重複だけを除く。密な石灰化群では隣の粒子の FWHM 半径の内側にも
    別の石灰化があるため、FWHM 半径で除くと取りこぼす（v3.0 で確認）。"""
    parts = sorted(parts, key=lambda p: -p['contrast'])
    kept = []
    for p in parts:
        sep = md.PARAMS['PEAK_SEP_MM'] / p['px_mm']
        if any(np.hypot(p['cy'] - q['cy'], p['cx'] - q['cx']) < sep for q in kept):
            continue
        kept.append(p)
    return kept


def main():
    old_n, old_ok = {}, {}
    for r in csv.DictReader(open(OLD)):
        if r['category'][0] == '②' and r['in_cluster'] == '1':
            old_n[r['case']] = old_n.get(r['case'], 0) + 1
            old_ok[r['case']] = old_ok.get(r['case'], 0) + int(r['shape_ok'])
    rows, summ = [], []
    log = open(HERE / 'mag_run_log.txt', 'w')
    for cdir in sorted(glob.glob(str(ANN / 'case*'))):
        case = os.path.basename(cdir)
        fs = sorted(glob.glob(os.path.join(cdir, '②*.dcm')))
        assert len(fs) == 1, case
        f = Path(fs[0])
        t0 = time.time()
        _, det, px_det, *_ = load_dicom(f)
        px_mm, mag = sd.object_px_mm(pydicom.dcmread(str(f), stop_before_pixels=True), px_det)
        roi = np.squeeze(np.asarray(nib.load(str(f)[:-4] + '_manual_mask.nii.gz').dataobj))
        roi = (roi.T if roi.shape != det.shape else roi) > 0
        seeds, o = md.detect(det, px_mm, roi, return_maps=True)
        everything = np.ones(det.shape, bool)
        parts = []
        for y, x, d, snr, rels in seeds:
            m = sd.measure_particle(det, everything, y, x, d / px_mm / 2, px_mm, max_diam_mm=md.PARAMS['MAX_DIAM_MM'])
            if not m:
                continue
            m.update(px_mm=px_mm, px_mm_detector=px_det, mag_factor=mag, snr=snr,
                     **{f'rel_s{i + 1}': v for i, v in enumerate(rels)})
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
                 roi_area_mm2=round(float(roi.sum()) * px_mm ** 2, 1), noise=round(o['noise'], 5),
                 sec=round(time.time() - t0, 1))
        summ.append(s)
        msg = (f"{case:9s} 新 {len(parts):4d}（形 {n_ok:4d}）  旧 {s['old_n_particles']:4d}（形 {s['old_n_shape_ok']:4d}）"
               f"  ROI {s['roi_area_mm2']:7.1f} mm²  {s['sec']:4.1f}s")
        print(msg, flush=True); log.write(msg + '\n'); log.flush()
    lead = ['case', 'category', 'file', 'cy', 'cx', 'fwhm_diam_mm', 'iw_size_mm', 'elongation', 'solidity',
            'sharpness_per_mm', 'contrast', 'cnr', 'shape_ok', 'area_mm2', 'peak', 'bg', 'edge_touch', 'in_cluster',
            'px_mm', 'px_mm_detector', 'mag_factor', 'snr', 'rel_s1', 'rel_s2', 'rel_s3', 'dicom_path']
    with open(HERE / 'particles_mag_v3.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=lead); w.writeheader(); w.writerows(rows)
    with open(HERE / 'mag_v3_by_case.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0])); w.writeheader(); w.writerows(summ)
    h = hashlib.sha256(open(HERE / 'mag_detector.py', 'rb').read()).hexdigest()
    (HERE / 'mag_run_meta.json').write_text(json.dumps(dict(detector_sha256=h, params=md.PARAMS, n_cases=len(summ),
                                                            n_particles=len(rows)), ensure_ascii=False, indent=1))
    msg = f"\n合計 {len(rows)} 粒子 / {len(summ)} 例  mag_detector sha256 {h[:12]}"
    print(msg); log.write(msg + '\n'); log.close()


if __name__ == '__main__':
    main()
