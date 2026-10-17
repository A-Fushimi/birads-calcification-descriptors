#!/usr/bin/env python3
"""
37_cbis_particle_morphometry.py — CBIS-DDSM の放射線科医ラベル付き病変に粒子計測を適用

目的：自施設36例で得た「BI-RADS 形態記述子は粒子形状ではなくコントラスト・粒子数に対応する」
という所見を、放射線科医がラベルを付けた公開データ 1,871 病変で外部検証する。

CBIS-DDSM の構造上の注意
  ・各病変ディレクトリの "cropped images" シリーズに2ファイルが入る：
    大きい方（数千×数千, 8bit）= ROI マスク（全体像座標系）、小さい方（数百×数百, 16bit）= 病変クロップ。
    マスクはクロップと座標系が違うため、**クロップ画像そのものを解析対象**とする
    （クロップは ROI のバウンディングボックスで定義されているため病変を含む）。
  ・PixelSpacing が入っていない（DDSM はフィルムのデジタイズで 42–50 µm と装置依存）。
    したがって **無次元の指標（伸長・solidity・CV・エントロピー・コントラスト比）を主**とし、
    絶対サイズと 1/mm 単位の鮮鋭度は px 単位のまま補助的に扱う。

出力: cbis_particle_morphometry.csv（病変単位）
"""
import os, sys, csv, glob, math, importlib.util
import numpy as np
import pydicom
from skimage import feature, morphology, filters

HERE = os.path.dirname(os.path.abspath(__file__))
# --- packaged-copy path resolution: fall back to ../results for inputs ---
def _pkg_path(fn, _here=None):
    import os
    here = _here or os.path.dirname(os.path.abspath(__file__))
    p = os.path.join(here, fn)
    if os.path.exists(p):
        return p
    alt = os.path.abspath(os.path.join(here, '..', 'results', fn))
    return alt if os.path.exists(alt) else p

TCIA = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', 'TCIA'))

# 30_particle_morphometry.py から計測関数を再利用（同一の測り方を保証する）
spec = importlib.util.spec_from_file_location('pm', os.path.join(HERE, '30_particle_morphometry.py'))
pm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pm)

PX_MM_ASSUMED = 0.05      # DDSM デジタイズの代表値。無次元指標には影響しない
MARGIN_FRAC = 0.06        # クロップ辺縁は打ち切りアーチファクトが乗るため除外


def load_crop(lesion_dir):
    """cropped image（小さい方・16bit）を返す。マスクは座標系が異なるため使わない。"""
    files = glob.glob(os.path.join(lesion_dir, '*', '*', '*.dcm'))
    if not files:
        return None
    best = None
    for f in files:
        try:
            ds = pydicom.dcmread(f, stop_before_pixels=True)
        except Exception:
            continue
        n = int(ds.get('Rows', 0)) * int(ds.get('Columns', 0))
        bits = int(ds.get('BitsStored', 0))
        if n == 0:
            continue
        # 16bit かつ画素数が少ない方＝クロップ
        score = (0 if bits >= 12 else 1, n)
        if best is None or score < best[0]:
            best = (score, f)
    if best is None:
        return None
    ds = pydicom.dcmread(best[1])
    raw = ds.pixel_array.astype(np.float32)
    if str(ds.get('PhotometricInterpretation', 'MONOCHROME2')) == 'MONOCHROME1':
        raw = raw.max() - raw
    p1, p9999 = np.percentile(raw, [1, 99.99])
    img = np.clip((raw - p1) / (p9999 - p1 + 1e-9), 0, 1)
    return img


def detect_seeds(img, px_mm=PX_MM_ASSUMED, min_sigma_mm=0.05, max_sigma_mm=0.5):
    """白色トップハット＋極大点で石灰化候補の重心を得る（院内 v7 と同じ思想の簡易版）。"""
    H, W = img.shape
    if H < 40 or W < 40:
        return []
    # 辺縁の打ち切りを除外
    my, mx = int(H * MARGIN_FRAC) + 2, int(W * MARGIN_FRAC) + 2
    valid = np.zeros_like(img, bool)
    valid[my:H - my, mx:W - mx] = True
    if valid.sum() < 400:
        return []

    r_max = max(2, int(round(max_sigma_mm / px_mm)))
    th = morphology.white_tophat(img, morphology.disk(r_max))
    bg = float(np.median(th[valid]))
    mad = float(1.4826 * np.median(np.abs(th[valid] - bg))) or 1e-6
    thr = bg + 3.0 * mad
    coords = feature.peak_local_max(filters.gaussian(th, sigma=0.8, preserve_range=True),
                                    min_distance=max(2, int(round(0.08 / px_mm))),
                                    threshold_abs=thr, exclude_border=False)
    return [(float(y), float(x)) for y, x in coords if valid[int(y), int(x)]]


def process_lesion(lesion_dir):
    img = load_crop(lesion_dir)
    if img is None:
        return None
    seeds = detect_seeds(img)
    if len(seeds) < 5:
        return None
    parts = []
    for cy, cx in seeds:
        p = pm.measure_particle(img, cy, cx, r_seed_px=3, px_mm=PX_MM_ASSUMED)
        if p:
            p['in_cluster'] = 1
            parts.append(p)
    if len(parts) < pm.MIN_PARTICLES_FOR_LESION:
        return None
    les = pm.aggregate(parts, PX_MM_ASSUMED)
    les['n_seeds'] = len(seeds)
    les['img_h'], les['img_w'] = img.shape
    return les


def main():
    labels = {}
    for f in ['calc_case_description_train_set.csv', 'calc_case_description_test_set.csv']:
        split = 'train' if 'train' in f else 'test'
        for r in csv.DictReader(open(os.path.join(TCIA, f))):
            key = (f"Calc-{'Training' if split == 'train' else 'Test'}_"
                   f"{r['patient_id']}_{r['left or right breast']}_{r['image view']}_"
                   f"{r['abnormality id']}")
            labels[key] = dict(split=split, calc_type=r['calc type'],
                               calc_distribution=r['calc distribution'],
                               pathology=r['pathology'], assessment=r['assessment'],
                               subtlety=r['subtlety'], breast_density=r['breast density'],
                               patient_id=r['patient_id'])

    dirs = sorted(glob.glob(os.path.join(TCIA, 'DICOM', 'manifest-*', 'CBIS-DDSM', 'Calc-*')))
    print(f'lesion dirs: {len(dirs)}  labelled: {len(labels)}', flush=True)

    rows, skipped = [], 0
    for i, d in enumerate(dirs):
        name = os.path.basename(d)
        lab = labels.get(name)
        if lab is None:
            skipped += 1
            continue
        try:
            les = process_lesion(d)
        except Exception as e:
            les = None
            if skipped < 5:
                print(f'  err {name}: {e}', flush=True)
        if les is None:
            skipped += 1
            continue
        les.update(lesion=name, **lab)
        rows.append(les)
        if (i + 1) % 100 == 0:
            print(f'  {i+1}/{len(dirs)}  kept={len(rows)} skipped={skipped}', flush=True)

    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    lead = [k for k in ['lesion', 'patient_id', 'split', 'calc_type', 'calc_distribution',
                        'pathology', 'assessment', 'subtlety', 'breast_density'] if k in keys]
    keys = lead + [k for k in keys if k not in lead]
    out = _pkg_path('cbis_particle_morphometry.csv')
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f'wrote cbis_particle_morphometry.csv: {len(rows)} lesions (skipped {skipped})')


if __name__ == '__main__':
    main()
