#!/usr/bin/env python3
"""
mag_detector.py — 拡大撮影（②）の index cluster の石灰化粒子検出 v3

v2（v7 の種、index cluster = v7 のクラスタ包絡）の下見で、包絡が病変より広く、乳腺の模様
（約 1 mm の明るいむら）に印が多く付いていた。

v3 の考え方：
  1. 範囲：読影者が拡大撮影に描いた手動 ROI（ROI_annotation/case*/②*_manual_mask.nii.gz）を
     index cluster とする。境界に乗る粒子を落とさないよう ROI_MARGIN_MM だけ広げ、粒子の頂点がその中にあるものを採る。
  2. 候補：円板オープニングとの差（白色 top-hat）を 3 つのスケールで取る。乳腺の背景は空気がないので
     組織マスクは使わない。閾値は ROI 周辺の高域ノイズ（MAD）の倍数（SNR）。
     候補の領域は小・中スケールの残差で作る（大スケールで作ると密な石灰化群が1つの塊になる）。
  3. 種：候補領域の中の、最小スケールの残差の局所最大（間隔 PEAK_SEP_MM 以上）。密な石灰化群でも 1 粒ずつ分ける。
     点状らしさ：種で、最小スケールの残差が閾値を超え、かつ最大スケールの残差の POINT_RATIO 倍以上。
     石灰化はスケールを上げても残差がほぼ横ばいだが、乳腺のむらは大きいスケールほど残差が増える。
     最小スケールで強い頂点（S1_STRONG×ノイズ以上）は大きく濃い石灰化として点状らしさを問わない。
  4. 計測は specimen_detector.measure_particle（30番と同じ定義）。背景の制限は掛けない（全面を組織とみなす）。

画素間隔は specimen_detector.object_px_mm（拡大撮影の DICOM の拡大率は 1.0 / 1.07 で、ほぼ検出器面の値）。
"""
import math
import numpy as np
from scipy import ndimage as ndi
from skimage import feature, filters, measure, morphology

# v3.1（2026-10-18）：第1回目視（7〜8割、取りこぼしあり・余計な印は少ない）を受け、
# 閾値 5.0/7.0→4.5/6.5、種の間隔 0.3→0.2 mm。v3.0 は snapshot_mag_v3.0/。
PARAMS = dict(
    ROI_MARGIN_MM=1.0,        # 手動 ROI を広げる幅
    PAD_MM=3.0,               # 計算範囲（ROI の外接矩形 + 余白）
    SCALES=((0.15, 4.5), (0.3, 6.5), (0.8, 10.0)),  # (円板の半径 mm, 高い方の閾値 ×ノイズ)。最大スケールは点状らしさの判定のみ
    LO_FRAC=0.6,              # ヒステリシスの低い方 = 高い方 × LO_FRAC
    POINT_RATIO=0.35,         # 最小スケールの残差 / 最大スケールの残差 がこれ以上
    PEAK_SEP_MM=0.2,          # 種（局所最大）どうしの最小間隔
    S1_STRONG=12.0,           # 最小スケールの残差がこれ（×ノイズ）以上なら点状らしさを問わない
    DET_SMOOTH_PX=0.7,        # 検出前の軽い平滑化（画素）
    NOISE_SIGMA_PX=2.0,       # ノイズ推定の高域フィルタ
    MIN_DIAM_MM=0.10,
    MAX_DIAM_MM=1.5,          # 拡大撮影の上限（v7 と同じ 1.5 mm）
)


def _disk(r):
    return morphology.disk(max(1, int(round(r))))


def detect(det, px_mm, roi, P=PARAMS, return_maps=False):
    """det: 0–1 の線形画像、roi: 手動 ROI の bool マスク。種 (cy, cx, 等価直径 mm, SNR, 各スケールの残差/ノイズ) を返す。"""
    H, W = det.shape
    ys, xs = np.where(roi)
    pad = int(P['PAD_MM'] / px_mm) + 2
    r0, r1 = max(0, ys.min() - pad), min(H, ys.max() + pad + 1)
    c0, c1 = max(0, xs.min() - pad), min(W, xs.max() + pad + 1)
    img = filters.gaussian(det[r0:r1, c0:c1], sigma=P['DET_SMOOTH_PX'], preserve_range=True)
    roi_c = roi[r0:r1, c0:c1]
    area = morphology.binary_dilation(roi_c, _disk(P['ROI_MARGIN_MM'] / px_mm))

    hp = img - filters.gaussian(img, sigma=P['NOISE_SIGMA_PX'], preserve_range=True)
    v = hp[area]
    noise = float(1.4826 * np.median(np.abs(v - np.median(v)))) or 1e-6

    res_by = []
    for r_mm, k in P['SCALES']:
        op = ndi.grey_opening(img, footprint=_disk(r_mm / px_mm))
        res_by.append(img - op)
    his = [k * noise for _, k in P['SCALES']]
    # 候補の領域は小・中スケールだけで作る（大スケールで作ると密な石灰化群が1つの塊になり、上限で落ちる）
    cand = np.zeros(img.shape, bool)
    for rr, hi in zip(res_by[:-1], his[:-1]):
        cand |= filters.apply_hysteresis_threshold(rr, P['LO_FRAC'] * hi, hi)

    # 種は最小スケールの残差の局所最大（密な石灰化群でも 1 粒ずつ分ける）。候補領域の中だけで探す
    a_max = int(math.pi * (P['MAX_DIAM_MM'] / 2 / px_mm) ** 2)
    lab = measure.label(cand)
    sizes = np.bincount(lab.ravel())
    pk = feature.peak_local_max(np.where(cand & area, res_by[0], 0), min_distance=max(1, int(round(P['PEAK_SEP_MM'] / px_mm))),
                                threshold_abs=his[0], exclude_border=False)
    seeds, rejected = [], []
    for yy, xx in pk:
        rels = [float(rr[yy, xx] / noise) for rr in res_by]
        why = None
        if sizes[lab[yy, xx]] > 20 * a_max:
            why = 'size'                                    # 広い明るい構造（乳腺・血管の重なり）
        elif rels[0] < P['S1_STRONG'] and rels[0] < P['POINT_RATIO'] * rels[-1]:
            why = 'not_point_like'
        rec = (float(yy + r0), float(xx + c0), 0.3, max(rels), rels)
        (rejected if why else seeds).append(rec if not why else rec + (why,))
    out = dict(noise=noise, bbox=(r0, r1, c0, c1), area=area, rejected=rejected)
    return (seeds, out) if return_maps else seeds
