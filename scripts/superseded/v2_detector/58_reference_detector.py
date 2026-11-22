#!/usr/bin/env python3
"""
58_reference_detector.py — 独立設計の参照検出器 Ref-1

方向性仕様書 §2 に凍結した仕様の実装。v7 との設計差分は4点のみで、
いずれも今回特定した v7 の欠陥に一対一で対応する。

  D1 形状 censoring   : 形状ゲートを持たない。等方トップハットに加えて
                        **方向性トップハット**（線状SE・6方向・max融合）を併用し、
                        細長い粒子にも応答する。Hessian blobness は使わない
                        （λ比が線状構造を設計上抑制するため）。
  D2 量依存 censoring : 画像内 percentile ではなく **ノイズ参照の絶対閾値**
                        response > median + k·MAD（有効領域で推定）。
                        石灰化が多い病変ほど閾値が上がる、という挙動を持たない。
  D3 淡い側の盲点     : 検出ゲートは k=2.0（v7 相当より淡い側まで拾う）。
                        ※計測段の shape_ok = 3σ は**変更しない**（計測器は凍結）。
  D4 飽和域の削除     : 組織マスクから輝度上限（img<0.90）を外す。
                        ハードウェア除外（>0.90 かつ >20mm² 連結）は残す。

変えないもの（v7 と共通）：
  ・入力は img_det（raw percentile stretch）
  ・サイズ帯 0.10–1.50 mm
  ・下流の FWHM 再分割と強度重み付きモーメント計測（30番）は一切変更しない

このファイルは実行前に sha256 を FREEZE_S9.md に記録する。以後、下流の結果を見てからの
パラメータ変更は禁止（仕様書からの逸脱＝バグ、の修正のみ、全件ログ）。
"""
import numpy as np
from skimage import measure, morphology, filters, feature

# ---- 凍結パラメータ ----
K_MAD = 2.0                 # D3: ノイズ参照ゲート
CALC_MIN_DIAMETER_MM = 0.10
CALC_MAX_DIAMETER_MM = 1.50
ISO_RADII_MM = (0.1, 0.2, 0.4, 0.8)     # 等方トップハットの半径（v7 と同じ帯）
LINE_LEN_MM = 1.5           # D1: 方向性トップハットの線状SE
LINE_WID_MM = 0.3
N_ORIENT = 6
NMS_MM = 0.3                # 非最大抑制の最小距離
SKIN_EROSION_MM = 2.0
HARDWARE_MM2 = 20.0         # これ以上の飽和連結領域はハードウェア


def _line_se(length_px, width_px, angle_deg):
    """指定角度の線状構造要素を作る。"""
    L = max(3, int(length_px) | 1)
    W = max(1, int(width_px) | 1)
    se = np.zeros((L, L), bool)
    se[L // 2 - W // 2: L // 2 + W // 2 + 1, :] = True
    from scipy import ndimage
    rot = ndimage.rotate(se.astype(float), angle_deg, reshape=False, order=0)
    out = rot > 0.5
    return out if out.any() else se


def tissue_mask_ref(img, px_mm):
    """D4：輝度上限除外を持たない組織マスク。

    ハードウェア（飽和かつ >20mm² 連結）は除外するが、小さな飽和画素
    （＝石灰化そのもの）は残す。皮膚縁は 2mm 収縮。
    """
    saturated = img > 0.90
    lbl = measure.label(saturated)
    hardware = np.zeros_like(saturated)
    for r in measure.regionprops(lbl):
        if r.area * px_mm ** 2 > HARDWARE_MM2:
            hardware[lbl == r.label] = True
    if hardware.any():
        hardware = morphology.binary_dilation(
            hardware, morphology.disk(max(int(3 / px_mm), 5)))
    valid = ~hardware

    smoothed = filters.gaussian(img, sigma=max(int(2 / px_mm), 5))
    vals = smoothed[valid & (smoothed > 0.01)]
    if len(vals) < 100:
        return np.zeros_like(img, bool)
    try:
        thr = filters.threshold_otsu(vals)
    except Exception:
        thr = float(np.percentile(vals, 30))
    # ★ v7 の & (img < 0.90) は付けない（D4）
    tissue = (smoothed > thr * 0.5) & valid
    tissue = morphology.remove_small_objects(tissue, int(50 / px_mm ** 2) + 1)
    tissue = morphology.binary_erosion(
        tissue, morphology.disk(max(int(SKIN_EROSION_MM / px_mm), 1)))
    return tissue


def response_ref(img, px_mm):
    """D1：等方トップハット ∪ 方向性トップハット（max 融合）。"""
    iso = None
    for r_mm in ISO_RADII_MM:
        r = max(1, int(round(r_mm / px_mm)))
        t = morphology.white_tophat(img, morphology.disk(r))
        iso = t if iso is None else np.maximum(iso, t)

    L = max(3, int(round(LINE_LEN_MM / px_mm)))
    W = max(1, int(round(LINE_WID_MM / px_mm)))
    if L > 201:                      # 高解像度画像での計算量を抑える
        scale = 201 / L
        L, W = 201, max(1, int(W * scale))
    ori = None
    for k in range(N_ORIENT):
        se = _line_se(L, W, 180.0 * k / N_ORIENT)
        t = morphology.white_tophat(img, se)
        ori = t if ori is None else np.maximum(ori, t)
    return np.maximum(iso, ori)


def detect_ref1(img, px_mm, tissue=None, k_mad=K_MAD, anat_img=None):
    """Ref-1 本体。種の (cy, cx, eq_diameter_mm) のリストを返す。

    img      : 検出に使う画像（raw percentile stretch, = img_det）
    anat_img : 組織マスクの算出に使う画像（VOI-LUT, = img）。v7 の anatomy_* と同じ入力。
               省略すると img から作るが、raw-stretch では密乳腺の p90 が 0.96+ に達し
               ハードウェア判定が暴走するため、実運用では必ず VOI 画像を渡すこと。
    """
    if tissue is None:
        tissue = tissue_mask_ref(img if anat_img is None else anat_img, px_mm)
    if tissue.sum() < 100:
        return [], tissue

    R = response_ref(img, px_mm) * tissue
    v = R[tissue & (R > 0)]
    if v.size < 50:
        return [], tissue
    # D2：ノイズ参照の絶対閾値（画像内 percentile ではない）
    med = float(np.median(v))
    mad = float(1.4826 * np.median(np.abs(v - med))) or 1e-9
    thr = med + k_mad * mad

    cand = morphology.binary_opening(R >= thr, morphology.disk(1)) & tissue
    r_min = max(int(CALC_MIN_DIAMETER_MM / 2 / px_mm), 1)
    r_max = max(int(CALC_MAX_DIAMETER_MM / 2 / px_mm), 3)
    min_area, max_area = max(int(np.pi * r_min ** 2), 2), int(np.pi * r_max ** 2)

    seeds = []
    for reg in measure.regionprops(measure.label(cand), intensity_image=img):
        if not (min_area <= reg.area <= max_area):
            continue
        # ★ 形状ゲートは無い（D1）
        y, x = reg.centroid
        seeds.append((float(y), float(x), float(reg.equivalent_diameter * px_mm),
                      float(reg.max_intensity)))

    # 非最大抑制（明るい順に NMS_MM 以内を間引く）
    seeds.sort(key=lambda s: -s[3])
    d_min = max(NMS_MM / px_mm, 1.5)
    kept = []
    for y, x, d, _ in seeds:
        if all((y - ky) ** 2 + (x - kx) ** 2 >= d_min ** 2 for ky, kx, _ in kept):
            kept.append((y, x, d))
    return kept, tissue


if __name__ == '__main__':
    import sys, glob, os
    ROI = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..',
                                       'ROI_annotation'))
    sys.path.insert(0, ROI)
    from auto_segment_v7 import load_dicom
    from pathlib import Path
    n = 0
    for f in sorted(glob.glob(os.path.join(ROI, 'case01_R', '*.dcm')))[:3]:
        _, det, px_mm, *_ = load_dicom(Path(f))
        s, t = detect_ref1(det, px_mm)
        print(f'{os.path.basename(f):26s} px={px_mm:.4f} tissue={t.sum()} seeds={len(s)}')
        n += 1
    print(f'unit test done ({n} images)')
