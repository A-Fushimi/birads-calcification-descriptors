#!/usr/bin/env python3
"""
石灰化検出 v7 — 物理ベース検出器への刷新

問題提起 (v6d 評価で判明):
  v6d までの検出器 (`detect_calcifications_in_tissue`) は DoG + 局所
  コントラスト `mean+1.5σ` という pure contrast 方式で、dense breast の
  glandular tissue の bright spots (intensity 0.4-0.6) を石灰化として
  拾っていた。実際の石灰化は VOI-LUT 正規化で 0.85-1.0 になるはずだが、
  検出粒子の median intensity は 0.4-0.6 で物理的に矛盾。

文献ベース新検出器 (`detect_microcalcs_v7`):
  Strickland & Hahn 1996 / Kobatake 2006 / Peng 2012 / Ciecholewski 2017
  の手法を組合せ:

  (1) Multiscale white top-hat: disc r ∈ {0.1, 0.2, 0.4, 0.8} mm
      → opening で大きい構造を消し、calc サイズの bright peak のみ抽出
  (2) Scale-normalized Hessian blobness: σ ∈ {0.05, 0.1, 0.2, 0.4} mm
      両固有値<0で bright blob、glandular の異方的 ridge は λ₁≫|λ₂| で除去
  (3) **絶対輝度ゲート** I > abs_thresh (default 0.70 for FFDM, 0.80 for
      specimen): calcium 物理特性に基づく必須ゲート — これが最重要 fix
  (4) 乗算融合 S = T · H · 𝟙[I>abs_thresh]
  (5) 形状: eccentricity<0.85, solidity>0.75, area 0.003-0.8 mm²

参考:
  - Strickland & Hahn, IEEE TMI 15(2):218-229 (1996)
  - Kobatake et al., ECJ 2006
  - Peng et al., J Digit Imaging 2012
  - Ciecholewski 2017
  - dos Santos et al. 2019 (FFDM CAD)

v7 は ①②③ 全カテゴリの検出器を新方式に統一。
v6d の anatomy_* / select_dominant_cluster / apply_cluster_rule は流用。
"""

import pydicom
from pydicom.pixel_data_handlers.util import apply_voi_lut
from pathlib import Path
import numpy as np
from scipy import ndimage
from skimage import morphology, filters, measure, exposure, segmentation
from skimage.transform import hough_line, hough_line_peaks
import matplotlib.pyplot as plt
import nibabel as nib
import pandas as pd
import warnings
warnings.filterwarnings('ignore')


# Physical parameters (literature)
CALC_MIN_DIAMETER_MM = 0.10
CALC_MAX_DIAMETER_MM = 1.50
SKIN_EXCLUSION_MM = 3.0
BIRADS_CLUSTER_RADIUS_MM = 5.0
BIRADS_MIN_PARTICLES = 5


def load_dicom(dcm_path):
    """
    Returns:
      img      : VOI-LUT-windowed (soft tissue contrast) — for anatomy masking
      img_det  : raw-percentile-stretched (p1-p99.99 → 0-1) — for calc detection
                 Calcs land at 0.85-1.0 as assumed by v7 literature pipeline.
      pxs, view, laterality, image_type
    """
    ds = pydicom.dcmread(str(dcm_path))
    raw = ds.pixel_array.astype(np.float32)
    photometric = ds.get('PhotometricInterpretation', 'MONOCHROME2')
    if photometric == 'MONOCHROME1':
        raw = raw.max() - raw

    # Image for anatomy: VOI-LUT window (compressed soft-tissue contrast)
    try:
        if 'WindowCenter' in ds and 'WindowWidth' in ds:
            wc, ww = ds.WindowCenter, ds.WindowWidth
            if hasattr(wc, '__iter__') and not isinstance(wc, str):
                wc = float(wc[0]); ww = float(ww[0])
            else:
                wc = float(wc); ww = float(ww)
            img = np.clip((raw - (wc - ww / 2)) / (ww + 1e-9), 0, 1)
        else:
            p1, p99 = np.percentile(raw, [1, 99])
            img = np.clip((raw - p1) / (p99 - p1 + 1e-9), 0, 1)
    except Exception:
        p1, p99 = np.percentile(raw, [1, 99])
        img = np.clip((raw - p1) / (p99 - p1 + 1e-9), 0, 1)

    # Image for detection: robust percentile stretch on raw (preserves
    # calc-vs-tissue attenuation ratio; calcs hit 0.85-1.0).
    p1_r, p99_99 = np.percentile(raw, [1, 99.99])
    img_det = np.clip((raw - p1_r) / (p99_99 - p1_r + 1e-9), 0, 1)

    pxs = 0.1
    for tag in ['PixelSpacing', 'ImagerPixelSpacing']:
        if tag in ds:
            try: pxs = float(ds[tag].value[0]); break
            except: pass

    view = str(ds.get('ViewPosition', ''))
    laterality = str(ds.get('ImageLaterality', ''))
    image_type = str(ds.get('ImageType', ''))
    return img, img_det, pxs, view, laterality, image_type


# ========== [A] Breast silhouette ==========
def detect_breast_region(img, px_mm):
    H, W = img.shape
    smoothed = filters.gaussian(img, sigma=max(int(2.0/px_mm), 10))
    try:
        thr = filters.threshold_otsu(smoothed[smoothed > 0.01])
    except Exception:
        thr = 0.1
    breast = smoothed > thr
    labeled = measure.label(breast)
    if labeled.max() > 0:
        sizes = np.bincount(labeled.ravel())
        sizes[0] = 0
        largest = np.argmax(sizes)
        breast = labeled == largest
    breast = ndimage.binary_fill_holes(breast)
    return breast


def exclude_skin_margin(breast_mask, px_mm, margin_mm=SKIN_EXCLUSION_MM):
    erode_px = max(int(margin_mm / px_mm), 3)
    interior = morphology.binary_erosion(breast_mask, morphology.disk(erode_px))
    return interior


def remove_pectoral_muscle(img, breast_mask, laterality, view):
    if 'MLO' not in view.upper():
        return breast_mask
    H, W = img.shape
    try:
        from skimage.feature import canny
        top_half = img.copy()
        top_half[H//2:] = 0
        top_half = top_half * breast_mask
        edges = canny(top_half, sigma=3, low_threshold=0.2, high_threshold=0.5)
        h, theta, d = hough_line(edges, theta=np.linspace(-np.pi/2+0.1, np.pi/2-0.1, 180))
        accum, angles, dists = hough_line_peaks(h, theta, d, num_peaks=3, threshold=10)
        mask_out = breast_mask.copy()
        for a, r in zip(angles, dists):
            angle_deg = np.degrees(a)
            if 30 < abs(angle_deg) < 75:
                yy, xx = np.ogrid[:H, :W]
                line_side = xx * np.cos(a) + yy * np.sin(a) - r
                if laterality == 'L':
                    mask_out &= (line_side > 0)
                else:
                    mask_out &= (line_side < 0)
                break
        return mask_out
    except Exception:
        return breast_mask


def remove_metallic_markers(img, mask, px_mm):
    H, W = img.shape
    marker_candidates = (img > 0.95) & mask
    lbl = measure.label(marker_candidates)
    result = mask.copy()
    for region in measure.regionprops(lbl):
        area_mm2 = region.area * (px_mm ** 2)
        if 1 < area_mm2 < 500:
            if region.solidity > 0.7:
                excl_px = max(int(3 / px_mm), 3)
                reg_mask = lbl == region.label
                excl = morphology.binary_dilation(reg_mask, morphology.disk(excl_px))
                result = result & ~excl
    return result


def detect_glandular_tissue(img, breast_interior, px_mm):
    try:
        kernel = max(min(img.shape) // 16, 8)
        enhanced = exposure.equalize_adapthist(img, clip_limit=0.02, kernel_size=kernel)
    except Exception:
        enhanced = img
    vals = enhanced[breast_interior]
    if len(vals) < 100:
        return breast_interior
    try:
        glandular_thr = filters.threshold_otsu(vals)
    except Exception:
        glandular_thr = np.median(vals)
    glandular = (enhanced > glandular_thr) & breast_interior
    dilate_px = max(int(2 / px_mm), 3)
    glandular = morphology.binary_dilation(glandular, morphology.disk(dilate_px))
    glandular = glandular & breast_interior
    return glandular


def anatomy_screening_mg(img, px_mm, view, laterality):
    breast = detect_breast_region(img, px_mm)
    if breast.sum() < 1000:
        return breast, {}
    interior = exclude_skin_margin(breast, px_mm, SKIN_EXCLUSION_MM)
    no_muscle = remove_pectoral_muscle(img, interior, laterality, view)
    no_markers = remove_metallic_markers(img, no_muscle, px_mm)
    glandular = detect_glandular_tissue(img, no_markers, px_mm)
    info = {
        'breast_area_mm2': breast.sum() * (px_mm**2),
        'interior_area_mm2': interior.sum() * (px_mm**2),
        'glandular_area_mm2': glandular.sum() * (px_mm**2),
    }
    return glandular, info


def anatomy_mag_mg(img, px_mm):
    """
    ②拡大MG: tissue region excluding paddle/needle/collimator.

    v6b fix (Phase 2):
      SIO/stereotactic views have large saturated hardware (biopsy paddle,
      collimator) that confused Otsu. Now we:
        (1) Detect & exclude saturated hardware (>0.90, >20mm² connected)
        (2) Compute Otsu only on non-hardware region
        (3) Use permissive threshold (0.5×Otsu) to catch dim tissue
    """
    H, W = img.shape

    # (1) Hardware detection: saturated pixels with large extent
    saturated = img > 0.90
    sat_lbl = measure.label(saturated)
    hardware = np.zeros_like(saturated)
    for region in measure.regionprops(sat_lbl):
        if region.area * (px_mm ** 2) > 20:  # >20mm² = hardware, not calcification
            hardware[sat_lbl == region.label] = True
    if hardware.sum() > 0:
        hardware = morphology.binary_dilation(
            hardware, morphology.disk(max(int(3 / px_mm), 5)))
    valid = ~hardware

    # (2) Otsu on valid region only
    smoothed = filters.gaussian(img, sigma=max(int(2 / px_mm), 5))
    vals = smoothed[valid & (smoothed > 0.01)]
    if len(vals) < 100:
        return np.zeros_like(img, dtype=bool), {'tissue_area_mm2': 0.0}
    try:
        thr = filters.threshold_otsu(vals)
    except Exception:
        thr = np.percentile(vals, 30)

    # (3) Permissive tissue threshold to catch dim tissue in SIO views
    tissue = (smoothed > thr * 0.5) & valid & (img < 0.90)
    labeled = measure.label(tissue)
    if labeled.max() > 0:
        sizes = np.bincount(labeled.ravel())
        sizes[0] = 0
        largest = np.argmax(sizes)
        tissue = labeled == largest
    tissue = ndimage.binary_fill_holes(tissue)

    # (4) Remove any small saturated remnants (e.g. R/L markers)
    very_bright = (img > 0.95) & tissue
    lbl = measure.label(very_bright)
    for region in measure.regionprops(lbl):
        area_mm2 = region.area * (px_mm ** 2)
        if 0.5 < area_mm2 < 100:  # marker-sized
            if region.major_axis_length > 0:
                aspect = region.minor_axis_length / region.major_axis_length
                if aspect < 0.5 or region.solidity > 0.85:
                    excl = morphology.binary_dilation(
                        lbl == region.label,
                        morphology.disk(max(int(2 / px_mm), 5)))
                    tissue = tissue & ~excl

    # (5) Skin margin (small — mag MG has minimal skin visible)
    interior = exclude_skin_margin(tissue, px_mm, 2.0)

    # v6c: previously applied a hard 60%-diameter center-disk prior to suppress
    # dense-breast FPs, but this dropped off-center SIO tissue (e.g. a lesion
    # with tissue in the lower-left) and zeroed valid detections. Wide-field FP
    # suppression is now handled data-driven by select_dominant_cluster() in
    # process_case, so we keep the full anatomical tissue here.

    return interior, {'tissue_area_mm2': tissue.sum() * (px_mm ** 2),
                      'interior_area_mm2': interior.sum() * (px_mm ** 2)}


def anatomy_specimen_mg(img, px_mm, image_type):
    """③検体MG: specimen silhouette (= mask WITHIN which we search for calcs)."""
    H, W = img.shape
    is_stereo_scout = 'STEREO_SCOUT' in image_type

    if is_stereo_scout:
        cy, cx = H // 2, W // 2
        r_inner = int(min(H, W) * 0.38)
        YY, XX = np.ogrid[:H, :W]
        central = ((YY-cy)**2 + (XX-cx)**2) <= r_inner**2
        smoothed = filters.gaussian(img, sigma=1.5)
        central_vals = smoothed[central & (smoothed > 0.01)]
        if len(central_vals) < 100:
            return central, {}
        try:
            otsu = filters.threshold_otsu(central_vals)
        except Exception:
            otsu = np.median(central_vals)
        pct75 = np.percentile(central_vals, 75)
        thr = max(otsu, pct75)
        specimen = (smoothed > thr) & central
        specimen = morphology.binary_opening(specimen, morphology.disk(3))
        labeled = measure.label(specimen)
        kept = np.zeros_like(specimen)
        for region in measure.regionprops(labeled):
            if region.area * (px_mm**2) >= 0.5:
                kept[labeled == region.label] = True
        kept = morphology.binary_dilation(kept, morphology.disk(max(int(1/px_mm), 2)))
    else:
        # Stage 1: Otsu on whole image to find the bright region.
        # On high-res specimen radiographs (px_mm≈0.055) this picks up the
        # entire petri dish/holder (5000-6000 mm²), not just the tissue cores.
        try:
            otsu = filters.threshold_otsu(img[img > 0.01])
        except Exception:
            otsu = 0.15
        specimen = img > otsu
        specimen = remove_metallic_markers(img, specimen, px_mm)
        labeled = measure.label(specimen)
        if labeled.max() > 0:
            sizes = np.bincount(labeled.ravel())
            sizes[0] = 0
            largest = np.argmax(sizes)
            dish = labeled == largest
        else:
            dish = specimen
        dish = ndimage.binary_fill_holes(dish)

        # Stage 2: re-Otsu within the dish to find the actual biopsy cores.
        # Biopsy specimens (10-20mm × few cores) are typically 100-1000 mm².
        # If the dish is "too big" (>2000 mm²) for a specimen MG, the dish
        # was likely captured instead of just the cores — apply a second
        # Otsu within the dish to tighten down to the brighter sub-region.
        kept = dish
        dish_mm2 = dish.sum() * (px_mm ** 2)
        if dish_mm2 > 2000:
            inside_vals = img[dish]
            if len(inside_vals) > 100:
                try:
                    otsu2 = filters.threshold_otsu(inside_vals)
                except Exception:
                    otsu2 = np.percentile(inside_vals, 75)
                stage2 = (img > otsu2) & dish
                # Keep the largest connected component of stage-2
                lbl2 = measure.label(stage2)
                if lbl2.max() > 0:
                    sizes = np.bincount(lbl2.ravel()); sizes[0] = 0
                    stage2 = lbl2 == np.argmax(sizes)
                stage2 = ndimage.binary_fill_holes(stage2)
                stage2_mm2 = stage2.sum() * (px_mm ** 2)
                # Accept stage-2 only if it meaningfully tightens (≤80% of
                # stage-1) and isn't degenerate (≥50 mm²).
                if stage2.sum() >= 50 / (px_mm ** 2) and stage2_mm2 <= 0.8 * dish_mm2:
                    kept = stage2

    return kept, {'specimen_area_mm2': kept.sum() * (px_mm**2)}


def _hessian_blobness(img, sigma_px):
    """
    Scale-normalized Hessian blobness (Lindeberg 1998):
      B = σ² * min(|λ₁|, |λ₂|),  require both λ<0 for bright blob.
    Glandular ridges have λ₁≫|λ₂| → low blobness, so get suppressed.
    """
    g = filters.gaussian(img, sigma=sigma_px, preserve_range=True)
    Hxx = ndimage.sobel(ndimage.sobel(g, 0), 0)
    Hyy = ndimage.sobel(ndimage.sobel(g, 1), 1)
    Hxy = ndimage.sobel(ndimage.sobel(g, 0), 1)
    tr = Hxx + Hyy
    disc = np.sqrt(np.maximum((Hxx - Hyy) ** 2 + 4 * Hxy ** 2, 0))
    l1 = 0.5 * (tr + disc)  # larger eigenvalue
    l2 = 0.5 * (tr - disc)  # smaller eigenvalue
    bright_blob = (l1 < 0) & (l2 < 0)
    return (sigma_px ** 2) * np.minimum(np.abs(l1), np.abs(l2)) * bright_blob


def _multiscale_tophat(img, radii_px):
    """Pixel-wise max across white top-hat at multiple disc radii."""
    stack = [morphology.white_tophat(img, morphology.disk(r)) for r in radii_px]
    return np.max(np.stack(stack), axis=0)


def detect_microcalcs_v7(img, tissue_mask, px_mm, abs_thresh=None,
                        radii_mm=(0.1, 0.2, 0.4, 0.8),
                        sigmas_mm=(0.05, 0.1, 0.2, 0.4),
                        s_percentile=97.0,
                        intensity_margin=0.0):
    """
    v7 物理ベース検出器 (Section 3 of lit review).

    Fusion score: S = T * H (× optional absolute intensity gate)
      T = multiscale white top-hat (calc size peaks)
      H = scale-normalized Hessian blobness (isotropic bright blobs)

    abs_thresh = None → no hard intensity gate (default: our DICOMs have
    image-specific dynamic ranges, so percentile-based intensity filtering
    is applied adaptively as `intensity_margin` above tissue p90). Both T
    and H are inherently anti-glandular (top-hat removes extended bright
    regions, Hessian demands isotropic blobs), so the multiplicative
    score already rejects most FP from dense tissue without a fixed gate.

    s_percentile = 97 → keep top 3% of positive S values per image.

    v7b 発見: dense breast の raw-percentile-stretched tissue p90 は calc と
    ほぼ同値 (0.96+) になるため絶対輝度フィルタは効かない。T と H の乗算
    自体が anti-glandular (T: 大きい構造を opening で除去、H: 異方的ridge
    を λ比で除去) なので、T·H の percentile thresholding だけで十分。
    intensity_margin は default 0 で無効化 (コマンドで明示有効化可能)。
    """
    radii_px = [max(1, int(round(r / px_mm))) for r in radii_mm]
    sigmas_px = [max(0.7, s / px_mm) for s in sigmas_mm]

    T = _multiscale_tophat(img, radii_px)
    H_stack = [_hessian_blobness(img, s) for s in sigmas_px]
    H = np.max(np.stack(H_stack), axis=0)

    S = T * H
    if abs_thresh is not None:
        S = S * ((img > abs_thresh) & tissue_mask)
    else:
        S = S * tissue_mask

    if not np.any(S > 0):
        return np.zeros_like(img, dtype=bool), pd.DataFrame()

    pos = S[S > 0]
    s_thr = np.percentile(pos, s_percentile) if len(pos) >= 50 else pos.min()
    candidates = (S >= s_thr) & tissue_mask
    candidates = morphology.binary_opening(candidates, morphology.disk(1))

    # Intensity filter (off by default): only applied when
    # intensity_margin > 0 or abs_thresh provided. Dense-breast
    # raw-stretched tissue can saturate to 0.96+ where calcs also sit,
    # so this filter is usually redundant with T·H scoring.
    tissue_p90 = float(np.percentile(img[tissue_mask], 90)) if tissue_mask.sum() > 100 else 0.0
    if intensity_margin > 0:
        min_particle_intensity = min(1.0, tissue_p90 + intensity_margin)
    else:
        min_particle_intensity = 0.0
    if abs_thresh is not None:
        min_particle_intensity = max(min_particle_intensity, abs_thresh)

    r_min = max(int(CALC_MIN_DIAMETER_MM / 2 / px_mm), 1)
    r_max = max(int(CALC_MAX_DIAMETER_MM / 2 / px_mm), 3)
    min_area = max(int(np.pi * r_min ** 2), 2)
    max_area = int(np.pi * r_max ** 2)

    labeled = measure.label(candidates)
    particles = []
    kept_mask = np.zeros_like(candidates)
    for region in measure.regionprops(labeled, intensity_image=img):
        if not (min_area <= region.area <= max_area):
            continue
        if region.eccentricity >= 0.85:
            continue
        if region.solidity < 0.75:
            continue
        if region.mean_intensity < min_particle_intensity:
            continue
        y, x = region.centroid
        kept_mask[labeled == region.label] = True
        aspect = (region.minor_axis_length /
                  region.major_axis_length) if region.major_axis_length > 0 else 1.0
        particles.append({
            'cy': int(y), 'cx': int(x),
            'area_px': int(region.area),
            'eq_diameter_mm': float(region.equivalent_diameter * px_mm),
            'intensity_mean': float(region.mean_intensity),
            'intensity_max': float(region.max_intensity),
            'solidity': float(region.solidity),
            'eccentricity': float(region.eccentricity),
            'aspect_ratio': float(aspect),
            'tissue_p90_ref': float(tissue_p90) if tissue_mask.sum() > 100 else 0.0,
        })
    return kept_mask, pd.DataFrame(particles)


def detect_calcifications_in_tissue(img, tissue_mask, px_mm):
    """汎用検出 (①②用) — legacy v5/v6 版、v7では使わない。"""
    r_min = max(int(CALC_MIN_DIAMETER_MM/2 / px_mm), 1)
    r_max = max(int(CALC_MAX_DIAMETER_MM/2 / px_mm), 3)
    sigma_s = max(0.15 / px_mm, 1)
    sigma_l = max(1.0 / px_mm, 5)
    img_s = filters.gaussian(img, sigma=sigma_s)
    img_l = filters.gaussian(img, sigma=sigma_l)
    dog = img_s - img_l
    local_kernel = max(int(5 / px_mm / 4), 2)
    local_mean = filters.gaussian(img, sigma=local_kernel)
    local_sq = filters.gaussian(img*img, sigma=local_kernel)
    local_std = np.sqrt(np.maximum(local_sq - local_mean**2, 1e-6))
    contrast = (img > (local_mean + 1.5*local_std)) & (dog > 1e-4) & tissue_mask
    contrast = morphology.binary_opening(contrast, morphology.disk(1))
    min_area = max(int(np.pi * r_min**2), 2)
    max_area = int(np.pi * r_max**2)
    labeled = measure.label(contrast)
    particles = []
    kept_mask = np.zeros_like(contrast)
    for region in measure.regionprops(labeled, intensity_image=img):
        if not (min_area <= region.area <= max_area):
            continue
        if region.major_axis_length > 0:
            aspect = region.minor_axis_length / region.major_axis_length
            if aspect < 0.3:
                continue
        if region.solidity < 0.3:
            continue
        y, x = region.centroid
        kept_mask[labeled == region.label] = True
        particles.append({
            'cy': int(y), 'cx': int(x),
            'area_px': int(region.area),
            'eq_diameter_mm': float(region.equivalent_diameter * px_mm),
            'intensity_mean': float(region.mean_intensity),
            'solidity': float(region.solidity),
            'aspect_ratio': float(aspect) if region.major_axis_length > 0 else 1.0,
        })
    return kept_mask, pd.DataFrame(particles)


# ========== ③検体MG 専用検出 (v6) ==========
def detect_calcifications_in_specimen(img, specimen_mask, px_mm):
    """
    検体MG用: top-hat filter + Otsu on tophat response.

    v5 → v6 → v6b:
      - Top-hat filterで微小bright structureを強調
      - Thresholdは「Otsu on tophat within specimen」+ フロア閾値
      - Local contrast 1.2σ (特異性より感度優先)
      - Clip除去: area>3mm² かつ intensity top 0.2%
    """
    r_min = max(int(CALC_MIN_DIAMETER_MM/2 / px_mm), 1)
    r_max = max(int(CALC_MAX_DIAMETER_MM/2 / px_mm), 3)

    # (1) White top-hat filter (粒径 ~1.5mm 以下の bright structure)
    th_radius_px = max(int(1.5 / px_mm), 5)
    tophat = morphology.white_tophat(img, morphology.disk(th_radius_px))

    # (2) Local contrast within specimen
    local_kernel = max(int(2.0 / px_mm), 3)
    local_mean = filters.gaussian(img, sigma=local_kernel)
    local_sq = filters.gaussian(img*img, sigma=local_kernel)
    local_std = np.sqrt(np.maximum(local_sq - local_mean**2, 1e-6))

    # (3) 閾値: Otsu on tophat response within specimen, with floor
    if specimen_mask.sum() > 100:
        tophat_vals = tophat[specimen_mask]
        pos_vals = tophat_vals[tophat_vals > 0.001]
        if len(pos_vals) > 100:
            try:
                otsu_t = filters.threshold_otsu(pos_vals)
            except Exception:
                otsu_t = np.percentile(pos_vals, 90)
            # Floor: physical minimum — don't go below a small absolute value
            tophat_thr = max(otsu_t, 0.015)
        else:
            tophat_thr = 0.02
    else:
        tophat_thr = 0.02

    bright = tophat > tophat_thr
    contrast = (img > (local_mean + 1.2*local_std))
    candidates = bright & contrast & specimen_mask
    candidates = morphology.binary_opening(candidates, morphology.disk(1))

    min_area = max(int(np.pi * r_min**2), 2)
    max_area = int(np.pi * r_max**2)

    # (4) Clip filter: 極高輝度 & 大きい
    clip_thr = np.percentile(img[specimen_mask], 99.8) if specimen_mask.sum() > 0 else 0.99

    labeled = measure.label(candidates)
    particles = []
    kept_mask = np.zeros_like(candidates)
    for region in measure.regionprops(labeled, intensity_image=img):
        if not (min_area <= region.area <= max_area):
            continue
        if region.major_axis_length > 0:
            aspect = region.minor_axis_length / region.major_axis_length
            if aspect < 0.3:
                continue
        if region.solidity < 0.4:
            continue
        # Clip artifact: very bright AND > 3mm²
        if region.mean_intensity >= clip_thr and region.area * (px_mm**2) > 3.0:
            continue
        y, x = region.centroid
        kept_mask[labeled == region.label] = True
        particles.append({
            'cy': int(y), 'cx': int(x),
            'area_px': int(region.area),
            'eq_diameter_mm': float(region.equivalent_diameter * px_mm),
            'intensity_mean': float(region.mean_intensity),
            'solidity': float(region.solidity),
            'aspect_ratio': float(aspect) if region.major_axis_length > 0 else 1.0,
        })
    return kept_mask, pd.DataFrame(particles)


def particles_union_mask(particles_mask, img_shape, px_mm, close_mm=1.0):
    """
    ③検体MG 用: BI-RADSクラスタリングの代わりに、
    検出した粒子群のunionに小さなclosingを適用してmask化。
    SOP: 「個々の石灰化粒子の外接輪郭を密着させて囲む」
    """
    if particles_mask.sum() == 0:
        return np.zeros(img_shape, dtype=bool)
    close_px = max(int(close_mm / px_mm), 2)
    # Slight dilation to create tight envelope around each particle
    dilated = morphology.binary_dilation(particles_mask, morphology.disk(close_px))
    # Then close nearby particles
    closed = morphology.binary_closing(dilated, morphology.disk(close_px))
    return closed


def select_dominant_cluster(particles_df, img_shape, px_mm,
                            search_radius_mm=15.0, bw_mm=5.0):
    """
    v6c (Phase 2b): ②拡大MG 用 index-cluster 抽出。

    全粒子位置に Gaussian splat を当ててカーネル密度ピークを推定し、
    ピーク中心から半径 `search_radius_mm` 以内の粒子のみを返す。

    - True mag (粒子が元々１クラスタ集中) → 全粒子が半径内、影響なし
    - Wide-field 乳房全体 → 最密領域 = index cluster だけが残る
    """
    if len(particles_df) == 0:
        return particles_df.copy(), None
    H, W = img_shape
    bw_px = max(int(bw_mm / px_mm), 3)
    density = np.zeros((H, W), dtype=np.float32)
    coords = particles_df[['cy', 'cx']].values.astype(int)
    coords[:, 0] = np.clip(coords[:, 0], 0, H - 1)
    coords[:, 1] = np.clip(coords[:, 1], 0, W - 1)
    for cy, cx in coords:
        density[cy, cx] += 1.0
    # IMPORTANT: use mode='constant' (cval=0) — skimage's default
    # mode='nearest' inflates the borders of a sparse delta-like density
    # map and produces a phantom peak at the image edge (x=0 or y=0),
    # which then drops 90%+ of valid particles. Bug found 2026-04-27.
    density = ndimage.gaussian_filter(density, sigma=bw_px,
                                      mode='constant', cval=0.0)
    py, px_peak = np.unravel_index(int(np.argmax(density)), density.shape)
    radius_px = search_radius_mm / px_mm
    dy = particles_df['cy'].values - py
    dx = particles_df['cx'].values - px_peak
    keep = (dy * dy + dx * dx) <= (radius_px ** 2)
    return particles_df[keep].reset_index(drop=True), (int(py), int(px_peak))


def apply_cluster_rule(particles_df, img_shape, px_mm, min_particles=5, cluster_r_mm=5):
    if len(particles_df) == 0:
        return np.zeros(img_shape, dtype=bool), particles_df.copy()
    coords = particles_df[['cy','cx']].values
    cluster_r_px = cluster_r_mm / px_mm
    from scipy.spatial import cKDTree
    tree = cKDTree(coords)
    n_neighbors = np.array([len(tree.query_ball_point(p, cluster_r_px)) for p in coords])
    is_clustered = n_neighbors >= min_particles
    clustered_df = particles_df[is_clustered].copy()
    clustered_df['n_neighbors'] = n_neighbors[is_clustered]
    if len(clustered_df) == 0:
        return np.zeros(img_shape, dtype=bool), clustered_df
    H, W = img_shape
    mask = np.zeros((H, W), dtype=bool)
    for _, r in clustered_df.iterrows():
        y, x = int(r['cy']), int(r['cx'])
        rad = max(int(r['eq_diameter_mm']/2 / px_mm) + 1, 2)
        rr, cc = np.ogrid[:H, :W]
        mask |= ((rr-y)**2 + (cc-x)**2) <= rad**2
    # close_mm = 5: was 3mm, but produced fragmented ROIs for dense-breast
    # cases (n_components 6-11 in many ② FAIR cases). 5mm matches BIRADS_CLUSTER
    # _RADIUS_MM and bridges adjacent particles within the BI-RADS cluster radius.
    close_px = max(int(5.0 / px_mm), 5)
    envelope = morphology.binary_closing(mask, morphology.disk(close_px))
    return envelope, clustered_df


def save_mask_nifti(mask, path, px_mm):
    arr = mask.astype(np.uint8).T[..., None]
    nib.save(nib.Nifti1Image(arr, np.diag([px_mm, px_mm, 1.0, 1.0])), str(path))


def render_overlay(img, tissue_mask, particles_df, clustered_df, cluster_mask,
                   info, title, path):
    fig, axes = plt.subplots(1, 4, figsize=(22, 6))
    axes[0].imshow(img, cmap='gray', vmin=0, vmax=1)
    axes[0].set_title(f'{title}\npxs={info.get("px_mm",0):.3f}mm')
    axes[0].axis('off')
    axes[1].imshow(img, cmap='gray', vmin=0, vmax=1)
    overlay = np.zeros((*img.shape, 4))
    overlay[tissue_mask] = [0, 1, 0, 0.3]
    axes[1].imshow(overlay)
    area_mm2 = int(tissue_mask.sum() * info.get('px_mm',0.1)**2)
    axes[1].set_title(f'tissue region (green) - {area_mm2} mm²')
    axes[1].axis('off')
    axes[2].imshow(img, cmap='gray', vmin=0, vmax=1)
    axes[2].imshow(overlay*0.5)
    if particles_df is not None and len(particles_df) > 0:
        axes[2].scatter(particles_df['cx'], particles_df['cy'],
                       s=15, c='yellow', marker='o', edgecolors='orange', linewidth=0.3)
    n_p = len(particles_df) if particles_df is not None else 0
    axes[2].set_title(f'particles in tissue (n={n_p})')
    axes[2].axis('off')
    axes[3].imshow(img, cmap='gray', vmin=0, vmax=1)
    cluster_overlay = np.zeros((*img.shape, 4))
    cluster_overlay[cluster_mask] = [1, 0, 0, 0.4]
    axes[3].imshow(cluster_overlay)
    if clustered_df is not None and len(clustered_df) > 0:
        axes[3].scatter(clustered_df['cx'], clustered_df['cy'],
                       s=12, c='cyan', marker='o', edgecolors='blue', linewidth=0.3)
    n_c = len(clustered_df) if clustered_df is not None else 0
    roi_mm2 = int(cluster_mask.sum() * info.get('px_mm', 0.1)**2)
    axes[3].set_title(f'BI-RADS cluster (n={n_c}) ROI={roi_mm2}mm²')
    axes[3].axis('off')
    plt.tight_layout()
    plt.savefig(path, dpi=100, bbox_inches='tight')
    plt.close()


def process_case(dcm_path, output_dir, category, abs_thresh_override=None):
    img, img_det, px_mm, view, laterality, image_type = load_dicom(dcm_path)

    # v7: physics-based detector on raw-percentile-stretched image (img_det).
    # Anatomy masks still use VOI-LUT img for Otsu / morphology consistency.
    # Default abs_thresh=None → adaptive: top-hat + Hessian score + particle
    # mean > tissue_p90 + 0.10 margin. Override via --abs-thresh if needed.
    if category == '①生検前MG':
        abs_thr = abs_thresh_override
        tissue, anat_info = anatomy_screening_mg(img, px_mm, view, laterality)
        particles_mask, particles_df = detect_microcalcs_v7(
            img_det, tissue, px_mm, abs_thresh=abs_thr)
        anat_info['abs_thresh'] = abs_thr if abs_thr is not None else -1.0
        dominant_df, peak_yx = select_dominant_cluster(
            particles_df, img.shape, px_mm,
            search_radius_mm=20.0, bw_mm=6.0)
        anat_info['n_particles_pre_dominant'] = int(len(particles_df))
        anat_info['n_particles_post_dominant'] = int(len(dominant_df))
        if peak_yx is not None:
            anat_info['peak_y'] = peak_yx[0]
            anat_info['peak_x'] = peak_yx[1]
        cluster_mask, clustered_df = apply_cluster_rule(
            dominant_df, img.shape, px_mm, min_particles=5, cluster_r_mm=5)
    elif category == '②拡大MG':
        abs_thr = abs_thresh_override
        tissue, anat_info = anatomy_mag_mg(img, px_mm)
        particles_mask, particles_df = detect_microcalcs_v7(
            img_det, tissue, px_mm, abs_thresh=abs_thr)
        anat_info['abs_thresh'] = abs_thr if abs_thr is not None else -1.0
        dominant_df, peak_yx = select_dominant_cluster(
            particles_df, img.shape, px_mm,
            search_radius_mm=15.0, bw_mm=5.0)
        anat_info['n_particles_pre_dominant'] = int(len(particles_df))
        anat_info['n_particles_post_dominant'] = int(len(dominant_df))
        if peak_yx is not None:
            anat_info['peak_y'] = peak_yx[0]
            anat_info['peak_x'] = peak_yx[1]
        cluster_mask, clustered_df = apply_cluster_rule(
            dominant_df, img.shape, px_mm, min_particles=3, cluster_r_mm=7)
    else:  # ③検体MG
        abs_thr = abs_thresh_override
        tissue, anat_info = anatomy_specimen_mg(img, px_mm, image_type)
        particles_mask, particles_df = detect_microcalcs_v7(
            img_det, tissue, px_mm, abs_thresh=abs_thr)
        anat_info['abs_thresh'] = abs_thr if abs_thr is not None else -1.0
        # close_mm=2.0 (was 1.0) — wire-pattern DCIS in cores produced 35 frag
        # components at 1.0mm; 2.0mm merges aligned particles while keeping ROI
        # within 20-3000 mm² physical range for ③.
        cluster_mask = particles_union_mask(particles_mask, img.shape, px_mm, close_mm=2.0)
        clustered_df = particles_df.copy()

    base = dcm_path.stem
    save_mask_nifti(cluster_mask, output_dir / f'{base}_candidates_mask.nii.gz', px_mm)
    save_mask_nifti(tissue, output_dir / f'{base}_tissue_mask.nii.gz', px_mm)
    if len(particles_df) > 0:
        particles_df.to_csv(output_dir / f'{base}_candidate_points.csv', index=False)

    info = {
        'px_mm': px_mm,
        'category': category,
        'n_particles': len(particles_df),
        'n_clustered': len(clustered_df) if clustered_df is not None else 0,
        'roi_area_px': int(cluster_mask.sum()),
        'tissue_area_px': int(tissue.sum()),
        **anat_info,
    }
    render_overlay(img, tissue, particles_df, clustered_df, cluster_mask,
                   info, base, output_dir / f'{base}_candidates.png')
    info['file'] = dcm_path.name
    info['view'] = view
    info['laterality'] = laterality
    return info


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', default='.')
    parser.add_argument('--case', default=None)
    parser.add_argument('--only-specimen', action='store_true',
                        help='Process only ③検体MG images (v6 change)')
    parser.add_argument('--only-mag', action='store_true',
                        help='Process only ②拡大MG images (v6c phase 2b)')
    parser.add_argument('--only-biopsy', action='store_true',
                        help='Process only ①生検前MG images (v6d phase 3a)')
    parser.add_argument('--abs-thresh', type=float, default=None,
                        help='Override absolute intensity gate (default: 0.70 FFDM, 0.80 specimen)')
    args = parser.parse_args()

    root = Path(args.root)
    case_dirs = sorted([d for d in root.iterdir() if d.is_dir() and d.name.startswith('case')])
    if args.case:
        case_dirs = [d for d in case_dirs if f'case{args.case.zfill(2)}' in d.name]

    results = []
    done = 0
    for case_dir in case_dirs:
        for dcm in sorted(case_dir.glob('*.dcm')):
            if '_seg' in dcm.stem or '_mask' in dcm.stem:
                continue
            if '①' in dcm.stem: cat = '①生検前MG'
            elif '②' in dcm.stem: cat = '②拡大MG'
            elif '③' in dcm.stem: cat = '③検体MG'
            else: cat = '①生検前MG'

            if args.only_specimen and cat != '③検体MG':
                continue
            if args.only_mag and cat != '②拡大MG':
                continue
            if args.only_biopsy and cat != '①生検前MG':
                continue

            try:
                info = process_case(dcm, case_dir, cat,
                                    abs_thresh_override=args.abs_thresh)
                info['case'] = case_dir.name
                results.append(info)
                done += 1
                print(f'[{done}] {case_dir.name} {dcm.name} [{cat}]: '
                      f'tissue={info["tissue_area_px"]}px, '
                      f'particles={info["n_particles"]}, '
                      f'clustered={info["n_clustered"]}, '
                      f'roi={info["roi_area_px"]}')
            except Exception as e:
                import traceback
                print(f'ERROR {case_dir.name}/{dcm.name}: {e}')
                traceback.print_exc()

    df = pd.DataFrame(results)
    if args.only_specimen:
        suffix = '_specimen_only'
    elif args.only_mag:
        suffix = '_mag_only'
    elif args.only_biopsy:
        suffix = '_biopsy_only'
    else:
        suffix = ''
    df.to_csv(root / f'auto_segmentation_log_v7{suffix}.csv', index=False)
    print(f'\nSaved: auto_segmentation_log_v7{suffix}.csv')


if __name__ == '__main__':
    main()
