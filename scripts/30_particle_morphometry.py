#!/usr/bin/env python3
"""
30_particle_morphometry.py — 石灰化粒子の形態計測（読影者代用のための定量化）

これまでの客観検証が「形は差なし」で終わった理由は3つあり、本スクリプトはそれを潰す:

  (1) 2値マスクの形状（circularity/eccentricity）を見ていた。粒子は 3-6 px しかなく、
      大域しきい値で2値化した形状は量子化ノイズが支配する。
      → 各粒子を局所背景に対する**半値幅(FWHM)**で切り出し、背景差分後の
        強度重み付き2次モーメント（サブピクセル）で測る。

  (2) 粒子の「平均」を見ていた。しかし BI-RADS の pleomorphic は
      "varying in size and shape" ＝ 病変内の**ばらつき**の記述である。
      → 病変レベルで分布統計（CV, IQR/median, エントロピー, p90/p50）を出す。
        単形性指数 monomorphism = 1/(1+CV) が punctate ↔ pleomorphic の物理的対応物。

  (3) 辺縁の鮮鋭度を測っていなかった。punctate=鋭い / amorphous=ぼやける は
      形ではなく**エッジ勾配**の差である。
      → 境界上の勾配をコントラストで正規化した sharpness (1/mm) を測る。

入力:
  ROI_annotation/case*/{①②③}*.dcm
  同 *_candidate_points.csv  … v7 検出の粒子重心（**位置の種としてのみ**使用）
  同 *_tissue_mask.nii.gz / *_manual_mask.nii.gz … 参考情報として面積のみ記録

出力:
  particle_morphometry_particles.csv  … 粒子単位
  particle_morphometry_lesion.csv     … 病変（症例×撮影種別）単位

注意: 計測は img_det（生画素 p1-p99.99 ストレッチ）で行う。
      VOI-LUT 画像は石灰化のコントラストを圧縮するため使わない。
"""
import sys, csv, glob, os, math
import numpy as np
import nibabel as nib
from skimage import measure, morphology, filters, segmentation

_here = os.path.dirname(os.path.abspath(__file__))                      # outputs/part3/v2
ROOT = os.path.abspath(os.path.join(_here, '..', '..', '..'))           # マンモトーム石灰化/
ROI_DIR = os.path.join(ROOT, 'ROI_annotation')
OUT_DIR = _here
sys.path.insert(0, ROI_DIR)
from auto_segment_v7 import load_dicom  # noqa: E402

CATEGORIES = {'①': '①生検前MG', '②': '②拡大MG', '③': '③検体MG'}
MIN_PARTICLE_PX = 3           # FWHM 領域が 3px 未満は測定不能
MAX_PARTICLE_DIAM_MM = 3.0    # 超える塊は微小石灰化ではない（クリップ・検体辺縁）
MIN_PARTICLES_FOR_LESION = 5  # 分布統計を出す最低粒子数


# ---------- 粒子単位の計測 ----------
def measure_particle(img, cy, cx, r_seed_px, px_mm):
    """半値幅で粒子を切り出し、背景差分後に形・コントラスト・辺縁鮮鋭度を測る。"""
    H, W = img.shape
    r = int(max(2, min(r_seed_px, 15)))
    pad = int(min(max(8, 4 * r), 40))
    r0, r1 = max(0, int(cy) - pad), min(H, int(cy) + pad + 1)
    c0, c1 = max(0, int(cx) - pad), min(W, int(cx) + pad + 1)
    win = img[r0:r1, c0:c1].astype(np.float64)
    if win.size < 49:
        return None
    ly, lx = int(cy) - r0, int(cx) - c0

    yy, xx = np.mgrid[0:win.shape[0], 0:win.shape[1]]
    dist = np.hypot(yy - ly, xx - lx)

    # 局所背景: 粒子から離れた輪帯（他粒子の混入は中央値で吸収）
    ann = (dist >= 2.5 * r + 2) & (dist <= 4.0 * r + 6)
    if ann.sum() < 25:
        ann = dist >= 2.5 * r + 2
    if ann.sum() < 15:
        return None
    bgv = win[ann]
    bg = float(np.median(bgv))
    sd = float(1.4826 * np.median(np.abs(bgv - bg))) or 1e-6

    core = dist <= max(1.5, r)
    peak = float(win[core].max())
    contrast = peak - bg
    if contrast <= 0:
        return None
    # 形状計測は SN が足りる粒子のみ。ただしコントラスト自体は全粒子で集計する
    # （コントラストで足切りしてからコントラストを測ると「淡さ」が消える）。
    shape_ok = contrast > 3 * sd

    # --- 半値幅(FWHM)で粒子領域を確定 ---
    half = bg + 0.5 * contrast
    bw = win >= half
    lab = measure.label(bw)
    pid = lab[ly, lx]
    if pid == 0:                       # 種の直上が閾値未満 → 近傍の最大画素へ寄せる
        sub = np.where(core, win, -np.inf)
        py, px_ = np.unravel_index(np.argmax(sub), sub.shape)
        pid = lab[py, px_]
        if pid == 0:
            return None
    m = (lab == pid)
    if m.sum() < MIN_PARTICLE_PX:
        return None
    if m.sum() > math.pi * (MAX_PARTICLE_DIAM_MM / 2 / px_mm) ** 2:
        return None
    touching = bool(segmentation.find_boundaries(m, mode='outer')[[0, -1], :].any() or
                    segmentation.find_boundaries(m, mode='outer')[:, [0, -1]].any())

    props = measure.regionprops(m.astype(np.uint8))[0]

    # --- 強度重み付き2次モーメント（2値形状に依存しないサイズ・伸長） ---
    net = np.where(m, np.clip(win - bg, 0, None), 0.0)
    tot = net.sum()
    if tot <= 0:
        return None
    my = (net * yy).sum() / tot
    mx = (net * xx).sum() / tot
    mu20 = (net * (yy - my) ** 2).sum() / tot
    mu02 = (net * (xx - mx) ** 2).sum() / tot
    mu11 = (net * (yy - my) * (xx - mx)).sum() / tot
    tr, det_ = mu20 + mu02, mu20 * mu02 - mu11 ** 2
    disc = max(tr * tr / 4 - det_, 0.0)
    l1 = max(tr / 2 + math.sqrt(disc), 1e-9)
    l2 = max(tr / 2 - math.sqrt(disc), 1e-9)
    sig_maj, sig_min = math.sqrt(l1), math.sqrt(l2)
    elong = sig_min / sig_maj                       # 1.0=真円、小さいほど伸長
    iw_size_mm = 2.0 * math.sqrt(sig_maj * sig_min) * px_mm

    # --- 辺縁鮮鋭度: 境界上の勾配 / コントラスト（1/mm） ---
    sm = filters.gaussian(win, sigma=0.6, preserve_range=True)
    gy, gx = np.gradient(sm)
    gmag = np.hypot(gy, gx)
    edge = m ^ morphology.binary_erosion(m, morphology.disk(1))
    if edge.sum() == 0:
        edge = m
    sharp = float(np.median(gmag[edge])) / contrast / px_mm

    return dict(
        cy=float(cy), cx=float(cx),
        area_mm2=float(m.sum()) * px_mm ** 2,
        fwhm_diam_mm=float(props.equivalent_diameter) * px_mm,
        iw_size_mm=iw_size_mm,
        elongation=elong,
        solidity=float(props.solidity),
        peak=peak, bg=bg, contrast=contrast, cnr=contrast / sd,
        sharpness_per_mm=sharp,
        edge_touch=int(touching), shape_ok=int(shape_ok),
    )


# ---------- 病変単位の集約 ----------
def _stats(vals, name, out):
    v = np.asarray([x for x in vals if np.isfinite(x)], dtype=float)
    if v.size == 0:
        return
    med = float(np.median(v))
    sd = float(v.std(ddof=1)) if v.size > 1 else np.nan
    q1, q3 = np.percentile(v, [25, 75])
    out[f'{name}_med'] = med
    out[f'{name}_sd'] = sd
    out[f'{name}_cv'] = (sd / med) if (np.isfinite(sd) and med != 0) else np.nan
    out[f'{name}_iqr_ratio'] = float((q3 - q1) / med) if med != 0 else np.nan
    out[f'{name}_p10'] = float(np.percentile(v, 10))
    out[f'{name}_p90'] = float(np.percentile(v, 90))
    out[f'{name}_p90_p50'] = float(np.percentile(v, 90) / med) if med != 0 else np.nan


def _entropy_log(vals, nbins=12):
    """log スケールのヒストグラム・エントロピー（サイズの多様性、0-1 正規化）。"""
    v = np.asarray([x for x in vals if np.isfinite(x) and x > 0], dtype=float)
    if v.size < 5:
        return np.nan
    h, _ = np.histogram(np.log(v), bins=nbins)
    p = h[h > 0] / h.sum()
    return float(-(p * np.log(p)).sum() / np.log(nbins))


def aggregate(parts, px_mm):
    """コントラスト系は全粒子で、形状系は shape_ok（SN十分）粒子のみで集計する。"""
    shp = [p for p in parts if p['shape_ok']]
    out = {'n_particles': len(parts), 'n_particles_shape': len(shp)}
    if len(parts) < MIN_PARTICLES_FOR_LESION:
        return out
    for key, name in [('contrast', 'contrast'), ('cnr', 'cnr')]:
        _stats([p[key] for p in parts], name, out)
    if len(shp) >= MIN_PARTICLES_FOR_LESION:
        for key, name in [('iw_size_mm', 'size'), ('fwhm_diam_mm', 'diam'), ('area_mm2', 'area'),
                          ('elongation', 'elong'), ('solidity', 'solid'),
                          ('sharpness_per_mm', 'sharp')]:
            _stats([p[key] for p in shp], name, out)
        out['size_entropy'] = _entropy_log([p['iw_size_mm'] for p in shp])

    cv_s, cv_e = out.get('size_cv', np.nan), out.get('elong_cv', np.nan)
    out['monomorphism_size'] = 1.0 / (1.0 + cv_s) if np.isfinite(cv_s) else np.nan
    out['monomorphism_shape'] = 1.0 / (1.0 + cv_e) if np.isfinite(cv_e) else np.nan
    if np.isfinite(cv_s) and np.isfinite(cv_e):
        out['monomorphism_index'] = 2.0 / (2.0 + cv_s + cv_e)

    # 空間配置（BI-RADS 分布カテゴリの物理的対応物）
    xy = np.array([[p['cy'] * px_mm, p['cx'] * px_mm] for p in parts])
    d = np.hypot(xy[:, None, 0] - xy[None, :, 0], xy[:, None, 1] - xy[None, :, 1])
    np.fill_diagonal(d, np.inf)
    _stats(d.min(1), 'nnd', out)
    cov = np.cov((xy - xy.mean(0)).T)
    ev = np.sort(np.linalg.eigvalsh(cov))[::-1]
    out['cluster_elongation'] = float(math.sqrt(max(ev[1], 0) / max(ev[0], 1e-9)))
    out['cluster_spread_mm'] = float(math.sqrt(max(ev[0], 0)))
    span_y = xy[:, 0].max() - xy[:, 0].min()
    span_x = xy[:, 1].max() - xy[:, 1].min()
    out['cluster_bbox_mm2'] = float(max(span_y, 1e-6) * max(span_x, 1e-6))
    out['particle_density_per_mm2'] = len(parts) / out['cluster_bbox_mm2']
    return out


# ---------- 1画像の処理 ----------
def process_image(dcm_path):
    base = dcm_path[:-4]
    pts_path = base + '_candidate_points.csv'
    if not os.path.exists(pts_path):
        return None, []
    seeds = list(csv.DictReader(open(pts_path)))
    if not seeds:
        return None, []

    img, img_det, px_mm, view, lat, itype = load_dicom(dcm_path)

    # candidate_points.csv は**クラスタ選別前の全候補**（乳房全体に散在する良性石灰化を含む）。
    # v7 のクラスタ包絡マスクに入るものを index cluster として別に集計する。
    cmask = None
    cpath = base + '_candidates_mask.nii.gz'
    if os.path.exists(cpath):
        a = np.squeeze(np.asarray(nib.load(cpath).dataobj))
        if a.shape != img_det.shape:
            a = a.T
        if a.shape == img_det.shape:
            cmask = a > 0

    parts = []
    for s in seeds:
        try:
            cy, cx = float(s['cy']), float(s['cx'])
            r_seed = float(s.get('eq_diameter_mm', 0.2)) / px_mm / 2
        except (KeyError, ValueError):
            continue
        p = measure_particle(img_det, cy, cx, r_seed, px_mm)
        if p:
            p['in_cluster'] = int(bool(cmask is not None and
                                       cmask[min(int(cy), cmask.shape[0] - 1),
                                             min(int(cx), cmask.shape[1] - 1)]))
            parts.append(p)

    les = aggregate(parts, px_mm)
    # index cluster に限定した集計（接頭辞 cl_）。空間指標はこちらを正とする。
    cl = [p for p in parts if p.get('in_cluster')]
    les['n_in_cluster'] = len(cl)
    if len(cl) >= MIN_PARTICLES_FOR_LESION:
        for k, v in aggregate(cl, px_mm).items():
            les[f'cl_{k}'] = v
    les.update(px_mm=px_mm, view=view, laterality=lat, image_type=itype,
               n_seeds=len(seeds))
    for suf, key in [('_manual_mask.nii.gz', 'manual_roi_area_mm2'),
                     ('_tissue_mask.nii.gz', 'tissue_area_mm2')]:
        p = base + suf
        if os.path.exists(p):
            a = np.squeeze(np.asarray(nib.load(p).dataobj))
            les[key] = float((a > 0).sum()) * px_mm ** 2
    return les, parts


def main():
    rows_les, rows_part = [], []
    for cdir in sorted(glob.glob(os.path.join(ROI_DIR, 'case*_*'))):
        if not os.path.isdir(cdir):
            continue
        case = os.path.basename(cdir)
        for prefix, cat in CATEGORIES.items():
            for dcm in sorted(glob.glob(os.path.join(cdir, prefix + '*.dcm'))):
                les, parts = process_image(dcm)
                if les is None:
                    print(f'  skip {case} {os.path.basename(dcm)}', flush=True)
                    continue
                les.update(case=case, category=cat, file=os.path.basename(dcm))
                rows_les.append(les)
                for p in parts:
                    p.update(case=case, category=cat, file=os.path.basename(dcm))
                    rows_part.append(p)
                print(f'{case} {cat} seeds={les["n_seeds"]:4d} kept={les["n_particles"]:4d} '
                      f'mono={les.get("monomorphism_index", float("nan")):.3f} '
                      f'sharp={les.get("sharp_med", float("nan")):.2f} '
                      f'cnr={les.get("cnr_med", float("nan")):.1f}', flush=True)

    for rows, fn in [(rows_les, 'particle_morphometry_lesion.csv'),
                     (rows_part, 'particle_morphometry_particles.csv')]:
        keys = []
        for r in rows:
            for k in r:
                if k not in keys:
                    keys.append(k)
        lead = [k for k in ['case', 'category', 'file'] if k in keys]
        keys = lead + [k for k in keys if k not in lead]
        with open(os.path.join(OUT_DIR, fn), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        print(f'wrote {fn}: {len(rows)} rows', flush=True)


if __name__ == '__main__':
    main()
