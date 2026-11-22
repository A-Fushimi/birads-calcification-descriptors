#!/usr/bin/env python3
"""
specimen_detector.py — 検体撮影（③）の石灰化粒子検出 v3

旧検出（v7 の種＋67番の容器内側）の目視確認で、見える石灰化の多くを取りこぼし、
組織片（生検コア）の縁や先端を多く拾っていた。原因は「空気を含む局所背景に対する明るさ」で
候補を選んでいたこと。コアは幅約 2 mm と細く、縁や先端はそれだけで背景（空気）より明るい。

v3 の考え方：
  1. 組織マスク：線形輝度から「コアより大きな円板（4 mm）のオープニング」＝容器の床の局所レベルを引き、
     床の揺らぎ（MAD）の K 倍を超える部分を組織とする（0.2 mm 格子で計算）。床の明るさのむらや
     装置の枠の段差に引っ張られない。画像の縁に接する成分（装置の枠）、輪状の成分と照射野の縁に
     沿う成分（容器の縁）、太い部分から離れた細い構造（空気中の線）は除く。
  2. 石灰化の候補：組織の外を +∞ にした円板オープニングとの差（残差）を 3 つのスケールで取る。
     空気を背景に使わないので、コアの縁・先端は「明るい局所構造」にならない。
     スケールが大きいほど組織片自体の起伏（盛り上がり・重なり）を拾いやすいので閾値を高くする。
     閾値は「組織と床の濃度差 D」の倍数と、組織内ノイズの倍数の両方を満たすこと（ヒステリシス）。
     粒子は最小スケール（0.12 mm）で閾値を超える点状の頂点を必ず含むこと。さらに、最小スケールの
     残差が最大スケール（0.5 mm）の残差の POINT_RATIO 倍以上あること（点状らしさ）。石灰化はスケールを
     上げても残差がほぼ横ばいだが、組織片の盛り上がりは大きいスケールほど残差が増える。
     最小スケールで S1_STRONG×D 以上の強い頂点は、大きく濃い石灰化として点状らしさを問わない。
  3. 粒子の計測は 30番と同じ定義（FWHM 再分割・強度重みモーメント・solidity・鮮鋭度）。
     ただし局所背景は組織マスク内の画素だけから取り、FWHM 領域も組織内に限る。

画素間隔は被写体面の値（検出器面の画素間隔 ÷ 拡大率。古い装置 約 0.031 mm、新しい装置 約 0.093 mm）を使い、
すべての大きさの定数は被写体面の mm で与えて画素に換算する（object_px_mm）。
"""
import math
import numpy as np
from scipy import ndimage as ndi
from skimage import filters, measure, morphology, segmentation

# ---------------- パラメータ（目視合格の時点で凍結する） ----------------
# v3.1（2026-10-18）：第1回目視（約9割、余計な印ほぼなし）を受け、最小スケールの閾値 0.4→0.3、SNR_HI 6→5。
# v3.0 の版は snapshot_v3.0/ に保存。
PARAMS = dict(
    TISSUE_SMOOTH_MM=0.3,     # 組織マスク用の平滑化
    DISH_INNER_FRAC=0.95,     # 古い装置：容器半径のこの割合より内側（縁の円環を外す）
    DISH_MIN_R_MM=12.0,       # 容器とみなす最小半径（被写体面）
    TISSUE_BG_R_MM=4.0,       # 組織マスクの局所背景（容器の床）を取る円板の半径
    TISSUE_K=6.0,             # 組織＝床の水準 + K × 床の揺らぎ（MAD）を超える
    THICK_R_MM=0.4,           # これより細い組織は「太い部分の近く」だけ残す
    TIP_REACH_MM=1.0,         # 太い部分からこの距離までの細い部分（コアの先端）は残す
    EDGE_MM=2.0,              # 古い装置：照射野の縁の帯の幅
    TISSUE_MIN_MM2=1.0,       # これより小さい組織成分は捨てる
    RING_FILL_MAX=0.25,       # 面積/穴埋め面積がこれ未満の大きな成分は容器の縁とみなす
    SCALES=((0.12, 0.3), (0.25, 1.0), (0.5, 2.0)),   # (円板の半径 mm, 高い方の閾値 ×D)。
                              # 粒子は最小スケールの閾値を超える点を必ず含むこと（大きいスケールは広がりの把握に使う）
    POINT_RATIO=0.6,          # 点状らしさ：最小スケールの残差 / 最大スケールの残差 がこれ以上
    S1_STRONG=1.0,            # 最小スケールの残差がこれ（×D）以上なら点状らしさを問わない（大きく濃い石灰化）
    SMALL_R_MIN_PX=2,         # 円板の半径の下限（画素）。新しい装置では 0.12 mm が 2 画素になる
    LO_FRAC=0.5,              # ヒステリシスの低い方の閾値 = 高い方 × LO_FRAC
    DET_SMOOTH_MM=0.04,       # 検出前の軽い平滑化（ノイズ抑制）
    SNR_HI=5.0, SNR_LO=3.0,   # 閾値の下限（残差 / 組織内ノイズ）
    MAX_FRAC_OF_PIECE=0.25,   # 粒子がその組織片の面積のこの割合を超えるものは除く（容器の縁の破片など）
    MIN_DIAM_MM=0.10,         # 粒子の最小等価直径
    MAX_DIAM_MM=3.0,          # 粒子の最大等価直径（67番と同じ）
)


def _disk(r):
    return morphology.disk(max(1, int(round(r))))


def dish_circle(det):
    """古い装置の容器（最大の明るい連結領域）の中心と半径（67番 dish_interior と同じ求め方）。"""
    body = morphology.remove_small_objects(det > np.percentile(det, 60), 5000)
    pr = measure.regionprops(measure.label(body))
    if not pr:
        return None
    big = max(pr, key=lambda r: r.area)
    cy, cx = big.centroid
    return cy, cx, math.sqrt(big.area / math.pi)


def field_mask(det, px_mm, P=PARAMS):
    """照射野。古い装置（被写体面の画素 < 0.06 mm）は容器の内側、新しい装置は全面。"""
    H, W = det.shape
    if px_mm < 0.06:
        d = dish_circle(det)
        if d is not None and d[2] * px_mm >= P['DISH_MIN_R_MM']:   # 小さすぎる円は容器ではない
            cy, cx, R = d
            yy, xx = np.ogrid[:H, :W]
            return ((yy - cy) ** 2 + (xx - cx) ** 2) <= (P['DISH_INNER_FRAC'] * R) ** 2, d
    m = np.ones((H, W), bool)
    return m, None


def tissue_mask(det, px_mm, P=PARAMS):
    """組織（生検コア）のマスクと、容器の床の局所レベル（floor）を返す。"""
    field, dish = field_mask(det, px_mm, P)
    sm = filters.gaussian(det, sigma=max(1.0, P['TISSUE_SMOOTH_MM'] / px_mm))
    L = sm                       # 線形輝度（対数は暗部のノイズを過大に強調するため使わない）
    f = max(1, int(round(0.2 / px_mm)))
    H, W = det.shape
    Hs, Ws = H // f, W // f
    Ls = L[:Hs * f, :Ws * f].reshape(Hs, f, Ws, f).mean(axis=(1, 3))
    fs = field[:Hs * f, :Ws * f].reshape(Hs, f, Ws, f).all(axis=(1, 3))
    # 照射野の外は照射野内の中央値で埋め、オープニングが外の値に引っ張られないようにする
    Lf = np.where(fs, Ls, np.median(Ls[fs]) if fs.any() else np.median(Ls))
    rad = max(2, int(round(P['TISSUE_BG_R_MM'] / (px_mm * f))))
    bgs = ndi.grey_opening(Lf, footprint=_disk(rad))
    bgs = filters.gaussian(bgs, sigma=1.0, preserve_range=True)   # 強く平滑化すると段差の脇に偽の帯ができる
    ds_ = Lf - bgs
    # 閾値：照射野の大半は床（空気）なので、差分の中央値と MAD が床の水準と揺らぎを表す
    v = ds_[fs]
    m0 = float(np.median(v)); sg = float(1.4826 * np.median(np.abs(v - m0)))
    if sg < 1e-4:   # 床が 0 に切り詰められた画像（揺らぎが測れない）は、明るい側の広がりの 2% を下限にする
        sg = 0.02 * (float(np.percentile(v, 99.5)) - m0)
    thr = m0 + P['TISSUE_K'] * sg
    ts = (ds_ > thr) & fs
    t = np.zeros((H, W), bool)
    t[:Hs * f, :Ws * f] = np.repeat(np.repeat(ts, f, 0), f, 1)
    # 元の解像度で縁を整える：拡大した差分の代わりに、縮小格子の閾値を元画像の局所レベルで再判定
    bg_full = np.zeros((H, W)); bg_full[:Hs * f, :Ws * f] = np.repeat(np.repeat(bgs, f, 0), f, 1)
    if Hs * f < H: bg_full[Hs * f:, :] = bg_full[Hs * f - 1, :]
    if Ws * f < W: bg_full[:, Ws * f:] = bg_full[:, [Ws * f - 1]]
    near = morphology.binary_dilation(t, _disk(2 * f))
    t = near & ((L - bg_full) > thr) & field
    # 細い構造（容器の縁の断片・段差の帯・空気中の線）は、太い部分（コア本体）の近くだけ残す
    thick = morphology.binary_opening(t, _disk(P['THICK_R_MM'] / px_mm))
    t = t & morphology.binary_dilation(thick, _disk(P['TIP_REACH_MM'] / px_mm))
    t = morphology.remove_small_objects(t, max(4, int(P['TISSUE_MIN_MM2'] / px_mm ** 2)))
    # 照射野の縁から EDGE_MM 以内に大半がある成分は容器の縁とみなす
    if dish is not None:
        edge_band = field & ~morphology.binary_erosion(field, _disk(P['EDGE_MM'] / px_mm))
    else:
        edge_band = np.zeros_like(field)
    lab = measure.label(t)
    keep = np.zeros(lab.max() + 1, bool)
    for r in measure.regionprops(lab):
        y0, x0, y1, x1 = r.bbox
        if y0 == 0 or x0 == 0 or y1 == H or x1 == W:          # 装置の枠・照射野の外
            continue
        if r.area * px_mm ** 2 > 20 and r.area / r.filled_area < P['RING_FILL_MAX']:   # 容器の縁
            continue
        if edge_band[r.coords[:, 0], r.coords[:, 1]].mean() > 0.5:
            continue
        keep[r.label] = True
    t = keep[lab]
    if t.any():
        t = ndi.binary_fill_holes(t) & field
    return t, field, dish, bg_full, thr


def detect(det, px_mm, P=PARAMS, return_maps=False):
    """検体画像 det（0–1 の線形画像）から粒子の種 (cy, cx, 等価直径 mm, SNR, 各スケールの残差/D) を返す。"""
    tissue, field, dish, floor, thr = tissue_mask(det, px_mm, P)
    out = dict(tissue=tissue, field=field, dish=dish)
    if tissue.sum() < 100:
        return ([], out) if return_maps else []
    # 計算は組織の外接矩形（＋余白）に限る
    pad = int(1.0 / px_mm) + 4
    ys, xs = np.where(tissue)
    r0, r1 = max(0, ys.min() - pad), min(det.shape[0], ys.max() + pad + 1)
    c0, c1 = max(0, xs.min() - pad), min(det.shape[1], xs.max() + pad + 1)
    img = filters.gaussian(det[r0:r1, c0:c1], sigma=max(0.5, P['DET_SMOOTH_MM'] / px_mm), preserve_range=True)
    tis = tissue[r0:r1, c0:c1]
    # 組織内のノイズ：高域成分（画像 − σ2画素の平滑）の MAD
    hp = img - filters.gaussian(img, sigma=2.0, preserve_range=True)
    v = hp[morphology.binary_erosion(tis, _disk(2))] if tis.sum() > 500 else hp[tis]
    noise = float(1.4826 * np.median(np.abs(v - np.median(v)))) or 1e-6
    # 組織と空気の濃度差 D：組織内の (画像 − 局所の床) の中央値。床の明るさが場所で違っても測れる
    D = max(float(np.median((img - floor[r0:r1, c0:c1])[tis])), 1e-6)

    # マルチスケールの残差：組織の外を +∞ にした円板オープニングとの差。
    # 大きいスケールほど組織片自体の起伏（盛り上がり・重なり）を拾いやすいので、閾値を高くする。
    big = float(img.max()) + 1.0
    x = np.where(tis, img, big)
    cand = np.zeros_like(tis)
    res_best = np.zeros(img.shape)          # 各画素で (残差 / そのスケールの閾値) が最大のもの
    res_by = []
    for r_mm, thr_d in P['SCALES']:
        r_px = max(r_mm / px_mm, P['SMALL_R_MIN_PX'])
        op = ndi.grey_opening(x, footprint=_disk(r_px))
        res = np.where(tis, img - np.minimum(op, img), 0.0)
        hi = max(P['SNR_HI'] * noise, thr_d * D)
        lo = max(P['SNR_LO'] * noise, P['LO_FRAC'] * thr_d * D)
        cand |= filters.apply_hysteresis_threshold(res, lo, hi) & tis
        res_best = np.maximum(res_best, res / hi)
        res_by.append(res)
        if len(res_by) == 1:
            hi_first = hi
    r_min = P['MIN_DIAM_MM'] / 2 / px_mm
    r_max = P['MAX_DIAM_MM'] / 2 / px_mm
    a_min, a_max = max(2, int(math.pi * r_min ** 2)), int(math.pi * r_max ** 2)
    tlab = measure.label(tis)
    tarea = np.bincount(tlab.ravel())
    seeds = []
    for reg in measure.regionprops(measure.label(cand)):
        if not (a_min <= reg.area <= a_max):
            continue
        cc = reg.coords
        comp = np.bincount(tlab[cc[:, 0], cc[:, 1]]).argmax()
        if reg.area > P['MAX_FRAC_OF_PIECE'] * tarea[comp]:      # 組織片の中の石灰化ではなく、明るい小片そのもの
            continue
        s1 = res_by[0][cc[:, 0], cc[:, 1]].max()
        if s1 < hi_first:                                        # 最小スケールで点状の頂点がない
            continue
        s3 = res_by[-1][cc[:, 0], cc[:, 1]].max()
        if s1 < P['S1_STRONG'] * D and s1 < P['POINT_RATIO'] * s3:   # 大きいスケールほど高い＝組織片の盛り上がり
            continue
        k = np.argmax(res_best[cc[:, 0], cc[:, 1]])
        yy, xx = cc[k]
        rels = [float(rr[cc[:, 0], cc[:, 1]].max() / D) for rr in res_by]
        seeds.append((float(yy + r0), float(xx + c0), float(reg.equivalent_diameter * px_mm),
                      float(max(rr[cc[:, 0], cc[:, 1]].max() for rr in res_by) / noise), rels))
    out.update(noise=noise, D=D, bbox=(r0, r1, c0, c1), res_best=res_best)
    return (seeds, out) if return_maps else seeds


# ---------------- 粒子の計測（30番と同じ定義、背景は組織内のみ） ----------------
def measure_particle(img, tissue, cy, cx, r_seed_px, px_mm, max_diam_mm=PARAMS['MAX_DIAM_MM']):
    H, W = img.shape
    # 30番の画素単位の窓の定数（0.1 mm 画素で r 2–15、pad 8–40）を mm に読み替える
    k = 0.1 / px_mm
    r = int(max(2 * k, min(r_seed_px, 15 * k)))
    pad = int(min(max(8 * k, 4 * r), 40 * k))
    r0, r1 = max(0, int(cy) - pad), min(H, int(cy) + pad + 1)
    c0, c1 = max(0, int(cx) - pad), min(W, int(cx) + pad + 1)
    win = img[r0:r1, c0:c1].astype(np.float64)
    tw = tissue[r0:r1, c0:c1]
    if win.size < 49:
        return None
    ly, lx = int(cy) - r0, int(cx) - c0
    yy, xx = np.mgrid[0:win.shape[0], 0:win.shape[1]]
    dist = np.hypot(yy - ly, xx - lx)

    # 局所背景：輪帯のうち組織内の画素だけ（空気を背景に入れない）
    ann = (dist >= 2.5 * r + 2) & (dist <= 4.0 * r + 6) & tw
    if ann.sum() < 15:
        ann = (dist >= 1.5 * r + 1) & tw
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
    shape_ok = contrast > 3 * sd

    half = bg + 0.5 * contrast
    bw = (win >= half) & tw
    lab = measure.label(bw)
    pid = lab[ly, lx]
    if pid == 0:
        sub = np.where(core, win, -np.inf)
        py, px_ = np.unravel_index(np.argmax(sub), sub.shape)
        pid = lab[py, px_]
        if pid == 0:
            return None
    m = (lab == pid)
    if m.sum() < 3:                    # 30番と同じ（画素単位。装置間で mm の下限は揃わない）
        return None
    if m.sum() > math.pi * (max_diam_mm / 2 / px_mm) ** 2:
        return None
    bnd = segmentation.find_boundaries(m, mode='outer')
    touching = bool(bnd[[0, -1], :].any() or bnd[:, [0, -1]].any())
    props = measure.regionprops(m.astype(np.uint8))[0]

    net = np.where(m, np.clip(win - bg, 0, None), 0.0)
    tot = net.sum()
    if tot <= 0:
        return None
    my = (net * yy).sum() / tot
    mx = (net * xx).sum() / tot
    mu20 = (net * (yy - my) ** 2).sum() / tot
    mu02 = (net * (xx - mx) ** 2).sum() / tot
    mu11 = (net * (yy - my) * (xx - mx)).sum() / tot
    tr, dt = mu20 + mu02, mu20 * mu02 - mu11 ** 2
    disc = max(tr * tr / 4 - dt, 0.0)
    l1 = max(tr / 2 + math.sqrt(disc), 1e-9)
    l2 = max(tr / 2 - math.sqrt(disc), 1e-9)
    sig_maj, sig_min = math.sqrt(l1), math.sqrt(l2)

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
        iw_size_mm=2.0 * math.sqrt(sig_maj * sig_min) * px_mm,
        elongation=sig_min / sig_maj,
        solidity=float(props.solidity),
        peak=peak, bg=bg, contrast=contrast, cnr=contrast / sd,
        sharpness_per_mm=sharp,
        edge_touch=int(touching), shape_ok=int(shape_ok),
    )


def object_px_mm(ds, px_det):
    """被写体面の画素間隔 = 検出器面の画素間隔 / 拡大率（拡大率の記録がなければ SID/SOD、なければ 1）。"""
    mag = None
    try:
        mag = float(ds.EstimatedRadiographicMagnificationFactor)
    except Exception:
        try:
            mag = float(ds.DistanceSourceToDetector) / float(ds.DistanceSourceToPatient)
        except Exception:
            mag = 1.0
    return px_det / mag, mag
