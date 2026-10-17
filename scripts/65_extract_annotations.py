#!/usr/bin/env python3
"""
65_extract_annotations.py — 先生が描いた赤丸を画像から自動抽出する

注釈の形式は「石灰化1個ごとの点」ではなく「石灰化のある**領域**を囲む赤い円」だった。
そこで円の中心と半径を取り出し、クロップ座標系（＝元DICOM座標系）へ戻す。

座標復元：
  PNG は matplotlib の描画物なので、画像領域は図の一部分にすぎない。
  白背景でない画素の占有率から軸領域の外接矩形を求め、index.csv の (h, w) へ線形写像する。
  シアンのグリッド線（10mm 間隔）が復元位置と合うかを検算に使う。

出力: groundtruth_regions.csv（列 name, cy, cx, r_px, r_mm ＝クロップ座標系）
"""
import os, csv
import numpy as np
from PIL import Image
from skimage import measure, morphology

HERE = os.path.dirname(os.path.abspath(__file__))
GT = os.path.join(HERE, 'groundtruth')


def axes_bbox(rgb):
    """図の中で画像が描かれている矩形を求める（白背景でない画素の占有率から）。"""
    nonwhite = ~((rgb[:, :, 0] > 245) & (rgb[:, :, 1] > 245) & (rgb[:, :, 2] > 245))
    rows = nonwhite.mean(axis=1)
    cols = nonwhite.mean(axis=0)
    ry = np.where(rows > 0.9)[0]
    rx = np.where(cols > 0.9)[0]
    if len(ry) < 10 or len(rx) < 10:
        return None
    return ry.min(), ry.max(), rx.min(), rx.max()


def red_mask(rgb):
    """赤の注釈だけを取り出す。シアンのグリッド（R低）や灰色画像（R≈G≈B）は除く。"""
    r = rgb[:, :, 0].astype(int)
    g = rgb[:, :, 1].astype(int)
    b = rgb[:, :, 2].astype(int)
    return (r > 120) & (r - np.maximum(g, b) > 60)


def main():
    idx = {r['name']: r for r in csv.DictReader(open(os.path.join(GT, 'index.csv')))}
    rows = []
    for name, rec in sorted(idx.items()):
        p = os.path.join(GT, f'{name}.png')
        if not os.path.exists(p):
            continue
        rgb = np.asarray(Image.open(p).convert('RGB'))
        bb = axes_bbox(rgb)
        if bb is None:
            print(f'{name}: 軸領域を特定できず'); continue
        y0, y1, x0, x1 = bb
        m = red_mask(rgb)[y0:y1 + 1, x0:x1 + 1]
        if m.sum() < 50:
            print(f'{name}: 注釈なし')
            continue
        # 円周が途切れていても拾えるよう軽く閉じる
        m = morphology.binary_closing(m, morphology.disk(3))
        H, W = m.shape
        h, w = int(rec['h']), int(rec['w'])
        px_mm = float(rec['px_mm'])
        sy, sx = h / H, w / W
        n = 0
        for reg in measure.regionprops(measure.label(m)):
            if reg.area < 200:                      # 描画ノイズを除く
                continue
            ry0, rx0, ry1, rx1 = reg.bbox
            cy = (ry0 + ry1) / 2 * sy
            cx = (rx0 + rx1) / 2 * sx
            r_px = 0.25 * ((ry1 - ry0) * sy + (rx1 - rx0) * sx)   # 平均半径
            rows.append(dict(name=name, case=rec['case'], category=rec['category'],
                             file=rec['file'], px_mm=px_mm,
                             cy=round(cy, 1), cx=round(cx, 1),
                             r_px=round(r_px, 1), r_mm=round(r_px * px_mm, 2),
                             r0=int(rec['r0']), c0=int(rec['c0'])))
            n += 1
        print(f'{name:16s} 円 {n} 個   （PNG軸 {W}x{H} → クロップ {w}x{h}, {px_mm:.3f} mm/px）')
    if not rows:
        print('\n赤い注釈が見つからなかった'); return
    with open(os.path.join(HERE, 'groundtruth_regions.csv'), 'w', newline='') as f:
        w2 = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w2.writeheader(); w2.writerows(rows)
    print(f'\nwrote groundtruth_regions.csv （{len(rows)} 領域 / '
          f'{len({r["name"] for r in rows})} 画像）')
    rr = [r['r_mm'] for r in rows]
    print(f'領域半径: 中央値 {np.median(rr):.1f} mm, 範囲 {min(rr):.1f}-{max(rr):.1f} mm')


if __name__ == '__main__':
    main()
