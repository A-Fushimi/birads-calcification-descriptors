#!/usr/bin/env python3
"""
61_groundtruth_prepare.py — 正解注釈アーム：先生がクリックする画像を書き出す

検出器同士の一致は「どちらが正しいか」を決められない。真の感度を与えられるのは
読影者の注釈だけ（赤チーム指摘#1）。層別ランダム15病変を選び、index cluster 域の
拡大PNGを書き出す。先生は各画像で**視認できる石灰化を全点クリック**するだけでよい。

選択は結果を見る前に固定シードで行う（都合のよい症例を選ばないため）。
検出結果は**表示しない**（アンカリングを避けるため）。

出力:
  groundtruth/<case>_<acq>.png     注釈用画像（等倍・グリッド付き）
  groundtruth/index.csv            画像とクロップ座標の対応（採点に使う）
  groundtruth/README.md            先生への手順
"""
import os, sys, csv, glob, random
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ANN = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'ROI_annotation'))
sys.path.insert(0, ANN)
from auto_segment_v7 import load_dicom            # noqa: E402
OUT = os.path.join(HERE, 'groundtruth')
N_PER_ACQ = 5
SEED = 20260816


def main():
    os.makedirs(OUT, exist_ok=True)
    part = [r for r in csv.DictReader(open(os.path.join(HERE, 'particle_morphometry_particles.csv')))]
    by = {}
    for r in part:
        if r.get('in_cluster') == '1':
            by.setdefault((r['case'], r['category'], r['file']), []).append(r)

    rng = random.Random(SEED)
    chosen = []
    for cat in ('①生検前MG', '②拡大MG', '③検体MG'):
        keys = sorted([k for k in by if k[1] == cat and len(by[k]) >= 10])
        chosen += rng.sample(keys, min(N_PER_ACQ, len(keys)))

    idx = []
    for case, cat, fn in chosen:
        f = os.path.join(ANN, case, fn)
        if not os.path.exists(f):
            continue
        img, det, px_mm, *_ = load_dicom(Path(f))
        pts = [(float(r['cy']), float(r['cx'])) for r in by[(case, cat, fn)]]
        ys = np.array([p[0] for p in pts]); xs = np.array([p[1] for p in pts])
        half = min(int(0.5 * max(np.ptp(ys), np.ptp(xs)) * 1.4 + 5.0 / px_mm),
                   int(min(det.shape) * 0.48))
        cy, cx = (ys.min() + ys.max()) / 2, (xs.min() + xs.max()) / 2
        r0, r1 = max(0, int(cy - half)), min(det.shape[0], int(cy + half))
        c0, c1 = max(0, int(cx - half)), min(det.shape[1], int(cx + half))
        crop = det[r0:r1, c0:c1]
        lo, hi = np.percentile(crop, [45, 99.2])
        disp = np.clip((crop - lo) / (hi - lo + 1e-9), 0, 1)

        name = f'{case}_{cat[0]}'
        fig, ax = plt.subplots(figsize=(12, 12 * disp.shape[0] / max(disp.shape[1], 1)))
        ax.imshow(disp, cmap='gray', vmin=0, vmax=1, interpolation='nearest')
        # 10mm グリッド（座標復元とクリック精度の補助）
        step = 10.0 / px_mm
        for gx in np.arange(0, disp.shape[1], step):
            ax.axvline(gx, color='#00FFFF', lw=0.3, alpha=0.35)
        for gy in np.arange(0, disp.shape[0], step):
            ax.axhline(gy, color='#00FFFF', lw=0.3, alpha=0.35)
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f'{name}   ({cat})   grid = 10 mm', fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, f'{name}.png'), dpi=110)
        plt.close(fig)
        idx.append(dict(name=name, case=case, category=cat, file=fn, px_mm=px_mm,
                        r0=r0, c0=c0, h=disp.shape[0], w=disp.shape[1],
                        n_v7_in_cluster=len(pts)))
        print(f'{name:16s} {disp.shape[1]}x{disp.shape[0]} px  '
              f'({disp.shape[1]*px_mm:.0f}x{disp.shape[0]*px_mm:.0f} mm)', flush=True)

    with open(os.path.join(OUT, 'index.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(idx[0].keys())); w.writeheader(); w.writerows(idx)

    open(os.path.join(OUT, 'README.md'), 'w').write("""# 正解注釈のお願い（所要 1〜2時間）

## 目的
検出器の**真の感度**を測るには、読影者が「見える石灰化」を全点指し示した参照が要ります。
検出器同士を比べても、どちらが正しいかは決まりません。

## 手順
1. このフォルダの PNG を1枚ずつ開いてください（15枚）。
2. **視認できる石灰化をすべてクリック**して、座標を記録してください。
   - 迷ったものは含めて構いません（後で局所コントラストで層別します）
   - 明らかな血管・皮膚・線維組織は含めないでください
3. 記録方法はどれでも構いません：
   - Preview.app で長方形選択して座標を読む
   - 好きな画像ソフトのポイント注釈
   - あるいは `annotate_<name>.csv` に `x,y` を1行ずつ書く（左上原点・ピクセル）
4. 各画像について `annotate_<name>.csv`（列 `x,y`）としてこのフォルダに保存してください。

## 注意
- **検出結果は意図的に表示していません**（見えると判断が引きずられるため）
- 画像は index cluster の周囲を切り出したものです。青緑のグリッドは 10 mm 間隔です
- 完璧である必要はありません。15枚・各20〜40点程度を想定しています

## 保存後
`62_groundtruth_score.py` を実行すると、v7 と Ref-1 の感度を
**注釈粒子の局所コントラスト三分位で層別**して算出します。
""")
    print(f'\nwrote {len(idx)} images to {OUT}/')


if __name__ == '__main__':
    main()
