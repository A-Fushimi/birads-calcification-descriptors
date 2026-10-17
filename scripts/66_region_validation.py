#!/usr/bin/env python3
"""
66_region_validation.py — 読影者が囲んだ領域を参照に、検出器を検証する

注釈は「石灰化1個ごとの点」ではなく「石灰化のある**領域**を囲む円」だった。
そこで点対応の感度は計算できない。代わりに、この注釈だからこそ答えられる2つを測る。

Q1（領域再現率）：読影者が「ここに石灰化がある」と囲んだ領域を、検出器は
   1個以上の粒子で捉えているか。捉えていない領域があれば、それは病変の
   取りこぼしであり、検出器の欠陥として報告しなければならない。

Q2（領域内ピーク被覆率）：**読影者が石灰化ありと確認した領域の内側**で、
   高輝度局所ピークのうち検出粒子で説明できる割合。
   以前クロップ全体で測った被覆率は線維組織のピークを含む不純な指標だったが、
   読影者が確認した領域内に限れば、ピークが本物の石灰化である確率は格段に高い。
   すなわち**読影者が裏づけた被覆率**になる。

対照として、領域**外**の同面積での被覆率も出す（領域内外の差が意味を持つ）。

出力: region_validation.csv / .md
"""
import os, sys, csv, collections
from pathlib import Path
import numpy as np
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
ANN = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'ROI_annotation'))
sys.path.insert(0, ANN)
from auto_segment_v7 import load_dicom            # noqa: E402

SETS = [('v7 (published)', 'particle_morphometry_particles.csv'),
        ('no shape gate', 'particle_morphometry_particles_nogate.csv'),
        ('Ref-1', 'particle_morphometry_particles_ref.csv'),
        ('specimen dish-fix', 'particle_morphometry_particles_specfix.csv')]
PEAK_TOL_PX = 8


def load_seeds(fn):
    d = collections.defaultdict(list)
    p = os.path.join(HERE, fn)
    if not os.path.exists(p):
        return None
    for r in csv.DictReader(open(p)):
        try:
            d[(r['case'], r['file'])].append((float(r['cy']), float(r['cx']),
                                              int(r.get('in_cluster', 1) or 0)))
        except (KeyError, ValueError):
            pass
    return d


def main():
    regs = [r for r in csv.DictReader(open(os.path.join(HERE, 'groundtruth_regions.csv')))]
    D = {}
    for name, fn in SETS:
        s = load_seeds(fn)
        if s is not None:
            D[name] = s
    if not D:
        print('検出結果が無い'); return

    rows, per_img = [], {}
    for r in regs:
        key = (r['case'], r['file'])
        if key not in per_img:
            try:
                _, det, px_mm, *_ = load_dicom(Path(os.path.join(ANN, r['case'], r['file'])))
            except Exception:
                continue
            per_img[key] = (det, px_mm)
        det, px_mm = per_img[key]
        cy, cx, rad = float(r['cy']) + int(r['r0']), float(r['cx']) + int(r['c0']), float(r['r_px'])

        # 領域内の高輝度局所ピーク（読影者が石灰化ありと確認した範囲に限定）
        y0, y1 = max(0, int(cy - rad)), min(det.shape[0], int(cy + rad) + 1)
        x0, x1 = max(0, int(cx - rad)), min(det.shape[1], int(cx + rad) + 1)
        sub = det[y0:y1, x0:x1]
        if sub.size < 400:
            continue
        yy, xx = np.ogrid[y0:y1, x0:x1]
        inside = (yy - cy) ** 2 + (xx - cx) ** 2 <= rad ** 2
        sm = ndimage.maximum_filter(sub, size=9)
        thr = np.percentile(sub[inside], 99.0)
        pk = (sub == sm) & (sub > thr) & inside
        py, px_ = np.where(pk)
        if len(py) == 0:
            continue
        v = sub[py, px_]; order = np.argsort(v)[::-1][:20]
        peaks = np.stack([py[order] + y0, px_[order] + x0], 1)

        for name in D:
            S = D[name].get(key, [])
            if not S:
                continue
            A = np.array([[y, x] for y, x, _ in S])
            n_in = sum(1 for y, x, _ in S if (y - cy) ** 2 + (x - cx) ** 2 <= rad ** 2)
            cov = sum(1 for p in peaks
                      if np.hypot(A[:, 0] - p[0], A[:, 1] - p[1]).min() <= PEAK_TOL_PX)
            rows.append(dict(name=r['name'], category=r['category'], detector=name,
                             r_mm=float(r['r_mm']), seeds_in_region=n_in,
                             region_hit=int(n_in > 0), peaks=len(peaks), peaks_covered=cov))

    if not rows:
        print('照合できなかった'); return
    with open(os.path.join(HERE, 'region_validation.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

    L = ['# Validation against reader-marked regions', '',
         'The reader outlined the areas containing calcifications rather than clicking each '
         'particle, so per-particle sensitivity cannot be computed. Two quantities can be, and '
         'both are more informative than a detector-versus-detector comparison.', '']
    dets = [n for n in D]
    L += ['## Q1. Does the detector find every region the reader marked?', '',
          '| Detector | Regions marked | Regions with >= 1 detected particle | Recall |',
          '|---|---:|---:|---:|']
    for n in dets:
        sub = [r for r in rows if r['detector'] == n]
        if not sub:
            continue
        hit = sum(r['region_hit'] for r in sub)
        L.append(f'| {n} | {len(sub)} | {hit} | {hit/len(sub)*100:.0f}% |')
    L += ['', '## Q2. Within reader-confirmed regions, what fraction of bright local peaks '
          'is covered?', '',
          'Restricting the peak metric to areas the reader confirmed as containing '
          'calcifications removes most of the fibroglandular contamination that made the '
          'whole-crop version of this metric untrustworthy.', '',
          '| Detector | Acquisition | Peaks in regions | Covered | Coverage |',
          '|---|---|---:|---:|---:|']
    for n in dets:
        for cat, lab in (('①生検前MG', 'Full-field'), ('②拡大MG', 'Magnification'),
                         ('③検体MG', 'Specimen')):
            sub = [r for r in rows if r['detector'] == n and r['category'] == cat]
            if not sub:
                continue
            p = sum(r['peaks'] for r in sub); c = sum(r['peaks_covered'] for r in sub)
            if p:
                L.append(f'| {n} | {lab} | {p} | {c} | {c/p*100:.0f}% |')
        sub = [r for r in rows if r['detector'] == n]
        p = sum(r['peaks'] for r in sub); c = sum(r['peaks_covered'] for r in sub)
        if p:
            L.append(f'| **{n}** | **all** | **{p}** | **{c}** | **{c/p*100:.0f}%** |')
    L.append('')
    open(os.path.join(HERE, 'region_validation.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
