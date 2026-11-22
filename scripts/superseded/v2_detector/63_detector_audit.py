#!/usr/bin/env python3
"""
63_detector_audit.py — v7 / Ref-1 / nogate の相互監査

  ・相互ヒット率（0.5mm 照合）：どちらがどちらを含むか
  ・撮影系別の粒子数比
  ・36症例の seed-peak 被覆率分布 → **Fig 1 用の中央値症例**を同定
    （best-of-36 を選ぶのは開示付きでもチェリーピック。中央値を使う：赤チーム#6）

出力: detector_audit.csv / .md
"""
import os, sys, csv, glob, collections
from pathlib import Path
import numpy as np
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
ANN = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'ROI_annotation'))
sys.path.insert(0, ANN)
from auto_segment_v7 import load_dicom            # noqa: E402

MATCH_MM = 0.5
SETS = [('v7', 'particle_morphometry_particles.csv'),
        ('no shape gate', 'particle_morphometry_particles_nogate.csv'),
        ('Ref-1', 'particle_morphometry_particles_ref.csv')]


def load(fn):
    d = collections.defaultdict(list)
    p = os.path.join(HERE, fn)
    if not os.path.exists(p):
        return d
    for r in csv.DictReader(open(p)):
        if r.get('in_cluster') != '1':
            continue
        try:
            d[(r['case'], r['category'], r['file'])].append((float(r['cy']), float(r['cx'])))
        except (KeyError, ValueError):
            pass
    return d


def main():
    D = {name: load(fn) for name, fn in SETS}
    avail = [n for n in D if D[n]]
    rows, L = [], ['# Detector audit', '']

    # ---- 粒子数比 ----
    L += ['## Index-cluster particles by acquisition', '',
          '| Acquisition | ' + ' | '.join(avail) + ' |',
          '|---' * (len(avail) + 1) + '|']
    for cat in ('①生検前MG', '②拡大MG', '③検体MG'):
        lab = {'①生検前MG': 'Full-field', '②拡大MG': 'Magnification',
               '③検体MG': 'Specimen'}[cat]
        cells = []
        for n in avail:
            cells.append(sum(len(v) for k, v in D[n].items() if k[1] == cat))
        L.append(f'| {lab} | ' + ' | '.join(str(c) for c in cells) + ' |')
        rows.append(dict(metric='particles', acquisition=lab,
                         **{n: c for n, c in zip(avail, cells)}))
    L.append('')

    # ---- 相互ヒット率 ----
    if len(avail) >= 2:
        L += ['## Mutual hit rate (0.5 mm matching, index cluster)', '',
              '| Acquisition | Pair | A seeds matched by B | B seeds matched by A |',
              '|---|---|---:|---:|']
        px = {}
        for cdir in sorted(glob.glob(os.path.join(ANN, 'case*'))):
            for f in sorted(glob.glob(os.path.join(cdir, '*.dcm'))):
                pass
        for i in range(len(avail)):
            for j in range(i + 1, len(avail)):
                a, b = avail[i], avail[j]
                for cat in ('①生検前MG', '②拡大MG', '③検体MG'):
                    lab = {'①生検前MG': 'Full-field', '②拡大MG': 'Magnification',
                           '③検体MG': 'Specimen'}[cat]
                    ha = hb = na = nb = 0
                    for k in set(D[a]) | set(D[b]):
                        if k[1] != cat:
                            continue
                        A = np.array(D[a].get(k, [])); B = np.array(D[b].get(k, []))
                        if not len(A) or not len(B):
                            continue
                        pmm = px.get(k)
                        if pmm is None:
                            try:
                                _, _, pmm, *_ = load_dicom(Path(os.path.join(ANN, k[0], k[2])))
                            except Exception:
                                continue
                            px[k] = pmm
                        thr = MATCH_MM / pmm
                        for y, x in A:
                            if np.hypot(B[:, 0] - y, B[:, 1] - x).min() <= thr:
                                ha += 1
                        for y, x in B:
                            if np.hypot(A[:, 0] - y, A[:, 1] - x).min() <= thr:
                                hb += 1
                        na += len(A); nb += len(B)
                    if na and nb:
                        L.append(f'| {lab} | {a} vs {b} | {ha}/{na} ({ha/na*100:.0f}%) | '
                                 f'{hb}/{nb} ({hb/nb*100:.0f}%) |')
                        rows.append(dict(metric='mutual_hit', acquisition=lab, pair=f'{a}|{b}',
                                         a_matched=ha, a_total=na, b_matched=hb, b_total=nb))
        L.append('')

    # ---- 被覆率分布と中央値症例 ----
    L += ['## Seed coverage of the brightest local peaks (magnification view)', '',
          'For each lesion the 30 brightest local maxima inside the index-cluster crop were '
          'located, and the fraction lying within 8 px of a detected seed recorded. This is an '
          'impure metric — fibroglandular texture also peaks — but it is the quantity that made '
          'the display case look wrong, so its distribution is reported.', '']
    cov = []
    for k, pts in D.get('v7', {}).items():
        if k[1] != '②拡大MG' or len(pts) < 10:
            continue
        try:
            _, det, pmm, *_ = load_dicom(Path(os.path.join(ANN, k[0], k[2])))
        except Exception:
            continue
        A = np.array(pts)
        half = min(int(0.5 * max(np.ptp(A[:, 0]), np.ptp(A[:, 1])) * 1.35 + 4.0 / pmm),
                   int(min(det.shape) * 0.48))
        cy, cx = A[:, 0].mean(), A[:, 1].mean()
        r0, r1 = max(0, int(cy - half)), min(det.shape[0], int(cy + half))
        c0, c1 = max(0, int(cx - half)), min(det.shape[1], int(cx + half))
        crop = det[r0:r1, c0:c1]
        if crop.size < 5000:
            continue
        sm = ndimage.maximum_filter(crop, size=9)
        pk = (crop == sm) & (crop > np.percentile(crop, 99.5))
        py, pxx = np.where(pk)
        if not len(py):
            continue
        v = crop[py, pxx]; idx = np.argsort(v)[::-1][:30]
        P = np.stack([A[:, 0] - r0, A[:, 1] - c0], 1)
        c = sum(1 for i in idx if np.hypot(P[:, 0] - py[i], P[:, 1] - pxx[i]).min() <= 8)
        cov.append((k[0], c / len(idx)))
    if cov:
        vals = np.array([c for _, c in cov])
        med = float(np.median(vals))
        mid = min(cov, key=lambda t: abs(t[1] - med))
        L += [f'- Lesions assessed: **{len(cov)}**',
              f'- Coverage: median **{med*100:.0f}%**, IQR '
              f'{np.percentile(vals,25)*100:.0f}-{np.percentile(vals,75)*100:.0f}%, '
              f'range {vals.min()*100:.0f}-{vals.max()*100:.0f}%',
              f'- **Median-coverage case: `{mid[0]}` ({mid[1]*100:.0f}%)** — used for Figure 1',
              '']
        rows.append(dict(metric='coverage_summary', median=med, n=len(cov),
                         median_case=mid[0], median_case_cov=mid[1]))
        for cse, c in sorted(cov, key=lambda t: -t[1]):
            rows.append(dict(metric='coverage', case=cse, coverage=c))

    keys = sorted({k for r in rows for k in r})
    with open(os.path.join(HERE, 'detector_audit.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
    open(os.path.join(HERE, 'detector_audit.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    main()
