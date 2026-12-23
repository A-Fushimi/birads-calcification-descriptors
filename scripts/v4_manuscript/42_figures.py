#!/usr/bin/env python3
"""
42_figures.py — 論文用 Figure 1–6 の作成

出力: figs_paper/Figure1.pdf … Figure6.pdf（＋ .png）
英文誌投稿を前提に、図中の文字はすべて英語。
"""
import os, csv, glob, sys, math
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
ROI_DIR = os.path.join(ROOT, 'ROI_annotation')
OUT = os.path.join(HERE, 'figs_paper')
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, ROI_DIR)

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
    'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 9,
    'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.linewidth': 0.7, 'xtick.major.width': 0.7, 'ytick.major.width': 0.7,
    'figure.dpi': 150, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
})
C_SHAPE, C_CONTRAST, C_SIZE, C_COUNT, C_EDGE = '#C1442E', '#1F4E79', '#4C9F70', '#8A6BBE', '#B08A2E'
# 形状・不均一性は同じ family なので同色になる。線が重なる図では濃淡とマーカーで区別する。
SHAPE_SHADE = {'solid_med': '#8C2A1B', 'elong_med': '#C1442E',
               'size_cv': '#DE7C55', 'monomorphism_index': '#EBA98A'}
SHAPE_MARK = {'solid_med': 'o', 'elong_med': 's',
              'size_cv': 'D', 'monomorphism_index': '^'}
FAMILY_COLOR = {'shape': C_SHAPE, 'heterogeneity': C_SHAPE, 'contrast': C_CONTRAST,
                'size': C_SIZE, 'count_extent': C_COUNT, 'count': C_COUNT, 'edge': C_EDGE}


def save(fig, name):
    for ext in ('pdf', 'png'):
        fig.savefig(os.path.join(OUT, f'{name}.{ext}'))
    # European Radiology は TIFF/EPS・300 dpi 以上を要求する
    fig.savefig(os.path.join(OUT, f'{name}.tif'), dpi=300,
                pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)
    print(f'  wrote {name}.pdf/.png/.tif', flush=True)


def read(fn):
    path = os.path.join(HERE, fn)
    if not os.path.exists(path):
        return []
    return list(csv.DictReader(open(path)))


def f(x, d=np.nan):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


# ---------------------------------------------------------------- Figure 1
RING_SCALE = 3.0   # 実測 FWHM 径の何倍で円を描くか（凡例に明記する）


def figure1():
    """Study design: cohort flow, three imaging levels, FWHM particle measurement."""
    from auto_segment_v7 import load_dicom
    from matplotlib.patches import Circle
    PARTICLES = read('particle_morphometry_particles.csv')
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.05, 1], hspace=0.32, wspace=0.22)

    # (a) cohort flow
    ax = fig.add_subplot(gs[0, 0]); ax.axis('off')
    ax.set_title('a  Cohort', loc='left', fontweight='bold')
    boxes = [(0.40, 0.90, 'Stereotactic VAB for\ncalcifications, 2018–2024\nn = 83'),
             (0.40, 0.50, 'Biopsy diagnosis: DCIS\nn = 36'),
             (0.40, 0.16, 'Final surgical pathology\npure DCIS 30 / micro-inv 5 / inv 1')]
    for x, y, t in boxes:
        ax.text(x, y, t, ha='center', va='center', fontsize=7,
                bbox=dict(boxstyle='round,pad=0.45', fc='#F3F5F7', ec='#1F4E79', lw=0.8))
    for y0, y1 in [(0.775, 0.60), (0.40, 0.27)]:
        ax.annotate('', xy=(0.40, y1), xytext=(0.40, y0),
                    arrowprops=dict(arrowstyle='-|>', lw=0.8, color='#555'))
    # 除外内訳は1行にして箱と縦方向で衝突させない
    ax.annotate('', xy=(0.52, 0.69), xytext=(0.40, 0.69),
                arrowprops=dict(arrowstyle='-|>', lw=0.7, color='#888'))
    ax.text(0.545, 0.69, 'excluded 47\n(invasive 19, atypia 9, benign 19)', fontsize=5.0,
            ha='left', va='center', color='#555', linespacing=1.3)
    ax.set_xlim(0, 1.28); ax.set_ylim(0.02, 1.02)

    # (b-d) three imaging levels, real images from one case
    # 例示症例は**検出器の性能に依らない基準**で選ぶ。
    # 拡大MG の粒子数とその粒子コントラストが、いずれもコホート中央値に最も近い症例。
    # （当初 case33_L → case24_R と選んだが、被覆率という性能指標で上位を選ぶのは
    #   開示付きでもチェリーピック。次に中央値被覆率の case07_R としたが、
    #   同症例は粒子コントラストが極端に低く印刷で判読できなかった。
    #   粒子数 34（中央値 33）、粒子コントラスト 0.0509（中央値 0.0511）。）
    # v3（2026-10-19）：同じ規則をデータから計算する。拡大 index cluster の粒子数とコントラスト中央値の
    # 順位が、どちらもコホート中央値の順位に最も近い症例（順位差の大きい方が最小。同順は和で決める）。
    # 検体撮影で5粒子以上ある症例に限る。
    # 選んだ症例と値は figure1_example.csv に書く（凡例の数値はそこから転記する）。
    master = read('analysis_master.csv')
    elig = [r for r in master if np.isfinite(f(r.get('mag_cl_n_particles'))) and
            np.isfinite(f(r.get('mag_cl_contrast_med'))) and f(r.get('spec_n_particles'), 0) >= 5]
    from scipy.stats import rankdata
    rk_n = rankdata([f(r['mag_cl_n_particles']) for r in elig])
    rk_c = rankdata([f(r['mag_cl_contrast_med']) for r in elig])
    mid = (len(elig) + 1) / 2
    dn, dc = np.abs(rk_n - mid), np.abs(rk_c - mid)
    best = int(np.lexsort((dn + dc, np.maximum(dn, dc)))[0])
    case = elig[best]['case_id'] if elig[best].get('case_id') else None
    if not case:
        n = int(f(elig[best]['case_num']))
        case = os.path.basename(glob.glob(os.path.join(ROI_DIR, f'case{n:02d}_*'))[0])
    allm = [r for r in master if np.isfinite(f(r.get('mag_cl_n_particles')))]
    with open(os.path.join(HERE, 'figure1_example.csv'), 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['case', 'mag_cl_n_particles', 'mag_cl_contrast_med', 'cohort_median_n',
                    'cohort_median_contrast', 'n_lesions'])
        w.writerow([case, elig[best]['mag_cl_n_particles'], elig[best]['mag_cl_contrast_med'],
                    np.median([f(r['mag_cl_n_particles']) for r in allm]),
                    np.median([f(r['mag_cl_contrast_med']) for r in allm]), len(allm)])
    print('  Figure 1 example:', case, flush=True)
    panels = [('①', 'b  Full-field mammography'), ('②', 'c  Magnification view'),
              ('③', 'd  Specimen radiograph')]
    for j, (prefix, title) in enumerate(panels):
        ax = fig.add_subplot(gs[0, 1] if j == 0 else gs[0, 2] if j == 1 else gs[1, 0])
        files = sorted(glob.glob(os.path.join(ROI_DIR, case, prefix + '*.dcm')))
        if not files:
            ax.axis('off'); continue
        _, det, px_mm, *_ = load_dicom(files[0])
        # 実際に解析に用いた粒子（index cluster）だけを、実測 FWHM 径で示す。
        # `*_candidate_points.csv` はクラスタ選別**前**の全候補（乳房全体の散在石灰化を含む）
        # なので図示に使ってはならない — Supplementary S3 の落とし穴そのもの。
        fname = os.path.basename(files[0])
        pts = [(f(r['cy']), f(r['cx']), f(r['fwhm_diam_mm']))
               for r in PARTICLES
               if r['case'] == case and r['file'] == fname and r['in_cluster'] == '1']
        if pts:
            arr = np.array([[y, x] for y, x, _ in pts])
            cy, cx = np.median(arr[:, 0]), np.median(arr[:, 1])
        else:
            cy, cx = np.array(det.shape) / 2
        # クロップは index cluster の外接矩形＋余白。固定 mm 幅だと病変外の
        # 高輝度構造（血管・線維組織）が写り込み、円が付いていない明るい点が並んでしまう。
        # ①全視野MGだけは個々の粒子を囲む縮尺ではないので、広めに取って矩形で位置だけ示す。
        ys = np.array([y for y, _, _ in pts]); xsv = np.array([x for _, x, _ in pts])
        span = max(np.ptp(ys), np.ptp(xsv))
        pad = 2.6 if prefix == '①' else 1.35
        half = int(0.5 * span * pad + (12.0 if prefix == '①' else 4.0) / px_mm)
        half = min(half, int(min(det.shape) * 0.48))
        cy, cx = (ys.min() + ys.max()) / 2, (xsv.min() + xsv.max()) / 2
        r0, r1 = max(0, int(cy - half)), min(det.shape[0], int(cy + half))
        c0, c1 = max(0, int(cx - half)), min(det.shape[1], int(cx + half))
        crop = det[r0:r1, c0:c1]
        # 表示窓：白点を下げて淡い粒子を飽和させる（拡大MGは粒子コントラストが低い）
        lo, hi = np.percentile(crop, [45, 99.2])
        ax.imshow(np.clip((crop - lo) / (hi - lo + 1e-9), 0, 1), cmap='gray', vmin=0, vmax=1)
        if prefix == '①':
            # 全視野像では個々の粒子は分解して示せない。index cluster の範囲を矩形で示す。
            from matplotlib.patches import Rectangle
            ax.add_patch(Rectangle((xsv.min() - c0, ys.min() - r0),
                                   np.ptp(xsv), np.ptp(ys), fill=False,
                                   edgecolor='#39C0C8', linewidth=0.9))
        else:
            # 測定対象の粒子を、実測 FWHM 径に比例した円で示す（RING_SCALE 倍して視認性を確保）
            for y, x, dmm in pts:
                if not (r0 <= y < r1 and c0 <= x < c1) or not np.isfinite(dmm):
                    continue
                rad_px = RING_SCALE * (dmm / 2.0) / px_mm
                ax.add_patch(Circle((x - c0, y - r0), max(rad_px, 1.2), fill=False,
                                    edgecolor='#39C0C8', linewidth=0.55, alpha=0.95))
        ax.set_xlim(0, crop.shape[1]); ax.set_ylim(crop.shape[0], 0)
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(title, loc='left', fontweight='bold')
        span_mm = (c1 - c0) * px_mm
        scale_mm = 10 if span_mm > 28 else (5 if span_mm > 14 else 2)
        px = scale_mm / px_mm
        if px < crop.shape[1] * 0.8:
            ax.plot([crop.shape[1] * 0.06, crop.shape[1] * 0.06 + px],
                    [crop.shape[0] * 0.94] * 2, lw=2, color='w')
            ax.text(crop.shape[1] * 0.06, crop.shape[0] * 0.90, f'{scale_mm} mm',
                    color='w', fontsize=6)

    # (e) FWHM measurement schematic
    ax = fig.add_subplot(gs[1, 1])
    x = np.linspace(-3, 3, 400)
    prof = 0.9 * np.exp(-x ** 2 / (2 * 0.55 ** 2)) + 0.08
    ax.plot(x, prof, color='#1F4E79', lw=1.4)
    bg, peak = 0.08, prof.max()
    half = bg + 0.5 * (peak - bg)
    ax.axhline(bg, color='#999', ls=':', lw=0.8)
    ax.axhline(half, color=C_SHAPE, ls='--', lw=0.9)
    idx = np.where(prof >= half)[0]
    ax.annotate('', xy=(x[idx[0]], half), xytext=(x[idx[-1]], half),
                arrowprops=dict(arrowstyle='<->', color=C_SHAPE, lw=1.0))
    ax.text(0.85, half + 0.03, 'FWHM', ha='left', color=C_SHAPE, fontsize=7)
    ax.text(2.9, 0.012, 'local background', ha='right', va='bottom', fontsize=6, color='#666')
    ax.text(2.9, peak - 0.05, 'peak', ha='right', fontsize=6, color='#666')
    ax.set_xlabel('distance (pixels)'); ax.set_ylabel('normalised intensity')
    ax.set_title('e  Particle segmentation', loc='left', fontweight='bold')
    ax.set_ylim(0, 1.08)

    # (f) analysis outline
    ax = fig.add_subplot(gs[1, 2]); ax.axis('off')
    ax.set_title('f  Analyses', loc='left', fontweight='bold')
    # v4（2026-12-23）：解析の流れを v4 の構成（再現性→必要粒子数→記述子→遺伝子型）に合わせた
    items = ['1. Split-half reliability of\n    lesion-level features',
             '2. Particles required vs\n    particles per lesion',
             '3. Descriptor separation:\n    CBIS-DDSM, 657 lesions\n    with one descriptor',
             '4. Hotspot driver mutations\n    (exploratory; 36 lesions)']
    for i, t in enumerate(items):
        ax.text(0.02, 0.88 - i * 0.24, t, fontsize=7, va='top')
    save(fig, 'Figure1')


# ---------------------------------------------------------------- Figure 2
# v4（2026-11-23、決裁 C案）：主図を「粒子数の壁」に作り替えた。
#   a 粒子数と再現性（CBIS・病変集合固定）＋ Spearman–Brown の予言曲線（80粒子の値から）
#   b 病変あたりの形状粒子数（記述子別・自施設）と必要数
#   c r_xx 0.8 に要る粒子数（95%CI、病変ブートストラップ）
LBL = {'size_med': 'Particle size', 'size_cv': 'Size CV', 'elong_med': 'Elongation',
       'elong_cv': 'Elongation CV', 'solid_med': 'Solidity',
       'monomorphism_index': 'Monomorphism index', 'sharp_med': 'Edge sharpness',
       'contrast_med': 'Contrast', 'cnr_med': 'CNR'}
FAM = {'contrast_med': 'contrast', 'cnr_med': 'contrast', 'size_med': 'size', 'sharp_med': 'edge',
       'solid_med': 'shape', 'elong_med': 'shape', 'elong_cv': 'shape', 'size_cv': 'heterogeneity',
       'monomorphism_index': 'shape'}


def sb_curve(r80, n):
    k = np.asarray(n, float) / 80.0
    return k * r80 / (1 + (k - 1) * r80)


def figure2():
    """The particle-number constraint."""
    kk = read('reliability_vs_total_particles.csv')
    req = {r['feature']: r for r in read('A2_required_particles_ci.csv')}
    # v4（2026-11-23）：2×2 に。d は粒子1個の再現性（A4）
    fig, axs = plt.subplots(2, 2, figsize=(9.6, 7.2), gridspec_kw={'wspace': 0.75, 'hspace': 0.5})
    axes = [axs[0, 0], axs[0, 1], axs[1, 0], axs[1, 1]]

    # (a)
    ax = axes[0]
    feats = [('contrast_med', C_CONTRAST, 'o'), ('size_med', C_SIZE, 'v'),
             ('solid_med', SHAPE_SHADE['solid_med'], 'o'), ('elong_med', SHAPE_SHADE['elong_med'], 's'),
             ('size_cv', SHAPE_SHADE['size_cv'], 'D'), ('monomorphism_index', SHAPE_SHADE['monomorphism_index'], '^')]
    grid = np.geomspace(5, 400, 200)
    for key, col, mk in feats:
        pts = sorted([(int(r['total_particles']), f(r['r_xx'])) for r in kk
                      if r['dataset'] == 'CBIS-DDSM' and r['feature'] == key])
        r80 = dict(pts)[80]
        ax.plot(grid, sb_curve(r80, grid), color=col, lw=0.9, ls='--', alpha=0.8)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], marker=mk, ms=3.6, color=col, ls='none',
                label=LBL[key])
    ax.axhline(0.8, color='#333', ls=':', lw=0.8)
    ax.set_xscale('log'); ax.set_xlim(5, 400); ax.set_xticks([10, 20, 40, 80, 160, 320])
    ax.set_xticklabels(['10', '20', '40', '80', '160', '320'])
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlabel('Particles per lesion (total)'); ax.set_ylabel('Split-half reliability  r$_{xx}$')
    ax.set_ylim(0, 1.02)
    ax.legend(frameon=False, fontsize=6, loc='lower right')
    ax.set_title('a  Reliability and particle number', loc='left', fontweight='bold')

    # (b)
    ax = axes[1]
    les = read('cbis_lesion_morphometry.csv')
    # v4 r1：粒子数は再現性と同じ単位（病変ごとに粒子数最大の1ビュー、cbis_particles_lesion.csv）で数える
    sv = defaultdict(int)
    for r in csv.DictReader(open(os.path.join(HERE, 'cbis_particles_lesion.csv'))):
        if r.get('shape_ok') == '1':
            sv[r['lesion'].replace('_CC_', '_').replace('_MLO_', '_')] += 1
    for r in les:
        r['n_particles_shape'] = sv.get(r['lesion'], 0)
    groups = [('Punctate', 'PUNCTATE'), ('Pleomorphic', 'PLEOMORPHIC'), ('Amorphous', 'AMORPHOUS'),
              ('Fine-linear-\nbranching', 'FINE_LINEAR_BRANCHING')]
    data = [[f(r['n_particles_shape']) for r in les if r['calc_type'] == g and np.isfinite(f(r['n_particles_shape']))]
            for _, g in groups]
    pp = read('particle_morphometry_particles.csv')
    cases = sorted({r['case'] for r in pp})
    def inst(cat, cl):
        c = defaultdict(int)
        for r in pp:
            if r['category'].startswith(cat) and r['shape_ok'] == '1' and (not cl or r['in_cluster'] == '1'):
                c[r['case']] += 1
        return [max(c.get(k, 0), 0.5) for k in cases]   # 0 粒子は対数軸の下端に置く
    data += [inst('②', True), inst('③', False)]
    names = [g[0] for g in groups] + ['Institutional\nmagnification', 'Institutional\nspecimen']
    bp = ax.boxplot([np.maximum(d, 0.5) for d in data], vert=False, widths=0.55, showfliers=True,
                    flierprops=dict(ms=1.5, alpha=0.4), medianprops=dict(color='#C1442E', lw=1.2),
                    patch_artist=True)
    for i, box in enumerate(bp['boxes']):
        box.set_facecolor('#E8E8E8' if i < 4 else '#D6E2F0'); box.set_linewidth(0.6)
    for key, ls in (('solid_med', '-'), ('elong_med', '--'), ('monomorphism_index', ':')):
        n = f(req[key]['n_req_from_r80'])
        ax.axvline(n, color=SHAPE_SHADE[key], ls=ls, lw=1.1, label=f'{LBL[key]}: {int(n)} required')
    ax.set_yticks(range(1, len(data) + 1)); ax.set_yticklabels(names, fontsize=6.3)
    ax.set_xscale('log'); ax.set_xlim(0.45, 2000)
    ax.set_xticks([1, 10, 100, 1000]); ax.set_xticklabels(['≤1', '10', '100', '1000'])
    ax.set_ylim(0.4, len(data) + 1.6); ax.invert_yaxis()
    leg = ax.legend(frameon=True, fontsize=5.8, loc='lower left', handlelength=2.4, framealpha=1)
    leg.get_frame().set_edgecolor('none')
    ax.set_xlabel('Shape-eligible particles per lesion')
    ax.set_title('b  Particles available vs required', loc='left', fontweight='bold')

    # (c)
    ax = axes[2]
    order = sorted(req, key=lambda k: f(req[k]['n_req_from_r80']))
    y = np.arange(len(order))
    for i, k in enumerate(order):
        col = FAMILY_COLOR.get(FAM[k], '#888')
        lo, hi = f(req[k]['n_req_ci_lo']), f(req[k]['n_req_ci_hi'])
        ax.plot([max(lo, 1), hi], [i, i], color=col, lw=1.6, solid_capstyle='round')
        ax.plot(max(f(req[k]['n_req_from_r80']), 1), i, 'o', color=col, ms=4.5)
    q = [f(r['n_particles_shape']) for r in les if r['calc_type'] in
         ('PUNCTATE', 'AMORPHOUS', 'PLEOMORPHIC', 'FINE_LINEAR_BRANCHING') and np.isfinite(f(r['n_particles_shape']))]
    q1, q3 = np.percentile(q, [25, 75])
    ax.axvspan(q1, q3, color='#DDD', alpha=0.6, zorder=0)
    ax.text(np.sqrt(q1 * q3), -0.9, 'typical lesion\n(IQR)', fontsize=5.6, ha='center', va='bottom', color='#666')
    ax.set_ylim(-1.0, len(order) - 0.4)
    ax.set_yticks(y); ax.set_yticklabels([LBL[k] for k in order], fontsize=6.5)
    ax.set_xscale('log'); ax.set_xlim(1, 1000)
    ax.set_xticks([1, 10, 100, 1000]); ax.set_xticklabels(['1', '10', '100', '1000'])
    ax.set_xlabel('Particles needed for r$_{xx}$ = 0.8 (95% CI)')
    ax.set_title('c  Particles required', loc='left', fontweight='bold')

    # (d)
    ax = axes[3]
    a4 = sorted(read('A4_single_particle.csv'), key=lambda r: -f(r['r1_single_particle']))
    y = np.arange(len(a4))
    ax.barh(y, [f(r['r1_single_particle']) for r in a4], height=0.55,
            color=[FAMILY_COLOR.get(FAM[r['feature']], '#888') for r in a4])
    for i, r in enumerate(a4):
        ax.text(f(r['r1_single_particle']) + 0.015, i, f"{f(r['r1_single_particle']):.2f}", va='center', fontsize=6.5)
    ax.set_yticks(y); ax.set_yticklabels([LBL[r['feature']] for r in a4], fontsize=6.5)
    ax.set_xlim(0, 1); ax.invert_yaxis()
    ax.set_xlabel('Reliability of a single particle')
    ax.set_title('d  What one particle tells', loc='left', fontweight='bold')
    save(fig, 'Figure2')


# ---------------------------------------------------------------- Figure 3
def figure3():
    """v4：v3 の Figure 2a（自施設の再現性）と 2c（母集団依存）。v3 の Figure 3（撮影間の対応）は補足 S5c へ。"""
    harm = read('reliability_harmonised.csv')
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.1), gridspec_kw={'width_ratios': [1.2, 1]})
    ax = axes[0]
    mag = {r['feature']: r for r in harm if r['dataset'].endswith('magnification')}
    spec = {r['feature']: r for r in harm if r['dataset'].endswith('specimen')
            and r['feature'] in ('contrast_med', 'cnr_med')}
    order = sorted(mag, key=lambda k: -f(mag[k]['r_xx']))
    y = np.arange(len(order))
    ax.barh(y - 0.19, [f(mag[k]['r_xx']) for k in order], height=0.36,
            color=[FAMILY_COLOR.get(mag[k]['family'], '#888') for k in order], label='Magnification view')
    ax.barh(y + 0.19, [f(spec[k]['r_xx']) if k in spec else np.nan for k in order], height=0.36,
            color=[FAMILY_COLOR.get(mag[k]['family'], '#888') for k in order], alpha=0.45,
            label='Specimen radiograph')
    ax.axvline(0.8, color='#333', ls='--', lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels([LBL.get(k, k) for k in order])
    ax.set_xlim(0, 1); ax.invert_yaxis()
    ax.set_xlabel('Split-half reliability  r$_{xx}$')
    leg = ax.legend(loc='lower right', frameon=True, framealpha=1); leg.get_frame().set_edgecolor('none')
    ax.set_title('a  Institutional cohort', loc='left', fontweight='bold')

    ax = axes[1]
    strata = [('CBIS punctate\n+ pleomorphic', ('CBIS-DDSM', 'punctate + pleomorphic')),
              ('CBIS four\nclasses', ('CBIS-DDSM', 'all four descriptor classes')),
              ('CBIS every\nlabelled lesion', ('CBIS-DDSM', 'every labelled lesion'))]
    for key, label, col, ls, mk in [
            ('contrast_med', 'Contrast', C_CONTRAST, '-', 'o'),
            ('elong_med', 'Elongation', SHAPE_SHADE['elong_med'], '-', 's'),
            ('size_cv', 'Size CV', SHAPE_SHADE['size_cv'], '-.', 'D'),
            ('monomorphism_index', 'Monomorphism', SHAPE_SHADE['monomorphism_index'], ':', '^')]:
        vals = []
        for _, (ds, st) in strata:
            m = [r for r in harm if r['feature'] == key and r['dataset'] == ds and r['stratum'] == st]
            vals.append(f(m[0]['r_xx']) if m else np.nan)
        ax.plot(range(len(strata)), vals, marker=mk, ms=4, color=col, ls=ls, lw=1.3, label=label)
    ax.set_xticks(range(len(strata))); ax.set_xticklabels([s[0] for s in strata], fontsize=6)
    ax.set_ylabel('Split-half reliability  r$_{xx}$'); ax.set_ylim(0, 1.02)
    ax.legend(frameon=False, fontsize=6.5, loc='lower right', handlelength=2.8)
    ax.set_title('b  Case-mix heterogeneity (archive only)', loc='left', fontweight='bold')
    save(fig, 'Figure3')


# ---------------------------------------------------------------- Figure 4
def figure4():
    """CBIS-DDSM external validation: positive control and the punctate–pleomorphic null."""
    sem = read('cbis_descriptor_semantics.csv')
    cbis = read('cbis_lesion_morphometry.csv')
    mv = read('descriptor_multivariable_v2.csv')
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 0.85], height_ratios=[1, 0.78],
                          wspace=0.55, hspace=0.45)

    lbl = {'elong_med': 'Elongation', 'elong_cv': 'Elongation CV', 'solid_med': 'Solidity',
           'monomorphism_index': 'Monomorphism', 'size_cv': 'Size CV',
           'size_entropy': 'Size entropy', 'size_p90_p50': 'Size p90/p50',
           'size_med': 'Particle size', 'diam_med': 'FWHM diameter',
           'contrast_med': 'Contrast', 'cnr_med': 'CNR', 'contrast_cv': 'Contrast CV',
           'sharp_med': 'Edge sharpness', 'n_particles': 'Particle count',
           'cluster_spread_mm': 'Cluster spread', 'particle_density_per_mm2': 'Particle density'}

    ref = sorted([r for r in sem if r['comparison'] == 'FINE_LINEAR_BRANCHING vs PLEOMORPHIC'],
                 key=lambda r: abs(f(r['auc']) - 0.5))
    feat_order = [r['feature'] for r in ref]
    for j, (comp, title) in enumerate([
            ('FINE_LINEAR_BRANCHING vs PLEOMORPHIC', 'a  Fine-linear-branching\n     vs pleomorphic'),
            ('PUNCTATE vs PLEOMORPHIC', 'b  Punctate vs pleomorphic')]):
        ax = fig.add_subplot(gs[0, j])
        byf = {r['feature']: r for r in sem if r['comparison'] == comp}
        rows = [byf[k] for k in feat_order if k in byf]
        y = np.arange(len(rows))
        for i, r in enumerate(rows):
            col = FAMILY_COLOR.get(r['family'], '#888')
            ax.plot([f(r['ci_lo']), f(r['ci_hi'])], [i, i], color=col, lw=1.5)
            ax.plot(f(r['auc']), i, 'o', color=col, ms=4)
        ax.axvline(0.5, color='#333', lw=0.8)
        ax.set_yticks(y); ax.set_yticklabels([lbl.get(r['feature'], r['feature']) for r in rows],
                                             fontsize=6.4)
        ax.set_xlim(0.15, 0.85); ax.set_xlabel('AUC (95% CI)')
        ax.set_title(title, loc='left', fontweight='bold')

    ax = fig.add_subplot(gs[0, 2])
    classes = [('PUNCTATE', 'Punctate'), ('AMORPHOUS', 'Amorphous'),
               ('PLEOMORPHIC', 'Pleomorphic'), ('FINE_LINEAR_BRANCHING', 'Fine-linear-br.')]
    data, labels = [], []
    for key, name in classes:
        v = [f(r['elong_med']) for r in cbis if r['calc_type'].strip().upper() == key]
        v = [x for x in v if np.isfinite(x)]
        if len(v) >= 15:
            data.append(v); labels.append(f'{name}\n(n={len(v)})')
    parts = ax.violinplot(data, showmedians=True, widths=0.8)
    for i, b in enumerate(parts['bodies']):
        b.set_facecolor(C_SHAPE if i == len(data) - 1 else '#BBBBBB')
        b.set_alpha(0.75); b.set_edgecolor('none')
    for k in ('cmedians', 'cbars', 'cmins', 'cmaxes'):
        if k in parts:
            parts[k].set_color('#333'); parts[k].set_linewidth(0.9)
    ax.set_xticks(range(1, len(labels) + 1))
    ax.set_xticklabels([l.replace('\n', ' ') for l in labels], fontsize=6.2,
                       rotation=35, ha='right')
    ax.set_ylabel('Particle elongation (median)')
    ax.set_title('c  Elongation by descriptor', loc='left', fontweight='bold')

    # (d) 多変量：特徴量群ごとの交差検証AUC
    ax = fig.add_subplot(gs[1, 0])
    comps = ['Fine-linear-branching vs pleomorphic', 'Punctate vs pleomorphic',
             'Amorphous vs pleomorphic']
    sets = ['shape', 'size+count', 'contrast', 'size+count+contrast', 'all (adds shape)']
    colors = [C_SHAPE, C_COUNT, C_CONTRAST, '#999999', '#333333']
    width = 0.16
    xs = np.arange(len(comps))
    for i, (st, col) in enumerate(zip(sets, colors)):
        vals, los, his = [], [], []
        for c in comps:
            m = [r for r in mv if r['comparison'] == c and r['feature_set'] == st]
            vals.append(f(m[0]['auc']) if m else np.nan)
            los.append(f(m[0]['ci_lo']) if m else np.nan)
            his.append(f(m[0]['ci_hi']) if m else np.nan)
        vals = np.array(vals); los = np.array(los); his = np.array(his)
        pos = xs + (i - 2) * width
        ax.bar(pos, vals - 0.5, bottom=0.5, width=width * 0.92, color=col,
               label=st, edgecolor='white', linewidth=0.4)
        ax.errorbar(pos, vals, yerr=[vals - los, his - vals], fmt='none',
                    ecolor='#333', elinewidth=0.7, capsize=1.5)
    ax.axhline(0.5, color='#333', lw=0.8)
    ax.set_xticks(xs)
    ax.set_xticklabels(['Fine-linear-branching\nvs pleomorphic', 'Punctate\nvs pleomorphic',
                        'Amorphous\nvs pleomorphic'], fontsize=7)
    # 本論の主張である「形を足したときの増分」を各群の上に明示する
    for k, c in enumerate(comps):
        m = [r for r in mv if r['comparison'] == c and r['feature_set'] == 'INCREMENT shape']
        if not m:
            continue
        d, dlo, dhi = f(m[0]['auc']), f(m[0]['ci_lo']), f(m[0]['ci_hi'])
        sig = dlo > 0 or dhi < 0
        fm = lambda v: f'{v:+.3f}' if abs(v) < 0.005 else f'{v:+.2f}'
        ax.text(xs[k], 0.845, f'shape adds {fm(d)}\n({fm(dlo)}, {fm(dhi)})',
                ha='center', va='center', fontsize=6,
                color='#1F4E79' if sig else '#777',
                fontweight='bold' if sig else 'normal')
    ax.set_ylabel('Cross-validated AUC')
    ax.set_ylim(0.37, 0.88)   # すべての信頼区間が収まるようにする（従来は下端で切れていた）
    ax.legend(frameon=False, ncol=5, fontsize=6.5, loc='upper center',
              bbox_to_anchor=(0.5, -0.16), columnspacing=1.2, handlelength=1.2)
    ax.set_title('d  Which feature families predict the descriptor', loc='left',
                 fontweight='bold')
    save(fig, 'Figure4')


# ---------------------------------------------------------------- Figure 5
def figure5():
    """What the descriptor tracks differs between readers; shape never does."""
    master = read('analysis_master.csv')
    sem = read('cbis_descriptor_semantics.csv')
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.0),
                             gridspec_kw={'width_ratios': [1, 1], 'wspace': 0.42})

    # (a) in-house: reader punctate vs pleomorphic
    ax = axes[0]
    # 2026-10-18：71番（reader_feature_auc.csv）から読む。index cluster・局所コントラスト（本文の主定義）。
    colmap = {'contrast': C_CONTRAST, 'count': C_COUNT, 'shape': C_SHAPE}
    labels, aucs, cols, los, his = [], [], [], [], []
    n_inst = 0
    for r in read('reader_feature_auc.csv'):
        labels.append(r['label']); aucs.append(f(r['auc'])); cols.append(colmap[r['family']])
        los.append(f(r['ci_lo'])); his.append(f(r['ci_hi']))
        n_inst = max(n_inst, int(f(r['n_pleomorphic'])) + int(f(r['n_punctate'])))
    yy = np.arange(len(labels))
    ax.barh(yy, [a - 0.5 for a in aucs], left=0.5, color=cols, height=0.6,
            edgecolor='#333', linewidth=0.5)
    ax.errorbar(aucs, yy, xerr=[np.array(aucs) - np.array(los), np.array(his) - np.array(aucs)],
                fmt='none', ecolor='#333', elinewidth=0.7, capsize=1.5)
    ax.axvline(0.5, color='#333', lw=0.8)
    ax.set_yticks(yy); ax.set_yticklabels(labels)
    ax.set_xlim(0.1, 1.0); ax.set_xlabel('AUC (pleomorphic vs punctate)')
    ax.invert_yaxis()
    ax.set_title(f'a  Single reader, institutional cohort (n = {n_inst})',
                 loc='left', fontweight='bold')

    # (b) CBIS same comparison
    ax = axes[1]
    rows = {r['feature']: r for r in sem if r['comparison'] == 'PUNCTATE vs PLEOMORPHIC'}
    keymap = [('contrast_med', 'Contrast', C_CONTRAST), ('n_particles', 'Particle count', C_COUNT),
              ('size_cv', 'Size CV', C_SHAPE), ('elong_med', 'Elongation', C_SHAPE),
              ('monomorphism_index', 'Monomorphism', C_SHAPE), ('solid_med', 'Solidity', C_SHAPE)]
    labels, aucs, cols, los, his = [], [], [], [], []
    n_cbis, n_cbis_min = 0, 10 ** 9
    for key, lab, col in keymap:
        if key in rows:
            r = rows[key]
            # punctate 基準の AUC を pleomorphic 基準に反転する。CI も同時に反転させる。
            labels.append(lab); aucs.append(1 - f(r['auc'])); cols.append(col)
            los.append(1 - f(r['ci_hi'])); his.append(1 - f(r['ci_lo']))
            n_cbis = max(n_cbis, int(f(r['n_a'])) + int(f(r['n_b'])))
            n_cbis_min = min(n_cbis_min, int(f(r['n_a'])) + int(f(r['n_b'])))
    yy = np.arange(len(labels))
    ax.barh(yy, [a - 0.5 for a in aucs], left=0.5, color=cols, height=0.6,
            edgecolor='#333', linewidth=0.5)
    ax.errorbar(aucs, yy, xerr=[np.array(aucs) - np.array(los), np.array(his) - np.array(aucs)],
                fmt='none', ecolor='#333', elinewidth=0.7, capsize=1.5)
    ax.axvline(0.5, color='#333', lw=0.8)
    ax.set_yticks(yy); ax.set_yticklabels(labels)
    ax.set_xlim(0.2, 1.0); ax.set_xlabel('AUC (pleomorphic vs punctate)')
    ax.invert_yaxis()
    ax.set_title(f'b  Archive labels, CBIS-DDSM (n = {n_cbis_min}–{n_cbis})', loc='left', fontweight='bold')
    save(fig, 'Figure5')


# ---------------------------------------------------------------- Figure 6
def figure6():
    """Genotype association across measurement systems, and analytic reversals."""
    t3 = [r for r in read('Table3_effect_sizes.csv') if r['family'].startswith('A.')]
    fig = plt.figure(figsize=(5.6, 7.0))
    # v4（2本柱、2026-11-23）：a 遺伝子型群ごとの読影者の形態判定、b 19特徴の効果量、c 並べ替えによる較正
    gs = fig.add_gridspec(3, 1, height_ratios=[0.42, 1, 0.34], hspace=0.75)
    ax0 = fig.add_subplot(gs[0, 0])
    mst = read('analysis_master.csv')
    hcv = [r for r in read('variant_reannotation.csv') if str(r['high_conf_oncogenic']) in ('True', '1')]
    drv = {r['case'] for r in hcv}
    akt = {r['case'] for r in hcv if r['Gene'] == 'AKT1'}
    cats = [('円形/点状', 'Punctate', '#C1442E'), ('淡く不明瞭', 'Amorphous', '#B9B4AA'), ('微細多形性', 'Fine pleomorphic', '#5E6B7A')]
    groups = [('AKT1 E17K', lambda k: k in akt), ('Other hotspot driver\n(PIK3CA, SF3B1)', lambda k: k in drv and k not in akt),
              ('No hotspot driver', lambda k: k not in drv)]
    for gi, (gname, fn) in enumerate(groups):
        rows = [r for r in mst if fn(r['case_id'].split('_')[0])]
        left = 0
        for ja, lab, col in cats:
            n = sum(1 for r in rows if r['read_morph'] == ja)
            if n:
                ax0.barh(gi, n, left=left, color=col, height=0.6, label=lab if gi == 0 or (gi == 2) else None)
                ax0.text(left + n / 2, gi, str(n), ha='center', va='center', fontsize=6.5,
                         color='white' if col != '#B9B4AA' else '#222')
            left += n
    ax0.set_yticks(range(len(groups))); ax0.set_yticklabels([g[0] for g in groups], fontsize=6.4)
    ax0.invert_yaxis(); ax0.set_xlabel("Lesions, by the blinded reader's morphology call")
    hnd, lab = ax0.get_legend_handles_labels(); uniq = dict(zip(lab, hnd))
    ax0.legend(uniq.values(), uniq.keys(), frameon=False, fontsize=6, loc='lower right', ncol=3, bbox_to_anchor=(1.0, 1.02))
    ax0.set_title("a  Reader's call by genotype", loc='left', fontweight='bold')
    axes = [fig.add_subplot(gs[1, 0])]

    ax = axes[0]
    order = sorted(t3, key=lambda r: f(r['delta']))
    y = np.arange(len(order))
    name_map = {
        '盲検読影：円形/点状と判定': 'Reader: punctate call',
        '盲検読影：濃さ（1淡い–3濃い）': 'Reader: density',
        '盲検読影：区域性分布': 'Reader: segmental',
        'CBIS 転移スコア d8 Composite-LR': 'CBIS transfer score (d8)',
        'CBIS 転移スコア f16 Composite-LR': 'CBIS transfer score (f16)',
        '②拡大MG：単形性指数（FWHM計測）': 'Monomorphism index',
        '②拡大MG：粒子サイズ CV': 'Size CV',
        '②拡大MG：粒子伸長 CV': 'Elongation CV',
        '②拡大MG：サイズ多様度（エントロピー）': 'Size entropy',
        '②拡大MG：辺縁鮮鋭度': 'Edge sharpness',
        '②拡大MG：コントラスト（局所背景差）': 'Contrast (local)',
        '②拡大MG：CNR（局所ノイズ規格化）': 'CNR',
        '②拡大MG：コントラスト比（大域参照）': 'Contrast ratio (global ref)',
        '②拡大MG：粒子数': 'Particle count',
        '②拡大MG：クラスタ広がり（index cluster）': 'Cluster spread (mag)',
        '③検体MG：コントラスト（局所背景差）': 'Contrast (specimen)',
        '③検体MG：単形性指数': 'Monomorphism (specimen)',
        '①生検前MG：クラスタ広がり（index cluster）': 'Cluster spread (full-field)',
        '①生検前MG：全候補の広がり（誤指標・参考）': 'Spread, all candidates*',
    }
    for i, r in enumerate(order):
        col = '#C1442E' if f(r['q_bh']) < 0.05 else '#777777'
        ax.plot([f(r['ci_lo']), f(r['ci_hi'])], [i, i], color=col, lw=1.5)
        ax.plot(f(r['delta']), i, 'o', color=col, ms=4)
    ax.axvline(0, color='#333', lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([name_map.get(r['name'], r['name']) for r in order], fontsize=6.4)
    ax.set_xlabel("Cliff's δ, AKT1 E17K vs wild-type (95% CI)")
    ax.set_xlim(-1, 1)
    ax.set_title('b  Imaging features vs genotype (19 features, three acquisitions)',
                 loc='left', fontweight='bold')

    # (c) ラベル並べ替えによる偽陽性率
    ax = fig.add_subplot(gs[2, 0])
    cal = {r[0]: r[1] for r in csv.reader(open(os.path.join(HERE, 'permutation_calibration.csv')))
           if len(r) == 2}
    frac = f(cal.get('frac_perm_any_p_lt_005'))
    frac_q = f(cal.get('frac_perm_any_q_lt_005'))
    obs_p = f(cal.get('observed_min_p'))
    fam_p = f(cal.get('family_wise_p_of_observed_min'))
    bars = [('At least one\nuncorrected p < 0.05', frac * 100, '#C1442E'),
            ('At least one\nBH q < 0.05', frac_q * 100, '#1F4E79')]
    yy = np.arange(len(bars))
    ax.barh(yy, [b[1] for b in bars], color=[b[2] for b in bars], height=0.55)
    for i, b in enumerate(bars):
        ax.text(b[1] + 1.5, i, f'{round(b[1] + 1e-9, 1):.1f}%', va='center', fontsize=7)   # 四捨五入（50.75→50.8）
    ax.set_yticks(yy); ax.set_yticklabels([b[0] for b in bars], fontsize=7)
    ax.set_xlim(0, 70); ax.set_xlabel('Percentage of 10,000 random label permutations')
    ax.invert_yaxis()
    ax.set_title('c  False-positive calibration of the 19-feature screen',
                 loc='left', fontweight='bold')
    ax.text(0.985, 0.12, f'observed minimum p = {obs_p:.4f}\n(family-wise p = {round(fam_p + 1e-9, 3):.3f})',
            transform=ax.transAxes, ha='right', va='bottom', fontsize=6.5, color='#555')
    save(fig, 'Figure6')


if __name__ == '__main__':
    print('building figures...', flush=True)
    for fn in (figure1, figure2, figure3, figure4, figure5, figure6):
        try:
            fn()
        except Exception as e:
            print(f'  !! {fn.__name__} failed: {e}', flush=True)
    print('done ->', OUT)
