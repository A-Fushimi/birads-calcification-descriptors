#!/usr/bin/env python3
"""
35_build_table3.py — Table 3（画像 × 遺伝子型：効果量と95%信頼区間）

陰性所見は「p>0.05 だった」ではなく「どの大きさの効果まで除外できるか」で提示する。
全比較について Cliff's δ とそのブートストラップ95%CI、両側 p、族内 BH-FDR を出す。

族の設計
  A  AKT1 E17K 陽性6例 vs 陰性30例  … 6系統の測定系すべて
  A' 同、ただし**推定純度 ≥10% の症例に限定**（検出可能だった症例間の比較）
     ← 純度はホットスポット VAF×2 で推定するため「AKT1陽性」は「高純度」の代理になる。
        AKT1陽性の純度中央値 20% vs 陰性 8%（p=0.001）。この循環を切るための感度分析。
  B  PI3K-Akt 高信頼度変異あり vs なし
  C  高信頼度 oncogenic 変異あり vs なし

さらに n=6 vs 30 で 80% の検出力を得るのに必要な効果量（MDE）をシミュレーションで示す。
"""
import os, csv, itertools
import numpy as np
from scipy import stats

# --- packaged-copy path resolution: fall back to ../results for inputs ---
def _pkg_path(fn, _here=None):
    import os
    here = _here or os.path.dirname(os.path.abspath(__file__))
    p = os.path.join(here, fn)
    if os.path.exists(p):
        return p
    alt = os.path.abspath(os.path.join(here, '..', 'results', fn))
    return alt if os.path.exists(alt) else p

HERE = os.path.dirname(os.path.abspath(__file__))
RNG = np.random.default_rng(20260815)

METRICS = [
    ('read_morph_punctate', '盲検読影：円形/点状と判定', 'bin'),
    ('read_density_ord', '盲検読影：濃さ（1淡い–3濃い）', 'num'),
    ('read_dist_segmental', '盲検読影：区域性分布', 'bin'),
    ('d8_composite_lr', 'CBIS 転移スコア d8 Composite-LR', 'num'),
    ('f16_composite_lr', 'CBIS 転移スコア f16 Composite-LR', 'num'),
    ('mag_cl_monomorphism_index', '②拡大MG：単形性指数（FWHM計測）', 'num'),
    ('mag_cl_size_cv', '②拡大MG：粒子サイズ CV', 'num'),
    ('mag_cl_elong_cv', '②拡大MG：粒子伸長 CV', 'num'),
    ('mag_cl_size_entropy', '②拡大MG：サイズ多様度（エントロピー）', 'num'),
    ('mag_cl_sharp_med', '②拡大MG：辺縁鮮鋭度', 'num'),
    ('mag_cl_contrast_med', '②拡大MG：コントラスト（局所背景差）', 'num'),
    ('mag_cl_cnr_med', '②拡大MG：CNR（局所ノイズ規格化）', 'num'),
    ('mag_cl_v7_ratio_globalref', '②拡大MG：コントラスト比（大域参照）', 'num'),
    ('mag_cl_n_particles', '②拡大MG：粒子数', 'num'),
    ('mag_cl_cluster_spread_mm', '②拡大MG：クラスタ広がり（index cluster）', 'num'),
    ('spec_contrast_med', '③検体MG：コントラスト（局所背景差）', 'num'),
    ('spec_monomorphism_index', '③検体MG：単形性指数', 'num'),
    ('pre_cl_cluster_spread_mm', '①生検前MG：クラスタ広がり（index cluster）', 'num'),
    ('pre_cluster_spread_mm', '①生検前MG：全候補の広がり（誤指標・参考）', 'num'),
]


def cliffs_delta(a, b):
    gt = sum(x > y for x, y in itertools.product(a, b))
    lt = sum(x < y for x, y in itertools.product(a, b))
    return (gt - lt) / (len(a) * len(b))


def delta_ci(a, b, n_boot=5000):
    d = [cliffs_delta(RNG.choice(a, len(a), True), RNG.choice(b, len(b), True))
         for _ in range(n_boot)]
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    adj, prev = np.empty(n), 1.0
    for rank, i in enumerate(np.argsort(p)[::-1]):
        prev = min(prev, p[i] * n / (n - rank))
        adj[i] = prev
    return adj


def prep(rows):
    for r in rows:
        r['read_morph_punctate'] = '1' if r.get('read_morph') == '円形/点状' else '0'
        r['read_dist_segmental'] = '1' if r.get('read_dist') == '区域性' else '0'
    return rows


def val(r, k):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return np.nan

def merge_index_cluster_globalref(rows):
    """70番の index cluster 版の大域参照コントラストを症例番号で結合する。"""
    g = {r['case_num']: r for r in csv.DictReader(open(_pkg_path('index_cluster_globalref.csv')))}
    for r in rows:
        r.update({k: v for k, v in g.get(str(int(float(r['case_num']))), {}).items() if k != 'case_num'})
    return rows



def run_family(rows, group_key, label, pos='1'):
    a_rows = [r for r in rows if r.get(group_key) == pos]
    b_rows = [r for r in rows if r.get(group_key) == '0']
    out = []
    for key, name, kind in METRICS:
        a = np.array([val(r, key) for r in a_rows])
        b = np.array([val(r, key) for r in b_rows])
        a, b = a[np.isfinite(a)], b[np.isfinite(b)]
        if len(a) < 3 or len(b) < 5:
            continue
        if kind == 'bin':
            ca, cb = int(a.sum()), int(b.sum())
            p = stats.fisher_exact([[ca, len(a) - ca], [cb, len(b) - cb]])[1]
            summ_a, summ_b = f'{ca}/{len(a)}', f'{cb}/{len(b)}'
        else:
            p = stats.mannwhitneyu(a, b, alternative='two-sided').pvalue
            summ_a, summ_b = f'{np.median(a):.3f}', f'{np.median(b):.3f}'
        d = cliffs_delta(a, b)
        lo, hi = delta_ci(a, b)
        out.append(dict(family=label, metric=key, name=name, n_pos=len(a), n_neg=len(b),
                        summary_pos=summ_a, summary_neg=summ_b,
                        delta=d, ci_lo=lo, ci_hi=hi, p=p))
    for r, q in zip(out, bh([x['p'] for x in out])):
        r['q_bh'] = float(q)
    return out


def analytic_choices(rows, res):
    """図6b・補足S3 の「解析上の選択」。主解析の族（BH）には入れない。
    条件を1つずつ変える：粒子の集合（全候補か index cluster か）、病変の集合（36例か、index cluster の
    ある共通35例か）、大域参照の形（比か差か）、参照点（大域か局所か、いずれも差）。
    値は族 A と同じ定義（Cliff δ、両側 Mann-Whitney）で、CI は専用の乱数列で計算する。"""
    rng = np.random.default_rng(20261018)
    pos = [r for r in rows if r.get('akt1_e17k') == '1']
    neg = [r for r in rows if r.get('akt1_e17k') == '0']
    fa = {r['metric']: r for r in res if r['family'].startswith('A.')}
    cache = {}

    def one(key, subset=None):
        # Table 5 と同じ比較は Table 5 の値（CI を含む）を使い、それ以外は比較ごとに1回だけ計算する
        if subset is None and key in fa:
            r = fa[key]
            return {k: r[k] for k in ('metric', 'n_pos', 'n_neg', 'delta', 'ci_lo', 'ci_hi', 'p')}
        if (key, subset) in cache:
            return cache[(key, subset)]
        keep = (lambda r: True) if subset is None else subset
        a = np.array([val(r, key) for r in pos if keep(r)]); a = a[np.isfinite(a)]
        b = np.array([val(r, key) for r in neg if keep(r)]); b = b[np.isfinite(b)]
        d = [cliffs_delta(rng.choice(a, len(a), True), rng.choice(b, len(b), True)) for _ in range(5000)]
        cache[(key, subset)] = dict(metric=key, n_pos=len(a), n_neg=len(b), delta=cliffs_delta(a, b),
                                    ci_lo=float(np.percentile(d, 2.5)), ci_hi=float(np.percentile(d, 97.5)),
                                    p=stats.mannwhitneyu(a, b, alternative='two-sided').pvalue)
        return cache[(key, subset)]

    def common(r):
        return np.isfinite(val(r, 'pre_cl_cluster_spread_mm'))
    spec = [
        ('lesion_set', 'Full-field spread, all candidates', 'all 36 lesions', one('pre_cluster_spread_mm')),
        ('lesion_set', 'Full-field spread, all candidates', '35 lesions with an index cluster', one('pre_cluster_spread_mm', common)),
        ('particle_set', 'Full-field spread, 35 lesions', 'all candidates', one('pre_cluster_spread_mm', common)),
        ('particle_set', 'Full-field spread, 35 lesions', 'index cluster', one('pre_cl_cluster_spread_mm')),  # 欠測を除くと共通35例と同じ集合
        ('contrast_form', 'Magnification contrast, global reference, all candidates', 'ratio', one('mag_v7_ratio_globalref')),
        ('contrast_form', 'Magnification contrast, global reference, all candidates', 'difference', one('mag_v7_contrast_globalref')),
        ('particle_set', 'Magnification contrast, global reference (ratio)', 'all candidates', one('mag_v7_ratio_globalref')),
        ('particle_set', 'Magnification contrast, global reference (ratio)', 'index cluster', one('mag_cl_v7_ratio_globalref')),
        ('reference_point', 'Magnification contrast, index cluster (difference)', 'global reference', one('mag_cl_v7_contrast_globalref')),
        ('reference_point', 'Magnification contrast, index cluster (difference)', 'local reference', one('mag_cl_contrast_med')),
    ]
    out = [dict(choice=c, feature=ft, option=o, **r) for c, ft, o, r in spec]
    with open(_pkg_path('analytic_choices.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    return out

def mde(n1, n2, n_sim=2000, alpha=0.05, power=0.8):
    """n1 vs n2 の Mann-Whitney で 80% 検出力を得る効果量（正規シフト→Cliff's δ 換算）。"""
    for shift in np.arange(0.2, 3.01, 0.1):
        hits, deltas = 0, []
        for _ in range(n_sim):
            a = RNG.normal(shift, 1, n1)
            b = RNG.normal(0, 1, n2)
            if stats.mannwhitneyu(a, b, alternative='two-sided').pvalue < alpha:
                hits += 1
            deltas.append(cliffs_delta(a, b))
        if hits / n_sim >= power:
            return shift, float(np.median(deltas))
    return None, None


def main():
    rows = merge_index_cluster_globalref(
        prep(list(csv.DictReader(open(_pkg_path('analysis_master.csv'))))))
    for r in rows:
        r['pi3k_akt'] = r.get('has_pi3k_akt', '0')
        r['any_driver'] = r.get('has_driver_t13', '0')

    pure = [r for r in rows if val(r, 'purity_pct') >= 10]
    res = []
    res += run_family(rows, 'akt1_e17k', 'A. AKT1 E17K（6 vs 30）')
    res += run_family(pure, 'akt1_e17k', f'A\'. AKT1 E17K・純度≥10%限定')
    res += run_family(rows, 'pi3k_akt', 'B. PI3K-Akt 経路変異')
    res += run_family(rows, 'any_driver', 'C. 高信頼度ドライバー（Tier1-3）')

    analytic_choices(rows, res)
    out = _pkg_path('Table3_effect_sizes.csv')
    keys = list(res[0].keys())
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(res)

    # ---- Markdown ----
    lines = ['# Table 3. 石灰化画像指標と遺伝子型：効果量と95%信頼区間', '',
             '陰性所見を「除外できる効果の大きさ」で提示する。'
             'δ = Cliff\'s delta（0=差なし、±0.33=中、±0.47=大）、CI はブートストラップ5000回。'
             'q は族内 BH-FDR。', '']
    fam = None
    for r in res:
        if r['family'] != fam:
            fam = r['family']
            n_pos, n_neg = r['n_pos'], r['n_neg']
            lines += ['', f'## {fam}', '',
                      '| 測定系 | 陽性群 | 陰性群 | δ | 95%CI | p | q |',
                      '|---|---|---|---:|---|---:|---:|']
        lines.append(f"| {r['name']} | {r['summary_pos']} | {r['summary_neg']} | "
                     f"{r['delta']:+.2f} | [{r['ci_lo']:+.2f}, {r['ci_hi']:+.2f}] | "
                     f"{r['p']:.3f} | {r['q_bh']:.3f} |")

    fa = {r['metric']: r for r in res if r['family'].startswith('A.')}
    d_glob, d_loc = fa['mag_cl_v7_ratio_globalref'], fa['mag_cl_contrast_med']
    shift, d80 = mde(6, 30)
    lines += ['', '## 検出力', '',
              f'n=6 vs 30、両側 α=0.05 の Mann-Whitney 検定で 80% の検出力を得るには、'
              f'およそ **Cliff\'s δ ≥ {abs(d80):.2f}**（正規分布で {shift:.1f} SD のシフトに相当）'
              f'の効果が必要である。本研究の形態・鮮鋭度・コントラスト指標の δ はいずれも '
              f'{abs(d80):.2f} を大きく下回り、95%CI もこの水準を含まないか、含んでも上限付近に留まる。',
              '',
              '## 解釈上の注意', '',
              '1. **純度の循環**：推定腫瘍純度はホットスポット VAF×2 で算出しているため、'
              'AKT1 E17K 陽性であること自体が高純度を意味する（陽性群の純度中央値 20% vs 陰性群 8%、p=0.001）。'
              '族 A\' はこの循環を切るための感度分析であり、主たる解釈はこちらを重視する。',
              '2. **陰性の非検出**：陰性30例には純度 0% の4例を含み、'
              '「AKT1 陰性」は「AKT1 が検出されなかった」であって「AKT1 変異がない」ではない。',
              '3. **読影の形態カテゴリ**が何に対応するかは 71番（reader_feature_auc.csv）を参照。'
              '読影所見の p 値は形態差の証拠として読めない。',
              '4. **コントラストの参照点依存**（いずれも index cluster）：大域参照（tissue p90 比）では '
              f"δ={d_glob['delta']:+.2f}/p={d_glob['p']:.3f}、局所背景差では δ={d_loc['delta']:+.2f}/p={d_loc['p']:.3f}。両者を併記した。"]

    md = _pkg_path('Table3_effect_sizes.md')
    open(md, 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    print(f'\nwrote {os.path.basename(md)} / {os.path.basename(out)}  ({len(res)} rows)')


if __name__ == '__main__':
    main()
