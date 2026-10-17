#!/usr/bin/env python3
"""
34_build_table1.py — Table 1（臨床病理学的特性）の確定版

【採用規則】投稿前に1つに固定する（本スクリプトが正）
  R1 病理値は**切除（最終手術病理）報告を優先**し、記載がなければ生検報告を用いる。
     由来は *_src 列に記録する。
  R2 ER / PgR 陽性の定義は **ASCO/CAP に合わせ ≥1%（J-Score ≥1）**。
     J-Score 分布も併記する（J-Score ≥2 を採ると PgR 陽性は 29→28 になるため）。
  R3 HER2 は DCIS では評価対象外の参考値。陽性/陰性に二値化せず score 分布のみ示す。
  R4 Ki67 も DCIS では参考値。切除優先で採る（中央値 13.6%）。
  R5 面疱壊死・病理報告中の石灰化は「記載あり/なし」であり、記載なしは陰性の証拠ではない。
  R6 核グレードは核グレード(low/int/high)の明示例を優先し、無ければ規約の
     組織学的グレード Grade1-3 を low/int/high に読み替える。由来を grade_src に併記。

出力: Table1_clinicopathological.csv / .md
"""
import os, csv
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
# --- packaged-copy path resolution: fall back to ../results for inputs ---
def _pkg_path(fn, _here=None):
    import os
    here = _here or os.path.dirname(os.path.abspath(__file__))
    p = os.path.join(here, fn)
    if os.path.exists(p):
        return p
    alt = os.path.abspath(os.path.join(here, '..', 'results', fn))
    return alt if os.path.exists(alt) else p

MASTER = _pkg_path('analysis_master.csv')


def med_range(vals):
    v = np.array([x for x in vals if np.isfinite(x)], float)
    return f'{np.median(v):.1f}（{v.min():.1f}–{v.max():.1f}）', len(v)


def num(rows, k):
    out = []
    for r in rows:
        try:
            out.append(float(r[k]))
        except (TypeError, ValueError):
            out.append(np.nan)
    return np.array(out)


def cnt(rows, k, order=None, labels=None):
    from collections import Counter
    c = Counter(r[k] for r in rows if r[k] not in ('', None))
    keys = order or sorted(c)
    return '・'.join(f'{(labels or {}).get(k2, k2)} {c.get(k2, 0)}' for k2 in keys), sum(c.values())


def compare(rows, key, kind):
    """AKT1 陽性6例 vs 陰性30例の記述的比較（探索的、多重補正なし）。"""
    a = [r for r in rows if r['akt1_e17k'] == '1']
    b = [r for r in rows if r['akt1_e17k'] == '0']
    if kind == 'num':
        va, vb = num(a, key), num(b, key)
        va, vb = va[np.isfinite(va)], vb[np.isfinite(vb)]
        if len(va) < 3 or len(vb) < 3:
            return '', '', ''
        p = stats.mannwhitneyu(va, vb, alternative='two-sided').pvalue
        return f'{np.median(va):.1f}', f'{np.median(vb):.1f}', f'{p:.2f}'
    ca = sum(1 for r in a if r[key] == '1')
    cb = sum(1 for r in b if r[key] == '1')
    tab = [[ca, len(a) - ca], [cb, len(b) - cb]]
    p = stats.fisher_exact(tab)[1]
    return f'{ca}/{len(a)}', f'{cb}/{len(b)}', f'{p:.2f}'


def main():
    rows = list(csv.DictReader(open(MASTER)))
    n = len(rows)
    lines = []
    add = lines.append

    add('# Table 1. 臨床病理学的特性（n=36）')
    add('')
    add('| 項目 | 値 | 記載例数 |')
    add('|---|---|---:|')

    v, k = med_range(num(rows, 'age'))
    add(f'| 年齢（歳），中央値（範囲） | {v} | {k} |')
    s, k = cnt(rows, 'side_path', ['左', '右', '両側'])
    add(f'| 患側 | {s} | {k} |')
    s, k = cnt(rows, 'surgery', ['部分切除', '全摘'])
    add(f'| 術式 | {s} | {k} |')
    s, k = cnt(rows, 'final_dx', ['pure_dcis', 'microinvasive', 'invasive'],
               {'pure_dcis': '純DCIS', 'microinvasive': '微小浸潤', 'invasive': '浸潤'})
    add(f'| 最終手術病理 | {s} | {k} |')
    up = sum(1 for r in rows if r['upstaged'] == '1')
    add(f'| 生検DCISからの upstaging | {up}/{n}（{100*up/n:.0f}%） | {n} |')
    v, k = med_range(num(rows, 'size_mm'))
    add(f'| 病変径・乳管内進展範囲（mm），中央値（範囲） | {v} | {k} |')
    s, k = cnt(rows, 'grade_any', ['low', 'intermediate', 'high'],
               {'low': '低', 'intermediate': '中間', 'high': '高'})
    add(f'| 核グレード（記載例のみ）† | {s} | {k} |')
    nec = sum(1 for r in rows if r['necrosis'] == '1')
    add(f'| 面疱壊死（記載あり）‡ | {nec} | {n} |')
    calc = sum(1 for r in rows if r['calc_in_path'] == '1')
    add(f'| 病理報告中の石灰化への言及‡ | {calc} | {n} |')
    erp = sum(1 for r in rows if r['er_jscore'] not in ('0', '', None))
    add(f'| ER 陽性（≥1%，J-Score ≥1）§ | {erp}・陰性 {n-erp} | {n} |')
    s, _ = cnt(rows, 'er_jscore', ['0', '1', '2', '3a', '3b'])
    add(f'| 　ER J-Score 分布 | {s} | {n} |')
    pgp = sum(1 for r in rows if r['pgr_jscore'] not in ('0', '', None))
    add(f'| PgR 陽性（≥1%，J-Score ≥1）§ | {pgp}・陰性 {n-pgp} | {n} |')
    s, _ = cnt(rows, 'pgr_jscore', ['0', '1', '2', '3a', '3b'])
    add(f'| 　PgR J-Score 分布 | {s} | {n} |')
    s, _ = cnt(rows, 'her2_score', ['0', '1', '2', '3'],
               {'0': 'score 0', '1': '1+', '2': '2+', '3': '3+'})
    add(f'| HER2（非浸潤病変のため参考値）¶ | {s} | {n} |')
    v, k = med_range(num(rows, 'ki67'))
    add(f'| Ki67 / MIB-1（%，参考値），中央値（範囲） | {v} | {k} |')
    v, k = med_range(num(rows, 'purity_pct'))
    add(f'| 推定腫瘍純度（%），中央値（範囲） | {v} | {k} |')

    add('')
    add('† 核グレードの明示例（低/中間/高）を優先し、無い場合は規約の組織学的グレード Grade 1–3 を'
        ' low/intermediate/high に読み替えた。由来は grade_src 列に記録。'
        f'記載なし {n - sum(1 for r in rows if r["grade_any"])} 例。')
    add('‡ 病理報告書に記載があった症例数。記載がないことは所見の陰性を意味しない。')
    add('§ ASCO/CAP に準拠し ≥1%（J-Score ≥1）を陽性とした。J-Score ≥2 を陽性とすると'
        ' PgR 陽性は 29→28 例となる。')
    add('¶ 浸潤成分を欠くため HER2 は評価対象外であり、参考値として score 分布のみ示す。')
    add('')
    add('病理値は切除（最終手術病理）報告を優先し、記載がなければ生検報告を用いた。'
        '生検・切除の両方に記載がある 31 例のうち、いずれかの項目で値が異なったのは'
        ' Ki67 を中心に多数あり、採用規則の固定が必須である。')

    # ---- 参考: AKT1 陽性/陰性の比較（探索的） ----
    add('')
    add('## 参考 Table 1b. AKT1 E17K 陽性6例 vs 陰性30例（探索的・多重補正なし）')
    add('')
    add('| 項目 | AKT1 陽性 | AKT1 陰性 | p |')
    add('|---|---|---|---:|')
    for key, label, kind in [('age', '年齢 中央値', 'num'),
                             ('size_mm', '病変径 中央値 (mm)', 'num'),
                             ('ki67', 'Ki67 中央値 (%)', 'num'),
                             ('purity_pct', '推定純度 中央値 (%)', 'num'),
                             ('upstaged', 'upstaging', 'bin'),
                             ('necrosis', '面疱壊死（記載あり）', 'bin'),
                             ('calc_in_path', '病理の石灰化言及', 'bin')]:
        x, y, p = compare(rows, key, kind)
        if x != '':
            add(f'| {label} | {x} | {y} | {p} |')
    ea = sum(1 for r in rows if r['akt1_e17k'] == '1' and r['er_jscore'] not in ('0', ''))
    eb = sum(1 for r in rows if r['akt1_e17k'] == '0' and r['er_jscore'] not in ('0', ''))
    add(f'| ER 陽性 | {ea}/6 | {eb}/30 | {stats.fisher_exact([[ea, 6-ea], [eb, 30-eb]])[1]:.2f} |')
    add('')
    add('AKT1 E17K 陽性6例は全例が純DCIS（upstaging 0/6）かつ ER 陽性であった。'
        'ただし n=6 では検出力が乏しく、いずれの比較も確定的ではない。')

    md = _pkg_path('Table1_clinicopathological.md')
    open(md, 'w').write('\n'.join(lines) + '\n')

    # CSV（表部分のみ）
    csv_path = _pkg_path('Table1_clinicopathological.csv')
    with open(csv_path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['項目', '値', '記載例数'])
        for ln in lines:
            if ln.startswith('|') and not ln.startswith('|---') and '項目' not in ln:
                cells = [c.strip() for c in ln.strip('|').split('|')]
                if len(cells) == 3:
                    w.writerow(cells)
    print('\n'.join(lines))
    print(f'\nwrote {os.path.basename(md)} / {os.path.basename(csv_path)}')


if __name__ == '__main__':
    main()
