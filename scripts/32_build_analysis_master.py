#!/usr/bin/env python3
"""
32_build_analysis_master.py — 解析用マスタの構築（画像 × 変異 × 純度 × 病理 × 読影）

これまで病理データは発表スライドの Table 1 に手で転記されただけで、症例単位の変数として
解析に入っていなかった。本スクリプトで初めて統合する。

入力
  pathology/病理データベース_36症例.xlsx      … 症例サマリー(36) / 報告書別データ(81)
  outputs/part3/integrated_dataset_manual.csv … 画像16特徴量 + d8/f16スコア + 変異 + 純度
  outputs/part3/v2/particle_morphometry_lesion.csv … FWHM粒子計測（②③）
  ROI_annotation/case*/②③*_candidate_points.csv  … v7粒子（大域参照コントラスト）
  outputs/part3/v2/reading/読影シート.xlsx + _KEY_private.csv … 盲検読影

出力
  outputs/part3/v2/analysis_master.csv        … 36行 × 全変数
  outputs/part3/v2/analysis_master_coverage.md … 変数ごとの記載率（原本由来の欠測を明示）

注意
  ・核グレードは「核グレード(low/int/high)」と「規約の組織学的グレード(Grade1-3)」が混在する。
    別カラムに分け、統合列 grade_any には由来 grade_src を必ず併記する。
  ・両側病変3例（症例番号は公開版では削除）は患側の対応が一意でないため bilateral フラグを立てる。
"""
import os, re, csv, glob, math
import numpy as np
import openpyxl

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

ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
PATH_XLSX = os.path.join(ROOT, 'pathology', '病理データベース_36症例.xlsx')
INTEGRATED = os.path.join(ROOT, 'outputs', 'part3', 'integrated_dataset_manual.csv')
MORPH = _pkg_path('particle_morphometry_lesion.csv')
READ_XLSX = os.path.join(HERE, 'reading', '読影シート.xlsx')
READ_KEY = os.path.join(HERE, 'reading', '_KEY_private.csv')
ROI_DIR = os.path.join(ROOT, 'ROI_annotation')

# Per-lesion genotype labels are institutional data and are NOT distributed
# (see README, "Data availability"). Supply them locally as a plain-text file with one
# case number per line, via the AKT1_CASES_FILE environment variable or ../private/akt1_e17k_cases.txt.
def _private_case_numbers(fn='akt1_e17k_cases.txt'):
    p = os.environ.get('AKT1_CASES_FILE') or os.path.join(
        os.path.dirname(os.path.abspath(__file__)), '..', 'private', fn)
    with open(p) as f:
        return {int(x) for x in f.read().split()}
AKT1_CASES = _private_case_numbers()


# ---------- 病理テキストのパース ----------
def parse_size_mm(txt):
    """'85x37x35 mm' / '11×3mm' / '5 x 3 mm (…)' → 最大径 mm。"""
    if not txt:
        return None
    t = str(txt).replace('×', 'x').replace('X', 'x')
    nums = [float(x) for x in re.findall(r'(\d+(?:\.\d+)?)\s*(?:x|mm)', t)]
    if not nums:
        nums = [float(x) for x in re.findall(r'(\d+(?:\.\d+)?)', t)]
    return max(nums) if nums else None


def parse_nuclear_grade(txt):
    """核グレード（low / intermediate / high）。規約の Grade1-3 とは別物。"""
    if not txt:
        return None
    t = str(txt).lower()
    if re.search(r'high[- ]?(nuclear )?grade|high nuclear|高度', t):
        return 'high'
    if re.search(r'intermediate[- ]?grade|中等度', t):
        return 'intermediate'
    if re.search(r'low[- ]?(nuclear )?grade|軽度', t):
        return 'low'
    return None


def parse_histologic_grade(txt):
    """規約の組織学的グレード Grade 1-3（DCIS では参考値）。"""
    if not txt:
        return None
    m = re.search(r'grade\s*([123])', str(txt).lower())
    return int(m.group(1)) if m else None


def parse_ki67(txt):
    if not txt:
        return None
    m = re.search(r'(\d+(?:\.\d+)?)\s*%', str(txt))
    return float(m.group(1)) if m else None


def parse_jscore(txt):
    """ER/PgR の J-Score（0,1,2,3a,3b）→ (score_str, positive?)"""
    if not txt:
        return None, None
    m = re.search(r'j-?score\s*([0-9][ab]?)', str(txt).lower())
    if not m:
        return None, None
    s = m.group(1)
    return s, int(s not in ('0', '1'))          # J-Score 2 以上を陽性とする


def parse_her2(txt):
    if not txt:
        return None
    m = re.search(r'score\s*([0-3])', str(txt).lower())
    return int(m.group(1)) if m else None


def parse_final_dx(txt):
    """最終診断 → pure_dcis / microinvasive / invasive"""
    t = str(txt or '')
    if re.search(r'微小浸潤', t):
        return 'microinvasive'
    if re.search(r'浸潤性乳管癌|浸潤癌|Invasive', t) and not re.search(r'非浸潤', t):
        return 'invasive'
    return 'pure_dcis'


def load_pathology():
    wb = openpyxl.load_workbook(PATH_XLSX, read_only=True)
    srows = list(wb['症例サマリー'].iter_rows(values_only=True))
    sh = {k: i for i, k in enumerate(srows[0])}
    rrows = list(wb['報告書別データ'].iter_rows(values_only=True))
    rh = {k: i for i, k in enumerate(rrows[0])}

    per = {}
    for r in srows[1:]:
        n = int(r[sh['症例No']])
        age = r[sh['年齢']]
        age = int(re.sub(r'\D', '', str(age))) if age else None
        er_s, er_p = parse_jscore(r[sh['ER']])
        pgr_s, pgr_p = parse_jscore(r[sh['PgR']])
        side = str(r[sh['患側']] or '').strip()
        per[n] = dict(
            case_num=n, age=age, side_path=side, bilateral=int(side == '両側'),
            surgery=str(r[sh['術式']] or '').strip(),
            final_dx=parse_final_dx(r[sh['最終診断']] or r[sh['組織型']]),
            pT=str(r[sh['pT']] or '').strip(),
            er_jscore=er_s, er_pos=er_p, pgr_jscore=pgr_s, pgr_pos=pgr_p,
            her2_score=parse_her2(r[sh['HER2']]),
        )

    # 報告書別（生検＋切除）から記載を拾う。切除を優先、無ければ生検。
    for r in rrows[1:]:
        n = int(r[rh['症例No']])
        if n not in per:
            continue
        kind = str(r[rh['種別']] or '')
        pri = 2 if kind == 'excision' else 1
        d = per[n]
        for col, key, fn in [('腫瘍径/進展', 'size_mm', parse_size_mm),
                             ('核グレード', 'nuclear_grade', parse_nuclear_grade),
                             ('核グレード', 'hist_grade', parse_histologic_grade),
                             ('Ki67/MIB-1', 'ki67', parse_ki67)]:
            v = fn(r[rh[col]])
            if v is None:
                continue
            if d.get(key) is None or d.get(key + '_pri', 0) < pri:
                d[key] = v
                d[key + '_pri'] = pri
                d[key + '_src'] = kind
        for col, key in [('面疱壊死', 'necrosis'), ('石灰化', 'calc_in_path')]:
            v = r[rh[col]]
            if v and str(v).strip():
                d[key] = 1
                d.setdefault(key + '_txt', str(v).replace('\n', ' ')[:80])

    for n, d in per.items():
        d.setdefault('necrosis', None)          # 記載が無い＝陰性ではなく「不明」
        d.setdefault('calc_in_path', None)
        # 解析用の2値: 「記載あり」vs「記載なし」。陰性の証拠ではない点は必ず限界に書く
        d['necrosis_documented'] = 1 if d.get('necrosis') else 0
        d['calc_documented'] = 1 if d.get('calc_in_path') else 0
        # 統合グレード（由来を必ず併記）
        if d.get('nuclear_grade'):
            d['grade_any'], d['grade_src'] = d['nuclear_grade'], 'nuclear'
        elif d.get('hist_grade'):
            d['grade_any'] = {1: 'low', 2: 'intermediate', 3: 'high'}[d['hist_grade']]
            d['grade_src'] = 'histologic_ref'
        else:
            d['grade_any'], d['grade_src'] = None, None
        d['upstaged'] = int(d['final_dx'] in ('microinvasive', 'invasive'))
        d['akt1_e17k'] = int(n in AKT1_CASES)
        for k in list(d):
            if k.endswith('_pri'):
                del d[k]
    return per


# ---------- 画像・変異・読影 ----------
def load_integrated():
    out = {}
    with open(INTEGRATED) as f:
        for r in csv.DictReader(f):
            out[int(float(r['case_num']))] = r
    return out


def load_morphometry():
    per = {}
    with open(MORPH) as f:
        for r in csv.DictReader(f):
            n = int(re.sub(r'\D', '', r['case'].split('_')[0]))
            tag = {'②': 'mag', '③': 'spec', '①': 'pre'}[r['category'][0]]
            for k, v in r.items():
                if k in ('case', 'category', 'file', 'view', 'laterality', 'image_type'):
                    continue
                per.setdefault(n, {})[f'{tag}_{k}'] = v
    return per


def load_v7_contrast():
    """v7 粒子から大域参照コントラスト（既報の測り方）を再計算。局所背景版と対比するため。"""
    per = {}
    for d in sorted(glob.glob(os.path.join(ROI_DIR, 'case*_*'))):
        if not os.path.isdir(d):
            continue
        n = int(re.sub(r'\D', '', os.path.basename(d).split('_')[0]))
        for prefix, tag in [('①', 'pre'), ('②', 'mag'), ('③', 'spec')]:
            for f in glob.glob(os.path.join(d, prefix + '*_candidate_points.csv')):
                rows = list(csv.DictReader(open(f)))
                if len(rows) < 5:
                    continue
                imax = np.array([float(x['intensity_max']) for x in rows])
                ref = float(rows[0]['tissue_p90_ref'])
                per.setdefault(n, {}).update({
                    f'{tag}_v7_n': len(rows),
                    f'{tag}_v7_imax_med': float(np.median(imax)),
                    f'{tag}_v7_tissue_ref': ref,
                    f'{tag}_v7_contrast_globalref': float(np.median(imax - ref)),
                    f'{tag}_v7_ratio_globalref': float(np.median(imax / max(ref, 1e-6))),
                })
    return per


def load_reading():
    key = {}
    with open(READ_KEY, encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            key[r['表示ID']] = r
    ws = openpyxl.load_workbook(READ_XLSX, read_only=True)['読影']
    per = {}
    for rid, morph, dist, dens, *_ in ws.iter_rows(min_row=2, values_only=True):
        if not rid or rid not in key:
            continue
        n = int(re.sub(r'\D', '', key[rid]['case_id'].split('_')[0]))
        per[n] = dict(read_id=rid,
                      read_morph=str(morph).split()[0],
                      read_dist=str(dist).split()[0],
                      read_density=str(dens).split()[0],
                      read_density_ord={'淡い': 1, '中間': 2, '濃い': 3}.get(str(dens).split()[0]))
    return per


def main():
    path = load_pathology()
    integ = load_integrated()
    morph = load_morphometry()
    v7 = load_v7_contrast()
    read = load_reading()

    rows = []
    for n in sorted(path):
        row = dict(path[n])
        row.update({k: v for k, v in (integ.get(n) or {}).items()})
        row.update(morph.get(n, {}))
        row.update(v7.get(n, {}))
        row.update(read.get(n, {}))
        rows.append(row)

    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    lead = ['case_num', 'case_id', 'akt1_e17k', 'age', 'side_path', 'bilateral', 'surgery',
            'final_dx', 'upstaged', 'pT', 'size_mm', 'grade_any', 'grade_src', 'nuclear_grade',
            'hist_grade', 'necrosis', 'calc_in_path', 'ki67', 'er_jscore', 'er_pos',
            'pgr_jscore', 'pgr_pos', 'her2_score', 'purity_pct',
            'read_morph', 'read_dist', 'read_density', 'read_density_ord']
    keys = [k for k in lead if k in keys] + [k for k in keys if k not in lead]

    out = _pkg_path('analysis_master.csv')
    with open(out, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f'wrote analysis_master.csv: {len(rows)} rows × {len(keys)} cols')

    # ---- 記載率レポート ----
    lines = ['# analysis_master.csv 変数カバレッジ', '',
             f'36症例 × {len(keys)}変数。**欠測は OCR の失敗ではなく原本の記載が無いこと**による。', '',
             '| 変数 | 記載あり | 欠測 | 備考 |', '|---|---:|---:|---|']
    notes = {'grade_any': '核グレードまたは規約グレード。由来は grade_src 参照',
             'nuclear_grade': '核グレード(low/int/high)の明示例のみ',
             'hist_grade': '規約の組織学的グレード（DCISでは参考値）',
             'necrosis': '「記載あり=1」。記載なしは陰性ではなく不明',
             'calc_in_path': '病理報告書中の石灰化への言及。同上',
             'size_mm': '切除検体の最大径（無ければ生検）',
             'ki67': 'DCISでは参考値'}
    for k in lead:
        if k not in keys:
            continue
        nz = sum(1 for r in rows if r.get(k) not in (None, '', 'None'))
        lines.append(f'| {k} | {nz} | {36 - nz} | {notes.get(k, "")} |')
    cov = _pkg_path('analysis_master_coverage.md')
    open(cov, 'w').write('\n'.join(lines) + '\n')
    print('wrote analysis_master_coverage.md')
    print('\n'.join(lines[5:]))


if __name__ == '__main__':
    main()
