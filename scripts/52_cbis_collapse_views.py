#!/usr/bin/env python3
"""
52_cbis_collapse_views.py — CBIS-DDSM を「病変×撮影方向」から「病変」へ集約する

第3回外部監査の指摘。CBIS-DDSM の ROI 識別子は
    Calc-Test_P_00038_LEFT_MLO_1
すなわち 患者_側_方向_病変番号 であり、同じ物理的病変が CC と MLO の2行に現れる。
これを独立標本として扱うと n が水増しされ、p 値・信頼区間が anti-conservative になる。

実測（cbis_particles.csv）：
    1,691 ビューレコード = 986 病変 / 747 患者（705病変が2ビュー、281病変が1ビュー）

対応：
  ・方向を落とした 患者_側_病変番号 を病変IDとする
  ・同一病変の複数ビューは特徴量を平均する（同じ物理的対象の反復測定）
  ・ビュー間でラベル（calc_type）が食い違う病変は除外する（46病変）
  ・粒子単位データは、粒子数の多いビューを1つだけ残す
    （再現性の分割半解析は1撮影内で完結すべきで、ビューをまたいで粒子を混ぜてはならない）

出力:
  cbis_lesion_morphometry.csv   病変単位の特徴量（41/47/51 が使う）
  cbis_particles_lesion.csv     病変あたり1ビューの粒子（50 が使う）
  cbis_collapse_views.md        集約の記録
"""
import os, csv, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def _pkg_path(name):
    """配布用フォルダから実行された場合は ../results を見る。"""
    p = os.path.join(HERE, name)
    return p if os.path.exists(p) else os.path.join(HERE, '..', 'results', name)


def lesion_id(view_id):
    """Calc-Test_P_00038_LEFT_MLO_1 -> Calc-Test_P_00038_LEFT_1"""
    return re.sub(r'_(CC|MLO)_', '_', view_id)


def main():
    rows = list(csv.DictReader(open(_pkg_path('cbis_particle_morphometry.csv'))))
    print(f'ビューレコード {len(rows)}')

    groups = {}
    for r in rows:
        groups.setdefault(lesion_id(r['lesion']), []).append(r)

    # ビュー間でラベルが食い違う病変は解析から外す
    discordant = [k for k, v in groups.items()
                  if len({r['calc_type'].strip().upper() for r in v}) > 1]
    for k in discordant:
        del groups[k]

    n_views = sum(len(v) for v in groups.values())
    print(f'病変 {len(groups)}（ラベル不一致で除外 {len(discordant)}）／残ビュー {n_views}')

    fields = list(rows[0].keys())
    numeric = [f for f in fields if f not in
               ('lesion', 'patient_id', 'split', 'calc_type', 'calc_distribution',
                'pathology', 'assessment', 'subtlety', 'breast_density')]

    out = []
    for lid, vs in sorted(groups.items()):
        rec = {'lesion': lid, 'n_views': len(vs)}
        for f in ('patient_id', 'split', 'calc_type', 'calc_distribution',
                  'pathology', 'assessment', 'subtlety', 'breast_density'):
            rec[f] = vs[0].get(f, '')
        if not rec.get('patient_id'):
            m = re.search(r'(P_\d+)', lid)
            rec['patient_id'] = m.group(1) if m else lid
        for f in numeric:
            vals = []
            for r in vs:
                try:
                    x = float(r[f])
                except (TypeError, ValueError):
                    continue
                if np.isfinite(x):
                    vals.append(x)
            # 粒子数はビューをまたいで足さない。同じ病変の反復測定なので平均する
            rec[f] = float(np.mean(vals)) if vals else ''
        out.append(rec)

    cols = ['lesion', 'n_views', 'patient_id', 'split', 'calc_type', 'calc_distribution',
            'pathology', 'assessment', 'subtlety', 'breast_density'] + numeric
    with open(os.path.join(HERE, 'cbis_lesion_morphometry.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(out)
    print(f'wrote cbis_lesion_morphometry.csv ({len(out)} 病変)')

    # ---- 粒子単位：病変ごとに粒子数最大の1ビューだけ残す ----
    keep_view = {}
    for lid, vs in groups.items():
        best, best_n = None, -1
        for r in vs:
            try:
                n = float(r['n_particles'])
            except (TypeError, ValueError):
                n = -1
            if n > best_n:
                best, best_n = r['lesion'], n
        keep_view[best] = lid

    kept = 0
    with open(_pkg_path('cbis_particles.csv')) as fin:
        rd = csv.DictReader(fin)
        with open(os.path.join(HERE, 'cbis_particles_lesion.csv'), 'w', newline='') as fout:
            w = csv.DictWriter(fout, fieldnames=rd.fieldnames)
            w.writeheader()
            for r in rd:
                if r['lesion'] in keep_view:
                    w.writerow(r)
                    kept += 1
    print(f'wrote cbis_particles_lesion.csv ({kept} 粒子 / {len(keep_view)} 病変)')

    pats = {r['patient_id'] for r in out}
    n2 = sum(1 for r in out if r['n_views'] == 2)
    md = ['# CBIS-DDSM をビュー単位から病変単位へ集約した記録', '',
          f'- 入力：{len(rows)} ビューレコード',
          f'- ビュー間でラベルが食い違い除外した病変：{len(discordant)}',
          f'- 解析対象：**{len(out)} 病変 / {len(pats)} 患者**',
          f'- うち2ビューを平均した病変：{n2}、1ビューのみ：{len(out) - n2}',
          '',
          'ROI 識別子は `患者_側_方向_病変番号` であり、CC と MLO は同一の物理的病変を'
          '2回撮影したものである。ビュー単位で扱うと標本が独立でなくなるため、'
          '方向を落とした識別子で集約し、特徴量はビュー間で平均した。',
          '粒子単位データは撮影をまたいで混ぜられないので、粒子数の多いビューを1つ残した。', '']
    open(os.path.join(HERE, 'cbis_collapse_views.md'), 'w').write('\n'.join(md))
    print('wrote cbis_collapse_views.md')


if __name__ == '__main__':
    main()
