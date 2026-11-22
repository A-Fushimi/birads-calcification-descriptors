#!/usr/bin/env python3
"""
02_run.py — v2 の解析スクリプトを編集せずに、構成ごとの作業フォルダで実行する

  35_build_table3.py         … Table 5（AKT1 E17K × 19特徴）、analytic_choices.csv（Figure 6b・S3）
  38_inbreast_vs_specimen.py … Figure 3・S5c（拡大撮影 index cluster vs 検体撮影）
  46_permutation_calibration.py … Figure 6c・S8
  50_reliability_harmonised.py  … Table 2・Figure 2・S5a/S5b
  71_reader_correlates.py    … Figure 5a（読影者の判定と画像特徴）
  74_akt1_exploratory.py     … S11（事前計画の族 F・族 C）。時間がかかるので --s11 のときだけ

各モジュールは HERE（と 74番の OUT）だけを work/<構成>/ に差し替える。
s2_min3 では、最低粒子数を決めている箇所（38番の min_particles=5、74番の MIN_N）を 3 にする。
50番の分割半の条件（合計10粒子以上）は信頼性の推定そのものの規則なので変えない。

使い方: python3 02_run.py [--s11] [--only-s11] [構成 ...]
"""
import os, sys, time
import common as C


def run(cfg_name, s11=False, only_s11=False):
    cfg = C.CONFIGS[cfg_name]
    d = C.workdir(cfg_name)
    if not os.path.exists(os.path.join(d, 'analysis_master.csv')):
        raise SystemExit(f'{d} に analysis_master.csv が無い（先に 01_build.py）')
    t0 = time.time()
    if not only_s11:
        C.load_v2('35_build_table3.py', here=d).main()
        m38 = C.load_v2('38_inbreast_vs_specimen.py', here=d)
        if cfg['min_n'] != 5:
            orig = m38.analyse
            m38.analyse = (lambda rows, pref, tag, min_particles=5, _o=orig, _n=cfg['min_n']:
                           _o(rows, pref, tag, _n if min_particles == 5 else min_particles))
        m38.main()
        C.load_v2('46_permutation_calibration.py', here=d).main()
        C.load_v2('50_reliability_harmonised.py', here=d).main()
        C.load_v2('71_reader_correlates.py', here=d).main()
    if s11 or only_s11:
        out = os.path.join(d, 'akt1_exploratory')
        os.makedirs(out, exist_ok=True)
        C.load_v2('74_akt1_exploratory.py', here=d, OUT=out, MIN_N=cfg['min_n']).main()
    print(f'[{cfg_name}] 完了 {time.time() - t0:.0f} 秒', flush=True)


def main():
    args = sys.argv[1:]
    s11, only = '--s11' in args, '--only-s11' in args
    cfgs = [a for a in args if not a.startswith('--')] or list(C.CONFIGS)
    for c in cfgs:
        run(c, s11=s11, only_s11=only)


if __name__ == '__main__':
    main()
