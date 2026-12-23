#!/usr/bin/env python3
"""01_setup_v4.py — v4 の追加解析（../v4_reanalysis/results/）を v4_manuscript に写す。00_setup.py の後に実行する。
A1〜A3 は ../v4_reanalysis/10_v4_analyses.py が生成する。"""
import os, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', 'v4_reanalysis', 'results')
for fn in ['A1_particle_availability.csv', 'A1_reach_required.csv', 'A2_required_particles_ci.csv',
           'A2_prophecy_check.csv', 'A3_disattenuation.csv', 'A3b_stratum_vs_curve.csv', 'A4_single_particle.csv', 'A5_akt1_reader_diagnostic.csv', 'A5_driver_reader_calls.csv', 'A5_punctate_by_akt1_particles.csv']:
    shutil.copy2(os.path.join(SRC, fn), os.path.join(HERE, fn))
    print('copied', fn)
