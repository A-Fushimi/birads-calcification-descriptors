#!/usr/bin/env python3
"""12_cbis_reliability_public.py — recompute the CBIS-DDSM reliability results from the public data alone.

50_reliability_harmonised.py produced the published values in a run that also processed the institutional
lesions and drew all random splits from one generator, so it needs an institutional file and its CBIS-DDSM
values cannot be reproduced to the last digit without it. This script calls the unchanged functions of
50_reliability_harmonised.py on the CBIS-DDSM particles only, with a fresh generator, and compares the result
with the published values (Monte Carlo differences only).

  python3 12_cbis_reliability_public.py

Reads  cbis_particles_lesion.csv, reliability_vs_total_particles.csv, cbis_reliability_by_stratum.csv
Writes cbis_reliability_rerun.csv (one row per value: published, recomputed, difference)
"""
import csv, importlib.util, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def first(*paths):
    for p in paths:
        if os.path.exists(p):
            return p
    raise SystemExit('not found: ' + ' / '.join(paths))


S50 = first(os.path.join(HERE, '..', '50_reliability_harmonised.py'),          # public repository
            os.path.join(HERE, '..', 'v2', '50_reliability_harmonised.py'))     # working tree
RES = os.path.dirname(first(os.path.join(HERE, '..', '..', 'results', 'cbis_reliability_by_stratum.csv'),
                            os.path.join(HERE, 'results', 'cbis_reliability_by_stratum.csv')))
CURVE = first(os.path.join(RES, 'reliability_vs_total_particles.csv'),
              os.path.join(HERE, '..', 'v3_manuscript', 'reliability_vs_total_particles.csv'))
OUT = os.path.join(HERE, 'cbis_reliability_rerun.csv')

spec = importlib.util.spec_from_file_location('s50', S50)
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
m.RNG = np.random.default_rng(20261223)
if not os.path.exists(os.path.join(os.path.dirname(S50), 'cbis_particles_lesion.csv')):
    m.HERE = os.path.dirname(S50)   # 50_ then falls back to ../results/

cbis, meta = m.load_cbis()
DESC4 = ('PUNCTATE', 'AMORPHOUS', 'PLEOMORPHIC', 'FINE_LINEAR_BRANCHING')
strata = {'every labelled lesion': list(cbis),
          'all four descriptor classes': [k for k in cbis if meta[k] in DESC4],
          'pleomorphic only': [k for k in cbis if meta[k] == 'PLEOMORPHIC'],
          'punctate + pleomorphic': [k for k in cbis if meta[k] in ('PUNCTATE', 'PLEOMORPHIC')]}
pub_s = {(r['stratum'], r['feature']): r for r in csv.DictReader(open(os.path.join(RES, 'cbis_reliability_by_stratum.csv')))}
pub_c = {(r['feature'], int(r['total_particles'])): r for r in csv.DictReader(open(CURVE)) if r['dataset'] == 'CBIS-DDSM'}

rows = []


def add(kind, group, key, n, r, p):
    if int(p['n_lesions']) != n:
        raise SystemExit(f'{kind} {group} {key}: {n} lesions, published {p["n_lesions"]}')
    rows.append(dict(analysis=kind, group=group, feature=key, n_lesions=n, r_xx_published=float(p['r_xx']),
                     r_xx_recomputed=r, difference=r - float(p['r_xx'])))


for key, label, fam, need_shape in m.FEATURES:
    for sname, ids in strata.items():
        sub = {k: cbis[k] for k in ids}
        r, _, _, n = m.reliability(sub, key, need_shape, fixed_set=m.eligible(sub, need_shape, m.MIN_TOTAL))
        add('stratum', sname, key, n, r, pub_s[sname, key])
    fixed = m.eligible(cbis, need_shape, max(m.KS_TOTAL))
    for total in m.KS_TOTAL:
        r, _, _, n = m.reliability(cbis, key, need_shape, k_half=total // 2, fixed_set=fixed)
        add('total particles', total, key, n, r, pub_c[key, total])
    print(label, 'done', flush=True)

with open(OUT, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n'); w.writeheader(); w.writerows(rows)
d = np.array([abs(r['difference']) for r in rows])
print(f'{len(rows)} values; largest absolute difference {d.max():.4f}, median {np.median(d):.4f}')
