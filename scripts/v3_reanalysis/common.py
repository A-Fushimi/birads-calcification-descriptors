"""
common.py — v3_reanalysis の共通部品

v2 のスクリプトは編集せずにモジュールとして読み込み、読み書きの場所（HERE など）だけを
構成ごとの作業フォルダ work/<構成>/ に差し替えて実行する。
作業フォルダには v2 の入力を「コピー」で置く（シンボリックリンクにすると v2 側へ書き戻すおそれがある）。
"""
import os, csv, hashlib, importlib.util, shutil

HERE = os.path.dirname(os.path.abspath(__file__))                 # outputs/part3/v3_reanalysis
PART3 = os.path.dirname(HERE)
V2 = PART3   # 公開リポジトリでは v2 のスクリプトと入力は scripts/ 直下（作業フォルダでは outputs/part3/v2/）
V3X = os.path.join(PART3, 'v3_reextract')
ROOT = os.path.abspath(os.path.join(PART3, '..', '..'))           # マンモトーム石灰化/
ROI_DIR = os.path.join(ROOT, 'ROI_annotation')
WORK = os.path.join(HERE, 'work')

# FREEZE_specimen_v3.1.md・FREEZE_mag_v3.1.md に記録された sha256
FROZEN = {
    'specimen_detector.py': '1f922f0b0adc8475e2aeea17d8e6a0bad6fb912b48868831a297dcaba12eb41e',
    '01_run_specimen.py': '477a4aa36bd61f5c68655bb17a36ed581747ec0a31798739fb210fa9b1373e0c',
    'particles_specimen_v3.csv': 'bf1f2e7422c6884e05330a390f02a09b6c1dfe78246092fd4d606e9bdaf9a52b',
    'specimen_v3_by_case.csv': 'af142b47ff80bf27304ac8d60b66a8a41366376ec6c185140753737713f0ee46',
    'qc_specimen_v3.1/qc_specimen_v3.1_blinded.pdf': 'a4d8eecb3ca86794dde2966971096cca9a4d6885968a3adc6c876c6507063a04',
    'mag_detector.py': '0b70049d089ce120efd6995bc012afbd74acd8bf014be57989faf9b0cc79d2b5',
    '05_run_mag.py': '2ac8bc259d5cb788eddf7dc328431ed68919e414d1b654ffaeaf3ed20d12747d',
    'particles_mag_v3.csv': '77128b1d930f78253ce351b3065439cfa2eceb1bb375370342b318c4e4963652',
    'mag_v3_by_case.csv': '5f302897feca4135a33c0594c18757bf887767f995d689657224e27188777198',
    'qc_mag_v3.1/qc_mag_v3.1_blinded.pdf': 'b3642eeadec0736e8e0ccde88c11c1088f0882b35f997d2ae286141b4ed76a64',
}

# 構成（DECISIONS.md）
CONFIGS = {
    'v2_repro':    dict(source='v2', calib='v2', min_n=5, floor_mm=0.0),
    'primary':     dict(source='v3', calib='detector', min_n=5, floor_mm=0.0),
    's1_objplane': dict(source='v3', calib='object', min_n=5, floor_mm=0.0),
    's2_min3':     dict(source='v3', calib='detector', min_n=3, floor_mm=0.0),
    's3_floor':    dict(source='v3', calib='detector', min_n=5, floor_mm=0.195),
}

# 作業フォルダに置く v2 の入力（解析で変わらないもの。読み取り専用として使う）
V2_UNCHANGED = ['cbis_particles_lesion.csv', 'cbis_descriptor_semantics.csv',
                'cbis_lesion_morphometry.csv', 'descriptor_multivariable_v2.csv',
                'groundtruth_regions.csv']


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def verify_frozen():
    bad = []
    for rel, want in FROZEN.items():
        got = sha256(os.path.join(V3X, rel))
        if got != want:
            bad.append((rel, want, got))
    if bad:
        for rel, want, got in bad:
            print(f'  不一致 {rel}: 記録 {want[:16]}… / 実際 {got[:16]}…')
        raise SystemExit('凍結ファイルの sha256 が記録と一致しない。解析を止める。')
    print(f'凍結ファイル {len(FROZEN)} 件の sha256 が記録と一致')


def workdir(cfg):
    d = os.path.join(WORK, cfg)
    os.makedirs(d, exist_ok=True)
    return d


def copy_unchanged(d):
    for fn in V2_UNCHANGED:
        dst = os.path.join(d, fn)
        if os.path.islink(dst):
            raise SystemExit(f'{dst} がリンクになっている')
        shutil.copyfile(os.path.join(V2, fn), dst)


def load_v2(fname, here=None, **patch):
    """v2 のスクリプトを編集せずに読み込み、HERE などのモジュール変数を差し替えて返す。"""
    name = 'v2_' + os.path.splitext(fname)[0]
    spec = importlib.util.spec_from_file_location(name, os.path.join(V2, fname))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if here is not None:
        mod.HERE = here
    for k, v in patch.items():
        if not hasattr(mod, k):
            raise SystemExit(f'{fname} に {k} が無い')
        setattr(mod, k, v)
    return mod


def read_csv(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, lead=()):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    lead = [k for k in lead if k in keys]
    keys = lead + [k for k in keys if k not in lead]
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
