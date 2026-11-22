# FREEZE — 拡大撮影（②）index cluster の粒子検出 v3.1

**凍結日時：2026-10-18 23:14 JST**
伏見医師の目視確認（遺伝子型を伏せた資料）で合格。検出は遺伝子型を一度も参照せずに作った。
以後、検出のパラメータは変更しない。許されるのは仕様からの逸脱（バグ）の修正のみで、その場合はここに追記する。
遺伝子型・記述子の再解析は、伏見医師の了承を得てから行う。

## 合格の根拠（qc_mag_v3/評価記録.md）
| 版 | 見える石灰化のうち拾えている割合 | 余計な印 | 判断 |
|---|---|---|---|
| v3.0 | 7〜8割 | 少ない | もう少し直す |
| v3.1（凍結） | 8〜9割 | 少ない | 合格 |
| v3.2（不採用、snapshot_mag_v3.2/） | — | 追加分（紫）に多い（「関係ないところを拾っていた」） | v3.1 を採る |

評価はチャットでの口頭評価（記入表は未記入）。

## 凍結対象
| ファイル | sha256 |
|---|---|
| `mag_detector.py` | `0b70049d089ce120efd6995bc012afbd74acd8bf014be57989faf9b0cc79d2b5` |
| `05_run_mag.py` | `2ac8bc259d5cb788eddf7dc328431ed68919e414d1b654ffaeaf3ed20d12747d` |
| `specimen_detector.py`（計測関数 measure_particle と object_px_mm を使う。検体撮影 v3.1 の凍結版） | `1f922f0b0adc8475e2aeea17d8e6a0bad6fb912b48868831a297dcaba12eb41e` |
| `particles_mag_v3.csv`（出力、36例・1,855粒子） | `77128b1d930f78253ce351b3065439cfa2eceb1bb375370342b318c4e4963652` |
| `mag_v3_by_case.csv`（出力） | `5f302897feca4135a33c0594c18757bf887767f995d689657224e27188777198` |
| `qc_mag_v3.1/qc_mag_v3.1_blinded.pdf`（合格した資料） | `b3642eeadec0736e8e0ccde88c11c1088f0882b35f997d2ae286141b4ed76a64` |

再現性：凍結時に v3.2 から v3.1 のコードへ戻して再実行し、`particles_mag_v3.csv` が評価時の版（snapshot_mag_v3.1/）と
sha256 で一致することを確認した。`mag_v3_by_case.csv` は処理時間の列（sec）だけが違ったため、評価時の版を残した。

## 凍結パラメータ（mag_detector.py の PARAMS）
ROI_MARGIN_MM 1.0、PAD_MM 3.0、SCALES ((0.15, 4.5), (0.3, 6.5), (0.8, 10.0))（円板の半径 mm、閾値 ×ノイズ）、LO_FRAC 0.6、
POINT_RATIO 0.35、PEAK_SEP_MM 0.2、S1_STRONG 12.0、DET_SMOOTH_PX 0.7、NOISE_SIGMA_PX 2.0、MIN_DIAM_MM 0.10、MAX_DIAM_MM 1.5。
index cluster の範囲：読影者の手動 ROI（`ROI_annotation/case*/②*_manual_mask.nii.gz`）＋1.0 mm。
重複除去：種の間隔（0.2 mm）より近いものだけ（05_run_mag.py の dedupe）。

## 実行環境
Python 3.9.6、numpy 2.0.2、scipy 1.13.1、scikit-image 0.24.0、pydicom 2.4.4（MacBook Pro のシステム python3）。

## 凍結しても未決の事項（解析の前に決める）
- 計測の最小面積は 3 画素（30番と同じ）。装置間（画素 0.094 / 0.093 mm）の差は小さい。
- 手動 ROI が極端に小さい病変がある（case01_R は 1.0 mm²、粒子 1）。病変単位の統計に入れる最低粒子数を解析前に決める。
- 古い装置の検体撮影の mm 校正（README の問題2）は拡大撮影の値とも比べて決める。
