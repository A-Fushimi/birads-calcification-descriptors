# FREEZE — 検体撮影（③）の粒子検出 v3.1

**凍結日時：2026-10-18 22:36 JST**
伏見医師の目視確認（遺伝子型を伏せた資料）で合格。検出は遺伝子型を一度も参照せずに作った。
以後、検出のパラメータは変更しない。許されるのは仕様からの逸脱（バグ）の修正のみで、その場合はここに追記する。
遺伝子型・記述子の再解析は、伏見医師の了承を得てから行う。

## 合格の根拠（qc_specimen_v3/評価記録.md）
| 版 | 見える石灰化のうち拾えている割合 | 余計な印 |
|---|---|---|
| v3.0 | 約9割 | ほぼない |
| v3.1（凍結） | v3.0 より増えた（追加分の紫で拾えた石灰化が増えた） | 追加分の紫にもほぼない |

評価はチャットでの口頭評価（記入表は未記入）。

## 凍結対象
| ファイル | sha256 |
|---|---|
| `specimen_detector.py` | `1f922f0b0adc8475e2aeea17d8e6a0bad6fb912b48868831a297dcaba12eb41e` |
| `01_run_specimen.py` | `477a4aa36bd61f5c68655bb17a36ed581747ec0a31798739fb210fa9b1373e0c` |
| `particles_specimen_v3.csv`（出力、36例・617粒子） | `bf1f2e7422c6884e05330a390f02a09b6c1dfe78246092fd4d606e9bdaf9a52b` |
| `specimen_v3_by_case.csv`（出力） | `af142b47ff80bf27304ac8d60b66a8a41366376ec6c185140753737713f0ee46` |
| `qc_specimen_v3.1/qc_specimen_v3.1_blinded.pdf`（合格した資料） | `a4d8eecb3ca86794dde2966971096cca9a4d6885968a3adc6c876c6507063a04` |

`02_make_qc_specimen.py`（資料の作成のみ、検出に影響しない）は凍結後に表紙の文言を直すことがある。
凍結時点：`5a28e5ace0ed91c4a485d25939cef48a0fd069670f19204ae057478c1d6a0f1e`。

## 凍結パラメータ（specimen_detector.py の PARAMS）
組織マスク：TISSUE_SMOOTH_MM 0.3、TISSUE_BG_R_MM 4.0、TISSUE_K 6.0、THICK_R_MM 0.4、TIP_REACH_MM 1.0、EDGE_MM 2.0、
TISSUE_MIN_MM2 1.0、RING_FILL_MAX 0.25、DISH_INNER_FRAC 0.95、DISH_MIN_R_MM 12.0。
検出：SCALES ((0.12, 0.3), (0.25, 1.0), (0.5, 2.0))、SMALL_R_MIN_PX 2、LO_FRAC 0.5、POINT_RATIO 0.6、S1_STRONG 1.0、
DET_SMOOTH_MM 0.04、SNR_HI 5.0、SNR_LO 3.0、MAX_FRAC_OF_PIECE 0.25、MIN_DIAM_MM 0.10、MAX_DIAM_MM 3.0。
画像の差し替え：case01_R は同じ検査の2枚目（IM-…-0002）（作業フォルダの README の問題1。公開版ではパスを伏せ、01_run_specimen.py は環境変数 CASE01_R_SPECIMEN から読む）。

## 実行環境
Python 3.9.6、numpy 2.0.2、scipy 1.13.1、scikit-image 0.24.0、pydicom 2.4.4（MacBook Pro のシステム python3）。

## 凍結しても未決の事項（解析の前に決める）
- 古い装置（case01–08）の mm 校正：出力の mm は DICOM の拡大率 1.8 で補正した被写体面の値。コア幅の実測では
  補正しない方が装置間で揃う（README の問題2、core_width_check.csv）。px_mm_detector と mag_factor を CSV に残してあるので、
  計測値の換算は後から可能。ただし検出のパラメータは被写体面の mm で与えており、校正を変える場合は古い装置の8例の
  検出が変わる（その場合は逸脱として扱い、目視を取り直す）。
- 装置をまたいだ大きさの下限（計測の最小面積は 3 画素のまま）。
