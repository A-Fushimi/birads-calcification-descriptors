# What do BI-RADS calcification descriptors measure? — analysis code and CBIS-DDSM derived data

Code and public-archive derived data for the manuscript

> Fushimi A, Kazama T, Taguchi E, Fuke A, Kamio M, Nogi H. *What Do BI-RADS Calcification Descriptors Measure? A Particle-Level Analysis of Mammographic Microcalcification.* Manuscript for *European Radiology* (Original Article).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23443635.svg)](https://doi.org/10.5281/zenodo.23443635)

The DOI above is the Zenodo concept DOI. It always resolves to the latest version of this repository.

## Version 1.1.0

The institutional magnification views and specimen radiographs are now measured with two detectors written for this study, **v3.1**, whose code, parameters and outputs were frozen with SHA-256 checksums before any analysis that used genotype or descriptors (manuscript Supplementary S1 and S9). Version 1.0.0 measured them with the earlier detectors; on visual review, the earlier specimen detector marked many tissue-fragment edges and tips.

- New: `scripts/v3_reextract/` (detectors and freeze records), `scripts/v3_reanalysis/`, `scripts/v3_manuscript/`.
- The full-field mammograms and every CBIS-DDSM analysis are unchanged, and so is everything in `results/`.
- Scripts used only with the earlier detectors were moved, not deleted, to `scripts/superseded/` (see its README).

## Contents

```
scripts/                  current analysis code that is unchanged from 1.0.0: CBIS-DDSM, full-field mammograms, and the
                          scripts the v3 analysis imports; detector module auto_segment_v7.py (26 files)
scripts/v3_reextract/     frozen v3.1 detectors for magnification views and specimen radiographs, their run scripts,
                          the freeze records and FROZEN_SHA256.txt (8 files)
scripts/v3_reanalysis/    institutional analysis on the v3.1 particles: main analysis and sensitivity analyses (6 files)
scripts/v3_manuscript/    builds the manuscript's figures, tables and supplement (6 files)
scripts/superseded/       scripts from 1.0.0 that no current result uses (18 files and a README)
results/                  derived data and results computed from the public CBIS-DDSM archive only (19 files)
```

### What is included

- **All analysis scripts** (`scripts/`), including those that operate on the institutional cohort. They are provided so the methods can be read and re-applied; the institutional inputs they read are not distributed (below).
- **CBIS-DDSM derived data and results** (`results/`):

| File | Content |
|---|---|
| `cbis_particle_morphometry.csv` | Lesion-level features per ROI record (1,691 view-level records) |
| `cbis_particles.csv` | Every measured particle (187,878 rows), view-level |
| `cbis_lesion_morphometry.csv`, `cbis_particles_lesion.csv`, `cbis_collapse_views.md` | Craniocaudal and mediolateral-oblique records merged to 940 lesions in 722 patients |
| `cbis_descriptor_semantics.csv` / `.md` | Descriptor-class separation (AUC, patient-level bootstrap CI, permutation p, BH q) |
| `descriptor_multivariable_v2.csv` / `.md` | Patient-grouped cross-validated multivariable models and shape increment |
| `particle_count_confound.csv` / `.md` | Particle-count sensitivity analysis |
| `reliability_vs_total_particles.csv` | Split-half reliability versus total particles, lesion set fixed |
| `robustness_analysis.csv` / `.md`, `cbis_particle_morphometry_k2.csv` | Detection-gate sensitivity analysis (3 → 2 MAD) |
| `cbis_reliability.csv` / `.md`, `descriptor_multivariable.csv` / `.md` | Earlier versions superseded in the manuscript; kept for transparency |

### What is not included, and why

The institutional mammograms (36 lesions × 3 acquisitions), the lesion-level clinical, pathological and genomic table, the institutional particle-level measurements (including the outputs of the v3.1 detectors), the DICOM acquisition parameters and every result computed from the institutional cohort are **not** distributed. They derive from 36 patients at a single centre and, even pseudonymised, carry a residual re-identification risk that the ethics approval and the opt-out consent procedure do not cover. They are available from the corresponding author on reasonable request, subject to a data-sharing agreement and approval by the institutional ethics committee. For the frozen detector outputs, only their SHA-256 checksums are published (below).

Consequences for the code:

- Per-lesion genotype labels were removed from `32_*`, `36_*`, `superseded/v2_analyses/31_*` and `v3_reanalysis/05_compare.py`. These scripts read the case numbers from a local non-public file (environment variable `AKT1_CASES_FILE`, or `private/akt1_e17k_cases.txt` at the top of this repository).
- For one lesion (`case01_R`) the specimen image in the annotation folder shows no tissue, and the v3.1 run uses another image from the same examination. Its local path contains the patient's initials and the examination date, so it was replaced by the environment variable `CASE01_R_SPECIMEN` in `v3_reextract/01_run_specimen.py`, `v3_manuscript/00_setup.py` and `v3_reextract/FREEZE_specimen_v3.1.md`.
- The in-house detector module `auto_segment_v7.py` (imported by `30_particle_morphometry.py` and the institutional scripts) is included in `scripts/`. It contains code only; the institutional images it was run on are not distributed.

## The frozen v3.1 detectors

| File | Role | SHA-256 |
|---|---|---|
| `specimen_detector.py` | Specimen-radiograph detector and the particle measurement shared by both detectors | `1f922f0b0adc8475e2aeea17d8e6a0bad6fb912b48868831a297dcaba12eb41e` |
| `mag_detector.py` | Magnification-view detector (index cluster = reader's outline + 1 mm) | `0b70049d089ce120efd6995bc012afbd74acd8bf014be57989faf9b0cc79d2b5` |
| `05_run_mag.py` | Runs the magnification detector on 36 lesions | `2ac8bc259d5cb788eddf7dc328431ed68919e414d1b654ffaeaf3ed20d12747d` |
| `01_run_specimen.py` | Runs the specimen detector on 36 lesions | frozen `477a4aa36bd61f5c68655bb17a36ed581747ec0a31798739fb210fa9b1373e0c`; published copy `ce7cfcf77e509223363cb5310fdd36a5ca675d65dee6127f5b6a0c1cd9d9429a` |

Check the published files with `cd scripts/v3_reextract && shasum -a 256 -c FROZEN_SHA256.txt`. Three of the four files are byte-identical to the frozen versions. `01_run_specimen.py` differs from its frozen version only in the redaction above: line 34 (the image path for `case01_R`, now read from `CASE01_R_SPECIMEN`) and the description of that image in lines 11–12 of the docstring. Restoring the local path and those two lines reproduces the frozen checksum; the frozen original is kept with the institutional data.

The frozen outputs (36 lesions; 617 specimen particles and 1,855 magnification-view particles) and the blinded visual-acceptance documents are not distributed. Their checksums are listed in `FROZEN_SHA256.txt` and in the freeze records `FREEZE_specimen_v3.1.md` and `FREEZE_mag_v3.1.md` (in Japanese, as written at freezing; they also give the frozen parameters and the acceptance ratings). `03_core_width_check.py` measures the width of the biopsy cores per system for the pixel calibration (Supplementary S9c).

## The institutional analysis (v3)

These steps need the institutional images and tables and cannot be run from this repository alone. They are listed so that the order and the data flow can be followed.

| Step | Script | Does |
|---|---|---|
| 1 | `v3_reextract/01_run_specimen.py`, `05_run_mag.py` | Detection and measurement → frozen particle files |
| 2 | `v3_reanalysis/01_build.py` | Checks the frozen checksums (stops on any mismatch); builds the particle and lesion tables and the analysis master for each configuration |
| 3 | `v3_reanalysis/02_run.py` | Runs the unchanged scripts 35, 38, 46, 50 and 71 on each configuration |
| 4 | `v3_reanalysis/03_s9f.py` | Reader-marked regions (Supplementary S9b; uses 66 and 67) |
| 5 | `v3_reanalysis/05_compare.py` | Compares the earlier and the v3.1 results |
| 6 | `v3_manuscript/00_setup.py` | Collects the result files of the main analysis; S4 acquisition parameters (54); S9d sensitivity table |
| 7 | `v3_manuscript/42_figures.py`, `49_build_tables.py`, `55_build_supplementary.py`, `44_*`, `43_*` | Figures, tables, supplement, documents |

- `v3_reanalysis/common.py` loads the scripts in `scripts/` as modules without editing them and redirects only their input and output folder, so the earlier particles reproduce the earlier results exactly and the v3.1 results differ only through their input. The analysis rules were fixed before the analyses were run (`v3_reanalysis/DECISIONS.md`, in Japanese): main analysis at detector-plane millimetres, at least 5 particles per lesion, no size floor; sensitivity analyses with object-plane calibration, at least 3 particles, and a specimen size floor of 0.195 mm (Supplementary S9d).
- `02_run.py --s11` (or `--only-s11`) runs an exploratory analysis that was removed from the manuscript; its script is not included.
- Differences from the working copies, apart from the redactions listed above: in `common.py` the folder of the earlier scripts (`V2`) is `scripts/` itself (in the working tree it is a separate folder).
- The v3.1 run scripts expect the private working tree: images in `ROI_annotation/case*/` two levels above `scripts/`, with `auto_segment_v7.py` in the same folder.

## Reproducing the CBIS-DDSM results

Environment used for the manuscript: Python 3.9.6, numpy 2.0.2, scipy 1.13.1, scikit-image 0.24.0, pydicom 2.4.4, nibabel 5.3.3, matplotlib 3.9.4, pandas 2.3.3, openpyxl 3.1.5, Pillow 11.3.0.

### From the released derived data (no image download needed)

```bash
cp results/*.csv scripts/
cd scripts
python3 52_cbis_collapse_views.py          # views -> lesions
python3 41_cbis_descriptor_semantics.py    # descriptor separation (Table 3, Figure 4a-b)
python3 51_descriptor_multivariable_v2.py  # multivariable models (Table 4, Figure 4d)
python3 53_particle_count_confound.py      # Supplementary S6
python3 64_robustness_analysis.py          # Supplementary S10
python3 48_cbis_reliability.py             # superseded reliability table
```

Outputs are written next to the scripts (except `48_*`, which writes to `results/`). Before release of version 1.1.0, these six scripts were run from a clean copy of this repository and all 13 output files were byte-identical to the files in `results/`.

### From the images

1. Download the calcification subset of CBIS-DDSM (`Calc-*` series and the two calcification case-description CSVs; the mass subset is not needed) from The Cancer Imaging Archive.
2. `37_cbis_particle_morphometry.py` looks for the archive at `TCIA/` four directory levels above `scripts/` (constant `TCIA`, line 35); edit that line to point to your copy. It expects `TCIA/calc_case_description_{train,test}_set.csv` and `TCIA/DICOM/manifest-*/CBIS-DDSM/Calc-*`.
3. Run `37_*` (lesion-level features), `45_*` (particle export), then the sequence above. `60_*` repeats detection at the lower gate for `64_*`.

`37_*` imports the frozen measurement module `30_particle_morphometry.py`, which in turn imports `load_dicom` from `auto_segment_v7.py` in the same folder.

## Licence

- Code: MIT License (`LICENSE.txt`). Copyright (c) 2026 Atsushi Fushimi, Takashi Kazama, Eriko Taguchi, Azusa Fuke, Makiko Kamio and Hiroko Nogi.
- Derived data in `results/`: CC BY 4.0. They are derived from CBIS-DDSM, which is distributed by TCIA under CC BY 3.0; reuse must also cite the dataset:
  Sawyer-Lee R, Gimenez F, Hoogi A, Rubin D (2016) Curated Breast Imaging Subset of Digital Database for Screening Mammography (CBIS-DDSM) [Data set]. The Cancer Imaging Archive. https://doi.org/10.7937/K9/TCIA.2016.7O02S9CY
  and Lee RS, Gimenez F, Hoogi A, Miyake KK, Gorovoy M, Rubin DL (2017) A curated mammography data set for use in computer-aided detection and diagnosis research. Sci Data 4:170177. https://doi.org/10.1038/sdata.2017.177

## Zenodo metadata

The same metadata are in `.zenodo.json`, which Zenodo reads when a GitHub release is archived.

| Field | Value |
|---|---|
| Upload type | Software (alternatively: Dataset) |
| Title | What do BI-RADS calcification descriptors measure? Analysis code and CBIS-DDSM derived data |
| Creators | Fushimi, Atsushi; Kazama, Takashi; Taguchi, Eriko; Fuke, Azusa; Kamio, Makiko; Nogi, Hiroko |
| Affiliation (all) | Division of Breast and Endocrine Surgery, Department of Surgery, The Jikei University School of Medicine, Tokyo, Japan |
| ORCID | Fushimi: 0000-0003-1328-8835 |
| Description | Particle-level measurement code for mammographic microcalcifications, the frozen v3.1 detectors for the institutional magnification views and specimen radiographs, and all derived data needed to reproduce the CBIS-DDSM analyses of the manuscript. Institutional data are not included. |
| Version | 1.1.0 (1.0.0: 10.5281/zenodo.23443636) |
| Licence | MIT (code); CC BY 4.0 (derived data) — see above |
| Keywords | Breast; Calcinosis; Carcinoma, intraductal, noninfiltrating; Mammography; Observer variation; BI-RADS; CBIS-DDSM; reliability |
| Related identifiers | isSupplementTo: manuscript DOI (after acceptance); isDerivedFrom: 10.7937/K9/TCIA.2016.7O02S9CY; references: 10.1038/sdata.2017.177 |
| Funding | JSPS KAKENHI Grant Number 23K15440 |
| Access | Open |

## Citation

Please cite the article (details to be added on publication), this repository (`CITATION.cff`; https://doi.org/10.5281/zenodo.23443635) and the CBIS-DDSM dataset above.
