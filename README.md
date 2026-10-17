# What do BI-RADS calcification descriptors measure? — analysis code and CBIS-DDSM derived data

Code and public-archive derived data for the manuscript

> Fushimi A, Kazama T, Taguchi E, Fuke A, Kamio M, Nogi H. *What Do BI-RADS Calcification Descriptors Measure? A Particle-Level Analysis of Mammographic Microcalcification.* Manuscript for *European Radiology* (Original Article).

<!-- DOI badge: add after the Zenodo DOI is minted -->

## Contents

```
scripts/   analysis code, numbered in execution order (30–72), and the detector module auto_segment_v7.py (44 files)
results/   derived data and results computed from the public CBIS-DDSM archive only (19 files)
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

The institutional mammograms (36 lesions × 3 acquisitions), the lesion-level clinical, pathological and genomic table, the institutional particle-level measurements, the DICOM acquisition parameters and every result computed from the institutional cohort are **not** distributed. They derive from 36 patients at a single centre and, even pseudonymised, carry a residual re-identification risk that the ethics approval and the opt-out consent procedure do not cover. They are available from the corresponding author on reasonable request, subject to a data-sharing agreement and approval by the institutional ethics committee.

Consequences for the code:

- Per-lesion genotype labels were removed from `31_*`, `32_*` and `36_*`; these scripts read them from a local non-public file (`AKT1_CASES_FILE` or `private/akt1_e17k_cases.txt`).
- The in-house detector module `auto_segment_v7.py` (imported by `30_particle_morphometry.py` and the institutional scripts) is included in `scripts/`. It contains code only; the institutional images it was run on are not distributed.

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

Outputs are written next to the scripts (except `48_*`, which writes to `results/`). Before release, these six scripts were run from a clean copy of this repository and all 13 output files were byte-identical to the files in `results/`.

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
| Description | Particle-level measurement code for mammographic microcalcifications and all derived data needed to reproduce the CBIS-DDSM analyses of the manuscript. Institutional data are not included. |
| Version | 1.0.0 |
| Licence | MIT (code); CC BY 4.0 (derived data) — see above |
| Keywords | Breast; Calcinosis; Carcinoma, intraductal, noninfiltrating; Mammography; Observer variation; BI-RADS; CBIS-DDSM; reliability |
| Related identifiers | isSupplementTo: manuscript DOI (after acceptance); isDerivedFrom: 10.7937/K9/TCIA.2016.7O02S9CY; references: 10.1038/sdata.2017.177 |
| Funding | JSPS KAKENHI Grant Number 23K15440 |
| Access | Open |

## Citation

Please cite the article (details to be added on publication) and the CBIS-DDSM dataset above.
