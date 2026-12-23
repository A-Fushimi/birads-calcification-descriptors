# Superseded scripts (versions 1.0.0 and 1.1.0 of this repository)

These scripts were part of version 1.0.0 or, in `v3_manuscript_build/`, version 1.1.0. They are **not used for any result in the current manuscript** and are kept unchanged so that the earlier analysis can still be read. Nothing here was deleted; the files were only moved.

In the current manuscript the institutional magnification views and specimen radiographs are measured with the frozen v3.1 detectors in `../v3_reextract/` (Supplementary S1 and S9). The full-field mammograms and the CBIS-DDSM analysis are unchanged and still use the scripts in `../`.

| Folder | Scripts | Why superseded |
|---|---|---|
| `v2_detector/` | 56, 57, 58, 59, 62, 63, 68, 69, 72 | Development, comparison and audit of the earlier detectors for the institutional images (v7 shape-gate removal, reference detector Ref-1, scoring against reader marks, specimen-container correction, lesion-table rebuild). Replaced by the v3.1 detectors and by `../v3_reanalysis/01_build.py` (lesion table). |
| `v2_analyses/` | 31, 33, 39, 40 | Earlier analyses of the institutional particles from the earlier detectors (genotype screen, positive control, attenuation-corrected ceiling, reliability versus particles per lesion). Not reported in the current manuscript. |
| `v2_manuscript_build/` | 42, 43, 44, 49, 55 | Figure, table, supplement and document builders for the earlier manuscript. Replaced by the versions in `../v4_manuscript/`. |
| `v3_manuscript_build/` | 42, 43, 44, 49, 55 | The same builders for the manuscript of version 1.1.0. Replaced by the versions in `../v4_manuscript/`. |

All of them read institutional inputs that are not distributed. Several import `30_particle_morphometry.py`, `50_reliability_harmonised.py`, `57_*`, `58_*` or `67_specimen_dish_fix.py` from their own folder, so to run one, copy it (and any superseded script it imports) back into `scripts/`.
