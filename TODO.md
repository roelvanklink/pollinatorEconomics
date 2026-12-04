# TODO

The analysis TODOs (weighting, Pakistan and *Apis*, Tweedie, groupings) are in the Dropbox working folder:
`C:\Dropbox\work\2017 iDiv\2018 insect biomass\Pollinator trends\TODO.md`.

## Restructure the pollinator projects (added 2026-12-04)

**Current state.** The work is spread over several places, and only part of it is under git:

| Place | Holds | Under git |
|---|---|---|
| This repo (`pollinatorEconomics`) | Old global model scripts (2024). Since 2026-12-04 also copies of the current scripts (`Scripts/`) and the export sent to the collaborators (`model_outputs/`) | Yes, partly; much of it untracked |
| Dropbox `work/2017 iDiv/2018 insect biomass/Pollinator trends` | The working copies of all current scripts, the fitted models (`model_outputs/*.rds`) and figures | No |
| Dropbox `Insect Biomass Trends/csvs` | Input data, including `completeDataPollinators.RDS` | No |
| Dropbox `insect-richness-trends` | The script that builds the data (`R/load and check data 20240607.R`) | Yes |
| Dropbox `Insect Biomass Trends/2023 pollinator economics` | Manuscript drafts, methods, literature | No |
| `Insect-diversity-trends-reanalysis-2026`, `insectChange2.0` | Related projects on newer data | Yes |

**Problem.** Since 2026-12-04 the scripts in `Scripts/` are *copies*. The Dropbox versions are still the ones being run and edited, so the two can drift apart. Until this is restructured, re-copy the scripts after every change, or edit only one side.

**To decide and do:**
- [ ] Make this repo the single working copy of the analysis code, and stop editing the scripts in Dropbox.
  - Replace the hard-coded `setwd()` and Dropbox paths with one config of paths (data, fitted models, outputs).
- [ ] Decide where data and fitted models live. They are too big for git (11–13 MB per fit) but must stay reproducible.
  - Options: Dropbox paths through the config, plus `.gitignore` for `*.rds`; or a data release / archive.
- [ ] Freeze the data for the pollinator paper: a dated copy of `completeDataPollinators.RDS` with its build script.
  - Extract the build into `R/01_build_data.R` (see the Dropbox TODO).
  - Decouple it from the insectChange2.0 reconstruction, which will be published later.
- [ ] Sort the old (2024–25) scripts and outputs: keep, archive or delete (`inla pollinator global model.R`, `weighting try out.R`, `FIXED HR.R`, the old `model_outputs`).
- [ ] Record which outputs went to the collaborators, and when, from which commit (an `outputs/` log or a README section).
- [ ] Decide how this relates to the reanalysis and insectChange2.0 repos: shared functions (groupings, indices, model code) in one place, or copies.
