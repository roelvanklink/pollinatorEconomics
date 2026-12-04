# pollinatorEconomics

Trends in wild pollinator abundance (bees, butterflies, hoverflies, moths), per world region and pollinator group,
and a weighted pollination service index. The outputs feed a global computable general equilibrium (CGE) model of how
pollinator decline affects the world economy, run by our collaborators. The data are a subset of InsectChange:
the InsectChange database up to 2023 (version 5.3) plus datasets added for this study in 2024 (`data/dataset_provenance.csv`).

## Layout

| Folder | Contents |
|---|---|
| `R/00_paths.R` | All paths (data, fitted models, outputs). Every script sources it. |
| `R/01_add_uganda_valtonen.R` | Makes the current data (48 datasets) from the July 2024 build: splits the Uganda butterflies into Valtonen 2013 (1394) and the Korkiatupa 2023 resurvey (1576) |
| `data/` | Dataset provenance table; the Valtonen 2013 Fig. 1E readings |
| `Scripts/` | Current analysis: `taxon continent model 4c.R`, `taxon global model 4c.R`, the two export scripts, `taxon continent figure.R`, `weighting options.R`, `dataset groupings.R` with `dataset_groupings.csv` |
| `Scripts/development/` | How the model was chosen: random-slope checks (steps 1–4), simulation (step 5), year-noise comparison (step 6), continent models, Tweedie |
| `Scripts/archive_2024/` | The 2024–25 global and weighted models (`inla-pollinator-global-model FIXED HR.R` produced the January 2025 numbers) |
| `model_outputs/` | CSVs sent to the collaborators |
| `graphs/` | Figures |
| `manuscript/` | Methods text |

Fitted models are too large for git (~1.8 GB). They live in the Dropbox working folder
`C:/Dropbox/work/2017 iDiv/2018 insect biomass/Pollinator trends/model_outputs` (`paths$fits`). The input data are in
`C:/Dropbox/Insect Biomass Trends/csvs`. On another machine, set the environment variables `POLL_WORK` and `POLL_DATA`.

## Running

Run from the repository root, with the system R library (INLA), for example:

```
Rscript --no-init-file "Scripts/taxon continent model 4c.R" fit mincell=2 stz2   # ~5 min
Rscript --no-init-file "Scripts/taxon continent model 4c.R" mincell=2 stz2       # summaries and posterior draws
Rscript --no-init-file "Scripts/taxon global model 4c.R" fit
Rscript --no-init-file "Scripts/taxon global model 4c.R"
Rscript --no-init-file "Scripts/export weighted estimates.R"
Rscript --no-init-file "Scripts/taxon continent figure.R"
```

The export scripts check the model objects (terms, constraints, data coverage, convergence, and that the draws belong
to the model) before writing anything.

## Sent to collaborators

| Date | Files (`model_outputs/`) | Models | Commit |
|---|---|---|---|
| 2024-08-06 | `final model estimates 20240806.csv` (whether this went out is unconfirmed) | 2024 global and continent models | before git |
| 2025-01-21 | `final model estimates negBino 20250121.csv`. The economists' EAAE draft uses its *weighted* rows. | `Scripts/archive_2024/inla-pollinator-global-model FIXED HR.R` | before git |
| 2026-12-04 | `final model estimates unweighted 4c 20261204.csv` | 4c: global (step 6) and continents, no group terms | 97bef74 |
| 2026-12-04 | `final model estimates weighted 20261204.csv`, `group trends per region 20261204.csv`, `group trends per region posterior draws 20261204.csv`, figure `graphs/taxon_continent_trends_service_index_v2.png` | taxon continent model `mincell=2 stz2` and taxon global model; main weighting "effectiveness", alternative "effectiveness x visitation" | 7ff450b, 4636efb |

Open questions and next steps: see `TODO.md`.
