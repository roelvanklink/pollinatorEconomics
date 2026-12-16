# TODO

Single TODO for the pollinator trend analysis. It merges the former Dropbox `Pollinator trends/TODO.md` on 2026-12-04.
Script paths below that predate the restructuring refer to the old Dropbox folder: the scripts are now in `Scripts/`,
`Scripts/development/` and `Scripts/archive_2024/`.

## Restructuring (started 2026-12-04)

**Layout now:**
- `R/00_paths.R`: one config for all paths. Run scripts from the repo root.
- `Scripts/`: current analysis (taxon models, exports, figure, groupings).
- `Scripts/development/`: model-selection history (steps 1–6, simulation, continent models, Tweedie).
- `Scripts/archive_2024/`: the 2024–25 global and weighted models (`FIXED HR.R` produced the January 2025 numbers).
- `model_outputs/`: the CSVs sent to the collaborators (tracked).
- `graphs/`: figures. `manuscript/`: text.
- Fitted models (`*.rds`, ~1.8 GB) stay in Dropbox: `Pollinator trends/model_outputs`, as `paths$fits`; they are git-ignored.

- [x] Make this repo the single working copy. The Dropbox script copies moved to `Pollinator trends/_scripts_moved_to_repo/`.
- [x] Decide where data and fitted models live: in Dropbox, through `R/00_paths.R` (override with `POLL_DATA` / `POLL_WORK`).
- [x] Sort the old (2024–25) scripts: tracked in `Scripts/archive_2024/`.
- [x] Verified: the exports and the figure, run from the repo, reproduce the committed files byte for byte.
- [ ] Freeze the data for the pollinator paper: a dated copy of `completeDataPollinators.RDS` plus its build script.
  - Extract the build into `R/01_build_data.R` (see "Data build" below).
  - Decouple it from the insectChange2.0 reconstruction, which will be published later.
  - **Provenance settled (2026-12-04):** see `data/dataset_provenance.csv`.
    - **Base:** the build script reads database 6.0. Database 6.0 is version 5.3 (Aug 2023) plus the 2024 additions: comparing `Data 5.3` with `Data 6.0`, the only changes in pollinator datasets are those additions and 1 row of NL light trap.
    - **34 datasets** come from InsectChange up to 2023, unchanged apart from 1394 (see below).
      - 22 datasets come from separate files, all dated 2023-08 or earlier except the 2024 additions.
      - Not compared row by row with the 2023 database.
    - **12 datasets were added for this study (2024):** 1563–1572, the hoverfly counts of 1409 Germany malaise traps (confirmed by the user), and the Uganda resurvey (Korkiatupa 2023, now 1576).
    - **2 older datasets were changed for this study:**
      - UK hoverflies Owen: bees added (confirmed by the user);
      - Panama bees: updated to 1979–2019 with 2 plots;
    - **Uganda (2026-12-04, user):** the 2024 build had put the Korkiatupa 2023 resurvey under ID 1394 and dropped Valtonen 2013 (plot 3, 2000–2011). They are separate datasets, as in insectChange2.0. `R/01_add_uganda_valtonen.R` restores Valtonen as 1394 (Fig. 1E rates × 88 trap-days, approximate counts) and relabels the resurvey as 1576, giving `completeDataPollinators 20261204.RDS` (48 datasets, now `paths$pollinator_data`; the July 2024 file is `paths$pollinator_data_2024`). Only the global models include Africa, so only they need refitting.
- [x] Record which outputs went to the collaborators, when, and from which commit: README, "Sent to collaborators". Keep it up to date.
- [ ] Decide how this repo relates to the reanalysis and insectChange2.0 repos: shared functions (groupings, indices, model code) in one place, or copies.
- [ ] Development scripts still `setwd()` into the Dropbox working folder and use relative `model_outputs/` paths. That works, but they could use `paths$fits` directly.

## Refit after excluding *A. mellifera* (decided 2026-12-16)

- [x] **Data without *A. mellifera*** (2026-12-16): `R/02_exclude_apis_mellifera.R` writes `completeDataPollinators 20261216.RDS`, now `paths$pollinator_data`. Pakistan (1571): Table 3 counts subtracted (bees 2006: 11616 → 8776). Georgia (1565): pooled share scaled per site; only 2019 changes, by 1 per site. Native *Apis* in Pakistan stay in.
- [x] **Refit** (2026-12-16) on the new data: `step6_model_4c`, `continent_model_4c`, `taxon_global_model_4c` (+ draws), `taxon_continent_model_4c_min2_stz2` (+ draws, CSVs). Previous fits kept with suffix `_data20261204` (48 datasets, with *A. mellifera*); the old `continent_model_4c` (July 2024 data) as `_data2024`. Effect is small: global unweighted −1.58 → −1.58 %/yr; global bees −1.89 → −1.84; Asia (unweighted continent) −1.78 → −1.88. Asia bees has no own deviation (1 dataset, `mincell=2`), so Pakistan's bees move only the dataset slope.

- [x] **Re-exported 2026-12-16** (Uganda split, 48 datasets, without *A. mellifera*): `final model estimates unweighted 4c 20261216.csv`, `final model estimates weighted 20261216.csv`, `group trends per region 20261216.csv` and `... posterior draws 20261216.csv`. Global: unweighted −1.58 %/yr, effectiveness −1.80, effectiveness × visitation −1.95. Not yet sent to the collaborators. Before: The global fits on the current data are already in `paths$fits`; the 47-dataset fits behind the sent numbers are kept as `*_data2024.rds`. Effect: unweighted −1.67 → −1.58 %/yr, effectiveness −1.97 → −1.84, effectiveness × visitation −2.11 → −2.01, butterflies −1.09 → −0.82; regional estimates unchanged. On re-export, change "47 datasets" in `export weighted estimates.R` and `taxon continent figure.R`, and the dataset counts in the methods.

## Outputs for collaborators (done 2026-12-04)

- [x] **Taxon-specific trends:** the group × continent model with `mincell=2 stz2`, plus a global taxon model.
- [x] **Weighted analysis:** a post-hoc service index from joint posterior draws. Main weighting: effectiveness. Alternative: effectiveness × visitation (Page et al. 2021 data).
- [x] **Sent to the collaborators:**
  - the unweighted csv (4c);
  - the weighted csv, the group trends per region and their posterior draws;
  - figure v2 (`figures/taxon_continent_trends_service_index_v2.png`).
  
  All in the pollinatorEconomics repo, `main` at cd2d469.
- [ ] **Awaiting answers from the collaborators:**
  - ~~honeybees~~: decided 2026-12-16, exclude managed *A. mellifera* (data done, refit pending; see above);
  - any crop-specific visitation shares.

- [ ] **Pakistan sensitivity (run 2026-12-04, `exclude=1571`; outputs `*_excl1571*`).** Without Pakistan:
  - the Asia unweighted service index goes from −4.2 to −1.1 and the weighted index from −5.8 to −1.1;
  - the group SD drops from 0.023 to 0.013 and the group × continent SD from 0.025 to 0.011;
  - the global bee trend goes from −4.7 to −2.4.
  
  Checked in the paper: no sign of changes in sampling method or effort (see below). The rule for cells with few data is done (`mincell=2 stz2`).
  - **Source:** Khan et al. 2022, *Agric. Ecosyst. Environ.* 339, doi:10.1016/j.agee.2022.108138 (loquat, Pothwar, 10 orchards, 2006–2018). The data come from Table 3. The reference is missing from `studies 6.0.csv`.
  - **Composition:** our Bees series includes all 4 *Apis* species (83% of individuals), managed *A. mellifera* among them.
    - Trends from the raw counts (NB GLM, %/yr): *Apis* −16.3, *A. mellifera* −19.7, wild non-*Apis* bees −14.3, hoverflies −9.5.
    - So the decline holds for wild bees.
    - The user (2026-12-04): *A. cerana*, *dorsata* and *florea* are native in Pakistan and count as wild. Only managed *A. mellifera* is a candidate for exclusion (19% of bees).
      - Bees without *mellifera*: −15.4 %/yr (vs −16.2 with it).
      - *A. cerana* is also kept in hives in parts of Asia; excluding it as well gives −13.3.
    - Checked 2026-12-04: Pakistan is the only pollinator dataset with *Apis* in the counts.
      - Georgia US bees (Ulyshen & Horn 2023): 3 *A. mellifera* in total, negligible.
      - Brazil bees Martins: honeybees were not counted in the early surveys and aren't in our species matrix.
      - Michigan blueberries (Graham 2021): "wild bees" only.
      - The other 7 bee datasets (taxon lists checked): no *Apis*.
  - **Full text read (2026-12-04; PDF now in `Insect Biomass Trends/Pakistan pollinators`):**
    - **Design:**
      - 10 loquat orchards about 20 km apart; 10 trees per orchard; 18 surveys per bloom (Feb–Mar) every year.
      - Same protocol and **same observers every year**, so no sign of a change in method or effort.
      - Our series is the total over all 10 orchards (Table 3), entered as 1 plot.
      - Per-orchard trends appear only as plots (Fig. S1); 3 orchards (1, 5, 10) declined less.
    - **Causes:** suggested in the discussion, not measured.
      - Listed: deforestation, habitat loss, intensive monocultures "and associated intensive pesticide use", perhaps climate.
      - The rapid decline "is more likely to be driven by a switch in agricultural practice, such as adoption of a new pesticide (e.g. neonicotinoids)". But "detailed records of … pesticide use are not readily available for Pothwar".
      - Netted trees with a small *A. mellifera* colony kept their yield, so the yield loss is attributed to pollination.
    - **Honeybees:** "No commercial hives of *A. mellifera* were placed within 1 km … but wild colonies may have been present."
    - **Not linear:** the decline was steepest in 2006–2009, then slower. A log-linear rate over 2006–2018 (−16 %/yr) overstates the recent rate; that matters for extrapolation.
  - [ ] Add the reference to `studies 6.0.csv` (dataset 1571).

- [ ] **Candidate model: taxon model with `mincell=2 stz2` (2026-12-04)** (`taxon continent model 4c.R`; outputs `*_min2_stz2*`).
  - **Thin-cell fallback:** cells with fewer than 2 datasets (only bees in Asia) get no deviation of their own.
  - **Constraints:** the group × continent deviations sum to zero within each continent and within each group.
  - **Why both are needed:** without the constraints, the removed deviation leaks into the continent slope (`_min2`) or the group slope (`_min2_stz`). Both runs still gave about −9 %/yr for bees in Asia.
  - **Result:** bees in Asia −4.1 [−9.0, +1.1]. Pakistan's deviation now sits in its dataset slope.
  - **Fit:** same as the unconstrained taxon model (ΔLPML −5, SE 8), and both are +104 over plain 4c.
  - **Done:** the figure (v2) and the weighting scheme (effectiveness as main, effectiveness × visitation as alternative). The methods draft is in `pollinatorEconomics/manuscript/methods_trend_estimation.md`.
  - **Still to do:** decide whether the same structure goes into the insectChange2.0 reanalysis.

## Data groupings and model indices (move into the analysis)

`Datasource2` and `Datasource3` are regroupings of datasets for sensitivity checks. Gaume: the Swengel datasets (US butterflies Barrens / Bogs / Grasslands) should count as one dataset, and the same goes for the British butterflies (GPDD 79, GPDD 380, ECN).

- [ ] **Move the grouping definitions and the index building out of the data build** (groupings DONE 2026-12-04; `addIndicies()` itself still to move) (`load and check data 20240607.R`, lines 1091–1147 and the `addIndicies()` function at line 1166) and into the pollinator analysis code. Rebuild them on every analysis run for the chosen grouping (`Datasource_ID`, `Datasource2` or `Datasource3`). Keep the groupings in one table (a csv with dataset → group), not in hard-coded lines.
- [x] **Bug: UK chalk grassland butterflies weren't grouped (fixed 2026-12-04: groupings now come from `dataset_groupings.csv` by ID, via `add_dataset_groupings()` in `dataset groupings.R`, which `FIXED HR.R` now uses).** The grouping code (build script line 1099 and `FIXED HR.R` line 517) matches `'GPDD 380 UK chalk grassland butterflies'`, but the dataset is called `BT380 UK chalk grassland butterflies` (Datasource_ID 380, 10 rows, 1978–1987, 1 plot). It is in the data but stays ungrouped (380) in both Datasource2 and Datasource3, so the UK butterflies group 10001 is missing it. Match on `Datasource_ID` instead of names in the new grouping table.
- [ ] **Fix in `addIndicies()`** (minor) (checked 2026-12-04 against `completeDataPollinators.RDS`):
  - The "cleaning" lines run `droplevels()` on the global `completeDataPollinators`, not on `myData`. That does nothing, and in a fresh R session it fails. Use `interaction(..., drop = TRUE)` instead. (The saved RDS has no unused levels, and the continent scripts call `droplevels(dc)`, so current fits are not affected.)
  - `Period_4INLA` is NA for 7449 rows: every dataset whose `Period` is NA gets no period effect. That's fine for annual data, but empty-string Periods (China migratory insects, Georgia US bees, Germany Randecker Maar, Michigan bees blueberries, Netherlands light trap) do get a period level. Brazil bees Martins mixes the two (3 rows NA). Make this consistent.
  - `cYear` is centred on the median year of whatever data is passed in, so it changes with each subset. `iYear`/`rYear`/`rYear2` count from the global minimum year; slopes should use `cYear`. `rYear`, `rYear2` and `Country_State_4INLA` look unused.
  - `Location` is empty for Illinois butterflies and Uganda butterflies (119 rows), so each becomes a single location. That's fine because locations are nested in datasets.
  - The Ohio and Illinois butterflies grouping (10000 = US butterflies) was moved from `Datasource2` to `Datasource3` after the RDS was saved (see the reproduction check). Confirm which grouping is intended.

## Continent models

- [ ] **Tweedie with per-dataset dispersion:** retry the Tweedie continent model (`continent_model_4c_twa`, script `tweedie vs nbinomial 4c.R`) with a dispersion (phi) estimated for each dataset instead of one shared phi. Questions:
  - Does the Asia estimate (−3.4 %/yr, driven by Pakistan pollinators and Russia hoverflies) hold up?
  - How do runtime and fit compare with 4c, 4b and 4d?

- [ ] **Recheck the 4b/4c/4d LPML comparison (`step6_summary.txt`) without the rows whose CPO failed.** In the taxon-model comparison (2026-12-04), all 4 failed CPOs were 1955 rows of Brazil bees Pereira. Their CPO values (~1e-235) gave +239 of the +343 LPML gain; without that dataset the gain is +104 (SE 16). Step 6 had 5–7 failed CPOs per model, so its dLPML values may be distorted the same way. Recompute without these rows, or run `inla.cpo()` to recompute them.

## Data build (provenance)

- [x] **Script found** that builds `completeDataPollinators.RDS`: `insect-richness-trends/R/load and check data 20240607.R`, lines 1–1251. Committed as a36599b on 2026-12-04.
- [x] **Reproduced** on 2026-12-04: every row with data is identical. Only the Period labels of some NA rows and the Datasource2/3 grouping differ.
- [ ] **Extract into `pollinatorEconomics/R/01_build_data.R`:** don't overwrite `taxa6.0.csv`, fix the paths, and drop the `completeData2021pure` check.

## Won't do

- Step 1 SE is NaN for Spain bumblebees and Brazil bees (Candido Cardoso). Not a bug: these datasets have only 2 data points. (Decided 2026-12-04.)
