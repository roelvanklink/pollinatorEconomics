# Paths for the pollinator trend analysis. Every script sources this first.
# Run scripts from the repository root: the RStudio project does this, or `Rscript "Scripts/<script>.R"` from there.
#
#   repo     this repository: code, exported CSVs (model_outputs/), figures (graphs/), manuscript text
#   data     input data (completeDataPollinators.RDS), in Dropbox
#   work     Dropbox working folder holding the fitted models (work/model_outputs, ~1.8 GB, not in git)
#            and the development figures (work/figures)
# Override data or work with the environment variables POLL_DATA and POLL_WORK (e.g. on another machine).

if (!file.exists("R/00_paths.R")) stop("Run from the repository root (pollinatorEconomics/), not from ", getwd())
paths <- list(repo = normalizePath(".", winslash = "/"),
              data = Sys.getenv("POLL_DATA", "C:/Dropbox/Insect Biomass Trends/csvs"),
              work = Sys.getenv("POLL_WORK", "C:/Dropbox/work/2017 iDiv/2018 insect biomass/Pollinator trends"))
paths$fits            <- file.path(paths$work, "model_outputs")     # fitted models, posterior draws, logs
paths$exports         <- file.path(paths$repo, "model_outputs")     # CSVs for the collaborators (tracked)
paths$graphs          <- file.path(paths$repo, "graphs")            # figures (tracked)
paths$groupings       <- file.path(paths$repo, "Scripts", "dataset_groupings.csv")
# July 2024 build (47 datasets): the data behind everything sent to the collaborators up to 2026-12-04.
paths$pollinator_data_2024 <- file.path(paths$data, "completeDataPollinators.RDS")
# 48 datasets: the 2024 build with the Uganda butterflies split into Valtonen 2013 (1394) and the
# Korkiatupa 2023 resurvey (1576). Made by R/01_add_uganda_valtonen.R.
paths$pollinator_data_20261204 <- file.path(paths$data, "completeDataPollinators 20261204.RDS")
# Current data (48 datasets): as 20261204, with Apis mellifera removed from the bees of Pakistan (1571) and
# Georgia (1565). Made by R/02_exclude_apis_mellifera.R. All model scripts read this.
paths$pollinator_data <- file.path(paths$data, "completeDataPollinators 20261216.RDS")
for (p in c("data", "work", "fits")) if (!dir.exists(paths[[p]])) stop("folder not found: ", paths[[p]], " (set POLL_DATA / POLL_WORK)")
