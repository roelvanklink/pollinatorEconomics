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
paths$pollinator_data <- file.path(paths$data, "completeDataPollinators.RDS")
for (p in c("data", "work", "fits")) if (!dir.exists(paths[[p]])) stop("folder not found: ", paths[[p]], " (set POLL_DATA / POLL_WORK)")
