# Dataset groupings for sensitivity analyses (Datasource2, Datasource3) and their INLA indices.
# The groupings live in dataset_groupings.csv, keyed by Datasource_ID; datasets not listed keep their own ID.
#   Datasource2: datasets from the same source or region merged (Swengel, UK butterflies, Czech moths,
#                Hungary moths, UK + Wales moths, Brazil bees)
#   Datasource3: as Datasource2, plus Ohio + Illinois into US butterflies, ECN butterflies into UK butterflies,
#                ECN moths into UK moths
# Gaume commented that the Swengel datasets, and likewise the British butterflies, should count as one dataset.
# Call this in each analysis, after loading the data and before fitting.

add_dataset_groupings <- function(d, file = "C:/Dropbox/work/2017 iDiv/2018 insect biomass/Pollinator trends/dataset_groupings.csv") {
  g <- read.csv(file)
  stopifnot(!anyDuplicated(g$Datasource_ID))
  missing <- setdiff(g$Datasource_ID, d$Datasource_ID)
  if (length(missing)) message("Groupings listed for Datasource_IDs not in these data: ", paste(missing, collapse = ", "))
  i <- match(d$Datasource_ID, g$Datasource_ID)
  for (v in c("Datasource2", "Datasource3")) {
    d[[v]] <- ifelse(is.na(i), d$Datasource_ID, g[[v]][i])
    # same index structure as Datasource_ID: dataset, location in dataset, plot in location; slope copies
    d[[paste0(v, "_4INLA")]]        <- factor(d[[v]])
    d[[paste0(v, "Loc_4INLA")]]     <- interaction(d[[v]], d$Loc_ID, sep = ":", drop = TRUE)
    d[[paste0(v, "LocPlot_4INLA")]] <- interaction(d[[v]], d$Loc_ID, d$Plot_ID, sep = ":", drop = TRUE)
    d[[paste0(v, "_4INLAslope")]]        <- d[[paste0(v, "_4INLA")]]
    d[[paste0(v, "Loc_4INLAslope")]]     <- d[[paste0(v, "Loc_4INLA")]]
    d[[paste0(v, "LocPlot_4INLAslope")]] <- d[[paste0(v, "LocPlot_4INLA")]]
  }
  d
}
