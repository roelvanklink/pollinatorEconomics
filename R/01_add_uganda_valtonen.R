# Split the Uganda butterflies into the two datasets they are, as in insectChange2.0:
#
#   1394 "Uganda butterflies"   Valtonen et al. 2013, Ecosphere 4(3): 36. 22 banana-baited traps in closed-canopy forest
#                               at the Makerere University Biological Field Station, Kibale NP; monthly, May 2000 - Dec 2011.
#                               In InsectChange up to 2023 (plot 3), but dropped from the 2024 pollinator build, where
#                               the resurvey took over its ID.
#   1576 "Uganda butterflies 2" Korkiatupa et al. 2023, Ecosphere 14: e4514 (Zenodo 7788027). Resurvey of a restoration
#                               area, 2011-12 and 2020-21; the 10 primary-forest sites are used. ID as in the
#                               InsectChange 1.1 sheet (user, 2026-11-02).
#
# Valtonen's values are readings of Fig. 1E in individuals per trap and day (data/valtonen_2013_fig1E.csv, copied from
# insectChange2.0 data/wrangled_data/Valtonen_2013/Valtonen_2013_raw.csv, commit e3f5659). No raw counts exist. They are
# converted to approximate counts per four-week study period: rate x 88 trap-days (22 traps x 4 days), rounded. The
# nominal effort ignores missed trap-days (about a quarter, Valtonen et al. 2013), which only rescales the series.
#
# The indices are appended on the scale of the existing data (cYear = Year - 2002, iYear = Year - 1954, new Loc_ID and
# Period_4INLA codes) so that nothing changes for the other 46 datasets. Recomputing them with the build's addIndicies()
# would shift the codes of every dataset.
#
# Input:  paths$pollinator_data_2024 (completeDataPollinators.RDS, July 2024; not modified)
# Output: paths$pollinator_data_20261204 (completeDataPollinators 20261204.RDS)
# Run:    Rscript --no-init-file "R/01_add_uganda_valtonen.R"

source("R/00_paths.R")
d <- readRDS(paths$pollinator_data_2024)
stopifnot(length(unique(d$Datasource_ID)) == 47, !1576 %in% d$Datasource_ID,
          all(d$Plot_name[d$Datasource_ID == 1394] %in% sprintf("MIF%s", c("2-004", "2-005", "2-017", "2-018", "2-020",
                                                                            "3-001", "3-002", "3-003", "3-005", "3-019"))),
          !3 %in% d$Plot_ID)
ref_median <- 2002; ref_min <- 1955
stopifnot(all(d$cYear == d$Year - ref_median), all(d$iYear == d$Year - ref_min + 1))

# factors to character, so new levels can be added; turned back into factors at the end
fac <- names(d)[vapply(d, is.factor, logical(1))]
for (v in fac) d[[v]] <- as.character(d[[v]])

# 1. the resurvey becomes 1576
r <- d$Datasource_ID == 1394
d$Datasource_ID[r] <- 1576L
d$Datasource_name[r] <- "Uganda butterflies 2"
d$DataSource[r] <- "Korkiatupa_2023_Ecosphere"
d$Datasource2[r] <- 1576; d$Datasource3[r] <- 1576
id_cols <- grep("^Datasource(Loc|LocPlot)?_4INLA(slope)?$", names(d), value = TRUE)
for (v in id_cols) d[[v]][r] <- sub("^1394", "1576", d[[v]][r])

# 2. Valtonen 2013 as 1394
v <- read.csv("data/valtonen_2013_fig1E.csv")
stopifnot(nrow(v) == 140, all(v$sample_effort == 88), !anyDuplicated(v[, c("year", "month")]))
new <- d[rep(which(r)[1], nrow(v)), ]
loc <- max(d$Loc_ID) + 1
per <- max(d$Period_4INLA, na.rm = TRUE) + seq_len(12)
new <- within(new, {
  Datasource_ID <- 1394L; Datasource_name <- "Uganda butterflies"; DataSource <- "Valtonen_2013_Ecosphere"
  Datasource2 <- 1394; Datasource3 <- 1394
  Plot_ID <- 3L; Plot_name <- "Makerere University Field Station"; Location <- "Makerere University Field Station"
  Details_plots <- "closed canopy forest"; Experimental_Treatment <- ""; Details_expt_trt <- ""
  Latitude <- 0.5649; Longitude <- 30.3612; Source_geogr_data <- "InsectChange 1.1 sheet (Molleman et al. 2006)"
  Quality_note <- "graph"; source <- "Fig. 1E, individuals per trap and day x 88 trap-days"
  Year <- v$year; Period <- month.name[v$month]
  Number <- v$value * 88; NumberRounded <- round(Number)
  Sample_ID <- NA_integer_
  Loc_ID <- loc
  cYear <- Year - ref_median; iYear <- Year - ref_min + 1; rYear <- iYear; rYear2 <- iYear
  Period_4INLA <- per[v$month]
})
new$Datasource_4INLA <- new$Datasource_4INLAslope <- "1394"
new$DatasourceLoc_4INLA <- new$DatasourceLoc_4INLAslope <- paste0("1394:", loc)
new$DatasourceLocPlot_4INLA <- new$DatasourceLocPlot_4INLAslope <- paste0("1394:", loc, ":3")
d <- rbind(d, new)
for (v in fac) d[[v]] <- factor(d[[v]])
rownames(d) <- NULL

# checks
stopifnot(length(unique(d$Datasource_ID)) == 48,
          sum(!is.na(d$NumberRounded[d$Datasource_ID == 1394])) == 140,
          sum(!is.na(d$NumberRounded[d$Datasource_ID == 1576])) == 20,
          nlevels(d$Datasource_4INLA) == 48)
old <- readRDS(paths$pollinator_data_2024)
keep <- old$Datasource_ID != 1394
same <- d[d$Datasource_ID != 1394 & d$Datasource_ID != 1576, ]
stopifnot(nrow(same) == sum(keep),
          identical(same$NumberRounded, old$NumberRounded[keep]), identical(same$cYear, old$cYear[keep]),
          identical(as.character(same$DatasourceLocPlot_4INLA), as.character(old$DatasourceLocPlot_4INLA[keep])),
          identical(same$Period_4INLA, old$Period_4INLA[keep]))

saveRDS(d, paths$pollinator_data_20261204)
cat("written:", paths$pollinator_data_20261204, "\n", nrow(d), "rows,", length(unique(d$Datasource_ID)), "datasets\n")
print(aggregate(NumberRounded ~ Year, d[d$Datasource_ID == 1394, ], sum))
