# Remove managed honeybees (Apis mellifera) from the bee counts (decision 2026-12-16: exclude A. mellifera wherever
# the data allow it). Native Apis species (A. cerana, dorsata, florea in Pakistan) stay in as wild bees.
#
# Only two datasets have A. mellifera in their bee counts (checked 2026-12-04 and 2026-12-16; see TODO.md):
#
#   1571 Pakistan pollinators  Khan et al. 2022, Agric. Ecosyst. Environ. 339: 108138, Table 3. One plot (Pothwar), all
#                              orchards pooled, raw counts per year. A. mellifera is about 19% of the bees. It is
#                              subtracted exactly.
#   1565 Georgia US Bees       Ulyshen & Horn 2023, Curr. Biol., supplement mmc2.xlsx. Our values are per site and
#                              year, standardised to 70 bowls and rounded (sheet A). A. mellifera is given only pooled
#                              over the 3 sites (sheet B: 1 in 2007, 2 in 2019, out of 607 and 476 bees). So each site's
#                              total is multiplied by (1 - A. mellifera / bee total) for that year, and rounded again.
#
# Cardoso (1560), Martins (1561) and Michigan (1564) already leave A. mellifera out; the other bee datasets have none.
#
# Only Number and NumberRounded change. The indices and row order stay the same.
#
# Input:  paths$pollinator_data_20261204 (completeDataPollinators 20261204.RDS, made by R/01_add_uganda_valtonen.R)
#         data/apis_mellifera_counts.csv  (A. mellifera and total bees per dataset and year, from the sources above)
# Output: paths$pollinator_data          (completeDataPollinators 20261216.RDS)
# Run:    Rscript --no-init-file "R/02_exclude_apis_mellifera.R"

source("R/00_paths.R")
d <- readRDS(paths$pollinator_data_20261204)
m <- read.csv("data/apis_mellifera_counts.csv")
stopifnot(length(unique(d$Datasource_ID)) == 48, setequal(unique(m$Datasource_ID), c(1565, 1571)),
          !anyDuplicated(m[, c("Datasource_ID", "year")]))

bees <- function(id) which(d$Datasource_ID == id & d$pollinatorGroup == "Bees" & !is.na(d$Number))

# Pakistan: one plot, raw counts. Our totals must equal the Table 3 bee totals before subtracting.
i <- bees(1571)
mp <- m[m$Datasource_ID == 1571, ]
k <- match(d$Year[i], mp$year)
stopifnot(length(i) == 13, !anyNA(k), all(d$Number[i] == mp$bees_raw_total[k]))
d$Number[i] <- d$Number[i] - mp$apis_mellifera[k]
d$NumberRounded[i] <- round(d$Number[i])

# Georgia: per site, standardised; scale by the pooled share of A. mellifera in that year.
i <- bees(1565)
mg <- m[m$Datasource_ID == 1565, ]
k <- match(d$Year[i], mg$year)
stopifnot(length(i) == 15, !anyNA(k))
d$Number[i] <- round(d$Number[i] * (1 - mg$apis_mellifera[k] / mg$bees_raw_total[k]))
d$NumberRounded[i] <- d$Number[i]

# checks: nothing else changed
old <- readRDS(paths$pollinator_data_20261204)
chg <- c(bees(1571), bees(1565))
stopifnot(nrow(d) == nrow(old), identical(d[-chg, ], old[-chg, ]),
          identical(d[, setdiff(names(d), c("Number", "NumberRounded"))],
                    old[, setdiff(names(old), c("Number", "NumberRounded"))]),
          all(d$Number[chg] <= old$Number[chg]))

saveRDS(d, paths$pollinator_data)
cat("written:", paths$pollinator_data, "\n")
print(data.frame(Datasource_ID = d$Datasource_ID[chg], Plot = d$Plot_name[chg], Year = d$Year[chg],
                 before = old$NumberRounded[chg], after = d$NumberRounded[chg]), row.names = FALSE)
