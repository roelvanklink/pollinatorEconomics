# Taxon x continent trends with model 4c (2026-12-04)
# Model 4c from "continent models step by step.R" (iid dataset x year, NB with one dispersion per dataset), plus:
#   - random slope per pollinator group                f(Taxon_slope, cYear)
#   - random slope per pollinator group x continent    f(TaxonCont_slope, cYear)
#     (all 16 group x continent cells are levels; cells without data get their posterior from the prior)
#   - random intercept per dataset x group (4 datasets hold 2 groups in the same plots)
# Trend of group g in continent c = continent slope + group slope + group x continent slope.
# Service index per continent = weighted mean of the group trends (log scale), from joint posterior draws.
#   weight = effectiveness x share; shares equal for now (2026-12-04). Effectiveness (Anne): bee 1,
#   butterfly 0.44, hoverfly 0.43, moth 0.3.
# Usage:
#   Rscript --no-init-file "taxon continent model 4c.R" fit     # fit and save the model (~10 min)
#   Rscript --no-init-file "taxon continent model 4c.R"         # summaries from the saved fit
#   Add exclude=<Datasource_ID>[,<ID>...] to either call for a sensitivity run without those datasets;
#   outputs get the suffix _excl<IDs>, e.g. exclude=1571 (Pakistan pollinators) -> taxon_continent_4c_trends_excl1571.csv

setwd("C:/Dropbox/work/2017 iDiv/2018 insect biomass/Pollinator trends")
suppressMessages(library(INLA))
d <- readRDS("C:/Dropbox/Insect Biomass Trends/csvs/completeDataPollinators.RDS")
args    <- commandArgs(trailingOnly = TRUE)
excl    <- sub("^exclude=", "", grep("^exclude=", args, value = TRUE))
excl    <- if (length(excl)) as.integer(strsplit(excl, ",")[[1]]) else integer(0)
tag     <- if (length(excl)) paste0("_excl", paste(excl, collapse = "_")) else ""
out     <- function(stem, ext) paste0("model_outputs/taxon_continent_", stem, tag, ext)
f_model <- out("model_4c", ".rds")

prior.int <- list(prec = list(prior = "pc.prec", param = c(1,    0.5)))
prior.slp <- list(prec = list(prior = "pc.prec", param = c(0.05, 0.5)))

# data (as in "continent models step by step.R") ##############################
dc <- subset(d, !Continent %in% c("Africa", "Oceania"))
dc$Continent2 <- dc$Continent
dc$Continent2[dc$Continent2 %in% c("Central America", "South America")] <- "Latin America"
if (length(excl)) {
  stopifnot(all(excl %in% dc$Datasource_ID))
  cat("excluded:", paste(unique(dc$Datasource_name[dc$Datasource_ID %in% excl]), collapse = ", "), "\n")
  dc <- subset(dc, !Datasource_ID %in% excl)
}
dc <- droplevels(dc)

conts     <- sort(unique(dc$Continent2))
groups    <- c("Bees", "Butterflies", "Hoverflies", "Moths")
stopifnot(all(unique(as.character(dc$pollinatorGroup)) %in% groups))
cont_cols <- paste0("cYear_", make.names(conts))
for (k in seq_along(conts)) dc[[cont_cols[k]]] <- dc$cYear * (dc$Continent2 == conts[k])

nloc <- ave(as.integer(factor(dc$DatasourceLoc_4INLA)), dc$Datasource_ID, FUN = function(x) length(unique(x)))
nplt <- ave(as.integer(factor(dc$DatasourceLocPlot_4INLA)), dc$DatasourceLoc_4INLA, FUN = function(x) length(unique(x)))
dc$has_loc    <- as.integer(nloc > 1)
dc$has_plot   <- as.integer(nplt > 1)
dc$cYear_loc  <- dc$cYear * dc$has_loc
dc$cYear_plot <- dc$cYear * dc$has_plot
dc$DatasetYear <- interaction(dc$Datasource_ID, dc$Year, drop = TRUE)

# taxon terms
cells <- expand.grid(group = groups, continent = conts, stringsAsFactors = FALSE)
cells$cell <- paste(cells$group, cells$continent, sep = " | ")
dc$Taxon_slope     <- factor(as.character(dc$pollinatorGroup), levels = groups)
dc$TaxonCont_slope <- factor(paste(dc$pollinatorGroup, dc$Continent2, sep = " | "), levels = cells$cell)
dc$DatasetTaxon    <- interaction(dc$Datasource_ID, dc$pollinatorGroup, drop = TRUE)

Kc  <- length(unique(dc$Datasource_ID))
dsc <- as.integer(factor(dc$Datasource_ID))
Yc  <- matrix(NA, nrow(dc), Kc)
Yc[cbind(seq_len(nrow(dc)), dsc)] <- dc$NumberRounded
dlc <- as.list(dc); dlc$Y <- Yc

form <- as.formula(paste(
  "Y ~ 0 + Continent2 +", paste(cont_cols, collapse = " + "), "+",
  "f(Datasource_4INLA,        model = 'iid', hyper = prior.int) +",
  "f(DatasetTaxon,            model = 'iid', hyper = prior.int) +",
  "f(DatasourceLoc_4INLA,     model = 'iid', hyper = prior.int) +",
  "f(DatasourceLocPlot_4INLA, model = 'iid', hyper = prior.int) +",
  "f(Period_4INLA,            model = 'iid', hyper = prior.int) +",
  "f(Datasource_4INLAslope,        cYear,      model = 'iid', hyper = prior.slp) +",
  "f(DatasourceLoc_4INLAslope,     cYear_loc,  model = 'iid', hyper = prior.slp) +",
  "f(DatasourceLocPlot_4INLAslope, cYear_plot, model = 'iid', hyper = prior.slp) +",
  "f(Taxon_slope,     cYear, model = 'iid', hyper = prior.slp) +",
  "f(TaxonCont_slope, cYear, model = 'iid', hyper = prior.slp) +",
  "f(DatasetYear, model = 'iid', hyper = prior.int)"))

if ("fit" %in% args) {
  t0 <- Sys.time()
  m <- inla(form, family = rep("nbinomial", Kc),
            control.compute = list(config = TRUE, waic = TRUE, cpo = TRUE),
            control.inla = list(int.strategy = "eb"),
            num.threads = 4, data = dlc)
  saveRDS(m, f_model)
  cat("fitted in", format(Sys.time() - t0), "\n")
  quit(save = "no")
}

# summaries ###################################################################
m <- readRDS(f_model)
pct <- function(x) (exp(x) - 1) * 100
q   <- function(x) c(mean = mean(x), lo = unname(quantile(x, 0.025)), hi = unname(quantile(x, 0.975)), P_decline = mean(x < 0))

cat("mode.status:", m$mode$mode.status, "  minutes:", round(m$cpu.used[["Total"]] / 60, 1), "\n")
hs <- m$summary.hyperpar
sd_of <- function(term) 1 / sqrt(hs[paste("Precision for", term), "mean"])
cat("SD group slope:", round(sd_of("Taxon_slope"), 4), "  SD group x continent slope:", round(sd_of("TaxonCont_slope"), 4),
    "  SD dataset slope:", round(sd_of("Datasource_4INLAslope"), 4), "\n")

# joint posterior draws of the trend components
set.seed(0)
sel <- c(setNames(as.list(rep(1, length(cont_cols))), cont_cols), list(Taxon_slope = 0, TaxonCont_slope = 0))
smp <- inla.posterior.sample(1000, m, selection = sel, add.names = FALSE)
lat <- sapply(smp, function(s) s$latent[, 1])
rn  <- rownames(smp[[1]]$latent)
B_cont <- lat[match(paste0(cont_cols, ":1"), rn), , drop = FALSE]
B_tax  <- lat[startsWith(rn, "Taxon_slope:"), , drop = FALSE]
B_tc   <- lat[startsWith(rn, "TaxonCont_slope:"), , drop = FALSE]
stopifnot(nrow(B_cont) == length(conts), nrow(B_tax) == length(groups), nrow(B_tc) == nrow(cells))
# rows of B_tax / B_tc follow the factor levels (= summary.random IDs)
stopifnot(identical(as.character(m$summary.random$Taxon_slope$ID), groups),
          identical(as.character(m$summary.random$TaxonCont_slope$ID), cells$cell))

# cell trends: group x continent, draws on the log scale
D <- B_cont[match(cells$continent, conts), ] + B_tax[match(cells$group, groups), ] + B_tc
nds <- table(factor(unique(dc[, c("Datasource_ID", "pollinatorGroup", "Continent2")])$pollinatorGroup, levels = groups),
             factor(unique(dc[, c("Datasource_ID", "pollinatorGroup", "Continent2")])$Continent2, levels = conts))
cells$n_datasets <- nds[cbind(match(cells$group, groups), match(cells$continent, conts))]
cell_tab <- cbind(cells[, c("continent", "group", "n_datasets")], t(apply(D, 1, q)))
cell_tab$pct_yr <- pct(cell_tab$mean); cell_tab$pct_lo <- pct(cell_tab$lo); cell_tab$pct_hi <- pct(cell_tab$hi)

# group trends (across continents: equal continent weights) and continent trends (fixed slopes)
grp_D <- t(sapply(groups, function(g) colMeans(D[cells$group == g, , drop = FALSE])))

# service index per continent: weighted mean of group trends
eff <- c(Bees = 1, Butterflies = 0.44, Hoverflies = 0.43, Moths = 0.3)
share <- c(Bees = 1, Butterflies = 1, Hoverflies = 1, Moths = 1)          # equal shares for now
index <- function(w, observed_only) do.call(rbind, lapply(conts, function(cn) {
  i <- which(cells$continent == cn & (if (observed_only) cells$n_datasets > 0 else TRUE))
  ww <- w[cells$group[i]] / sum(w[cells$group[i]])
  x <- colSums(D[i, , drop = FALSE] * ww)
  data.frame(continent = cn, groups_used = paste(cells$group[i], collapse = ", "), t(q(x)))
}))
idx <- rbind(
  cbind(index = "unweighted, groups with data",          index(share, TRUE)),
  cbind(index = "effectiveness-weighted, groups with data", index(eff * share, TRUE)),
  cbind(index = "unweighted, all 4 groups",              index(share, FALSE)),
  cbind(index = "effectiveness-weighted, all 4 groups",  index(eff * share, FALSE)))
idx$pct_yr <- pct(idx$mean); idx$pct_lo <- pct(idx$lo); idx$pct_hi <- pct(idx$hi)

fmt <- function(x, lo, hi) sprintf("%+.2f [%+.2f, %+.2f]", x, lo, hi)
cat("\nGroup x continent trends (%/yr [95% CrI], n datasets):\n")
wide <- reshape(data.frame(continent = cell_tab$continent, group = cell_tab$group,
                           v = paste0(fmt(cell_tab$pct_yr, cell_tab$pct_lo, cell_tab$pct_hi), " (", cell_tab$n_datasets, ")")),
                idvar = "continent", timevar = "group", direction = "wide")
names(wide) <- sub("^v\\.", "", names(wide)); print(wide, row.names = FALSE)
cat("\nGroup trends (mean over continents):\n")
print(data.frame(group = groups, `%/yr` = fmt(pct(rowMeans(grp_D)), pct(apply(grp_D, 1, quantile, .025)), pct(apply(grp_D, 1, quantile, .975))), check.names = FALSE), row.names = FALSE)
cat("\nContinent slopes (fixed effects, comparable to model 4c):\n")
print(data.frame(continent = conts, `%/yr` = fmt(pct(rowMeans(B_cont)), pct(apply(B_cont, 1, quantile, .025)), pct(apply(B_cont, 1, quantile, .975))), check.names = FALSE), row.names = FALSE)
cat("\nPollination service index per continent (%/yr [95% CrI]):\n")
print(data.frame(index = idx$index, continent = idx$continent, `%/yr` = fmt(idx$pct_yr, idx$pct_lo, idx$pct_hi),
                 P_decline = round(idx$P_decline, 2), check.names = FALSE), row.names = FALSE)

write.csv(cell_tab, out("4c_trends", ".csv"), row.names = FALSE)
write.csv(idx, out("4c_service_index", ".csv"), row.names = FALSE)
saveRDS(list(cells = cells, draws = D, continent_draws = B_cont, conts = conts, groups = groups),
        out("4c_draws", ".rds"))

# draws for the economists: one row per posterior draw, annual change in % per year
# columns: group x continent trends, then the service indices (groups with data)
idx_draws <- function(w) sapply(conts, function(cn) {
  i <- which(cells$continent == cn & cells$n_datasets > 0)
  colSums(D[i, , drop = FALSE] * (w[cells$group[i]] / sum(w[cells$group[i]])))
})
dr <- data.frame(draw = seq_len(ncol(D)), pct(t(D)), check.names = FALSE)
names(dr)[-1] <- cells$cell
ui <- pct(idx_draws(share)); colnames(ui) <- paste("Service index unweighted |", conts)
wi <- pct(idx_draws(eff * share)); colnames(wi) <- paste("Service index effectiveness-weighted |", conts)
write.csv(cbind(dr, ui, wi), out("4c_draws_pct_per_year", ".csv"), row.names = FALSE)
