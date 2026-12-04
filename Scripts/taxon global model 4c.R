# Global pollinator group trends with model 4c (2026-12-04), for the weighted global estimate (Rest of World in the
# economists' model). All 47 datasets, Africa and Oceania included; data preparation as in "model comparison step 6.R".
# Model: global 4c (one global slope cYear; random intercepts and slopes for dataset, location and plot; Period;
# iid dataset x year; negative binomial with one dispersion per dataset) plus
#   - random intercept per dataset x group (datasets that hold two groups)
#   - random slope per pollinator group, sum-to-zero, so cYear is the average group trend
# Trend of group g = cYear + group slope g.
# Usage:
#   Rscript --no-init-file "Scripts/taxon global model 4c.R" fit   # fit and save (~5 min)
#   Rscript --no-init-file "Scripts/taxon global model 4c.R"       # joint posterior draws of the group trends

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
suppressMessages(library(INLA))
d <- readRDS(paths$pollinator_data)
f_model <- "model_outputs/taxon_global_model_4c.rds"
f_draws <- "model_outputs/taxon_global_4c_draws.rds"

prior.int <- list(prec = list(prior = "pc.prec", param = c(1,    0.5)))
prior.slp <- list(prec = list(prior = "pc.prec", param = c(0.05, 0.5)))

# data, as in "model comparison step 6.R" ######################################
K  <- length(unique(d$Datasource_ID))
ds <- as.integer(factor(d$Datasource_ID))
Y  <- matrix(NA, nrow(d), K)
Y[cbind(seq_len(nrow(d)), ds)] <- d$NumberRounded
nloc_ds  <- ave(as.integer(factor(d$DatasourceLoc_4INLA)), d$Datasource_ID, FUN = function(x) length(unique(x)))
nplt_loc <- ave(as.integer(factor(d$DatasourceLocPlot_4INLA)), d$DatasourceLoc_4INLA, FUN = function(x) length(unique(x)))
d$has_loc    <- as.integer(nloc_ds  > 1)
d$has_plot   <- as.integer(nplt_loc > 1)
d$cYear_loc  <- d$cYear * d$has_loc
d$cYear_plot <- d$cYear * d$has_plot
d$DatasetYear <- interaction(d$Datasource_ID, d$Year, drop = TRUE)

groups <- c("Bees", "Butterflies", "Hoverflies", "Moths")
stopifnot(all(unique(as.character(d$pollinatorGroup)) %in% groups))
d$Taxon_slope  <- factor(as.character(d$pollinatorGroup), levels = groups)
d$DatasetTaxon <- interaction(d$Datasource_ID, d$pollinatorGroup, drop = TRUE)
dl <- as.list(d); dl$Y <- Y

form <- Y ~ cYear +
  f(Datasource_4INLA,        model = "iid", hyper = prior.int) +
  f(DatasetTaxon,            model = "iid", hyper = prior.int) +
  f(DatasourceLoc_4INLA,     model = "iid", hyper = prior.int) +
  f(DatasourceLocPlot_4INLA, model = "iid", hyper = prior.int) +
  f(Period_4INLA,            model = "iid", hyper = prior.int) +
  f(Datasource_4INLAslope,        cYear,      model = "iid", hyper = prior.slp) +
  f(DatasourceLoc_4INLAslope,     cYear_loc,  model = "iid", hyper = prior.slp) +
  f(DatasourceLocPlot_4INLAslope, cYear_plot, model = "iid", hyper = prior.slp) +
  f(Taxon_slope, cYear, model = "iid", hyper = prior.slp, constr = TRUE) +
  f(DatasetYear, model = "iid", hyper = prior.int)

if (identical(commandArgs(trailingOnly = TRUE), "fit")) {
  t0 <- Sys.time()
  m <- inla(form, family = rep("nbinomial", K),
            control.compute = list(config = TRUE, waic = TRUE, cpo = TRUE),
            control.inla = list(int.strategy = "eb"),
            num.threads = 4, data = dl)
  saveRDS(m, f_model)
  cat("fitted in", format(Sys.time() - t0), "\n")
  quit(save = "no")
}

# joint posterior draws of the group trends (log scale) ########################
m <- readRDS(f_model)
cat("mode.status:", m$mode$mode.status, "\n")
set.seed(0)
smp <- inla.posterior.sample(1000, m, selection = list(cYear = 1, Taxon_slope = 0), add.names = FALSE)
lat <- sapply(smp, function(s) s$latent[, 1]); rn <- rownames(smp[[1]]$latent)
stopifnot(identical(as.character(m$summary.random$Taxon_slope$ID), groups))
G <- matrix(lat[rn == "cYear:1", ], nrow = length(groups), ncol = 1000, byrow = TRUE) +
     lat[startsWith(rn, "Taxon_slope:"), , drop = FALSE]
rownames(G) <- groups
nds <- sapply(groups, function(g) length(unique(d$Datasource_ID[d$pollinatorGroup == g])))
saveRDS(list(draws = G, global_draws = lat[rn == "cYear:1", ], groups = groups, n_datasets = nds), f_draws)
pct <- function(x) (exp(x) - 1) * 100
print(data.frame(group = groups, n_datasets = nds, pct_yr = round(pct(rowMeans(G)), 2),
                 lo = round(pct(apply(G, 1, quantile, 0.025)), 2), hi = round(pct(apply(G, 1, quantile, 0.975)), 2)))
cat("written", f_draws, "\n")
