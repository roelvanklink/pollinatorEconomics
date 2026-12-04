# Compare all fitted continent models (2026-12-03)
#   4c: iid dataset x year, nbinomial per dataset          (continent models step by step.R)
#   4b: AR1 per plot, nbinomial per dataset
#   4d: both year terms, nbinomial per dataset
#   4c_twa: 4c with one Tweedie family, p = 1.5, offset
# Usage: Rscript --no-init-file "Scripts/development/continent models comparison.R"
# Uses whichever of these model files exist.

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
suppressMessages(library(INLA))
d <- readRDS(paths$pollinator_data)

# data as in "continent models step by step.R"
dc <- subset(d, !Continent %in% c("Africa", "Oceania"))
dc$Continent2 <- dc$Continent
dc$Continent2[dc$Continent2 %in% c("Central America", "South America")] <- "Latin America"
dc <- droplevels(dc)
conts     <- sort(unique(dc$Continent2))
cont_cols <- paste0("cYear_", make.names(conts))
nloc <- ave(as.integer(factor(dc$DatasourceLoc_4INLA)), dc$Datasource_ID, FUN = function(x) length(unique(x)))
nplt <- ave(as.integer(factor(dc$DatasourceLocPlot_4INLA)), dc$DatasourceLoc_4INLA, FUN = function(x) length(unique(x)))
dc$has_loc  <- as.integer(nloc > 1)
dc$has_plot <- as.integer(nplt > 1)
ds_per_cont <- table(unique(dc[, c("Datasource_ID", "Continent2")])$Continent2)

types <- c("4c", "4b", "4d", "4c_twa")
files <- setNames(paste0("model_outputs/continent_model_", types, ".rds"), types)
types <- types[file.exists(files)]
fits  <- lapply(setNames(types, types), function(t) readRDS(files[[t]]))
cat("models found:", paste(types, collapse = ", "), "\n")

pct <- function(x) (exp(x) - 1) * 100
sdh <- function(m, term) { r <- paste("Precision for", term); h <- m$summary.hyperpar
                           if (r %in% rownames(h)) 1 / sqrt(h[r, "mean"]) else NA }

# runtime and variance components
info <- do.call(rbind, lapply(types, function(t) {
  m <- fits[[t]]; h <- m$summary.hyperpar
  data.frame(model = t, minutes = round(m$cpu.used[["Total"]] / 60, 1),
             sd_slope_ds = sdh(m, "Datasource_4INLAslope"), sd_slope_loc = sdh(m, "DatasourceLoc_4INLAslope"),
             sd_slope_plot = sdh(m, "DatasourceLocPlot_4INLAslope"),
             sd_dsyear = sdh(m, "DatasetYear"), sd_ar1 = sdh(m, "iYear"),
             rho = if ("Rho for iYear" %in% rownames(h)) h["Rho for iYear", "mean"] else NA)
}))
cat("\nRuntime and variance components:\n"); print(info, digits = 3, row.names = FALSE)

# continent slopes
cont_tab <- do.call(rbind, lapply(types, function(t) {
  m <- fits[[t]]; fx <- m$summary.fixed[cont_cols, ]
  data.frame(model = t, continent = conts, n_datasets = as.vector(ds_per_cont[conts]),
             slope = fx$mean, lo = fx$`0.025quant`, hi = fx$`0.975quant`,
             pct_yr = pct(fx$mean), pct_lo = pct(fx$`0.025quant`), pct_hi = pct(fx$`0.975quant`),
             P_decline = sapply(cont_cols, function(cc) inla.pmarginal(0, m$marginals.fixed[[cc]])))
}))
rownames(cont_tab) <- NULL
fmt <- function(x, lo, hi) sprintf("%+.2f [%+.2f, %+.2f]", x, lo, hi)
wide <- data.frame(Continent = conts, Datasets = as.vector(ds_per_cont[conts]))
for (t in types) {
  s <- subset(cont_tab, model == t)
  wide[[paste0(t, ": %/yr [95% CrI]")]] <- fmt(s$pct_yr, s$pct_lo, s$pct_hi)
  wide[[paste0(t, ": P(decl)")]]        <- sprintf("%.2f", s$P_decline)
}
cat("\nContinent trends (% per year):\n"); print(wide, row.names = FALSE)

# dataset slopes: continent slope + deviations, mean over plots, from joint posterior draws
plc <- unique(dc[, c("Datasource_ID", "Datasource_name", "Continent2", "Datasource_4INLAslope",
                     "DatasourceLoc_4INLAslope", "DatasourceLocPlot_4INLAslope", "has_loc", "has_plot")])
get_lat <- function(smp, name) { rn <- rownames(smp[[1]]$latent); idx <- startsWith(rn, paste0(name, ":"))
                                 sapply(smp, function(s) s$latent[idx, 1]) }
ds_slopes <- lapply(types, function(t) {
  m <- fits[[t]]; sr <- m$summary.random
  j_ds  <- match(as.character(plc$Datasource_4INLAslope),        as.character(sr$Datasource_4INLAslope$ID))
  j_loc <- match(as.character(plc$DatasourceLoc_4INLAslope),     as.character(sr$DatasourceLoc_4INLAslope$ID))
  j_pl  <- match(as.character(plc$DatasourceLocPlot_4INLAslope), as.character(sr$DatasourceLocPlot_4INLAslope$ID))
  sel <- c(setNames(as.list(rep(1, length(cont_cols))), cont_cols),
           list(Datasource_4INLAslope = 0, DatasourceLoc_4INLAslope = 0, DatasourceLocPlot_4INLAslope = 0))
  s  <- inla.posterior.sample(1000, m, selection = sel)
  Bc <- t(sapply(cont_cols, function(cc) get_lat(s, cc)))
  ps <- Bc[match(paste0("cYear_", make.names(plc$Continent2)), cont_cols), ] +
        get_lat(s, "Datasource_4INLAslope")[j_ds, ] +
        plc$has_loc  * get_lat(s, "DatasourceLoc_4INLAslope")[j_loc, ] +
        plc$has_plot * get_lat(s, "DatasourceLocPlot_4INLAslope")[j_pl, ]
  dt <- rowsum(ps, plc$Datasource_ID) / as.vector(table(plc$Datasource_ID))
  o <- data.frame(Datasource_ID = rownames(dt), slope = rowMeans(dt),
                  lo = apply(dt, 1, quantile, 0.025), hi = apply(dt, 1, quantile, 0.975))
  names(o)[-1] <- paste0(names(o)[-1], "_", t); o
})
dsc <- Reduce(merge, ds_slopes)
dsc <- merge(unique(plc[, c("Datasource_ID", "Datasource_name", "Continent2")]), dsc)
ref <- readRDS("model_outputs/step1_reference_slopes.rds")[, c("Datasource_ID", "slope")]
names(ref)[2] <- "slope_step1"; dsc <- merge(dsc, ref)

sc <- c("slope_step1", paste0("slope_", types))
cat("\nDataset slopes: correlations\n"); print(round(cor(dsc[, sc]), 3))
for (t in types) {
  lo <- dsc[[paste0("lo_", t)]]; hi <- dsc[[paste0("hi_", t)]]
  cat(sprintf("%-7s mean CrI width %.4f | CrI excludes 0: %2d of %d (neg %d, pos %d)\n", t,
              mean(hi - lo), sum(lo > 0 | hi < 0), nrow(dsc), sum(hi < 0), sum(lo > 0)))
}

saveRDS(list(info = info, continents = cont_tab, datasets = dsc), "model_outputs/continent_models_comparison_all.rds")
write.csv(wide, "model_outputs/continent_models_comparison_all.csv", row.names = FALSE)
