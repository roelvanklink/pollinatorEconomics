# Continent models, built on the step-by-step global models (2026-12-02)
# See "random slopes step by step.R" for the reasoning behind each choice.
#
# Two versions, identical except for the year-level term:
#   4c-type: iid dataset x year effect
#   4b-type: AR1 per plot, rho prior pc.cor0(0.5, 0.5)
# Shared structure:
#   - intercept and slope per continent (fixed, explicit columns cYear_<continent>)
#   - random intercepts: dataset, location, plot, Period
#   - random slopes (deviations from the continent slope): dataset always,
#     location only in datasets with > 1 location, plot only in locations with > 1 plot
#   - negative binomial likelihood per dataset (own overdispersion)
# Continents: Central + South America -> Latin America; Europe NOT split;
#   Africa (1 dataset) and Oceania (2) dropped.
# Run with the system R library (INLA), not inside the renv project:
#   Rscript --no-init-file "Scripts/development/continent models step by step.R"

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
library(INLA)

d <- readRDS(paths$pollinator_data)

prior.int <- list(prec = list(prior = "pc.prec", param = c(1,    0.5)))
prior.slp <- list(prec = list(prior = "pc.prec", param = c(0.05, 0.5)))
prior.ar  <- list(prec = list(prior = "pc.prec", param = c(0.3,  0.01)),
                  rho  = list(prior = "pc.cor0", param = c(0.5,  0.5)))

get_lat <- function(smp, name) {           # rows = levels, columns = samples
  rn  <- rownames(smp[[1]]$latent)
  idx <- startsWith(rn, paste0(name, ":"))
  sapply(smp, function(s) s$latent[idx, 1])
}

# data ########################################################################
dc <- subset(d, !Continent %in% c("Africa", "Oceania"))
dc$Continent2 <- dc$Continent
dc$Continent2[dc$Continent2 %in% c("Central America", "South America")] <- "Latin America"
dc <- droplevels(dc)

conts     <- sort(unique(dc$Continent2))
cont_cols <- paste0("cYear_", make.names(conts))
for (k in seq_along(conts)) dc[[cont_cols[k]]] <- dc$cYear * (dc$Continent2 == conts[k])

nloc <- ave(as.integer(factor(dc$DatasourceLoc_4INLA)), dc$Datasource_ID, FUN = function(x) length(unique(x)))
nplt <- ave(as.integer(factor(dc$DatasourceLocPlot_4INLA)), dc$DatasourceLoc_4INLA, FUN = function(x) length(unique(x)))
dc$has_loc    <- as.integer(nloc > 1)
dc$has_plot   <- as.integer(nplt > 1)
dc$cYear_loc  <- dc$cYear * dc$has_loc
dc$cYear_plot <- dc$cYear * dc$has_plot
dc$DatasetYear <- interaction(dc$Datasource_ID, dc$Year, drop = TRUE)
dc$Plot_ID_rep <- match(dc$Plot_ID, sort(unique(dc$Plot_ID)))
val <- range(dc$iYear)

Kc  <- length(unique(dc$Datasource_ID))
dsc <- as.integer(factor(dc$Datasource_ID))
Yc  <- matrix(NA, nrow(dc), Kc)
Yc[cbind(seq_len(nrow(dc)), dsc)] <- dc$NumberRounded
dlc <- as.list(dc); dlc$Y <- Yc

ds_per_cont <- table(unique(dc[, c("Datasource_ID", "Continent2")])$Continent2)
print(ds_per_cont)

# models ######################################################################
base_terms <- paste(
  "Y ~ 0 + Continent2 +", paste(cont_cols, collapse = " + "), "+",
  "f(Datasource_4INLA,        model = 'iid', hyper = prior.int) +",
  "f(DatasourceLoc_4INLA,     model = 'iid', hyper = prior.int) +",
  "f(DatasourceLocPlot_4INLA, model = 'iid', hyper = prior.int) +",
  "f(Period_4INLA,            model = 'iid', hyper = prior.int) +",
  "f(Datasource_4INLAslope,        cYear,      model = 'iid', hyper = prior.slp) +",
  "f(DatasourceLoc_4INLAslope,     cYear_loc,  model = 'iid', hyper = prior.slp) +",
  "f(DatasourceLocPlot_4INLAslope, cYear_plot, model = 'iid', hyper = prior.slp)")
year_terms <- list(
  "4c" = "f(DatasetYear, model = 'iid', hyper = prior.int)",
  "4b" = "f(iYear, model = 'ar1', values = seq(val[1], val[2]), hyper = prior.ar, replicate = Plot_ID_rep)")

# extra versions (2026-12-03), fitted one at a time, each in its own R process:
#   Rscript --no-init-file "Scripts/development/continent models step by step.R" fit 4c_twa
#   Rscript --no-init-file "Scripts/development/continent models step by step.R" fit 4d
#   4d:     both year terms (best global model in step 6), nbinomial per dataset
#   4c_twa: 4c with ONE Tweedie family, p fixed at 1.5 (internal 0), offset log(exp(8)),
#           vague prior on log(phi) starting at the median of the step-6 single-dataset pre-fits
extra_terms <- list("4d"     = paste(year_terms[["4c"]], "+", year_terms[["4b"]]),
                    "4c_twa" = year_terms[["4c"]])
cl_args <- commandArgs(trailingOnly = TRUE)
if (length(cl_args) == 2 && cl_args[1] == "fit") {
  type <- cl_args[2]; t0 <- Sys.time()
  tw  <- type == "4c_twa"
  fam <- rep("nbinomial", Kc); cf <- rep(list(list()), Kc); off <- NULL   # one (empty) entry per family
  if (tw) {
    dlc$Y <- dc$NumberRounded
    off   <- rep(8, nrow(dc))                                   # log(exp(8)): mean count ~ exp(8)
    fam   <- "tweedie"
    cf    <- list(hyper = list(p   = list(fixed = TRUE, initial = 0),
                               phi = list(prior = "normal", param = c(0, 0.01),
                                          initial = median(readRDS("model_outputs/step6_tw_phi_init.rds")))))
  }
  m <- inla(as.formula(paste(base_terms, "+", extra_terms[[type]])),
            family = fam, control.family = cf, offset = off,
            control.compute = list(config = TRUE),
            control.inla = list(int.strategy = "eb"),
            num.threads = 4, data = dlc)
  saveRDS(m, paste0("model_outputs/continent_model_", type, ".rds"))
  cat("fitted", type, "in", format(Sys.time() - t0), "\n")
  quit(save = "no")
}

fits <- list()
for (type in names(year_terms)) {
  f <- paste0("model_outputs/continent_model_", type, ".rds")
  if (file.exists(f)) { fits[[type]] <- readRDS(f); next }
  t0 <- Sys.time()
  fits[[type]] <- inla(as.formula(paste(base_terms, "+", year_terms[[type]])),
                       family = rep("nbinomial", Kc),
                       control.compute = list(config = TRUE),
                       control.inla = list(int.strategy = "eb"),
                       num.threads = 4,
                       data = dlc)
  saveRDS(fits[[type]], f)
  cat("fitted", type, "in", format(Sys.time() - t0), "\n")
}

# continent slopes ############################################################
pct <- function(x) (exp(x) - 1) * 100
cont_tab <- do.call(rbind, lapply(names(fits), function(type) {
  m  <- fits[[type]]
  fx <- m$summary.fixed[cont_cols, ]
  # P(decline) from the posterior marginal of each continent slope
  pdec <- sapply(cont_cols, function(cc) inla.pmarginal(0, m$marginals.fixed[[cc]]))
  data.frame(model = type, continent = conts,
             n_datasets = as.vector(ds_per_cont[conts]),
             slope = fx$mean, lo = fx$`0.025quant`, hi = fx$`0.975quant`,
             pct_yr = pct(fx$mean), pct_lo = pct(fx$`0.025quant`), pct_hi = pct(fx$`0.975quant`),
             P_decline = pdec)
}))
rownames(cont_tab) <- NULL

# dataset slopes per model (continent slope + deviations, equal plot weights) #
srC <- fits[[1]]$summary.random                     # same factor levels in both models
plc <- unique(dc[, c("Datasource_ID", "Datasource_name", "Continent2", "Datasource_4INLAslope",
                     "DatasourceLoc_4INLAslope", "DatasourceLocPlot_4INLAslope", "has_loc", "has_plot")])
j_ds  <- match(as.character(plc$Datasource_4INLAslope),        as.character(srC$Datasource_4INLAslope$ID))
j_loc <- match(as.character(plc$DatasourceLoc_4INLAslope),     as.character(srC$DatasourceLoc_4INLAslope$ID))
j_pl  <- match(as.character(plc$DatasourceLocPlot_4INLAslope), as.character(srC$DatasourceLocPlot_4INLAslope$ID))
stopifnot(!anyNA(c(j_ds, j_loc, j_pl)))

ds_slopes <- lapply(names(fits), function(type) {
  set.seed(1)
  s  <- inla.posterior.sample(1000, fits[[type]])
  Bc <- t(sapply(cont_cols, function(cc) get_lat(s, cc)))        # continents x samples
  ps <- Bc[match(paste0("cYear_", make.names(plc$Continent2)), cont_cols), ] +
        get_lat(s, "Datasource_4INLAslope")[j_ds, ] +
        plc$has_loc  * get_lat(s, "DatasourceLoc_4INLAslope")[j_loc, ] +
        plc$has_plot * get_lat(s, "DatasourceLocPlot_4INLAslope")[j_pl, ]
  dt <- rowsum(ps, plc$Datasource_ID) / as.vector(table(plc$Datasource_ID))
  out <- data.frame(Datasource_ID = rownames(dt), slope = rowMeans(dt),
                    lo = apply(dt, 1, quantile, 0.025), hi = apply(dt, 1, quantile, 0.975))
  names(out)[-1] <- paste0(names(out)[-1], "_", type)
  out
})
dsc_tab <- merge(unique(plc[, c("Datasource_ID", "Datasource_name", "Continent2")]),
                 merge(ds_slopes[[1]], ds_slopes[[2]]))
ref <- readRDS("model_outputs/step1_reference_slopes.rds")[, c("Datasource_ID", "slope")]
names(ref)[2] <- "slope_step1"
dsc_tab <- merge(dsc_tab, ref)
saveRDS(list(continents = cont_tab, datasets = dsc_tab), "model_outputs/continent_models_comparison.rds")

# comparison table ############################################################
hyp <- function(m, term) 1 / sqrt(m$summary.hyperpar[paste("Precision for", term), "mean"])
cat("\nSD of dataset slopes   4c:", hyp(fits[["4c"]], "Datasource_4INLAslope"),
    "  4b:", hyp(fits[["4b"]], "Datasource_4INLAslope"), "\n")
cat("SD year term   4c (dataset x year):", hyp(fits[["4c"]], "DatasetYear"),
    "  4b (AR1):", hyp(fits[["4b"]], "iYear"),
    " rho:", fits[["4b"]]$summary.hyperpar["Rho for iYear", "mean"], "\n")

fmt <- function(x, lo, hi) sprintf("%+.2f [%+.2f, %+.2f]", x, lo, hi)
wide <- data.frame(
  Continent = conts,
  Datasets  = as.vector(ds_per_cont[conts]),
  "4c: %/yr [95% CrI]" = with(subset(cont_tab, model == "4c"), fmt(pct_yr, pct_lo, pct_hi)),
  "4c: P(decline)"     = sprintf("%.2f", subset(cont_tab, model == "4c")$P_decline),
  "4b: %/yr [95% CrI]" = with(subset(cont_tab, model == "4b"), fmt(pct_yr, pct_lo, pct_hi)),
  "4b: P(decline)"     = sprintf("%.2f", subset(cont_tab, model == "4b")$P_decline),
  check.names = FALSE)
print(wide, row.names = FALSE)
write.csv(wide, "model_outputs/continent_models_comparison.csv", row.names = FALSE)

cat("\nDataset slopes: cor(4c, 4b) =", round(cor(dsc_tab$slope_4c, dsc_tab$slope_4b), 3),
    "  cor(4c, step1) =", round(cor(dsc_tab$slope_4c, dsc_tab$slope_step1), 3),
    "  cor(4b, step1) =", round(cor(dsc_tab$slope_4b, dsc_tab$slope_step1), 3), "\n")
cat("sign differs 4c vs 4b:", sum(sign(dsc_tab$slope_4c) != sign(dsc_tab$slope_4b)), "of", nrow(dsc_tab), "\n")
