# Random slopes check, step by step (started 2026-12-02)
# Goal: understand why extracted random slopes did not match per-dataset slopes
# Run with the system R library (INLA lives there), not inside the renv project.

library(MASS)   # glm.nb

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
d <- readRDS(paths$pollinator_data)

# STEP 1: reference ("real") slopes ##########################################
# One negative binomial GLM per dataset:
#   NumberRounded ~ plot intercepts + Period intercepts + cYear
# - one common slope per dataset (per year, log scale), no random effects,
#   so nothing can absorb the trend except the single cYear term
# - plot and Period only shift the level, they cannot carry a trend

fit_one <- function(dat) {
  terms <- c(if (length(unique(dat$Plot_ID)) > 1) "factor(Plot_ID)",
             if (length(unique(dat$Period))  > 1) "factor(Period)",
             "cYear")
  form <- as.formula(paste("NumberRounded ~", paste(terms, collapse = " + ")))
  m <- tryCatch(glm.nb(form, data = dat), error = function(e) NULL)
  type <- "negbin"
  if (is.null(m)) {                       # fall back if glm.nb does not converge
    m <- glm(form, data = dat, family = quasipoisson)
    type <- "quasipoisson"
  }
  s <- summary(m)$coefficients["cYear", ]
  data.frame(slope = s[1], se = s[2], model = type)
}

if (file.exists("model_outputs/step1_reference_slopes.rds")) {
  ref <- readRDS("model_outputs/step1_reference_slopes.rds")   # skip refitting
} else {
ref <- do.call(rbind, lapply(split(d, d$Datasource_ID), function(dat)
  cbind(Datasource_ID   = dat$Datasource_ID[1],
        Datasource_name = dat$Datasource_name[1],
        n_plots = length(unique(dat$Plot_ID)),
        n_years = length(unique(dat$Year)),
        fit_one(dat))))
rownames(ref) <- NULL

ref$perc_per_year <- (exp(ref$slope) - 1) * 100
print(ref[order(ref$slope), ], digits = 3)

saveRDS(ref, "model_outputs/step1_reference_slopes.rds")
}
# The data contain rows with NA counts (unsampled years, e.g. Costa Rica bees:
# 43 years of rows but only 1977, 2018, 2019 sampled). Models ignore NA rows,
# but n_years must count SAMPLED years only (fix 2026-12-02).
ny_ds <- tapply(d$Year[!is.na(d$NumberRounded)], d$Datasource_ID[!is.na(d$NumberRounded)],
                function(y) length(unique(y)))
ref$n_years <- as.vector(ny_ds[as.character(ref$Datasource_ID)])

# compare with the per-dataset INLA "real" slopes from the old script
old <- read.csv("model_outputs/random vs real  NegBin prior 0.3 both.csv")
cmp <- merge(ref, old[, c("Datasource_ID", "realSlopeNB0.3", "randomSlopeNB0.3")])
cat("cor(GLM, old per-dataset INLA):", cor(cmp$slope, cmp$realSlopeNB0.3, use = "complete"), "\n")
cat("cor(GLM, old random slope)    :", cor(cmp$slope, cmp$randomSlopeNB0.3, use = "complete"), "\n")


# STEP 2: INLA, full hierarchy of intercepts, ONE slope level (dataset) ########
# - fixed slope and random slope use the SAME covariate (cYear, per year),
#   so total dataset slope = beta + u_dataset, no unit conversion needed
# - intercepts for dataset, location, plot and Period: absorb level differences
#   (incl. plot turnover); intercepts cannot compete with the slope
# - no location/plot slopes and no AR1 yet: nothing else can carry the trend
# Priors (PC priors on the random-effect SDs), weakly informative:
#   intercepts: P(sd > 1)    = 0.5  (log counts differ a lot between datasets)
#   slopes:     P(sd > 0.05) = 0.5  (step 1: SD of dataset slopes ~ 0.045)

library(INLA)

prior.int <- list(prec = list(prior = "pc.prec", param = c(1,    0.5)))
prior.slp <- list(prec = list(prior = "pc.prec", param = c(0.05, 0.5)))

if (file.exists("model_outputs/step2_model.rds")) {
  step2 <- readRDS("model_outputs/step2_model.rds")      # skip refitting
} else {
step2 <- inla(NumberRounded ~ cYear +
                f(Datasource_4INLA,        model = "iid", hyper = prior.int) +
                f(DatasourceLoc_4INLA,     model = "iid", hyper = prior.int) +
                f(DatasourceLocPlot_4INLA, model = "iid", hyper = prior.int) +
                f(Period_4INLA,            model = "iid", hyper = prior.int) +
                f(Datasource_4INLAslope, cYear, model = "iid", hyper = prior.slp),
              family = "nbinomial",
              control.compute = list(config = TRUE),   # needed for posterior samples
              num.threads = 4,
              data = d)

saveRDS(step2, "model_outputs/step2_model.rds")
}
print(summary(step2))

# total dataset slope = beta + u_dataset, from joint posterior samples
# (gives correct credible intervals; summing means alone would only give the mean)
set.seed(1)
smp <- inla.posterior.sample(1000, step2)
tot <- inla.posterior.sample.eval(function(...) cYear + Datasource_4INLAslope, smp)
# rows = levels of Datasource_4INLAslope, in the order of summary.random
s2 <- data.frame(Datasource_ID = step2$summary.random$Datasource_4INLAslope$ID,
                 slope_step2   = rowMeans(tot),
                 lo_step2      = apply(tot, 1, quantile, 0.025),
                 hi_step2      = apply(tot, 1, quantile, 0.975))

cmp2 <- merge(ref, s2)
cmp2$flip <- sign(cmp2$slope) != sign(cmp2$slope_step2)
cmp2$shrink <- cmp2$slope_step2 - cmp2$slope    # how far pulled from the reference
saveRDS(cmp2, "model_outputs/step2_comparison.rds")

cat("\nfixed slope beta:", step2$summary.fixed["cYear", "mean"], "\n")
cat("cor(step1, step2):", cor(cmp2$slope, cmp2$slope_step2), "\n")
cat("sign flips:", sum(cmp2$flip), "of", nrow(cmp2), "\n")
print(cmp2[order(-abs(cmp2$shrink)),
           c("Datasource_name", "n_plots", "n_years", "slope", "se",
             "slope_step2", "lo_step2", "hi_step2", "flip")][1:15, ], digits = 3)

png("model_outputs/step2_vs_step1.png", width = 1600, height = 1600, res = 250)
plot(cmp2$slope, cmp2$slope_step2, pch = 19, col = ifelse(cmp2$flip, "red", "black"),
     xlab = "Step 1: per-dataset GLM slope", ylab = "Step 2: beta + u_dataset",
     main = "Step 2 vs step 1 (red = sign flip)")
segments(cmp2$slope, cmp2$lo_step2, cmp2$slope, cmp2$hi_step2, col = "grey")
abline(0, 1); abline(h = 0, v = 0, lty = 3)
dev.off()


# STEP 2b: as step 2, but overdispersion PER DATASET ##########################
# Step 2 used one NB size for all datasets. Datasets that fluctuate less than
# average were then treated as too noisy and shrunk too much.
# Here: one negative-binomial likelihood per dataset, each with its own size.
# In INLA: response = matrix with one column per dataset (NA elsewhere),
# family = rep("nbinomial", K). All likelihoods share the same linear predictor.
# 47 extra hyperparameters -> int.strategy = "eb" (hyperparameters at their
# posterior mode) to keep it fast; fine for comparing the slopes.

K  <- length(unique(d$Datasource_ID))
ds <- as.integer(factor(d$Datasource_ID))
Y  <- matrix(NA, nrow(d), K)
Y[cbind(seq_len(nrow(d)), ds)] <- d$NumberRounded
dl <- as.list(d); dl$Y <- Y

if (file.exists("model_outputs/step2b_model.rds")) {
  step2b <- readRDS("model_outputs/step2b_model.rds")    # skip refitting
} else {
step2b <- inla(Y ~ cYear +
                 f(Datasource_4INLA,        model = "iid", hyper = prior.int) +
                 f(DatasourceLoc_4INLA,     model = "iid", hyper = prior.int) +
                 f(DatasourceLocPlot_4INLA, model = "iid", hyper = prior.int) +
                 f(Period_4INLA,            model = "iid", hyper = prior.int) +
                 f(Datasource_4INLAslope, cYear, model = "iid", hyper = prior.slp),
               family = rep("nbinomial", K),
               control.compute = list(config = TRUE),
               control.inla = list(int.strategy = "eb"),
               num.threads = 4,
               data = dl)
saveRDS(step2b, "model_outputs/step2b_model.rds")
}

cat("\nfixed slope beta (2b):", step2b$summary.fixed["cYear", "mean"], "\n")
cat("SD dataset slopes (2b):",
    1 / sqrt(step2b$summary.hyperpar["Precision for Datasource_4INLAslope", "mean"]),
    " (step 2:", 1 / sqrt(step2$summary.hyperpar["Precision for Datasource_4INLAslope", "mean"]), ")\n")

# NB size per dataset (column k = k-th level of factor(Datasource_ID))
hp <- step2b$summary.hyperpar
size <- hp[grepl("^size for the nbinomial", rownames(hp)), "mean"]
sizes <- data.frame(Datasource_ID = levels(factor(d$Datasource_ID)), size_2b = size)

set.seed(1)
smp <- inla.posterior.sample(1000, step2b)
tot <- inla.posterior.sample.eval(function(...) cYear + Datasource_4INLAslope, smp)
s2b <- data.frame(Datasource_ID = step2b$summary.random$Datasource_4INLAslope$ID,
                  slope_step2b  = rowMeans(tot),
                  lo_step2b     = apply(tot, 1, quantile, 0.025),
                  hi_step2b     = apply(tot, 1, quantile, 0.975))

cmp2b <- merge(merge(cmp2, s2b), sizes)
cmp2b$flip2b <- sign(cmp2b$slope) != sign(cmp2b$slope_step2b)
saveRDS(cmp2b, "model_outputs/step2b_comparison.rds")

cat("cor(step1, step2b):", cor(cmp2b$slope, cmp2b$slope_step2b),
    "  (step 2:", cor(cmp2b$slope, cmp2b$slope_step2), ")\n")
cat("sign flips 2b:", sum(cmp2b$flip2b), "of", nrow(cmp2b), " (step 2:", sum(cmp2b$flip), ")\n")
cat("NB size per dataset, range:", round(range(size), 2), " median:", round(median(size), 2),
    " (step 2 global: 3.15)\n")
print(cmp2b[order(-abs(cmp2b$slope_step2 - cmp2b$slope)),
            c("Datasource_name", "n_plots", "n_years", "slope", "se", "size_2b",
              "slope_step2", "slope_step2b", "lo_step2b", "hi_step2b", "flip2b")][1:15, ],
      digits = 3)

png("model_outputs/step2b_vs_step1.png", width = 1600, height = 1600, res = 250)
plot(cmp2b$slope, cmp2b$slope_step2b, pch = 19, col = ifelse(cmp2b$flip2b, "red", "black"),
     xlab = "Step 1: per-dataset GLM slope", ylab = "Step 2b: beta + u_dataset",
     main = "Step 2b (NB size per dataset) vs step 1")
arrows(cmp2b$slope, cmp2b$slope_step2, cmp2b$slope, cmp2b$slope_step2b,
       length = 0.04, col = "grey50")     # arrow: step 2 -> step 2b
abline(0, 1); abline(h = 0, v = 0, lty = 3)
dev.off()


# STEP 3: add LOCATION and PLOT slopes (all on cYear), NB size per dataset ####
# Same as step 2b plus two random-slope levels. Total slope of one plot:
#   beta + u_dataset + u_location + u_plot
# Dataset-level slope = mean of its plot slopes (each plot weighted equally).
# Question: how does INLA split the trend over the three levels, especially for
# the 26 single-plot datasets where all three levels describe the same series?

if (file.exists("model_outputs/step3_model.rds")) {
  step3 <- readRDS("model_outputs/step3_model.rds")
} else {
step3 <- inla(Y ~ cYear +
                f(Datasource_4INLA,        model = "iid", hyper = prior.int) +
                f(DatasourceLoc_4INLA,     model = "iid", hyper = prior.int) +
                f(DatasourceLocPlot_4INLA, model = "iid", hyper = prior.int) +
                f(Period_4INLA,            model = "iid", hyper = prior.int) +
                f(Datasource_4INLAslope,        cYear, model = "iid", hyper = prior.slp) +
                f(DatasourceLoc_4INLAslope,     cYear, model = "iid", hyper = prior.slp) +
                f(DatasourceLocPlot_4INLAslope, cYear, model = "iid", hyper = prior.slp),
              family = rep("nbinomial", K),
              control.compute = list(config = TRUE),
              control.inla = list(int.strategy = "eb"),
              num.threads = 4,
              data = dl)
saveRDS(step3, "model_outputs/step3_model.rds")
}

hp3 <- step3$summary.hyperpar
sdlev <- function(m, term) 1 / sqrt(m$summary.hyperpar[paste("Precision for", term), "mean"])
cat("\nfixed slope beta (3):", step3$summary.fixed["cYear", "mean"], "\n")
cat("SD of slopes  dataset:", sdlev(step3, "Datasource_4INLAslope"),
    " location:", sdlev(step3, "DatasourceLoc_4INLAslope"),
    " plot:", sdlev(step3, "DatasourceLocPlot_4INLAslope"), "\n")

# posterior samples -> matrices (rows = levels, columns = samples)
set.seed(1)
smp3 <- inla.posterior.sample(1000, step3)
get_lat <- function(smp, name) {
  rn  <- rownames(smp[[1]]$latent)
  idx <- startsWith(rn, paste0(name, ":"))
  sapply(smp, function(s) s$latent[idx, 1])
}
B    <- get_lat(smp3, "cYear")                         # vector, 1 per sample
Uds  <- get_lat(smp3, "Datasource_4INLAslope")
Uloc <- get_lat(smp3, "DatasourceLoc_4INLAslope")
Upl  <- get_lat(smp3, "DatasourceLocPlot_4INLAslope")

sr <- step3$summary.random
pl <- unique(d[, c("Datasource_ID", "Datasource_4INLAslope",
                   "DatasourceLoc_4INLAslope", "DatasourceLocPlot_4INLAslope")])
i_ds  <- match(as.character(pl$Datasource_4INLAslope),        as.character(sr$Datasource_4INLAslope$ID))
i_loc <- match(as.character(pl$DatasourceLoc_4INLAslope),     as.character(sr$DatasourceLoc_4INLAslope$ID))
i_pl  <- match(as.character(pl$DatasourceLocPlot_4INLAslope), as.character(sr$DatasourceLocPlot_4INLAslope$ID))
stopifnot(!anyNA(c(i_ds, i_loc, i_pl)))

plotSlopes <- sweep(Uds[i_ds, ] + Uloc[i_loc, ] + Upl[i_pl, ], 2, B, "+")  # plots x samples
saveRDS(list(plots = pl, samples = plotSlopes), "model_outputs/step3_plot_slope_samples.rds")

# dataset level = mean over its plots, per sample
dsTot <- rowsum(plotSlopes, pl$Datasource_ID) / as.vector(table(pl$Datasource_ID))
s3 <- data.frame(Datasource_ID = rownames(dsTot),
                 slope_step3 = rowMeans(dsTot),
                 lo_step3    = apply(dsTot, 1, quantile, 0.025),
                 hi_step3    = apply(dsTot, 1, quantile, 0.975))

# how the dataset deviation is split over the levels (posterior means, averaged over plots)
split_lev <- aggregate(cbind(u_ds  = rowMeans(Uds)[i_ds],
                             u_loc = rowMeans(Uloc)[i_loc],
                             u_pl  = rowMeans(Upl)[i_pl]),
                       list(Datasource_ID = pl$Datasource_ID), mean)

cmp3 <- merge(merge(cmp2b, s3), split_lev)
cmp3$flip3 <- sign(cmp3$slope) != sign(cmp3$slope_step3)
cmp3$in_ci2b <- cmp3$slope >= cmp3$lo_step2b & cmp3$slope <= cmp3$hi_step2b
cmp3$in_ci3  <- cmp3$slope >= cmp3$lo_step3  & cmp3$slope <= cmp3$hi_step3
saveRDS(cmp3, "model_outputs/step3_comparison.rds")

cat("cor(step1, step3):", cor(cmp3$slope, cmp3$slope_step3),
    "  (2b:", cor(cmp3$slope, cmp3$slope_step2b), ")\n")
cat("sign flips 3:", sum(cmp3$flip3), " (2b:", sum(cmp3$flip2b), ")\n")
cat("step-1 slope inside 95% CrI:  step 3:", sum(cmp3$in_ci3), "/", nrow(cmp3),
    "  step 2b:", sum(cmp3$in_ci2b), "/", nrow(cmp3), "\n")
cat("mean |CrI width|  step 3:", mean(cmp3$hi_step3 - cmp3$lo_step3),
    "  step 2b:", mean(cmp3$hi_step2b - cmp3$lo_step2b), "\n")

# single-plot datasets: the three levels describe ONE series -> how is it split?
one <- cmp3$n_plots == 1
cat("\nSingle-plot datasets (", sum(one), "): mean share of |deviation| per level\n")
absdev <- abs(cmp3[one, c("u_ds", "u_loc", "u_pl")])
print(round(colMeans(absdev / rowSums(absdev)), 2))
# posterior correlation between u_dataset and u_plot within single-plot datasets
cors <- sapply(which(pl$Datasource_ID %in% cmp3$Datasource_ID[one]), function(p)
  cor(Uds[i_ds[p], ], Upl[i_pl[p], ]))
cat("median posterior cor(u_dataset, u_plot) in single-plot datasets:", round(median(cors), 2), "\n")

print(cmp3[order(-abs(cmp3$slope_step3 - cmp3$slope_step2b)),
           c("Datasource_name", "n_plots", "slope", "slope_step2b", "slope_step3",
             "lo_step3", "hi_step3", "u_ds", "u_loc", "u_pl", "flip3")][1:15, ], digits = 3)

png("model_outputs/step3_vs_step1.png", width = 1600, height = 1600, res = 250)
plot(cmp3$slope, cmp3$slope_step3, pch = 19,
     col = ifelse(cmp3$flip3, "red", ifelse(one, "steelblue", "black")),
     xlab = "Step 1: per-dataset GLM slope", ylab = "Step 3: mean plot slope",
     main = "Step 3 vs step 1 (blue = single plot, red = flip)")
segments(cmp3$slope, cmp3$lo_step3, cmp3$slope, cmp3$hi_step3, col = "grey")
abline(0, 1); abline(h = 0, v = 0, lty = 3)
dev.off()


# STEP 3b: slope levels ONLY where there is replication ########################
# - location slope only in datasets with > 1 location
# - plot slope only in locations with > 1 plot
# Otherwise the covariate is set to 0, so that random slope does not enter the
# likelihood (its latent values are then just prior noise and must NOT be
# added when summing the total slope).
# Result: every series has exactly one random-slope "path" per real level of
# replication; a single-plot dataset only has the dataset slope (as in step 2b).

nloc_ds  <- ave(as.integer(factor(d$DatasourceLoc_4INLA)), d$Datasource_ID,
                FUN = function(x) length(unique(x)))
nplt_loc <- ave(as.integer(factor(d$DatasourceLocPlot_4INLA)), d$DatasourceLoc_4INLA,
                FUN = function(x) length(unique(x)))
d$has_loc  <- as.integer(nloc_ds  > 1)
d$has_plot <- as.integer(nplt_loc > 1)
d$cYear_loc  <- d$cYear * d$has_loc
d$cYear_plot <- d$cYear * d$has_plot
dl$cYear_loc <- d$cYear_loc; dl$cYear_plot <- d$cYear_plot

lev <- unique(d[, c("Datasource_ID", "has_loc")])
cat("\ndatasets with location slopes:", sum(lev$has_loc), "of", nrow(lev), "\n")
cat("plots with a plot slope:", length(unique(d$DatasourceLocPlot_4INLA[d$has_plot == 1])),
    "of", length(unique(d$DatasourceLocPlot_4INLA)), "\n")

if (file.exists("model_outputs/step3b_model.rds")) {
  step3b <- readRDS("model_outputs/step3b_model.rds")
} else {
step3b <- inla(Y ~ cYear +
                 f(Datasource_4INLA,        model = "iid", hyper = prior.int) +
                 f(DatasourceLoc_4INLA,     model = "iid", hyper = prior.int) +
                 f(DatasourceLocPlot_4INLA, model = "iid", hyper = prior.int) +
                 f(Period_4INLA,            model = "iid", hyper = prior.int) +
                 f(Datasource_4INLAslope,        cYear,      model = "iid", hyper = prior.slp) +
                 f(DatasourceLoc_4INLAslope,     cYear_loc,  model = "iid", hyper = prior.slp) +
                 f(DatasourceLocPlot_4INLAslope, cYear_plot, model = "iid", hyper = prior.slp),
               family = rep("nbinomial", K),
               control.compute = list(config = TRUE),
               control.inla = list(int.strategy = "eb"),
               num.threads = 4,
               data = dl)
saveRDS(step3b, "model_outputs/step3b_model.rds")
}

cat("fixed slope beta (3b):", step3b$summary.fixed["cYear", "mean"], "\n")
cat("SD of slopes  dataset:", sdlev(step3b, "Datasource_4INLAslope"),
    " location:", sdlev(step3b, "DatasourceLoc_4INLAslope"),
    " plot:", sdlev(step3b, "DatasourceLocPlot_4INLAslope"), "\n")

set.seed(1)
smp3b <- inla.posterior.sample(1000, step3b)
B    <- get_lat(smp3b, "cYear")
Uds  <- get_lat(smp3b, "Datasource_4INLAslope")
Uloc <- get_lat(smp3b, "DatasourceLoc_4INLAslope")
Upl  <- get_lat(smp3b, "DatasourceLocPlot_4INLAslope")
sr <- step3b$summary.random
pl <- unique(d[, c("Datasource_ID", "Datasource_4INLAslope", "DatasourceLoc_4INLAslope",
                   "DatasourceLocPlot_4INLAslope", "has_loc", "has_plot")])
i_ds  <- match(as.character(pl$Datasource_4INLAslope),        as.character(sr$Datasource_4INLAslope$ID))
i_loc <- match(as.character(pl$DatasourceLoc_4INLAslope),     as.character(sr$DatasourceLoc_4INLAslope$ID))
i_pl  <- match(as.character(pl$DatasourceLocPlot_4INLAslope), as.character(sr$DatasourceLocPlot_4INLAslope$ID))
stopifnot(!anyNA(c(i_ds, i_loc, i_pl)))

# only add a level where it is in the model (has_loc / has_plot = 1)
plotSlopes3b <- sweep(Uds[i_ds, ] + pl$has_loc * Uloc[i_loc, ] + pl$has_plot * Upl[i_pl, ],
                      2, B, "+")
saveRDS(list(plots = pl, samples = plotSlopes3b), "model_outputs/step3b_plot_slope_samples.rds")

dsTot <- rowsum(plotSlopes3b, pl$Datasource_ID) / as.vector(table(pl$Datasource_ID))
s3b <- data.frame(Datasource_ID = rownames(dsTot),
                  slope_step3b = rowMeans(dsTot),
                  lo_step3b    = apply(dsTot, 1, quantile, 0.025),
                  hi_step3b    = apply(dsTot, 1, quantile, 0.975))

cmp3b <- merge(cmp3, s3b)
cmp3b$flip3b   <- sign(cmp3b$slope) != sign(cmp3b$slope_step3b)
cmp3b$in_ci3b  <- cmp3b$slope >= cmp3b$lo_step3b & cmp3b$slope <= cmp3b$hi_step3b
saveRDS(cmp3b, "model_outputs/step3b_comparison.rds")

one <- cmp3b$n_plots == 1
cat("cor(step1, 3b):", cor(cmp3b$slope, cmp3b$slope_step3b),
    "  (3:", cor(cmp3b$slope, cmp3b$slope_step3), " 2b:", cor(cmp3b$slope, cmp3b$slope_step2b), ")\n")
cat("sign flips 3b:", sum(cmp3b$flip3b), " (3:", sum(cmp3b$flip3), " 2b:", sum(cmp3b$flip2b), ")\n")
cat("step-1 slope inside 95% CrI  3b:", sum(cmp3b$in_ci3b), " 3:", sum(cmp3b$in_ci3),
    " 2b:", sum(cmp3b$in_ci2b), " (of", nrow(cmp3b), ")\n")
cat("single-plot datasets: mean |slope - step1|  3b:",
    mean(abs(cmp3b$slope_step3b - cmp3b$slope)[one]),
    " 3:", mean(abs(cmp3b$slope_step3 - cmp3b$slope)[one]),
    " 2b:", mean(abs(cmp3b$slope_step2b - cmp3b$slope)[one]), "\n")
cat("max |3b - 2b| in single-plot datasets:", max(abs(cmp3b$slope_step3b - cmp3b$slope_step2b)[one]), "\n")

print(cmp3b[!cmp3b$in_ci3b | cmp3b$flip3b | !cmp3b$in_ci3,
            c("Datasource_name", "n_plots", "slope", "slope_step2b", "slope_step3",
              "slope_step3b", "lo_step3b", "hi_step3b", "flip3b")], digits = 3)

png("model_outputs/step3b_vs_step1.png", width = 1600, height = 1600, res = 250)
plot(cmp3b$slope, cmp3b$slope_step3b, pch = 19,
     col = ifelse(cmp3b$flip3b, "red", ifelse(one, "steelblue", "black")),
     xlab = "Step 1: per-dataset GLM slope", ylab = "Step 3b: mean plot slope",
     main = "Step 3b vs step 1 (blue = single plot, red = flip)")
segments(cmp3b$slope, cmp3b$lo_step3b, cmp3b$slope, cmp3b$hi_step3b, col = "grey")
abline(0, 1); abline(h = 0, v = 0, lty = 3)
dev.off()


# STEP 3c: same model as 3b, dataset slope = plot slopes WEIGHTED by n years ###
# Check whether the remaining mismatch in unbalanced multi-plot datasets is
# only a matter of definition (equal weight per plot vs weight per plot-year).
ok <- !is.na(d$NumberRounded)    # sampled years only
ny_plot <- tapply(d$Year[ok], d$DatasourceLocPlot_4INLAslope[ok], function(y) length(unique(y)))
ny_plot[is.na(ny_plot)] <- 0     # plots without any count get weight 0
w <- as.vector(ny_plot[as.character(pl$DatasourceLocPlot_4INLAslope)])
dsTotW <- rowsum(plotSlopes3b * w, pl$Datasource_ID) / as.vector(rowsum(w, pl$Datasource_ID))
s3c <- data.frame(Datasource_ID = rownames(dsTotW),
                  slope_step3c = rowMeans(dsTotW),
                  lo_step3c    = apply(dsTotW, 1, quantile, 0.025),
                  hi_step3c    = apply(dsTotW, 1, quantile, 0.975))
cmp3c <- merge(cmp3b, s3c)
cmp3c$in_ci3c <- cmp3c$slope >= cmp3c$lo_step3c & cmp3c$slope <= cmp3c$hi_step3c
saveRDS(cmp3c, "model_outputs/step3c_comparison.rds")
cat("\nstep-1 slope inside 95% CrI  3c (year-weighted):", sum(cmp3c$in_ci3c), "of", nrow(cmp3c), "\n")
print(cmp3c[cmp3c$n_plots > 1 & (!cmp3c$in_ci3b | !cmp3c$in_ci3c),
            c("Datasource_name", "n_plots", "slope", "slope_step3b", "slope_step3c",
              "lo_step3c", "hi_step3c")], digits = 3)


# STEP 4: step 3b + AR1 per plot, two priors on rho ###########################
# AR1 on the year index within each plot (replicate = plot), as in the old model.
#   4a: old rho prior pc.cor1(0.95, 0.5): P(rho > 0.95) = 0.5 -> near random walk
#   4b: milder prior  pc.cor0(0.5, 0.5):  P(|rho| > 0.5) = 0.5, centred on 0
# Precision prior the same in both (as in the old comparison: pc.prec(0.3, 0.01)),
# so only the rho prior differs.
# Diagnostic "absorbed trend": linear slope of the posterior-mean AR1 path over
# the years a plot was observed. If AR1 takes over trend, this is not ~0.

plot.id.values <- sort(unique(d$Plot_ID))
d$Plot_ID_rep  <- match(d$Plot_ID, plot.id.values)
dl$Plot_ID_rep <- d$Plot_ID_rep
dl$iYear       <- d$iYear
val <- range(d$iYear)

prior.ar.prec <- list(prior = "pc.prec", param = c(0.3, 0.01))
rho.priors <- list(a = list(prior = "pc.cor1", param = c(0.95, 0.5)),
                   b = list(prior = "pc.cor0", param = c(0.5,  0.5)))

fit_step4 <- function(rho.prior) {
  inla(Y ~ cYear +
         f(Datasource_4INLA,        model = "iid", hyper = prior.int) +
         f(DatasourceLoc_4INLA,     model = "iid", hyper = prior.int) +
         f(DatasourceLocPlot_4INLA, model = "iid", hyper = prior.int) +
         f(Period_4INLA,            model = "iid", hyper = prior.int) +
         f(Datasource_4INLAslope,        cYear,      model = "iid", hyper = prior.slp) +
         f(DatasourceLoc_4INLAslope,     cYear_loc,  model = "iid", hyper = prior.slp) +
         f(DatasourceLocPlot_4INLAslope, cYear_plot, model = "iid", hyper = prior.slp) +
         f(iYear, model = "ar1", values = seq(val[1], val[2]),
           hyper = list(prec = prior.ar.prec, rho = rho.prior),
           replicate = Plot_ID_rep),
       family = rep("nbinomial", K),
       control.compute = list(config = TRUE),
       control.inla = list(int.strategy = "eb"),
       num.threads = 4,
       data = dl)
}

summarise_step4 <- function(m, tag) {
  hp <- m$summary.hyperpar
  cat("\n--- step 4", tag, "---\n")
  cat("beta:", m$summary.fixed["cYear", "mean"],
      " [", m$summary.fixed["cYear", "0.025quant"], ",", m$summary.fixed["cYear", "0.975quant"], "]\n")
  cat("rho AR1:", hp["Rho for iYear", "mean"],
      " [", hp["Rho for iYear", "0.025quant"], ",", hp["Rho for iYear", "0.975quant"], "]",
      "  SD AR1:", 1 / sqrt(hp["Precision for iYear", "mean"]), "\n")
  cat("SD of slopes  dataset:", sdlev(m, "Datasource_4INLAslope"),
      " location:", sdlev(m, "DatasourceLoc_4INLAslope"),
      " plot:", sdlev(m, "DatasourceLocPlot_4INLAslope"), "\n")

  # total dataset slopes (equal plot weights, as 3b)
  set.seed(1)
  s <- inla.posterior.sample(1000, m)
  B <- get_lat(s, "cYear"); Uds <- get_lat(s, "Datasource_4INLAslope")
  Uloc <- get_lat(s, "DatasourceLoc_4INLAslope"); Upl <- get_lat(s, "DatasourceLocPlot_4INLAslope")
  ps <- sweep(Uds[i_ds, ] + pl$has_loc * Uloc[i_loc, ] + pl$has_plot * Upl[i_pl, ], 2, B, "+")
  dt <- rowsum(ps, pl$Datasource_ID) / as.vector(table(pl$Datasource_ID))
  out <- data.frame(Datasource_ID = rownames(dt), slope = rowMeans(dt),
                    lo = apply(dt, 1, quantile, 0.025), hi = apply(dt, 1, quantile, 0.975))

  # absorbed trend: slope of AR1 posterior mean over each plot's observed years
  ar <- m$summary.random$iYear
  nv <- val[2] - val[1] + 1
  ar$rep  <- rep(seq_len(nrow(ar) / nv), each = nv)
  obs <- unique(d[!is.na(d$NumberRounded), c("Datasource_ID", "Plot_ID_rep", "iYear")])
  obs$ar_mean <- ar$mean[(obs$Plot_ID_rep - 1) * nv + (obs$iYear - val[1] + 1)]
  absorbed <- sapply(split(obs, obs$Plot_ID_rep), function(x)
    if (nrow(x) > 2) unname(coef(lm(ar_mean ~ iYear, x))[2]) else NA)
  # (sapply names become "1.iYear" etc., so take the plot ids from the split)
  ab <- data.frame(Plot_ID_rep = as.integer(names(split(obs, obs$Plot_ID_rep))),
                   absorbed = unname(absorbed))
  ab$Datasource_ID <- obs$Datasource_ID[match(ab$Plot_ID_rep, obs$Plot_ID_rep)]
  ab_ds <- aggregate(absorbed ~ Datasource_ID, ab, mean)
  names(out)[2:4] <- paste0(names(out)[2:4], "_4", tag)
  names(ab_ds)[2] <- paste0("absorbed_4", tag)
  merge(out, ab_ds, all.x = TRUE)
}

for (tag in c("a", "b")) {
  f <- paste0("model_outputs/step4", tag, "_model.rds")
  if (!file.exists(f)) saveRDS(fit_step4(rho.priors[[tag]]), f)
}
step4a <- readRDS("model_outputs/step4a_model.rds")
step4b <- readRDS("model_outputs/step4b_model.rds")

cmp4 <- merge(merge(cmp3c, summarise_step4(step4a, "a")), summarise_step4(step4b, "b"))
for (tag in c("a", "b")) {
  cmp4[[paste0("flip4", tag)]]  <- sign(cmp4$slope) != sign(cmp4[[paste0("slope_4", tag)]])
  cmp4[[paste0("in_ci4", tag)]] <- cmp4$slope >= cmp4[[paste0("lo_4", tag)]] &
                                   cmp4$slope <= cmp4[[paste0("hi_4", tag)]]
}
saveRDS(cmp4, "model_outputs/step4_comparison.rds")

cat("\n=== comparison with step 1 ===\n")
for (v in c("step3b", "4a", "4b")) {
  sl <- if (v == "step3b") cmp4$slope_step3b else cmp4[[paste0("slope_", v)]]
  lo <- if (v == "step3b") cmp4$lo_step3b    else cmp4[[paste0("lo_", v)]]
  hi <- if (v == "step3b") cmp4$hi_step3b    else cmp4[[paste0("hi_", v)]]
  cat(sprintf("%-7s cor %.3f  flips %2d  in CrI %2d/%d  mean CrI width %.4f  cor with 3b %.3f\n",
      v, cor(cmp4$slope, sl), sum(sign(sl) != sign(cmp4$slope)),
      sum(cmp4$slope >= lo & cmp4$slope <= hi), nrow(cmp4), mean(hi - lo),
      cor(sl, cmp4$slope_step3b)))
}
cat("mean |absorbed AR1 trend| per dataset  4a:", mean(abs(cmp4$absorbed_4a), na.rm = TRUE),
    "  4b:", mean(abs(cmp4$absorbed_4b), na.rm = TRUE), "\n")
cat("cor(absorbed, step1 slope)  4a:", cor(cmp4$absorbed_4a, cmp4$slope, use = "complete"),
    "  4b:", cor(cmp4$absorbed_4b, cmp4$slope, use = "complete"), "\n")

cmp4$move4a <- cmp4$slope_4a - cmp4$slope_step3b
print(cmp4[order(-abs(cmp4$move4a)),
           c("Datasource_name", "n_plots", "n_years", "slope", "slope_step3b",
             "slope_4a", "absorbed_4a", "slope_4b", "absorbed_4b", "flip4a", "flip4b")][1:15, ],
      digits = 3)

png("model_outputs/step4_vs_step3b.png", width = 2400, height = 1200, res = 220)
par(mfrow = c(1, 2))
for (tag in c("a", "b")) {
  plot(cmp4$slope_step3b, cmp4[[paste0("slope_4", tag)]], pch = 19,
       col = ifelse(cmp4[[paste0("flip4", tag)]], "red", "black"),
       xlab = "Step 3b (no AR1)", ylab = paste0("Step 4", tag, " (with AR1)"),
       main = paste0("4", tag, ": ", rho.priors[[tag]]$prior, "(",
                     paste(rho.priors[[tag]]$param, collapse = ", "), ")"))
  abline(0, 1); abline(h = 0, v = 0, lty = 3)
}
dev.off()


# STEP 4c: step 3b + iid DATASET x YEAR effect instead of AR1 ##################
# One random effect per dataset-year, shared by all plots/periods of that
# dataset in that year: captures common annual fluctuations (weather years) and
# stops plots of one dataset counting as independent replicates of a year.
# iid -> no memory between years, so it cannot build up a trend the way an AR1
# can. ~1100 latent values instead of ~35,000 for the plot-AR1.
# Diagnostic "absorbed": slope of the posterior-mean year effects over the
# sampled years of each dataset (should be ~0 if they take no trend).

d$DatasetYear  <- interaction(d$Datasource_ID, d$Year, drop = TRUE)
dl$DatasetYear <- d$DatasetYear
cat("\ndataset-years:", nlevels(d$DatasetYear), "\n")

if (file.exists("model_outputs/step4c_model.rds")) {
  step4c <- readRDS("model_outputs/step4c_model.rds")
} else {
step4c <- inla(Y ~ cYear +
                 f(Datasource_4INLA,        model = "iid", hyper = prior.int) +
                 f(DatasourceLoc_4INLA,     model = "iid", hyper = prior.int) +
                 f(DatasourceLocPlot_4INLA, model = "iid", hyper = prior.int) +
                 f(Period_4INLA,            model = "iid", hyper = prior.int) +
                 f(DatasetYear,             model = "iid", hyper = prior.int) +
                 f(Datasource_4INLAslope,        cYear,      model = "iid", hyper = prior.slp) +
                 f(DatasourceLoc_4INLAslope,     cYear_loc,  model = "iid", hyper = prior.slp) +
                 f(DatasourceLocPlot_4INLAslope, cYear_plot, model = "iid", hyper = prior.slp),
               family = rep("nbinomial", K),
               control.compute = list(config = TRUE),
               control.inla = list(int.strategy = "eb"),
               num.threads = 4,
               data = dl)
saveRDS(step4c, "model_outputs/step4c_model.rds")
}

hp <- step4c$summary.hyperpar
cat("\n--- step 4c ---\n")
cat("beta:", step4c$summary.fixed["cYear", "mean"],
    " [", step4c$summary.fixed["cYear", "0.025quant"], ",", step4c$summary.fixed["cYear", "0.975quant"], "]\n")
cat("SD dataset-year effect:", sdlev(step4c, "DatasetYear"), "\n")
cat("SD of slopes  dataset:", sdlev(step4c, "Datasource_4INLAslope"),
    " location:", sdlev(step4c, "DatasourceLoc_4INLAslope"),
    " plot:", sdlev(step4c, "DatasourceLocPlot_4INLAslope"), "\n")

set.seed(1)
smp4c <- inla.posterior.sample(1000, step4c)
B <- get_lat(smp4c, "cYear"); Uds <- get_lat(smp4c, "Datasource_4INLAslope")
Uloc <- get_lat(smp4c, "DatasourceLoc_4INLAslope"); Upl <- get_lat(smp4c, "DatasourceLocPlot_4INLAslope")
ps4c <- sweep(Uds[i_ds, ] + pl$has_loc * Uloc[i_loc, ] + pl$has_plot * Upl[i_pl, ], 2, B, "+")
saveRDS(list(plots = pl, samples = ps4c), "model_outputs/step4c_plot_slope_samples.rds")
dt <- rowsum(ps4c, pl$Datasource_ID) / as.vector(table(pl$Datasource_ID))
s4c <- data.frame(Datasource_ID = rownames(dt), slope_4c = rowMeans(dt),
                  lo_4c = apply(dt, 1, quantile, 0.025), hi_4c = apply(dt, 1, quantile, 0.975))

# absorbed trend by the year effects (sampled years only)
ye <- step4c$summary.random$DatasetYear
dy <- unique(d[!is.na(d$NumberRounded), c("Datasource_ID", "Year", "DatasetYear")])
dy$ye <- ye$mean[match(as.character(dy$DatasetYear), as.character(ye$ID))]
ab4c <- sapply(split(dy, dy$Datasource_ID), function(x)
  if (nrow(x) > 2) unname(coef(lm(ye ~ Year, x))[2]) else NA)
s4c$absorbed_4c <- unname(ab4c[as.character(s4c$Datasource_ID)])

cmp4c <- merge(cmp4, s4c)
cmp4c$flip4c  <- sign(cmp4c$slope) != sign(cmp4c$slope_4c)
cmp4c$in_ci4c <- cmp4c$slope >= cmp4c$lo_4c & cmp4c$slope <= cmp4c$hi_4c
saveRDS(cmp4c, "model_outputs/step4c_comparison.rds")

cat("\n=== comparison with step 1 ===\n")
for (v in c("step3b", "4b", "4c")) {
  sl <- cmp4c[[paste0("slope_", v)]]; lo <- cmp4c[[paste0("lo_", v)]]; hi <- cmp4c[[paste0("hi_", v)]]
  cat(sprintf("%-7s cor %.3f  flips %2d  in CrI %2d/%d  mean CrI width %.4f  cor with 3b %.3f\n",
      v, cor(cmp4c$slope, sl), sum(sign(sl) != sign(cmp4c$slope)),
      sum(cmp4c$slope >= lo & cmp4c$slope <= hi), nrow(cmp4c), mean(hi - lo),
      cor(sl, cmp4c$slope_step3b)))
}
cat("mean |absorbed| per dataset  4c:", mean(abs(cmp4c$absorbed_4c), na.rm = TRUE),
    "  4b (AR1):", mean(abs(cmp4c$absorbed_4b), na.rm = TRUE), "\n")
cat("cor(absorbed, step1 slope)  4c:", cor(cmp4c$absorbed_4c, cmp4c$slope, use = "complete"),
    "  4b:", cor(cmp4c$absorbed_4b, cmp4c$slope, use = "complete"), "\n")

cmp4c$wid3b <- cmp4c$hi_step3b - cmp4c$lo_step3b
cmp4c$wid4c <- cmp4c$hi_4c - cmp4c$lo_4c
print(cmp4c[order(-abs(cmp4c$slope_4c - cmp4c$slope_step3b)),
            c("Datasource_name", "n_plots", "n_years", "slope", "slope_step3b", "slope_4b",
              "slope_4c", "lo_4c", "hi_4c", "wid3b", "wid4c", "absorbed_4c", "flip4c")][1:15, ],
      digits = 3)

png("model_outputs/step4c_vs_step1.png", width = 1600, height = 1600, res = 250)
plot(cmp4c$slope, cmp4c$slope_4c, pch = 19,
     col = ifelse(cmp4c$flip4c, "red", ifelse(cmp4c$n_plots == 1, "steelblue", "black")),
     xlab = "Step 1: per-dataset GLM slope", ylab = "Step 4c: mean plot slope",
     main = "Step 4c (dataset x year iid) vs step 1")
segments(cmp4c$slope, cmp4c$lo_4c, cmp4c$slope, cmp4c$hi_4c, col = "grey")
abline(0, 1); abline(h = 0, v = 0, lty = 3)
dev.off()

# CONTINENT MODELS: moved to "continent models step by step.R" (2026-12-02)
