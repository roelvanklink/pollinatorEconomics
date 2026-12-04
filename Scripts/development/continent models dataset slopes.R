# Dataset-level slopes from the two continent models, memory-light (2026-12-02)
# Run once per model in a fresh R process, then once with "combine":
#   Rscript --no-init-file "Scripts/development/continent models dataset slopes.R" 4c
#   Rscript --no-init-file "Scripts/development/continent models dataset slopes.R" 4b
#   Rscript --no-init-file "Scripts/development/continent models dataset slopes.R" combine
# inla.posterior.sample(..., selection = ...) only stores the slope terms
# (continent slopes + dataset/location/plot random slopes), not the AR1 field,
# year effects or intercepts -> far less memory than full samples.

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
arg <- commandArgs(trailingOnly = TRUE)[1]

d <- readRDS(paths$pollinator_data)

# same data preparation as in "continent models step by step.R"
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
plc <- unique(dc[, c("Datasource_ID", "Datasource_name", "Continent2", "Datasource_4INLAslope",
                     "DatasourceLoc_4INLAslope", "DatasourceLocPlot_4INLAslope", "has_loc", "has_plot")])

get_lat <- function(smp, name) {
  rn  <- rownames(smp[[1]]$latent)
  idx <- startsWith(rn, paste0(name, ":"))
  sapply(smp, function(s) s$latent[idx, 1])
}

if (arg %in% c("4c", "4b")) {
  suppressMessages(library(INLA))
  m <- readRDS(paste0("model_outputs/continent_model_", arg, ".rds"))
  sr <- m$summary.random
  j_ds  <- match(as.character(plc$Datasource_4INLAslope),        as.character(sr$Datasource_4INLAslope$ID))
  j_loc <- match(as.character(plc$DatasourceLoc_4INLAslope),     as.character(sr$DatasourceLoc_4INLAslope$ID))
  j_pl  <- match(as.character(plc$DatasourceLocPlot_4INLAslope), as.character(sr$DatasourceLocPlot_4INLAslope$ID))
  stopifnot(!anyNA(c(j_ds, j_loc, j_pl)))

  sel <- c(setNames(as.list(rep(1, length(cont_cols))), cont_cols),
           list(Datasource_4INLAslope = 0, DatasourceLoc_4INLAslope = 0,
                DatasourceLocPlot_4INLAslope = 0))           # 0 = all elements
  set.seed(1)
  s <- inla.posterior.sample(1000, m, selection = sel)
  rm(m); invisible(gc())

  Bc <- t(sapply(cont_cols, function(cc) get_lat(s, cc)))     # continents x samples
  ps <- Bc[match(paste0("cYear_", make.names(plc$Continent2)), cont_cols), ] +
        get_lat(s, "Datasource_4INLAslope")[j_ds, ] +
        plc$has_loc  * get_lat(s, "DatasourceLoc_4INLAslope")[j_loc, ] +
        plc$has_plot * get_lat(s, "DatasourceLocPlot_4INLAslope")[j_pl, ]
  dt <- rowsum(ps, plc$Datasource_ID) / as.vector(table(plc$Datasource_ID))
  out <- data.frame(Datasource_ID = rownames(dt), slope = rowMeans(dt),
                    lo = apply(dt, 1, quantile, 0.025), hi = apply(dt, 1, quantile, 0.975))
  saveRDS(out, paste0("model_outputs/continent_model_", arg, "_dataset_slopes.rds"))
  cat("done", arg, "\n")
}

if (arg == "combine") {
  a <- readRDS("model_outputs/continent_model_4c_dataset_slopes.rds"); names(a)[-1] <- paste0(names(a)[-1], "_4c")
  b <- readRDS("model_outputs/continent_model_4b_dataset_slopes.rds"); names(b)[-1] <- paste0(names(b)[-1], "_4b")
  ref <- readRDS("model_outputs/step1_reference_slopes.rds")[, c("Datasource_ID", "n_plots", "slope", "se")]
  names(ref)[3:4] <- c("slope_step1", "se_step1")
  ok <- !is.na(d$NumberRounded)
  nyr <- tapply(d$Year[ok], d$Datasource_ID[ok], function(y) length(unique(y)))
  ref$sampled_years <- as.vector(nyr[as.character(ref$Datasource_ID)])
  x <- merge(merge(unique(plc[, c("Datasource_ID", "Datasource_name", "Continent2")]), merge(a, b)), ref)

  x$flip_4c <- sign(x$slope_4c) != sign(x$slope_step1)
  x$flip_4b <- sign(x$slope_4b) != sign(x$slope_step1)
  x$in_4c <- x$slope_step1 >= x$lo_4c & x$slope_step1 <= x$hi_4c
  x$in_4b <- x$slope_step1 >= x$lo_4b & x$slope_step1 <= x$hi_4b
  saveRDS(x, "model_outputs/continent_models_dataset_comparison.rds")

  cat("datasets:", nrow(x), "\n")
  cat(sprintf("cor(4c, 4b) %.3f | cor(4c, step1) %.3f | cor(4b, step1) %.3f\n",
              cor(x$slope_4c, x$slope_4b), cor(x$slope_4c, x$slope_step1), cor(x$slope_4b, x$slope_step1)))
  cat(sprintf("sign flips vs step1: 4c %d, 4b %d | 4c vs 4b sign differs: %d\n",
              sum(x$flip_4c), sum(x$flip_4b), sum(sign(x$slope_4c) != sign(x$slope_4b))))
  cat(sprintf("step1 inside 95%% CrI: 4c %d, 4b %d | mean CrI width: 4c %.4f, 4b %.4f\n",
              sum(x$in_4c), sum(x$in_4b), mean(x$hi_4c - x$lo_4c), mean(x$hi_4b - x$lo_4b)))

  f <- function(m, l, h) sprintf("%+.3f [%+.3f, %+.3f]", m, l, h)
  tab <- data.frame(Continent = x$Continent2, Dataset = x$Datasource_name,
                    Plots = x$n_plots, Years = x$sampled_years,
                    Step1 = sprintf("%+.3f", x$slope_step1),
                    `4c [95% CrI]` = f(x$slope_4c, x$lo_4c, x$hi_4c),
                    `4b [95% CrI]` = f(x$slope_4b, x$lo_4b, x$hi_4b),
                    Flag = ifelse(sign(x$slope_4c) != sign(x$slope_4b), "4c/4b differ",
                           ifelse(x$flip_4c | x$flip_4b, "flip vs step1", "")),
                    check.names = FALSE)
  tab <- tab[order(tab$Continent, x$slope_step1), ]
  write.csv(tab, "model_outputs/continent_models_dataset_comparison.csv", row.names = FALSE)
  print(tab, row.names = FALSE)
}
