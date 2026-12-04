# STEP 5: simulation with known slopes on the real pollinator data structure
# (2026-12-02). Question: do the models recover the true slopes, and are the
# 95% CrIs calibrated?
#
# Usage (each call in a fresh R process, system library):
#   Rscript --no-init-file "Scripts/development/simulation step 5.R" setup
#   Rscript --no-init-file "Scripts/development/simulation step 5.R" run <scenario> <rep_from> <rep_to> [models]
#       scenario: S1 = year noise is iid dataset x year (what 4c assumes)
#                 S2 = year noise is AR1 per plot     (what 4b assumes)
#       models:   comma list from 3b,4c,4b   (default 3b,4c; 4b takes ~25 min per fit)
#   Rscript --no-init-file "Scripts/development/simulation step 5.R" summary
#
# Generating model (on the observed rows only; NA-count rows dropped):
#   log mu = fitted intercept part of step 4c (fixed + dataset + location + plot + Period)
#          + (beta + u_dataset + has_loc*u_location + has_plot*u_plot) * cYear
#          + year noise (S1 or S2)
#   count ~ NB(mu, size of that dataset, taken from step 4c)
#   beta and the slope SDs are taken from step 4c; the u's are drawn fresh per replicate.
# Truth per dataset = unweighted mean of its true plot slopes (the same estimand
# the models report: equal plot weights).
# Note for S2: the truth is the UNDERLYING slope, i.e. without the drift the AR1
# noise adds within a series.

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
dir.create("model_outputs/simulation", showWarnings = FALSE)
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]

d <- readRDS(paths$pollinator_data)
d <- d[!is.na(d$NumberRounded), ]          # simulate only sampled rows
d <- droplevels(d)

# data structure (as in step 3b / 4c) ##########################################
nloc <- ave(as.integer(factor(d$DatasourceLoc_4INLA)), d$Datasource_ID, FUN = function(x) length(unique(x)))
nplt <- ave(as.integer(factor(d$DatasourceLocPlot_4INLA)), d$DatasourceLoc_4INLA, FUN = function(x) length(unique(x)))
d$has_loc     <- as.integer(nloc > 1)
d$has_plot    <- as.integer(nplt > 1)
d$cYear_loc   <- d$cYear * d$has_loc
d$cYear_plot  <- d$cYear * d$has_plot
d$DatasetYear <- interaction(d$Datasource_ID, d$Year, drop = TRUE)
d$Plot_ID_rep <- match(d$Plot_ID, sort(unique(d$Plot_ID)))
val <- range(d$iYear)
K   <- length(unique(d$Datasource_ID))
ds  <- as.integer(factor(d$Datasource_ID))   # column k = k-th level of factor(Datasource_ID)

pl <- unique(d[, c("Datasource_ID", "Datasource_4INLAslope", "DatasourceLoc_4INLAslope",
                   "DatasourceLocPlot_4INLAslope", "has_loc", "has_plot")])

# SETUP: extract generating parameters from the fitted step 4c model ##########
if (mode == "setup") {
  m <- readRDS("model_outputs/step4c_model.rds")
  sr <- m$summary.random
  # NA index (e.g. Period_4INLA in single-period datasets) = no effect in INLA -> 0
  pick <- function(term, col) {
    v <- sr[[term]]$mean[match(as.character(d[[col]]), as.character(sr[[term]]$ID))]
    stopifnot(!anyNA(v[!is.na(d[[col]])]))            # every non-NA index must be found
    v[is.na(d[[col]])] <- 0
    v
  }
  eta_int <- m$summary.fixed["(Intercept)", "mean"] +
    pick("Datasource_4INLA", "Datasource_4INLA") + pick("DatasourceLoc_4INLA", "DatasourceLoc_4INLA") +
    pick("DatasourceLocPlot_4INLA", "DatasourceLocPlot_4INLA") + pick("Period_4INLA", "Period_4INLA")
  stopifnot(!anyNA(eta_int))
  hp <- m$summary.hyperpar
  sd_of <- function(term) 1 / sqrt(hp[paste("Precision for", term), "mean"])
  size <- hp[grepl("^size for the nbinomial", rownames(hp)), "mean"]
  stopifnot(length(size) == K)
  par <- list(eta_int = eta_int, beta = m$summary.fixed["cYear", "mean"],
              sd_ds = sd_of("Datasource_4INLAslope"), sd_loc = sd_of("DatasourceLoc_4INLAslope"),
              sd_plot = sd_of("DatasourceLocPlot_4INLAslope"), sd_year = sd_of("DatasetYear"),
              size = size,
              # AR1 noise for S2, from step 4b (global model)
              ar_rho = 0.69, ar_sd = 0.38)
  saveRDS(par, "model_outputs/simulation/sim_params.rds")
  str(par[-1])
  q()
}

# SIMULATE + FIT ###############################################################
if (mode == "run") {
  suppressMessages(library(INLA))
  par      <- readRDS("model_outputs/simulation/sim_params.rds")
  scenario <- args[2]
  reps     <- as.integer(args[3]):as.integer(args[4])
  models   <- if (length(args) >= 5) strsplit(args[5], ",")[[1]] else c("3b", "4c")

  prior.int <- list(prec = list(prior = "pc.prec", param = c(1,    0.5)))
  prior.slp <- list(prec = list(prior = "pc.prec", param = c(0.05, 0.5)))
  prior.ar  <- list(prec = list(prior = "pc.prec", param = c(0.3,  0.01)),
                    rho  = list(prior = "pc.cor0", param = c(0.5,  0.5)))
  base <- paste(
    "Y ~ cYear +",
    "f(Datasource_4INLA,        model = 'iid', hyper = prior.int) +",
    "f(DatasourceLoc_4INLA,     model = 'iid', hyper = prior.int) +",
    "f(DatasourceLocPlot_4INLA, model = 'iid', hyper = prior.int) +",
    "f(Period_4INLA,            model = 'iid', hyper = prior.int) +",
    "f(Datasource_4INLAslope,        cYear,      model = 'iid', hyper = prior.slp) +",
    "f(DatasourceLoc_4INLAslope,     cYear_loc,  model = 'iid', hyper = prior.slp) +",
    "f(DatasourceLocPlot_4INLAslope, cYear_plot, model = 'iid', hyper = prior.slp)")
  forms <- list(
    "3b" = base,
    "4c" = paste(base, "+ f(DatasetYear, model = 'iid', hyper = prior.int)"),
    "4b" = paste(base, "+ f(iYear, model = 'ar1', values = seq(val[1], val[2]), hyper = prior.ar, replicate = Plot_ID_rep)"))

  get_lat <- function(smp, name) {
    rn  <- rownames(smp[[1]]$latent)
    idx <- startsWith(rn, paste0(name, ":"))
    sapply(smp, function(s) s$latent[idx, 1])
  }
  lev <- function(col) levels(factor(d[[col]]))

  for (r in reps) {
    out_file <- sprintf("model_outputs/simulation/sim_%s_rep%03d.rds", scenario, r)
    if (file.exists(out_file)) next
    set.seed(1000 * match(scenario, c("S1", "S2")) + r)

    # true slopes
    u_ds   <- setNames(rnorm(length(lev("Datasource_4INLAslope")),        0, par$sd_ds),   lev("Datasource_4INLAslope"))
    u_loc  <- setNames(rnorm(length(lev("DatasourceLoc_4INLAslope")),     0, par$sd_loc),  lev("DatasourceLoc_4INLAslope"))
    u_plot <- setNames(rnorm(length(lev("DatasourceLocPlot_4INLAslope")), 0, par$sd_plot), lev("DatasourceLocPlot_4INLAslope"))
    slope_row <- par$beta + u_ds[as.character(d$Datasource_4INLAslope)] +
                 d$has_loc  * u_loc[as.character(d$DatasourceLoc_4INLAslope)] +
                 d$has_plot * u_plot[as.character(d$DatasourceLocPlot_4INLAslope)]

    # year noise
    if (scenario == "S1") {
      ye <- rnorm(nlevels(d$DatasetYear), 0, par$sd_year)
      noise <- ye[as.integer(d$DatasetYear)]
    } else {                               # stationary AR1 per plot over the full year index
      nyr <- val[2] - val[1] + 1; np <- max(d$Plot_ID_rep)
      ar <- matrix(NA, np, nyr)
      ar[, 1] <- rnorm(np, 0, par$ar_sd)
      for (t in 2:nyr) ar[, t] <- par$ar_rho * ar[, t - 1] +
                                  rnorm(np, 0, par$ar_sd * sqrt(1 - par$ar_rho^2))
      noise <- ar[cbind(d$Plot_ID_rep, d$iYear - val[1] + 1)]
    }

    mu <- exp(par$eta_int + slope_row * d$cYear + noise)
    y  <- rnbinom(nrow(d), mu = mu, size = par$size[ds])

    # truth per dataset = mean of true plot slopes
    true_plot <- par$beta + u_ds[as.character(pl$Datasource_4INLAslope)] +
                 pl$has_loc  * u_loc[as.character(pl$DatasourceLoc_4INLAslope)] +
                 pl$has_plot * u_plot[as.character(pl$DatasourceLocPlot_4INLAslope)]
    truth <- data.frame(Datasource_ID = names(tapply(true_plot, pl$Datasource_ID, mean)),
                        true = as.vector(tapply(true_plot, pl$Datasource_ID, mean)))

    Y <- matrix(NA, nrow(d), K); Y[cbind(seq_len(nrow(d)), ds)] <- y
    dl <- as.list(d); dl$Y <- Y

    res <- list(truth = truth, beta_true = par$beta)
    for (mod in models) {
      t0 <- Sys.time()
      fit <- tryCatch(inla(as.formula(forms[[mod]]),
                           family = rep("nbinomial", K),
                           control.compute = list(config = TRUE),
                           control.inla = list(int.strategy = "eb"),
                           num.threads = 4, data = dl),
                      error = function(e) NULL)
      if (is.null(fit)) { res[[mod]] <- "failed"; next }
      sr <- fit$summary.random
      i_ds  <- match(as.character(pl$Datasource_4INLAslope),        as.character(sr$Datasource_4INLAslope$ID))
      i_loc <- match(as.character(pl$DatasourceLoc_4INLAslope),     as.character(sr$DatasourceLoc_4INLAslope$ID))
      i_pl  <- match(as.character(pl$DatasourceLocPlot_4INLAslope), as.character(sr$DatasourceLocPlot_4INLAslope$ID))
      s <- inla.posterior.sample(1000, fit, selection = list(cYear = 1, Datasource_4INLAslope = 0,
                                   DatasourceLoc_4INLAslope = 0, DatasourceLocPlot_4INLAslope = 0))
      B  <- get_lat(s, "cYear")
      ps <- sweep(get_lat(s, "Datasource_4INLAslope")[i_ds, ] +
                  pl$has_loc  * get_lat(s, "DatasourceLoc_4INLAslope")[i_loc, ] +
                  pl$has_plot * get_lat(s, "DatasourceLocPlot_4INLAslope")[i_pl, ], 2, B, "+")
      dt <- rowsum(ps, pl$Datasource_ID) / as.vector(table(pl$Datasource_ID))
      res[[mod]] <- list(
        datasets = data.frame(Datasource_ID = rownames(dt), est = rowMeans(dt),
                              lo = apply(dt, 1, quantile, 0.025), hi = apply(dt, 1, quantile, 0.975)),
        beta = fit$summary.fixed["cYear", c("mean", "0.025quant", "0.975quant")],
        hyper = fit$summary.hyperpar[grepl("^Precision|^Rho", rownames(fit$summary.hyperpar)), "mean", drop = FALSE],
        minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
      rm(fit, s); invisible(gc())
    }
    saveRDS(res, out_file)
    cat(scenario, "rep", r, "done:", paste(sprintf("%s %.1f min", models,
        sapply(models, function(m) if (is.list(res[[m]])) res[[m]]$minutes else NA)), collapse = ", "), "\n")
  }
}

# SUMMARY ######################################################################
if (mode == "summary") {
  files <- list.files("model_outputs/simulation", "^sim_S[12]_rep", full.names = TRUE)
  ref <- readRDS("model_outputs/step1_reference_slopes.rds")[, c("Datasource_ID", "Datasource_name", "n_plots")]
  nyr <- tapply(d$Year, d$Datasource_ID, function(y) length(unique(y)))
  ref$sampled_years <- as.vector(nyr[as.character(ref$Datasource_ID)])
  ref$type <- ifelse(ref$sampled_years <= 3, "resurvey (<=3 yrs)",
              ifelse(ref$n_plots == 1, "single plot", "multi-plot"))

  rows <- list(); betas <- list()
  for (f in files) {
    r <- readRDS(f); sc <- sub(".*sim_(S[12])_rep.*", "\\1", f); rep <- as.integer(sub(".*rep(\\d+).*", "\\1", f))
    for (mod in setdiff(names(r), c("truth", "beta_true"))) {
      if (!is.list(r[[mod]])) next
      x <- merge(r$truth, r[[mod]]$datasets)
      x$scenario <- sc; x$rep <- rep; x$model <- mod
      rows[[length(rows) + 1]] <- x
      b <- r[[mod]]$beta
      betas[[length(betas) + 1]] <- data.frame(scenario = sc, rep = rep, model = mod, true = r$beta_true,
                                               est = b[[1]], lo = b[[2]], hi = b[[3]])
    }
  }
  a <- merge(do.call(rbind, rows), ref)
  b <- do.call(rbind, betas)
  a$err <- a$est - a$true
  a$cover <- a$true >= a$lo & a$true <= a$hi
  a$wrong_sign_sure <- (a$lo > 0 & a$true < 0) | (a$hi < 0 & a$true > 0)   # CrI excludes 0 on the wrong side
  saveRDS(list(datasets = a, beta = b), "model_outputs/simulation/summary.rds")

  a$err2 <- a$err^2; a$width <- a$hi - a$lo
  agg <- function(by) {
    o <- aggregate(a[, c("err", "err2", "cover", "width", "wrong_sign_sure")], a[by], mean)
    names(o)[names(o) == "err"] <- "bias"; o$rmse <- sqrt(o$err2); o$err2 <- NULL
    names(o)[names(o) == "cover"] <- "coverage"
    o
  }
  cat("\nReplicates per scenario x model:\n"); print(table(b$scenario, b$model))
  cat("\nDataset slopes, overall:\n")
  print(agg(c("scenario", "model")), digits = 3, row.names = FALSE)
  cat("\nDataset slopes by dataset type:\n")
  t <- agg(c("scenario", "type", "model"))
  print(t[order(t$scenario, t$type, t$model), ], digits = 3, row.names = FALSE)
  cat("\nGlobal beta:\n")
  b$cover <- b$true >= b$lo & b$true <= b$hi
  print(aggregate(cbind(bias = est - true, coverage = cover, width = hi - lo) ~ scenario + model, b, mean),
        digits = 3, row.names = FALSE)
}
