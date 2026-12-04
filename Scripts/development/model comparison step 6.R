# STEP 6: compare the year-noise structures on the real data (2026-12-03)
#   4b: step 3b + AR1 per plot           (rho prior pc.cor0(0.5, 0.5))
#   4c: step 3b + iid dataset x year
#   4d: step 3b + both terms
#   4c_tw: 4c with a Tweedie likelihood (per-dataset p and phi) instead of nbinomial
# Refits with WAIC and CPO switched on (the saved step-4 models do not have them).
# Same data, priors and settings as in "random slopes step by step.R".
#
# Usage (each fit in its own R process, system library):
#   Rscript --no-init-file "Scripts/development/model comparison step 6.R" fit 4c
#   Rscript --no-init-file "Scripts/development/model comparison step 6.R" fit 4b
#   Rscript --no-init-file "Scripts/development/model comparison step 6.R" fit 4d
#   Rscript --no-init-file "Scripts/development/model comparison step 6.R" fit 4c_tw
#   Rscript --no-init-file "Scripts/development/model comparison step 6.R" summary

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
suppressMessages(library(INLA))

d <- readRDS(paths$pollinator_data)

# data structure, as in steps 3b / 4 ##########################################
K  <- length(unique(d$Datasource_ID))
ds <- as.integer(factor(d$Datasource_ID))
Y  <- matrix(NA, nrow(d), K)
Y[cbind(seq_len(nrow(d)), ds)] <- d$NumberRounded
nloc_ds  <- ave(as.integer(factor(d$DatasourceLoc_4INLA)), d$Datasource_ID,
                FUN = function(x) length(unique(x)))
nplt_loc <- ave(as.integer(factor(d$DatasourceLocPlot_4INLA)), d$DatasourceLoc_4INLA,
                FUN = function(x) length(unique(x)))
d$has_loc     <- as.integer(nloc_ds  > 1)
d$has_plot    <- as.integer(nplt_loc > 1)
d$cYear_loc   <- d$cYear * d$has_loc
d$cYear_plot  <- d$cYear * d$has_plot
d$Plot_ID_rep <- match(d$Plot_ID, sort(unique(d$Plot_ID)))
d$DatasetYear <- interaction(d$Datasource_ID, d$Year, drop = TRUE)
val <- range(d$iYear)
dl <- as.list(d); dl$Y <- Y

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
t_dy <- "f(DatasetYear, model = 'iid', hyper = prior.int)"
t_ar <- "f(iYear, model = 'ar1', values = seq(val[1], val[2]), hyper = prior.ar, replicate = Plot_ID_rep)"
forms <- list("4b" = paste(base, "+", t_ar),
              "4c" = paste(base, "+", t_dy),
              "4d" = paste(base, "+", t_dy, "+", t_ar),
              "4c_tw"  = paste(base, "+", t_dy),   # 4c, Tweedie, p and phi estimated per dataset (slow: ~100 hyperpars)
              "4c_twb" = paste(base, "+", t_dy),   # 4c, Tweedie, p fixed at 1.5, phi per dataset, offset log(exp(8))
              "4c_twa" = paste(base, "+", t_dy))   # 4c, Tweedie, p fixed at 1.5, ONE family (single phi), offset
# Tweedie priors: INLA defaults pin phi near 1 (loggamma(100,100)) and p near 1.5 (normal, prec 100),
# far too tight for counts up to ~5e5. Vague normals on the internal scales instead.
prior.tw  <- list(hyper = list(p   = list(prior = "normal", param = c(0, 0.5)),                # sd 1.4 on logit(p - 1)
                               phi = list(prior = "normal", param = c(0, 0.01), initial = 0)))  # sd 10 on log(phi)
prior.twb <- list(hyper = list(p   = list(fixed = TRUE, initial = 0),                           # internal 0 = p 1.5
                               phi = list(prior = "normal", param = c(0, 0.01), initial = 0)))
# offset: shifts the linear predictor to the data scale (mean count ~2800 ~ exp(8)) so the optimiser
# starts near the data; it only changes the intercept, not the slopes or random effects
dl$E <- rep(exp(8), nrow(d))

out <- function(mod) sprintf("model_outputs/step6_model_%s.rds", mod)

# FIT ##########################################################################
if (mode == "fit") {
  mod <- args[2]
  t0 <- Sys.time()
  tw  <- grepl("_tw", mod)
  off <- if (mod %in% c("4c_twa", "4c_twb")) log(dl$E) else NULL
  cf  <- if (tw) rep(list(prior.tw), K) else rep(list(list()), K)   # one (empty) entry per family
  fam <- rep(if (tw) "tweedie" else "nbinomial", K)
  if (mod %in% c("4c_twa", "4c_twb")) {
    # start values for log(phi): the full model crashed when all 47 phi started at 1, while single-dataset
    # fits give phi ~ 13-250. Quick per-dataset pre-fits (cached) supply the start values.
    pf <- "model_outputs/step6_tw_phi_init.rds"
    if (!file.exists(pf)) {
      lphi <- sapply(sort(unique(ds)), function(k) {
        s <- d[ds == k & !is.na(d$NumberRounded), ]; s$E <- mean(s$NumberRounded)
        tryCatch(log(inla(NumberRounded ~ cYear + f(DatasourceLocPlot_4INLA, model = "iid"), family = "tweedie",
                          data = s, offset = log(E), control.family = prior.twb,
                          control.inla = list(int.strategy = "eb"), num.threads = 4)$summary.hyperpar[1, "mode"]),
                 error = function(e) NA)
      })
      lphi[is.na(lphi)] <- median(lphi, na.rm = TRUE)
      saveRDS(lphi, pf)
    }
    lphi <- readRDS(pf)
    cat("pre-fit phi per dataset:", round(summary(exp(lphi)), 1), "\n")
    mk <- function(init) { h <- prior.twb; h$hyper$phi$initial <- init; h }
    if (mod == "4c_twb") cf <- lapply(lphi, mk)
    if (mod == "4c_twa") { cf <- mk(median(lphi)); fam <- "tweedie"; dl$Y <- d$NumberRounded }
  }
  fit <- inla(as.formula(forms[[mod]]),
              family = fam,
              control.family = cf,
              offset = off,
              control.compute = list(config = TRUE, waic = TRUE, cpo = TRUE),
              control.inla = list(int.strategy = "eb"),
              num.threads = 4, data = dl)
  saveRDS(fit, out(mod))
  cat(mod, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}

# SUMMARY ######################################################################
if (mode == "summary") {
  mods <- c("4b", "4c", "4d")
  fits <- lapply(setNames(mods, mods), function(m) readRDS(out(m)))
  obs  <- !is.na(d$NumberRounded)

  # model fit
  tab <- do.call(rbind, lapply(mods, function(m) {
    f <- fits[[m]]
    cpo <- f$cpo$cpo[obs]
    data.frame(model = m, WAIC = f$waic$waic, p_eff = f$waic$p.eff,
               LPML = sum(log(cpo), na.rm = TRUE),
               cpo_failures = sum(f$cpo$failure[obs] > 0, na.rm = TRUE),
               cpo_NA = sum(is.na(cpo)))
  }))
  tab$dWAIC <- tab$WAIC - min(tab$WAIC)
  tab$dLPML <- tab$LPML - max(tab$LPML)
  cat("\nModel fit (observed rows:", sum(obs), "):\n"); print(tab, digits = 6, row.names = FALSE)

  # pairwise difference in log CPO with its SE (as for elpd differences)
  lc <- sapply(fits, function(f) log(f$cpo$cpo[obs]))
  ok <- complete.cases(lc)
  cat("\nPairwise sum of log CPO differences (", sum(ok), "rows with CPO in all models):\n")
  for (p in list(c("4d", "4b"), c("4d", "4c"), c("4b", "4c"))) {
    dd <- lc[ok, p[1]] - lc[ok, p[2]]
    cat(sprintf("  %s - %s: %9.1f  (SE %6.1f)\n", p[1], p[2], sum(dd), sqrt(sum(ok)) * sd(dd)))
  }
  # same per dataset: which datasets drive the difference
  cat("\nlog CPO difference 4b - 4c per dataset (top 10 by size):\n")
  dd <- tapply(lc[ok, "4b"] - lc[ok, "4c"], d$Datasource_name[obs][ok], sum)
  print(round(sort(dd[order(-abs(dd))][1:10]), 1))

  # parameters
  sdl <- function(f, term) { h <- f$summary.hyperpar; r <- paste("Precision for", term)
                             if (r %in% rownames(h)) 1 / sqrt(h[r, "mean"]) else NA }
  par <- do.call(rbind, lapply(mods, function(m) {
    f <- fits[[m]]; fx <- f$summary.fixed["cYear", ]; h <- f$summary.hyperpar
    data.frame(model = m, beta = fx$mean, lo = fx$`0.025quant`, hi = fx$`0.975quant`,
               pct_yr = 100 * (exp(fx$mean) - 1),
               sd_ds = sdl(f, "Datasource_4INLAslope"), sd_loc = sdl(f, "DatasourceLoc_4INLAslope"),
               sd_plot = sdl(f, "DatasourceLocPlot_4INLAslope"),
               sd_dsyear = sdl(f, "DatasetYear"), sd_ar1 = sdl(f, "iYear"),
               rho = if ("Rho for iYear" %in% rownames(h)) h["Rho for iYear", "mean"] else NA)
  }))
  cat("\nGlobal trend and variance components:\n"); print(par, digits = 3, row.names = FALSE)

  # dataset slopes (mean of plot slopes, equal plot weights)
  pl <- unique(d[, c("Datasource_ID", "Datasource_name", "Datasource_4INLAslope", "DatasourceLoc_4INLAslope",
                     "DatasourceLocPlot_4INLAslope", "has_loc", "has_plot")])
  get_lat <- function(smp, name) {
    rn <- rownames(smp[[1]]$latent); idx <- startsWith(rn, paste0(name, ":"))
    sapply(smp, function(s) s$latent[idx, 1])
  }
  slopes <- lapply(mods, function(m) {
    f <- fits[[m]]; sr <- f$summary.random
    i_ds  <- match(as.character(pl$Datasource_4INLAslope),        as.character(sr$Datasource_4INLAslope$ID))
    i_loc <- match(as.character(pl$DatasourceLoc_4INLAslope),     as.character(sr$DatasourceLoc_4INLAslope$ID))
    i_pl  <- match(as.character(pl$DatasourceLocPlot_4INLAslope), as.character(sr$DatasourceLocPlot_4INLAslope$ID))
    set.seed(1)
    s <- inla.posterior.sample(1000, f, selection = list(cYear = 1, Datasource_4INLAslope = 0,
                                 DatasourceLoc_4INLAslope = 0, DatasourceLocPlot_4INLAslope = 0))
    B  <- get_lat(s, "cYear")
    ps <- sweep(get_lat(s, "Datasource_4INLAslope")[i_ds, ] +
                pl$has_loc  * get_lat(s, "DatasourceLoc_4INLAslope")[i_loc, ] +
                pl$has_plot * get_lat(s, "DatasourceLocPlot_4INLAslope")[i_pl, ], 2, B, "+")
    dt <- rowsum(ps, pl$Datasource_ID) / as.vector(table(pl$Datasource_ID))
    o <- data.frame(Datasource_ID = rownames(dt), est = rowMeans(dt),
                    lo = apply(dt, 1, quantile, 0.025), hi = apply(dt, 1, quantile, 0.975))
    names(o)[-1] <- paste0(names(o)[-1], "_", m)
    o
  })
  sl <- Reduce(merge, slopes)
  ref <- readRDS("model_outputs/step1_reference_slopes.rds")[, c("Datasource_ID", "Datasource_name", "n_plots", "slope")]
  sl <- merge(ref, sl)
  saveRDS(list(fit = tab, par = par, slopes = sl), "model_outputs/step6_comparison.rds")

  cat("\nDataset slopes: correlations\n")
  print(round(cor(sl[, c("slope", "est_4b", "est_4c", "est_4d")]), 3))
  for (m in mods) {
    lo <- sl[[paste0("lo_", m)]]; hi <- sl[[paste0("hi_", m)]]
    cat(sprintf("%s: mean CrI width %.4f | CrI excludes 0: %d of %d (neg %d, pos %d)\n", m,
                mean(hi - lo), sum(lo > 0 | hi < 0), nrow(sl), sum(hi < 0), sum(lo > 0)))
  }
  cat("\nLargest differences 4d vs 4c:\n")
  sl$diff <- sl$est_4d - sl$est_4c
  print(sl[order(-abs(sl$diff)), c("Datasource_name", "n_plots", "slope", "est_4b", "est_4c", "est_4d",
                                   "lo_4d", "hi_4d")][1:10, ], digits = 3, row.names = FALSE)
}
