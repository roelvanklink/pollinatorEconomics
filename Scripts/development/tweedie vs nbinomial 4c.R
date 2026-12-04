# Compare model 4c (nbinomial) with the same model under a Tweedie likelihood (4c_tw) (2026-12-03)
# Both fitted by "model comparison step 6.R".
# Usage: Rscript --no-init-file "Scripts/development/tweedie vs nbinomial 4c.R" [4c_twb | 4c_tw]
#
# Caveat on WAIC / LPML: for y > 0 the Tweedie contributes a density, the nbinomial a
# probability mass. For integer counts the density at y approximates the mass on [y-0.5, y+0.5]
# when counts are large (median count here ~640), so the comparison is approximate, not exact.

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
suppressMessages(library(INLA))
d <- readRDS(paths$pollinator_data)
nloc_ds  <- ave(as.integer(factor(d$DatasourceLoc_4INLA)), d$Datasource_ID, FUN = function(x) length(unique(x)))
nplt_loc <- ave(as.integer(factor(d$DatasourceLocPlot_4INLA)), d$DatasourceLoc_4INLA, FUN = function(x) length(unique(x)))
d$has_loc  <- as.integer(nloc_ds  > 1)
d$has_plot <- as.integer(nplt_loc > 1)
obs <- !is.na(d$NumberRounded)

tw_mod <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(tw_mod)) tw_mod <- "4c_twb"
mods <- c(nb = "4c", tw = tw_mod)
fits <- lapply(mods, function(m) readRDS(sprintf("model_outputs/step6_model_%s.rds", m)))

# runtime and fit ##############################################################
tab <- do.call(rbind, lapply(names(fits), function(m) {
  f <- fits[[m]]; cpo <- f$cpo$cpo[obs]
  data.frame(model = mods[[m]], minutes = round(f$cpu.used[["Total"]] / 60, 1),
             mode_status = f$mode$mode.status,
             WAIC = f$waic$waic, p_eff = f$waic$p.eff, LPML = sum(log(cpo), na.rm = TRUE),
             cpo_failures = sum(f$cpo$failure[obs] > 0, na.rm = TRUE), cpo_NA = sum(is.na(cpo)))
}))
cat("\nRuntime and fit (approximate comparison, see caveat):\n"); print(tab, digits = 7, row.names = FALSE)
lc <- sapply(fits, function(f) log(f$cpo$cpo[obs])); ok <- complete.cases(lc)
dd <- lc[ok, "tw"] - lc[ok, "nb"]
cat(sprintf("Sum log CPO tw - nb: %.1f (SE %.1f), %d rows; tw better in %.0f%% of rows\n",
            sum(dd), sqrt(sum(ok)) * sd(dd), sum(ok), 100 * mean(dd > 0)))
cat("\nlog CPO difference tw - nb per dataset (largest 12 by size):\n")
pd <- tapply(dd, d$Datasource_name[obs][ok], sum)
print(round(pd[order(-abs(pd))][1:12], 1))
cat("\nlog CPO difference tw - nb for zero vs positive counts:\n")
print(round(tapply(dd, d$NumberRounded[obs][ok] == 0, sum), 1))

# global trend and variance components #########################################
sdl <- function(f, term) { h <- f$summary.hyperpar; r <- paste("Precision for", term)
                           if (r %in% rownames(h)) 1 / sqrt(h[r, "mean"]) else NA }
par <- do.call(rbind, lapply(names(fits), function(m) {
  f <- fits[[m]]; fx <- f$summary.fixed["cYear", ]
  data.frame(model = mods[[m]], beta = fx$mean, lo = fx$`0.025quant`, hi = fx$`0.975quant`,
             pct_yr = 100 * (exp(fx$mean) - 1),
             sd_int_ds = sdl(f, "Datasource_4INLA"), sd_int_loc = sdl(f, "DatasourceLoc_4INLA"),
             sd_int_plot = sdl(f, "DatasourceLocPlot_4INLA"), sd_period = sdl(f, "Period_4INLA"),
             sd_ds = sdl(f, "Datasource_4INLAslope"), sd_loc = sdl(f, "DatasourceLoc_4INLAslope"),
             sd_plot = sdl(f, "DatasourceLocPlot_4INLAslope"), sd_dsyear = sdl(f, "DatasetYear"))
}))
cat("\nGlobal trend and variance components:\n"); print(par, digits = 3, row.names = FALSE)

# Tweedie likelihood parameters per dataset ####################################
h <- fits$tw$summary.hyperpar
K <- length(unique(d$Datasource_ID))
pp  <- h[grepl("^p parameter for Tweedie", rownames(h)), "mean"]; if (!length(pp)) pp <- rep(1.5, K)  # p fixed
phi <- h[grepl("^Dispersion parameter for Tweedie", rownames(h)), "mean"]; if (length(phi) == 1) phi <- rep(phi, K)  # one family
hn  <- fits$nb$summary.hyperpar
size <- hn[grepl("^size for", rownames(hn)), "mean"]
lev <- levels(factor(d$Datasource_ID))
nm  <- d$Datasource_name[match(lev, d$Datasource_ID)]
lik <- data.frame(Datasource_name = nm, p = pp, phi = phi, nb_size = size,
                  median_count = as.vector(tapply(d$NumberRounded, factor(d$Datasource_ID), median, na.rm = TRUE)))
cat("\nTweedie p: "); print(summary(lik$p))
cat("Tweedie phi: "); print(summary(lik$phi))
cat("Datasets with p > 1.9 (close to gamma, i.e. variance ~ mu^2 like the nbinomial):", sum(lik$p > 1.9), "of", nrow(lik), "\n")
cat("Datasets with p < 1.2 (close to overdispersed Poisson):", sum(lik$p < 1.2), "\n")

# dataset slopes ###############################################################
pl <- unique(d[, c("Datasource_ID", "Datasource_name", "Datasource_4INLAslope", "DatasourceLoc_4INLAslope",
                   "DatasourceLocPlot_4INLAslope", "has_loc", "has_plot")])
get_lat <- function(smp, name) {
  rn <- rownames(smp[[1]]$latent); idx <- startsWith(rn, paste0(name, ":"))
  sapply(smp, function(s) s$latent[idx, 1])
}
slopes <- lapply(names(fits), function(m) {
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
sl <- merge(sl, lik[, c("Datasource_name", "p", "phi", "nb_size")], all.x = TRUE)

cat("\nDataset slopes: correlations\n")
print(round(cor(sl[, c("slope", "est_nb", "est_tw")]), 3))
for (m in names(fits)) {
  lo <- sl[[paste0("lo_", m)]]; hi <- sl[[paste0("hi_", m)]]
  cat(sprintf("%-5s: mean CrI width %.4f | CrI excludes 0: %d of %d (neg %d, pos %d)\n", mods[[m]],
              mean(hi - lo), sum(lo > 0 | hi < 0), nrow(sl), sum(hi < 0), sum(lo > 0)))
}
sig <- function(m) ifelse(sl[[paste0("hi_", m)]] < 0, "-", ifelse(sl[[paste0("lo_", m)]] > 0, "+", "0"))
cat("\nSignificance classification nb (rows) vs tw (cols):\n"); print(table(nb = sig("nb"), tw = sig("tw")))
cat("\nLargest slope differences tw vs nb:\n")
sl$diff <- sl$est_tw - sl$est_nb
print(sl[order(-abs(sl$diff)), c("Datasource_name", "n_plots", "slope", "est_nb", "est_tw",
                                 "lo_tw", "hi_tw", "p", "nb_size")][1:12, ], digits = 3, row.names = FALSE)

saveRDS(list(fit = tab, par = par, lik = lik, slopes = sl), sprintf("model_outputs/tweedie_vs_nb_%s.rds", tw_mod))

# plot: dataset slopes nb vs tw
png(sprintf("model_outputs/tweedie_vs_nb_%s_slopes.png", tw_mod), width = 1600, height = 1600, res = 220)
r <- range(sl[, c("lo_nb", "hi_nb", "lo_tw", "hi_tw")])
plot(sl$est_nb, sl$est_tw, xlim = r, ylim = r, pch = 19, col = "grey20",
     xlab = "Dataset slope, nbinomial (4c)", ylab = "Dataset slope, Tweedie (4c_tw)",
     main = "Dataset trends: nbinomial vs Tweedie")
segments(sl$lo_nb, sl$est_tw, sl$hi_nb, sl$est_tw, col = "grey70")
segments(sl$est_nb, sl$lo_tw, sl$est_nb, sl$hi_tw, col = "grey70")
points(sl$est_nb, sl$est_tw, pch = 19, cex = 0.8)
abline(0, 1, lty = 2); abline(h = 0, v = 0, col = "grey85")
dev.off()
