# Weighting options for the pollination service index (exploration, 2026-12-04).
# Uses the joint posterior draws of the group x continent trends from "taxon continent model 4c.R"
# (with and without Pakistan, exclude=1571). No refitting: every scheme is a weighted combination of the same draws.
#
# Service by group g is proportional to effectiveness per visit (e_g) x number of visits (v_g); the weight of a group
# in the service trend is its share of the service at baseline: w_g = e_g v_g / sum(e v).
#   equal         : w = 1/G                       (the "unweighted" index)
#   eff           : e = Anne's weights, v equal    (the current "weighted" index; assumes equal visitation)
#   eff_x_visits  : e = Anne's weights, v = visitation relative to wild bees, median of within-study ratios in the
#                   Page et al. 2021 data (FigShare_3_PageNicholson2021_SVE-visit-regression_data.csv):
#                   butterflies 0.17, flies 0.51 (all Diptera), moths 0.23. Crude: few studies, mixed metrics.
#   bees_only     : w = 1 for bees
# Rates on the log scale = constant %/yr at baseline. "arith_2030" instead sums the group abundances
# (S(t) = sum w_g exp(r_g t)) and gives the average %/yr over 2014-2030 (the economists' horizon): declining groups lose
# share over time, so the decline of the sum slows.
# Only groups with data in a continent are used (weights renormalised), except bees_only, which uses the bee cell
# even without data (then from the bee and continent trends only).

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
eff    <- c(Bees = 1, Butterflies = 0.44, Hoverflies = 0.43, Moths = 0.3)
visits <- c(Bees = 1, Butterflies = 0.17, Hoverflies = 0.51, Moths = 0.23)
schemes <- list(equal = c(Bees = 1, Butterflies = 1, Hoverflies = 1, Moths = 1), eff = eff,
                eff_x_visits = eff * visits, bees_only = c(Bees = 1, Butterflies = 0, Hoverflies = 0, Moths = 0))
cat("baseline service shares, eff_x_visits:", round(100 * schemes$eff_x_visits / sum(schemes$eff_x_visits)), "%\n")

pct <- function(x) (exp(x) - 1) * 100
fmt <- function(x) sprintf("%+.1f [%+.1f, %+.1f]", mean(x), quantile(x, 0.025), quantile(x, 0.975))
run <- function(f) {
  x <- readRDS(f); D <- x$draws; cl <- x$cells
  res <- list()
  for (cn in x$conts) {
    i <- which(cl$continent == cn); g <- cl$group[i]; has <- cl$n_datasets[i] > 0
    row <- c(continent = cn)
    for (s in names(schemes)) {
      w <- schemes[[s]][g] * if (s == "bees_only") 1 else has
      w <- w / sum(w)
      row[s] <- fmt(pct(colSums(D[i, , drop = FALSE] * w)))
    }
    w <- schemes$eff_x_visits[g] * has; w <- w / sum(w)
    S16 <- colSums(exp(D[i, , drop = FALSE] * 16) * w)
    row["eff_x_visits_arith_2030"] <- fmt(pct(log(S16) / 16))
    row["bee_datasets"] <- cl$n_datasets[i][g == "Bees"]
    res[[cn]] <- row
  }
  as.data.frame(do.call(rbind, res))
}
options(width = 220)
for (f in c("model_outputs/taxon_continent_4c_draws.rds", "model_outputs/taxon_continent_4c_draws_excl1571.rds",
            "model_outputs/taxon_continent_4c_draws_min2_stz2.rds")) {
  cat("\n==", f, " (%/yr, 95% CrI)\n"); print(run(f), row.names = FALSE)
}
