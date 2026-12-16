# Export of the weighted pollination service trends and the group x continent trends for the economic models
# (2026-12-04; re-exported 2026-12-16 on the data without Apis mellifera, 48 datasets). Three files in model_outputs/:
#   1. "final model estimates weighted 20261216.csv": same layout as the unweighted export; weighted service index
#      per region under two weightings (column weighting):
#        "effectiveness"              : Anne's per-visit effectiveness, equal visitation
#        "effectiveness x visitation" : effectiveness x visitation relative to bees (Page et al. 2021 data)
#      Continents: groups with data in that continent only (weights renormalised). Global: all four groups.
#   2. "group trends per region 20261216.csv": unweighted trend per pollinator group x region (+ Global), with the
#      number of datasets and how the estimate was obtained.
#   3. "group trends per region posterior draws 20261216.csv": 1000 joint posterior draws of those trends (log scale),
#      for any other weighting (for example per crop). Draws are joint within the continent model and within the
#      global model, not across the two.
# Sources (checked below from the model objects):
#   continents: model_outputs/taxon_continent_model_4c_min2_stz2.rds ("taxon continent model 4c.R" fit mincell=2 stz2),
#               draws model_outputs/taxon_continent_4c_draws_min2_stz2.rds
#   global:     model_outputs/taxon_global_model_4c.rds ("taxon global model 4c.R"), draws taxon_global_4c_draws.rds
# Usage: Rscript --no-init-file "Scripts/export weighted estimates.R"

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
suppressMessages(library(INLA))
d <- readRDS(paths$pollinator_data)
obs_ids <- function(dat) unique(dat$Datasource_ID[apply(!is.na(as.matrix(dat$Y)), 1, any)])
day <- "20261216"
f_w  <- file.path(paths$exports, paste0("final model estimates weighted ", day, ".csv"))
f_g  <- file.path(paths$exports, paste0("group trends per region ", day, ".csv"))
f_dr <- file.path(paths$exports, paste0("group trends per region posterior draws ", day, ".csv"))

eff    <- c(Bees = 1, Butterflies = 0.44, Hoverflies = 0.43, Moths = 0.3)
visits <- c(Bees = 1, Butterflies = 0.17, Hoverflies = 0.51, Moths = 0.23)
weightings <- list("effectiveness" = eff, "effectiveness x visitation" = eff * visits)
base_terms <- c("Datasource_4INLA", "DatasourceLoc_4INLA", "DatasourceLocPlot_4INLA", "Period_4INLA",
                "Datasource_4INLAslope", "DatasourceLoc_4INLAslope", "DatasourceLocPlot_4INLAslope", "DatasetYear",
                "DatasetTaxon", "Taxon_slope")
terms_of <- function(m) { fo <- paste(deparse(m$.args$formula), collapse = " ")
  list(fo = fo, terms = sort(sub("f\\(", "", regmatches(fo, gregexpr("f\\(([A-Za-z_0-9]+)", fo))[[1]]))) }

# continent model checks ######################################################
mc <- readRDS("model_outputs/taxon_continent_model_4c_min2_stz2.rds")
xc <- readRDS("model_outputs/taxon_continent_4c_draws_min2_stz2.rds")
tc <- terms_of(mc); dat <- mc$.args$data
cat("continent model: terms", paste(tc$terms, collapse = ", "), "\n")
stopifnot(identical(tc$terms, sort(c(base_terms, "TaxonCont_slope"))),
          grepl("extraconstr = constrTC", tc$fo, fixed = TRUE),
          all(mc$.args$family == "nbinomial"), length(mc$.args$family) == length(obs_ids(dat)),
          mc$mode$mode.status == 0,
          setequal(obs_ids(dat), unique(d$Datasource_ID[!is.na(d$NumberRounded) & !d$Continent %in% c("Africa", "Oceania")])),
          all(is.na(dat$TaxonCont_slope[dat$pollinatorGroup == "Bees" & dat$Continent2 == "Asia"])),   # fallback cell
          !anyNA(dat$TaxonCont_slope[!(dat$pollinatorGroup == "Bees" & dat$Continent2 == "Asia")]))
# the draws file belongs to this model: draw means equal continent + group + cell means from the model summary
cl <- xc$cells
impl <- mc$summary.fixed[paste0("cYear_", make.names(cl$continent)), "mean"] +
        mc$summary.random$Taxon_slope$mean[match(cl$group, mc$summary.random$Taxon_slope$ID)] +
        mc$summary.random$TaxonCont_slope$mean[match(cl$cell, mc$summary.random$TaxonCont_slope$ID)]
cat("continent draws vs model summary, max |diff|:", signif(max(abs(rowMeans(xc$draws) - impl)), 2), "\n")
stopifnot(max(abs(rowMeans(xc$draws) - impl)) < 0.003, ncol(xc$draws) == 1000)

# global model checks #########################################################
mg <- readRDS("model_outputs/taxon_global_model_4c.rds")
xg <- readRDS("model_outputs/taxon_global_4c_draws.rds")
tg <- terms_of(mg); dat <- mg$.args$data
cat("global model: terms", paste(tg$terms, collapse = ", "), "\n")
stopifnot(identical(tg$terms, sort(base_terms)),
          all(mg$.args$family == "nbinomial"), length(mg$.args$family) == length(obs_ids(dat)),
          mg$mode$mode.status == 0,
          setequal(obs_ids(dat), unique(d$Datasource_ID[!is.na(d$NumberRounded)])),
          any(dat$Continent %in% c("Africa", "Oceania")))
implg <- mg$summary.fixed["cYear", "mean"] + mg$summary.random$Taxon_slope$mean[match(xg$groups, mg$summary.random$Taxon_slope$ID)]
cat("global draws vs model summary, max |diff|:", signif(max(abs(rowMeans(xg$draws) - implg)), 2), "\n")
stopifnot(max(abs(rowMeans(xg$draws) - implg)) < 0.003, ncol(xg$draws) == 1000)

# summaries ###################################################################
p <- c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975)
summ <- function(x) {   # x: draws on the log scale
  q <- quantile(x, p, names = FALSE)
  s <- data.frame(logMean = mean(x), logsd = sd(x)); s[paste0(p, "quant")] <- as.list(q)
  s["mean%"] <- (exp(mean(x)) - 1) * 100; s[paste0(p, "quant%")] <- as.list((exp(q) - 1) * 100); s
}
conts <- xc$conts; groups <- xc$groups

# 1. weighted service index
w_rows <- list()
for (wn in names(weightings)) {
  w <- weightings[[wn]][groups]
  w_rows[[length(w_rows) + 1]] <- cbind(data.frame(model = "global", weighting = wn, Region = "Global"),
                                        summ(colSums(xg$draws[groups, ] * w / sum(w))))
  for (cn in conts) {
    i <- which(cl$continent == cn & cl$n_datasets > 0)
    wc <- weightings[[wn]][cl$group[i]]; wc <- wc / sum(wc)
    w_rows[[length(w_rows) + 1]] <- cbind(data.frame(model = "continental", weighting = wn, Region = cn),
                                          summ(colSums(xc$draws[i, , drop = FALSE] * wc)))
  }
}
W <- do.call(rbind, w_rows); rownames(W) <- NULL
write.csv(W, f_w)

# 2. group trends per region
how <- ifelse(cl$n_datasets == 0, "no data: continent + group trend",
       ifelse(cl$own_deviation, "estimated from data",
              "fewer than 2 datasets: continent + group trend (data inform the dataset only)"))
G <- rbind(
  cbind(data.frame(Region = "Global", group = groups, n_datasets = as.integer(xg$n_datasets[groups]),
                   estimate = "estimated from data (all 48 datasets, Africa and Oceania included)"),
        do.call(rbind, lapply(groups, function(g) summ(xg$draws[g, ])))),
  cbind(data.frame(Region = cl$continent, group = cl$group, n_datasets = as.integer(cl$n_datasets), estimate = how),
        do.call(rbind, lapply(seq_len(nrow(cl)), function(i) summ(xc$draws[i, ])))))
rownames(G) <- NULL
write.csv(G, f_g)

# 3. posterior draws (log scale; %/yr = (exp(x) - 1) * 100)
DR <- cbind(draw = 1:1000,
            setNames(as.data.frame(t(xg$draws[groups, ])), paste("Global", groups, sep = " | ")),
            setNames(as.data.frame(t(xc$draws)), paste(cl$continent, cl$group, sep = " | ")))
write.csv(DR, f_dr, row.names = FALSE)

cat("\nwritten:\n ", f_w, "\n ", f_g, "\n ", f_dr, "\n\nWeighted service index (%/yr):\n")
print(data.frame(W[, c("weighting", "Region")], `%/yr` = round(W$`mean%`, 2), `90% lo` = round(W$`0.05quant%`, 2),
                 `90% hi` = round(W$`0.95quant%`, 2), check.names = FALSE), row.names = FALSE)
cat("\nGroup trends per region (%/yr):\n")
print(data.frame(G[, c("Region", "group", "n_datasets")], `%/yr` = round(G$`mean%`, 2),
                 `90% lo` = round(G$`0.05quant%`, 2), `90% hi` = round(G$`0.95quant%`, 2), check.names = FALSE), row.names = FALSE)
