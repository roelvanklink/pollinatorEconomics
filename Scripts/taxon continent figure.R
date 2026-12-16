# Figure for collaborators: pollinator trends per group x region and the weighted pollination service index.
# Version 2 (2026-12-04; redrawn 2026-12-16 from the exports without Apis mellifera): constrained taxon model (mincell=2 stz2) and the global taxon model, read from the files
# sent to the collaborators, so the figure shows exactly those numbers (90% credible intervals):
#   model_outputs/group trends per region 20261204.csv
#   model_outputs/final model estimates weighted 20261204.csv
# (Version 1, from the unconstrained taxon model, is figures/taxon_continent_trends_service_index.png.)
# Usage: Rscript --no-init-file "Scripts/taxon continent figure.R"

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
library(ggplot2); library(grid)

cells <- read.csv(file.path(paths$exports, "group trends per region 20261216.csv"), check.names = FALSE)
idx   <- read.csv(file.path(paths$exports, "final model estimates weighted 20261216.csv"), check.names = FALSE)

txt1 <- "#191919"; txt2 <- "#666666"; grid_col <- "#e6e6e6"
blue <- "#257de0"; orange <- "#f47230"; nodata <- "#9c9c9c"

regions <- c("Global", "North America", "Latin America", "Europe", "Asia")   # top to bottom after rev
base_theme <- theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = grid_col, linewidth = 0.3),
        axis.text = element_text(colour = txt2), axis.title = element_text(colour = txt2, size = 10),
        strip.text = element_text(colour = txt1, face = "bold", hjust = 0, size = 11),
        plot.title = element_text(colour = txt1, face = "bold", size = 12),
        plot.subtitle = element_text(colour = txt2, size = 9.5),
        legend.position = "top", legend.justification = "left", legend.title = element_blank(),
        legend.text = element_text(colour = txt1))

# A: group x region ###########################################################
k_data <- "Estimated from data"
k_thin <- "One dataset: from regional and group trends"
k_none <- "No data: from regional and group trends"
cells$pct_yr <- cells$`mean%`; cells$pct_lo <- cells$`0.05quant%`; cells$pct_hi <- cells$`0.95quant%`
cells$kind <- factor(ifelse(cells$n_datasets == 0, k_none,
                     ifelse(grepl("^fewer than 2", cells$estimate), k_thin, k_data)), levels = c(k_data, k_thin, k_none))
cells$Region <- factor(cells$Region, levels = rev(regions))
cells$lab <- ifelse(cells$n_datasets > 0, paste0("n = ", cells$n_datasets), "no data")
xr <- range(c(cells$pct_lo, cells$pct_hi))
pA <- ggplot(cells, aes(y = Region)) +
  geom_hline(yintercept = 4.5, colour = grid_col, linewidth = 0.4) +             # separates Global from the continents
  geom_vline(xintercept = 0, colour = txt2, linewidth = 0.4) +
  geom_linerange(aes(xmin = pct_lo, xmax = pct_hi, colour = kind), linewidth = 1, lineend = "round") +
  geom_point(aes(x = pct_yr, colour = kind, fill = kind), shape = 21, size = 3, stroke = 1.2) +
  geom_label(aes(x = pct_hi + 0.8, label = lab), hjust = 0, size = 3, colour = txt2, fill = "white",
             linewidth = 0, label.padding = unit(0.08, "lines")) +
  facet_wrap(~ group, nrow = 1) +
  scale_colour_manual(values = setNames(c(blue, blue, nodata), c(k_data, k_thin, k_none)), drop = FALSE) +
  scale_fill_manual(values = setNames(c(blue, "white", "white"), c(k_data, k_thin, k_none)), drop = FALSE) +
  scale_x_continuous(limits = c(xr[1], xr[2] + 6), breaks = seq(-10, 10, 5)) +
  labs(x = "Change in abundance (% per year, 90% credible interval)", y = NULL,
       title = "A  Abundance trends per pollinator group and region",
       subtitle = paste("n = number of datasets. Bees in Asia: one dataset (Pakistan), so the estimate comes from the",
                        "Asian trend of the other groups\nand the global difference between bees and other pollinators.",
                        "Global: all datasets, Africa and Oceania included.")) +
  base_theme

# B: weighted service index ###################################################
k_eff <- "Effectiveness (main)"
k_vis <- "Effectiveness \u00d7 visitation (alternative)"
b <- idx
b$weighting <- factor(ifelse(b$weighting == "effectiveness", k_eff, k_vis), levels = c(k_vis, k_eff))
b$Region <- factor(b$Region, levels = rev(regions))
b$pct_yr <- b$`mean%`; b$pct_lo <- b$`0.05quant%`; b$pct_hi <- b$`0.95quant%`
b$lab <- sprintf("%+.1f%%", b$pct_yr)
dodge <- position_dodge(width = 0.55)
pB <- ggplot(b, aes(y = Region, colour = weighting, group = weighting)) +
  geom_hline(yintercept = 4.5, colour = grid_col, linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = txt2, linewidth = 0.4) +
  geom_linerange(aes(xmin = pct_lo, xmax = pct_hi), linewidth = 1, lineend = "round", position = dodge) +
  geom_point(aes(x = pct_yr), size = 3, position = dodge) +
  geom_label(aes(x = pct_hi + 0.3, label = lab), hjust = 0, size = 3, colour = txt1, fill = "white", linewidth = 0,
             label.padding = unit(0.08, "lines"), position = dodge) +
  scale_colour_manual(values = setNames(c(blue, orange), c(k_eff, k_vis)), breaks = c(k_eff, k_vis)) +
  scale_x_continuous(limits = c(min(b$pct_lo) - 0.5, max(b$pct_hi) + 2), breaks = seq(-8, 4, 2)) +
  labs(x = "Change in pollination service index (% per year, 90% credible interval)", y = NULL,
       title = "B  Pollination service index per region",
       subtitle = paste("Weighted mean of the group trends over the groups with data in each region.",
                        "Effectiveness per visit: bees 1, butterflies 0.44,\nhoverflies 0.43, moths 0.3.",
                        "Alternative: times visitation relative to bees (butterflies 0.17, flies 0.51, moths 0.23;",
                        "Page et al. 2021 data).")) +
  base_theme

foot <- paste("Continents: negative binomial INLA model with random intercepts and slopes for dataset, location and plot,",
              "a dataset x year effect, continent slopes and group slopes, and group x continent deviations",
              "(sum-to-zero within continents and groups; none for cells with fewer than 2 datasets). 44 datasets.",
              "Global: same model with one global slope and group slopes, 48 datasets.",
              "Credible intervals from 1000 joint posterior draws. 2026-12-16, without Apis mellifera.")

out <- file.path(paths$graphs, "taxon_continent_trends_service_index_v2.png")
ragg::agg_png(out, width = 10, height = 9.4, units = "in", res = 200, background = "white")
grid.newpage()
pushViewport(viewport(layout = grid.layout(3, 1, heights = unit(c(0.53, 0.40, 0.07), "null"))))
print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
grid.text(paste(strwrap(foot, 165), collapse = "\n"), x = unit(0.02, "npc"), hjust = 0,
          gp = gpar(fontsize = 8, col = txt2), vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
invisible(dev.off())
cat("written", out, "\n")
