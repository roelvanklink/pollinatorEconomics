# Figure for collaborators (2026-12-04): pollinator trends per group x continent and the
# pollination service index per continent, from "taxon continent model 4c.R".
# Usage: Rscript --no-init-file "taxon continent figure.R"

setwd("C:/Dropbox/work/2017 iDiv/2018 insect biomass/Pollinator trends")
library(ggplot2); library(grid)

cells <- read.csv("model_outputs/taxon_continent_4c_trends.csv")
idx   <- read.csv("model_outputs/taxon_continent_4c_service_index.csv")

txt1 <- "#191919"; txt2 <- "#666666"; grid_col <- "#e6e6e6"
blue <- "#257de0"; orange <- "#f47230"; nodata <- "#9c9c9c"

conts <- c("North America", "Latin America", "Europe", "Asia")       # top to bottom after rev
base_theme <- theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = grid_col, linewidth = 0.3),
        axis.text = element_text(colour = txt2), axis.title = element_text(colour = txt2, size = 10),
        strip.text = element_text(colour = txt1, face = "bold", hjust = 0, size = 11),
        plot.title = element_text(colour = txt1, face = "bold", size = 12),
        plot.subtitle = element_text(colour = txt2, size = 9.5),
        legend.position = "top", legend.justification = "left", legend.title = element_blank(),
        legend.text = element_text(colour = txt1))

# A: group x continent ########################################################
cells$continent <- factor(cells$continent, levels = rev(conts))
cells$data <- ifelse(cells$n_datasets > 0, "Estimated from data", "No data: from group and continent trends")
cells$lab  <- ifelse(cells$n_datasets > 0, paste0("n = ", cells$n_datasets), "no data")
xr <- range(c(cells$pct_lo, cells$pct_hi))
pA <- ggplot(cells, aes(y = continent)) +
  geom_vline(xintercept = 0, colour = txt2, linewidth = 0.4) +
  geom_linerange(aes(xmin = pct_lo, xmax = pct_hi, colour = data), linewidth = 1, lineend = "round") +
  geom_point(aes(x = pct_yr, colour = data, fill = data), shape = 21, size = 3, stroke = 1.2) +
  geom_label(aes(x = pct_hi + 0.8, label = lab), hjust = 0, size = 3, colour = txt2, fill = "white", linewidth = 0, label.padding = unit(0.08, "lines")) +
  facet_wrap(~ group, nrow = 1) +
  scale_colour_manual(values = c("Estimated from data" = blue, "No data: from group and continent trends" = nodata)) +
  scale_fill_manual(values = c("Estimated from data" = blue, "No data: from group and continent trends" = "white")) +
  scale_x_continuous(limits = c(xr[1], xr[2] + 6), breaks = seq(-15, 10, 5)) +
  labs(x = "Change in abundance (% per year, 95% credible interval)", y = NULL,
       title = "A  Abundance trends per pollinator group and continent",
       subtitle = "n = number of datasets. Bees in Asia rest on one dataset (Pakistan, 13 annual counts).") +
  base_theme

# B: service index ############################################################
b <- subset(idx, grepl("groups with data", index))
b$index <- ifelse(grepl("^unweighted", b$index), "Unweighted (equal shares)", "Weighted by pollinator effectiveness")
b$index <- factor(b$index, levels = c("Weighted by pollinator effectiveness", "Unweighted (equal shares)"))
b$continent <- factor(b$continent, levels = rev(conts))
b$lab <- sprintf("%+.1f%%", b$pct_yr)
dodge <- position_dodge(width = 0.55)
pB <- ggplot(b, aes(y = continent, colour = index, group = index)) +
  geom_vline(xintercept = 0, colour = txt2, linewidth = 0.4) +
  geom_linerange(aes(xmin = pct_lo, xmax = pct_hi), linewidth = 1, lineend = "round", position = dodge) +
  geom_point(aes(x = pct_yr), size = 3, position = dodge) +
  geom_text(aes(x = pct_hi + 0.3, label = lab), hjust = 0, size = 3, colour = txt1, position = dodge) +
  scale_colour_manual(values = c("Unweighted (equal shares)" = blue, "Weighted by pollinator effectiveness" = orange),
                      breaks = c("Unweighted (equal shares)", "Weighted by pollinator effectiveness")) +
  scale_x_continuous(limits = c(min(b$pct_lo) - 0.5, max(b$pct_hi) + 2), breaks = seq(-8, 4, 2)) +
  labs(x = "Change in pollination service index (% per year, 95% credible interval)", y = NULL,
       title = "B  Pollination service index per continent",
       subtitle = paste("Mean of group trends (log scale) over groups with data. Effectiveness weights: bees 1, butterflies 0.44,",
                        "hoverflies 0.43, moths 0.3.\nShares of the groups in pollination are set equal.")) +
  base_theme

foot <- paste("Model: negative binomial INLA model with random intercepts and slopes for dataset, location and plot,",
              "a dataset x year effect, and random slopes per group and group x continent (4c + taxon).",
              "44 datasets; Africa and Oceania excluded. Credible intervals from 1000 joint posterior draws",
              "(hyperparameters at their posterior mode, so intervals are slightly narrow). Draft, 2026-12-04.")

out <- "figures/taxon_continent_trends_service_index.png"
ragg::agg_png(out, width = 10, height = 8.6, units = "in", res = 200, background = "white")
grid.newpage()
pushViewport(viewport(layout = grid.layout(3, 1, heights = unit(c(0.52, 0.42, 0.06), "null"))))
print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pB, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
grid.text(paste(strwrap(foot, 165), collapse = "\n"), x = unit(0.02, "npc"), hjust = 0,
          gp = gpar(fontsize = 8, col = txt2), vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
invisible(dev.off())
cat("written", out, "\n")
