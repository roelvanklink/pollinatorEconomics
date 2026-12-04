# Figure: continent trends (% per year, 95% CrI) across continent models (2026-12-03)
# Input: model_outputs/continent_models_comparison_all.rds (from "continent models comparison.R")
# Output: figures/continent_trends_by_model.png
source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
suppressMessages(library(ggplot2))

ct <- readRDS("model_outputs/continent_models_comparison_all.rds")$continents
lab <- c("4c"     = "4c: dataset\u00d7year iid",
         "4b"     = "4b: AR1 per plot",
         "4d"     = "4d: both year terms",
         "4c_twa" = "4c Tweedie (p = 1.5)")
ct$Model <- factor(lab[ct$model], levels = lab)
ct$cont_lab <- sprintf("%s (%d datasets)", ct$continent, ct$n_datasets)
# order continents by the 4c trend, steepest decline at the bottom
ord <- with(subset(ct, model == "4c"), cont_lab[order(pct_yr, decreasing = TRUE)])
ct$cont_lab <- factor(ct$cont_lab, levels = rev(ord))

cols <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600"), lab)   # categorical slots 1-4
shps <- setNames(c(16, 15, 17, 18), lab)
pd <- position_dodge(width = 0.65)

p <- ggplot(ct, aes(x = pct_yr, y = cont_lab, colour = Model, shape = Model)) +
  geom_vline(xintercept = 0, colour = "#c2c2c2", linewidth = 0.5) +
  geom_errorbar(aes(xmin = pct_lo, xmax = pct_hi), width = 0, orientation = "y", linewidth = 0.8,
                 position = pd) +
  geom_point(size = 3, position = pd) +
  geom_text(aes(x = pct_hi, label = sprintf("P(decl) %.2f", P_decline)),
            hjust = -0.12, size = 2.8, colour = "#555555", position = pd, show.legend = FALSE) +
  scale_colour_manual(values = cols, breaks = unname(rev(lab))) +
  scale_shape_manual(values = shps, breaks = unname(rev(lab))) +
  scale_x_continuous(expand = expansion(mult = c(0.03, 0.18))) +
  labs(x = "Trend (% change per year, posterior mean and 95% CrI)", y = NULL,
       colour = NULL, shape = NULL,
       title = "Pollinator trends per continent across model structures",
       subtitle = "Nbinomial models 4c, 4b, 4d and the Tweedie variant of 4c") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "#e7e7e7", linewidth = 0.3),
        axis.text.y = element_text(colour = "#222222", size = 10),
        legend.position = "right", plot.title.position = "plot",
        plot.subtitle = element_text(colour = "#555555"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/continent_trends_by_model.png", p, width = 9, height = 5.2, dpi = 200, bg = "white")
cat("saved figures/continent_trends_by_model.png\n")
