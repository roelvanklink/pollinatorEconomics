# Figure: dataset slopes (% per year, 95% CrI) across continent models, with step 1 single-dataset fits (2026-12-03)
# Input: model_outputs/continent_models_comparison_all.rds (from "continent models comparison.R"),
#        model_outputs/step1_reference_slopes.rds
# Output: figures/dataset_slopes_by_model.png
source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
suppressMessages(library(ggplot2))

dsc <- readRDS("model_outputs/continent_models_comparison_all.rds")$datasets
ref <- readRDS("model_outputs/step1_reference_slopes.rds")
pct <- function(x) (exp(x) - 1) * 100

lab <- c("step1"  = "Step 1: single-dataset fit (\u00b11.96 SE)",
         "4c"     = "4c: dataset\u00d7year iid",
         "4b"     = "4b: AR1 per plot",
         "4d"     = "4d: both year terms",
         "4c_twa" = "4c Tweedie (p = 1.5)")
types <- c("4c", "4b", "4d", "4c_twa")
long <- do.call(rbind, lapply(types, function(t)
  data.frame(Datasource_ID = dsc$Datasource_ID, model = t, slope = dsc[[paste0("slope_", t)]],
             lo = dsc[[paste0("lo_", t)]], hi = dsc[[paste0("hi_", t)]])))
r1 <- ref[match(dsc$Datasource_ID, ref$Datasource_ID), ]
long <- rbind(long, data.frame(Datasource_ID = dsc$Datasource_ID, model = "step1", slope = r1$slope,
                               lo = r1$slope - 1.96 * r1$se, hi = r1$slope + 1.96 * r1$se))
long <- merge(long, dsc[, c("Datasource_ID", "Datasource_name", "Continent2")])
long[c("slope", "lo", "hi")] <- lapply(long[c("slope", "lo", "hi")], pct)
long$Model <- factor(lab[long$model], levels = lab)

# datasets ordered by the 4c slope within continent (steepest decline at the bottom)
o4c <- dsc$Datasource_name[order(dsc$slope_4c)]
long$Dataset <- factor(long$Datasource_name, levels = o4c)
long$Continent2 <- factor(long$Continent2, levels = c("Europe", "North America", "Asia", "Latin America"))

cols <- setNames(c("#8a8a8a", "#257de0", "#f47230", "#00b894", "#f2a600"), lab)  # grey = reference, slots 1-4
shps <- setNames(c(1, 16, 15, 17, 18), lab)
pd <- position_dodge(width = 0.8)
xl <- c(-16, 10)   # % per year shown; intervals reaching beyond are cut at the panel edge

p <- ggplot(long, aes(x = slope, y = Dataset, colour = Model, shape = Model)) +
  geom_vline(xintercept = 0, colour = "#c2c2c2", linewidth = 0.5) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", linewidth = 0.45, position = pd) +
  geom_point(size = 1.4, position = pd) +
  facet_grid(Continent2 ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = cols, breaks = unname(lab)) +
  scale_shape_manual(values = shps, breaks = unname(lab)) +
  coord_cartesian(xlim = xl) +
  labs(x = "Trend (% change per year, posterior mean and 95% CrI)", y = NULL, colour = NULL, shape = NULL,
       title = "Dataset trends across continent model structures",
       subtitle = "Datasets sorted by the 4c trend within continent; intervals beyond the panel edges are cut") +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE), shape = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.y = element_line(colour = "#f2f2f2", linewidth = 0.3),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "#e7e7e7", linewidth = 0.3),
        axis.text.y = element_text(colour = "#222222", size = 7.5),
        strip.text.y = element_text(angle = 0, hjust = 0, face = "bold", size = 9),
        panel.spacing.y = unit(8, "pt"),
        legend.position = "top", legend.justification = "left",
        plot.title.position = "plot", plot.subtitle = element_text(colour = "#555555"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/dataset_slopes_by_model.png", p, width = 9.5, height = 15, dpi = 200, bg = "white")
cat("saved figures/dataset_slopes_by_model.png\n")
cat("intervals cut at panel edge:", sum(long$lo < xl[1] | long$hi > xl[2], na.rm = TRUE), "of", nrow(long), "\n")
