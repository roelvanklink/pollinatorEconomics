# Export of the unweighted pollinator abundance trends for the economic models (2026-12-04; re-exported 2026-12-16 on the data without Apis mellifera, 48 datasets).
# Same layout as "model_outputs/final model estimates negBino 20250121.csv" (written by FIXED HR.R line 938).
#   Global:      model 4c on ALL data (Africa and Oceania included), from "model comparison step 6.R"
#                -> model_outputs/step6_model_4c.rds, fixed effect cYear
#   Continents:  model 4c with a slope per continent (Africa and Oceania excluded; Europe one region),
#                from "continent models step by step.R" -> model_outputs/continent_model_4c.rds,
#                fixed effects cYear_<continent>
#   Model 4c: negative binomial with one dispersion per dataset; random intercepts and slopes for dataset,
#   location and plot; Period; iid dataset x year. No pollinator group terms, no weights.
# The script first checks from the model objects themselves that each file is the model described above,
# and stops if not. Usage: Rscript --no-init-file "Scripts/export unweighted estimates 4c.R"

source("R/00_paths.R"); setwd(paths$work)   # fitted models are read and written in <work>/model_outputs
suppressMessages(library(INLA))
f_glob <- "model_outputs/step6_model_4c.rds"
f_cont <- "model_outputs/continent_model_4c.rds"
f_out  <- file.path(paths$exports, "final model estimates unweighted 4c 20261216.csv")
d <- readRDS(paths$pollinator_data)

# checks #######################################################################
check_4c <- function(m, label) {
  fo <- paste(deparse(m$.args$formula), collapse = " ")
  terms <- regmatches(fo, gregexpr("f\\(([A-Za-z_0-9]+)", fo))[[1]]
  terms <- sort(sub("f\\(", "", terms))
  expect <- sort(c("Datasource_4INLA", "DatasourceLoc_4INLA", "DatasourceLocPlot_4INLA", "Period_4INLA",
                   "Datasource_4INLAslope", "DatasourceLoc_4INLAslope", "DatasourceLocPlot_4INLAslope", "DatasetYear"))
  dat <- m$.args$data
  ids <- unique(dat$Datasource_ID[apply(!is.na(as.matrix(dat$Y)), 1, any)])
  cat("\n==", label, "\n")
  cat("random terms:", paste(terms, collapse = ", "), "\n")
  cat("families:", length(m$.args$family), "x", paste(unique(m$.args$family), collapse = ","),
      "| datasets with data:", length(ids), "| observed rows:", sum(!is.na(as.matrix(dat$Y))),
      "| mode.status:", m$mode$mode.status, "\n")
  cat("continents:", paste(sort(unique(as.character(dat$Continent))), collapse = ", "), "\n")
  stopifnot(identical(terms, expect),                       # exactly the 4c terms: no AR1, no taxon terms
            all(m$.args$family == "nbinomial"),
            length(m$.args$family) == length(ids),          # one NB dispersion per dataset
            m$mode$mode.status == 0)
  invisible(ids)
}
ids_g <- check_4c(mg <- readRDS(f_glob), "global: step6_model_4c.rds")
ids_c <- check_4c(mc <- readRDS(f_cont), "continents: continent_model_4c.rds")
stopifnot(setequal(ids_g, unique(d$Datasource_ID[!is.na(d$NumberRounded)])),          # global = all pollinator data
          any(mg$.args$data$Continent %in% c("Africa", "Oceania")),
          !any(mc$.args$data$Continent %in% c("Africa", "Oceania")),
          setequal(ids_c, unique(d$Datasource_ID[!is.na(d$NumberRounded) & !d$Continent %in% c("Africa", "Oceania")])))
stopifnot(identical(rownames(mg$summary.fixed), c("(Intercept)", "cYear")))

# cross-check: the continent slopes match an independent refit of 4c (built from the data preparation of
# "taxon continent model 4c.R" with the taxon terms removed; scratchpad, 2026-12-04), if it is still there
f_refit <- "C:/Users/rk59zeqi/AppData/Local/Temp/claude/s/199771222179/scratchpad/cont4c_cpo.rds"
cc <- grep("^cYear_", rownames(mc$summary.fixed), value = TRUE)
if (file.exists(f_refit)) {
  r <- readRDS(f_refit)$summary.fixed[cc, "mean"]
  cat("\ncross-check vs refit, max |difference| in slope:", signif(max(abs(r - mc$summary.fixed[cc, "mean"])), 2), "\n")
  stopifnot(max(abs(r - mc$summary.fixed[cc, "mean"])) < 5e-4)
}

# export #######################################################################
p  <- c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975)
row <- function(model, region, marg) {
  q <- sapply(p, function(x) inla.qmarginal(x, marg))
  mu <- inla.emarginal(identity, marg); s <- sqrt(inla.emarginal(function(x) x^2, marg) - mu^2)
  x <- data.frame(model = model, weighting = "not weighted", Region = region, logMean = mu, logsd = s)
  x[paste0(p, "quant")] <- as.list(q)
  x["mean%"] <- (exp(mu) - 1) * 100
  x[paste0(p, "quant%")] <- as.list((exp(q) - 1) * 100)
  x
}
regions <- sub("^cYear_", "", cc); regions <- gsub("\\.", " ", regions)
out <- rbind(row("global", "Global", mg$marginals.fixed$cYear),
             do.call(rbind, lapply(seq_along(cc), function(i) row("continental", regions[i], mc$marginals.fixed[[cc[i]]]))))
rownames(out) <- NULL
write.csv(out, f_out)
cat("\nwritten", f_out, "\n")
print(data.frame(Region = out$Region, `%/yr` = round(out$`mean%`, 2),
                 `90% lo` = round(out$`0.05quant%`, 2), `90% hi` = round(out$`0.95quant%`, 2),
                 `95% lo` = round(out$`0.025quant%`, 2), `95% hi` = round(out$`0.975quant%`, 2), check.names = FALSE))
