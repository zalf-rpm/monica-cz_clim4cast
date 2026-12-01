#### Figures of the German calibration and cross-validation (presentation) ####
#
# Run from the repository root (monica-cz_clim4cast), e.g.
#   Rscript presentation_de/plot_calibration_results.R
#
# Input per crop (repository root, <crop> = WW, SM, ...):
#   national_cv_<crop>.csv          cross-validated national means (evaluate-cv_de.py, national folds)
#   regional_cv_<crop>.csv          cross-validated regional yields (evaluate-cv_de.py, regional grid)
#   regional_cv_summary_<crop>.csv  CV RMSE per region
#   regional_best_<crop>.csv        calibrated FieldConditionModifier per region (collect-calibration-results_de.py)
#   calibration_<crop>_de.csv, Weights_<crop>_de.csv
# Simulated values are the leave-one-year-out cross-validated predictions throughout.

require("sf")
require("ggplot2")
require("RColorBrewer")

setwd("C:/Users/palka/GitHub/monica-cz_clim4cast")


#### Settings ####

# crop-specific settings; style and colours are the same for all crops
crops <- list(
  WW = list(name = "Winter wheat",
            yieldLimits = c(3, 9),  yieldBreaks = seq(3, 9, 1),
            diffLimits = c(-2, 2),  diffBreaks = seq(-2, 2, 1),
            rmseLimits = c(0, 1.5), rmseBreaks = seq(0, 1.5, 0.5),
            fcmLimits = c(0.74, 1.12), fcmBreaks = seq(0.8, 1.1, 0.1)),
  SM = list(name = "Silage maize",
            yieldLimits = c(6, 20), yieldBreaks = seq(6, 20, 2),
            diffLimits = c(-6, 6),  diffBreaks = seq(-6, 6, 2),
            rmseLimits = c(0, 5),   rmseBreaks = seq(0, 5, 1),
            fcmLimits = c(0.74, 1.12), fcmBreaks = seq(0.8, 1.1, 0.1))
)
myDryYears   <- c(2003, 2018)
firstYear    <- 1995
minObsYears  <- 2        # regions with fewer observed years use the national FieldConditionModifier
outFolder    <- "presentation_de/figures"

dir.create(outFolder, recursive = TRUE, showWarnings = FALSE)


#### Shapes ####

countyShapes <- st_read("data/de/DE_counties_25832.shp", quiet = TRUE)
states  <- st_geometry(st_read("R_scripts_plots/NUTS250_N1.shp", quiet = TRUE))
Germany <- st_geometry(st_read("R_scripts_plots/DE_genau.shp", quiet = TRUE))
Germany <- st_transform(Germany, crs = st_crs(states))


#### Colours ####

# 101 colours of a gradient with colour stops at the given positions (0-1), like
# scale_fill_gradientn(colours = ..., values = ...) in ggplot2
gradient_colors <- function(colours, positions, n = 101) {
  rgbStops <- col2rgb(colours)
  t <- seq(0, 1, length.out = n)
  rgb(approx(positions, rgbStops["red", ], t)$y,
      approx(positions, rgbStops["green", ], t)$y,
      approx(positions, rgbStops["blue", ], t)$y, maxColorValue = 255)
}

# yield palette (CSS gradient): light green - yellow - golden yellow - brown
yieldColours   <- c("#BFD679", "#F7FB7D", "#FCEB2E", "#AC6620")
yieldPositions <- c(0, 0.25, 0.50, 1)
yieldPalette   <- gradient_colors(yieldColours, yieldPositions)
diffPalette  <- brewer.pal(11, "RdBu")


#### Helper functions ####

stats_label <- function(obs, sim, r2 = TRUE) {
  d <- sim - obs
  lines <- c(sprintf("RMSE = %.2f t/ha", sqrt(mean(d^2))),
             sprintf("Bias = %+.2f t/ha", mean(d)))
  if (r2) lines <- c(sprintf("R² = %.2f", summary(lm(sim ~ obs))$r.squared), lines)
  paste(lines, collapse = "\n")
}

presentation_theme <- theme_bw() +
  theme(
    plot.title    = element_text(size = 18, face = "bold"),
    plot.subtitle = element_text(size = 14),
    axis.title    = element_text(size = 16),
    axis.text     = element_text(size = 14),
    legend.position   = c(0.15, 0.87),
    legend.background = element_rect(fill = "white", color = "black"),
    legend.title  = element_blank(),
    legend.text   = element_text(size = 14),
    legend.key.size = unit(1.5, "lines")
  )

save_plot <- function(p, name, width = 8, height = 6) {
  ggsave(file.path(outFolder, paste0(name, ".jpeg")), p, width = width, height = height, dpi = 300)
  ggsave(file.path(outFolder, paste0(name, ".pdf")), p, width = width, height = height)
}

scatter_plot <- function(df, title, pointColor, pointAlpha, pointSize) {
  lims <- range(c(df$obs, df$sim), na.rm = TRUE)
  label <- stats_label(df$obs, df$sim, r2 = FALSE)
  ggplot(df, aes(x = obs, y = sim)) +
    geom_point(color = pointColor, alpha = pointAlpha, size = pointSize) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                color = "black", linewidth = 0.6, linetype = "solid") +
    geom_abline(slope = 1, intercept = 0, linewidth = 1, linetype = "dashed") +
    annotate("text", x = Inf, y = -Inf, label = label,
             hjust = 1.05, vjust = -0.3, size = 5, lineheight = 1.1) +
    scale_x_continuous(limits = lims) +
    scale_y_continuous(limits = lims) +
    coord_fixed(ratio = 1) +
    labs(title = title, subtitle = "Leave-one-year-out cross-validation, 1995-2024",
         x = "Observed yield (t/ha)", y = "Simulated yield (t/ha)") +
    presentation_theme
}

# colour of every value: 101 colours between zlim, values outside clipped, NA grey
value_colors <- function(values, zlim, palette, naColor = "grey85") {
  cols <- colorRampPalette(palette)(101)
  v <- pmin(pmax(values, min(zlim)), max(zlim))
  idx <- round((v - min(zlim)) / diff(zlim) * 100) + 1
  out <- cols[idx]
  out[is.na(values)] <- naColor
  out
}

# horizontal colour bar below a map panel; barWidth: share of the panel width, barHeight: share of the
# legend row height (cf. legend.shrink / legend.width in plot_absolute_maps_Claas.R)
color_bar <- function(zlim, palette, breaks, title, barWidth = 0.5, barHeight = 0.22) {
  cols <- colorRampPalette(palette)(101)
  par(plt = c(0.5 - barWidth / 2, 0.5 + barWidth / 2, 0.55 - barHeight, 0.55))
  image(x = seq(min(zlim), max(zlim), length.out = 101), y = 1, z = matrix(seq_len(101), ncol = 1),
        col = cols, axes = FALSE, xlab = "", ylab = "")
  axis(1, at = breaks, labels = breaks, cex.axis = 1)
  box(col = "grey30")
  mtext(title, side = 3, line = 0.4, cex = 1)
}

map_panel <- function(counties, values, title, zlim, palette) {
  par(mar = c(0.1, 0.1, 3, 0.1))
  plot(st_geometry(counties), col = value_colors(values, zlim, palette),
       border = "grey70", lwd = 0.2, main = "")
  plot(states, col = NA, border = "grey50", lwd = 0.5, add = TRUE)
  plot(Germany, col = NA, border = "grey30", lwd = 1, add = TRUE)
  title(main = title, cex.main = 2)
}

# panels: list of list(values, title, zlim, palette, breaks, legend)
# height, resolution and outer margins as in plot_absolute_maps_Claas.R (8 in, 600 dpi, oma c(2, 2, 6, 2)).
# The width follows from the map size: the space beside the maps is gapShare (1/3) of the space they had in
# the original 17 in wide 3-panel layout, so the panels are closer to each other.
plot_maps <- function(counties, panels, file, mainTitle, height = 8, gapShare = 1 / 3) {
  n <- length(panels)
  lineIn <- 0.2                                     # height of a margin line (in)
  omaIn <- c(2, 2, 6, 2) * lineIn
  mapHeight <- (height - omaIn[1] - omaIn[3]) * 5 / 6 - 3.1 * lineIn
  bb <- st_bbox(Germany)
  mapWidth <- mapHeight * (bb[["xmax"]] - bb[["xmin"]]) / (bb[["ymax"]] - bb[["ymin"]])
  oldCell <- (17 - omaIn[2] - omaIn[4]) / 3
  cell <- mapWidth + gapShare * (oldCell - mapWidth)
  width <- n * cell + omaIn[2] + omaIn[4]
  png(filename = file.path(outFolder, file), width = width, height = height, units = "in", res = 600)
  layout(rbind(seq_len(n), n + seq_len(n)), heights = c(5, 1))
  par(oma = c(2, 2, 6, 2), xaxs = "i", yaxs = "i")
  for (p in panels) map_panel(counties, p$values, p$title, p$zlim, p$palette)
  # colour bars keep their absolute width (half of the original panel width)
  for (p in panels) color_bar(p$zlim, p$palette, p$breaks, p$legend, barWidth = min(0.9, 0.5 * oldCell / cell))
  mtext(mainTitle, side = 3, line = 1, outer = TRUE, cex = 2, font = 2, adj = 0)
  dev.off()
}


#### Figures of one crop ####

# figures:   which figures to make ("scatter", "timeseries", "mean", "dry", "fcm"), default all
# naRegions: region ids shown as NA (grey) in the yield maps (mean and dry years), e.g. for an extra
#            version without an outlier region; fileSuffix is added to the file names of these maps
make_crop_figures <- function(myCrop, cfg, figures = c("scatter", "timeseries", "mean", "dry", "fcm"),
                              naRegions = NULL, fileSuffix = "") {

  myCropName <- cfg$name

  #### Load data ####

  national <- read.csv(paste0("national_cv_", myCrop, ".csv"))
  regional <- read.csv(paste0("regional_cv_", myCrop, ".csv"))
  cvSummary <- read.csv(paste0("regional_cv_summary_", myCrop, ".csv"))
  best <- read.csv(paste0("regional_best_", myCrop, ".csv"))
  weights <- read.csv(paste0("Weights_", myCrop, "_de.csv"))

  # a region-year predicted twice (e.g. old and re-run grid evaluated together): keep the last one
  dup <- duplicated(regional[, c("region_id", "year")], fromLast = TRUE)
  if (any(dup)) {
    warning(sum(dup), " duplicated region-years in regional_cv_", myCrop, ".csv; the last one is used")
    regional <- regional[!dup, ]
  }

  # yields in t/ha
  national$obs <- national$obs_kg_ha / 1000
  national$sim <- national$sim_kg_ha / 1000
  regional$obs <- regional$obs_kg_ha / 1000
  regional$sim <- regional$sim_kg_ha / 1000

  # number of observed years per region in the calibration period
  obsFile <- read.csv(paste0("calibration_", myCrop, "_de.csv"), check.names = FALSE)
  yearCols <- names(obsFile)[suppressWarnings(as.numeric(names(obsFile))) >= firstYear]
  yearCols <- yearCols[!is.na(yearCols)]
  noOfObs <- data.frame(region_id = obsFile$region_id,
                        no_of_obs = rowSums(obsFile[, yearCols] >= 0))

  # district polygons (AGS) linked to the region ids via the weights file
  weights$AGS <- sprintf("%05d", as.integer(weights$NUTS_NAME))
  counties <- merge(countyShapes, weights[, c("AGS", "region_id", "NUTS_ID")], by = "AGS", all.x = TRUE)

  # observed, simulated and difference per region for the given years (same region-years for both)
  yield_panels <- function(years, label) {
    sel <- regional[regional$year %in% years, ]
    agg <- aggregate(cbind(obs, sim) ~ region_id, data = sel, FUN = mean)
    m <- match(counties$region_id, agg$region_id)
    m[counties$region_id %in% naRegions] <- NA
    list(
      list(values = agg$obs[m], title = paste("Observed", label), zlim = cfg$yieldLimits,
           palette = yieldPalette, breaks = cfg$yieldBreaks, legend = "Yield (t/ha)"),
      list(values = agg$sim[m], title = paste("Simulated", label), zlim = cfg$yieldLimits,
           palette = yieldPalette, breaks = cfg$yieldBreaks, legend = "Yield (t/ha)"),
      list(values = agg$sim[m] - agg$obs[m], title = "Simulated - observed", zlim = cfg$diffLimits,
           palette = diffPalette, breaks = cfg$diffBreaks, legend = "Difference (t/ha)")
    )
  }


  #### 1 Scatter plot (districts) ####

  if ("scatter" %in% figures) {
    p <- scatter_plot(regional, paste(myCropName, "- district yields"),
                      pointColor = "#366C62", pointAlpha = 0.15, pointSize = 1.5)
    save_plot(p, paste0(myCrop, "_scatter_regional"))
  }


  #### 2 National time series ####

  if ("timeseries" %in% figures) {

  # years without a prediction (e.g. a missing fold) as NA, so the lines show a gap instead of bridging it
  allYears <- seq(min(national$year), max(national$year))
  m <- match(allYears, national$year)
  lineData <- rbind(data.frame(year = allYears, yield = national$obs[m], type = "Observed"),
                    data.frame(year = allYears, yield = national$sim[m], type = "Simulated"))
  p <- ggplot(lineData, aes(x = year, y = yield, color = type)) +
    geom_line(linewidth = 1, na.rm = TRUE) +
    geom_point(size = 2.5, na.rm = TRUE) +
    annotate("text", x = Inf, y = Inf, label = stats_label(national$obs, national$sim, r2 = FALSE),
             hjust = 1.05, vjust = 1.3, size = 5, lineheight = 1.1) +
    scale_color_manual(values = c("Observed" = "grey70", "Simulated" = "#366C62")) +
    scale_x_continuous(breaks = seq(1995, 2025, by = 5)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +   # headroom for the RMSE/bias label
    labs(title = paste(myCropName, "- national mean yields"),
         subtitle = "Simulated: leave-one-year-out cross-validation",
         x = "", y = "Yield (t/ha)") +
    presentation_theme +
    theme(legend.position = "top", legend.justification = "left",
          legend.background = element_blank())
  save_plot(p, paste0(myCrop, "_timeseries_national"), width = 10, height = 5.5)
  }


  #### 3 Maps: mean over all years ####

  if ("mean" %in% figures) {
    plot_maps(counties, yield_panels(sort(unique(regional$year)), "(mean)"),
              paste0(myCrop, "_map_mean", fileSuffix, ".png"),
              paste(myCropName, "- mean yield", firstYear, "-", max(regional$year)))
  }


  #### 4 Maps: dry years ####

  if ("dry" %in% figures) {
    for (y in myDryYears) {
      plot_maps(counties, yield_panels(y, y), paste0(myCrop, "_map_", y, fileSuffix, ".png"),
                paste(myCropName, "-", y))
    }
  }


  #### 5 Maps: FieldConditionModifier and CV RMSE ####

  if (!("fcm" %in% figures)) return(invisible(NULL))

  best <- merge(best, noOfObs, by = "region_id", all.x = TRUE)
  regionalFcm <- ifelse(!is.na(best$rmse_kg_ha) & best$no_of_obs >= minObsYears, best$FieldConditionModifier, NA)
  fcm <- regionalFcm[match(counties$region_id, best$region_id)]
  rmse <- cvSummary$rmse_kg_ha[match(counties$region_id, cvSummary$region_id)] / 1000

  plot_maps(counties, list(
    list(values = fcm, title = "FieldConditionModifier", zlim = cfg$fcmLimits,
         palette = brewer.pal(9, "YlGnBu"), breaks = cfg$fcmBreaks, legend = "FieldConditionModifier (-)"),
    list(values = rmse, title = "Cross-validated RMSE", zlim = cfg$rmseLimits,
         palette = brewer.pal(9, "YlOrRd"), breaks = cfg$rmseBreaks, legend = "RMSE (t/ha)")
  ), paste0(myCrop, "_map_fcm_rmse.png"), paste(myCropName, "- regional calibration"))
}


#### Generate the figures of all crops ####

for (myCrop in names(crops)) {
  make_crop_figures(myCrop, crops[[myCrop]])
}


#### Extra versions (the figures above always include all regions) ####

# SM mean yield map without region 241 (DE717, Groß-Gerau, 10 SM pixels): mean difference -4.6 t/ha, which
# dominates the difference panel; shown as NA (grey) in all three panels
make_crop_figures("SM", crops$SM, figures = "mean", naRegions = 241, fileSuffix = "_without_DE717")
