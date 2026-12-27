# 00_s8_theme.R — Shared theme & vector export helpers for Supplementary Figure 8
# Derived directly from figures/scripts/00_shared_theme.R
# editable Cairo PDF + live-text svglite SVG + 600 dpi ragg PNG.

suppressPackageStartupMessages({
  library(ggplot2)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(patchwork)
  library(cowplot)
  library(svglite)
  library(ragg)
  library(grid)
})

options(warn = 1, datatable.print.class = FALSE, device = function(...) grDevices::pdf(NULL))
cowplot::set_null_device("agg")

FONT_FAMILY <- "Arial"
TXT_SM      <- 7.5 / .pt
TXT_MD      <- 7.8 / .pt
TXT_LG      <- 8.2 / .pt

if (.Platform$OS.type == "windows") {
  try(grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial")), silent = TRUE)
}
try(grDevices::pdfFonts(Arial = grDevices::pdfFonts("Helvetica")[[1]]), silent = TRUE)

# Cohort-distinct, colorblind-safe palette harmonized with accepted S1-S7
COHORT_COL <- c(
  CHARLS = "#0072B2",   # Deep cerulean blue (CHARLS, China 2013-2015)
  HRS    = "#D55E00"    # Warm vermilion (HRS, USA 2016-2018)
)

COHORT_LIGHT <- c(
  CHARLS = "#C6DFEE",
  HRS    = "#F6D5BD"
)

COHORT_DARK <- c(
  CHARLS = "#00446B",
  HRS    = "#8C3B00"
)

INTERF_COL <- c(
  "No interference"       = "#5C6F82",
  "Activity interference" = "#D55E00"
)

theme_s8_pub <- function(base_size = 7.8, grid = "none") {
  t <- theme_classic(base_size = base_size, base_family = FONT_FAMILY) +
    theme(
      text                  = element_text(family = FONT_FAMILY, colour = "#1A1A1A", size = base_size),
      plot.title            = element_blank(),
      plot.subtitle         = element_blank(),
      plot.caption          = element_blank(),
      axis.title            = element_text(family = FONT_FAMILY, size = 7.8, colour = "#1A1A1A", face = "plain"),
      axis.text             = element_text(family = FONT_FAMILY, size = 7.5, colour = "#222222"),
      axis.line             = element_line(colour = "#222222", linewidth = 0.42),
      axis.ticks            = element_line(colour = "#222222", linewidth = 0.38),
      axis.ticks.length     = unit(1.1, "mm"),
      legend.title          = element_text(family = FONT_FAMILY, size = 7.5, face = "bold", colour = "#1A1A1A"),
      legend.text           = element_text(family = FONT_FAMILY, size = 7.5, colour = "#222222"),
      legend.key.size       = unit(3.0, "mm"),
      legend.spacing.x      = unit(2.5, "mm"),
      legend.background     = element_rect(fill = "transparent", colour = NA),
      legend.box.background = element_blank(),
      legend.margin         = margin(0.5, 0.5, 0.5, 0.5, "mm"),
      strip.background      = element_rect(fill = "#F3F5F7", colour = "#D5DCE2", linewidth = 0.35),
      strip.text            = element_text(family = FONT_FAMILY, size = 7.6, face = "bold", colour = "#1A1A1A",
                                           margin = margin(1.2, 1.8, 1.2, 1.8, "mm")),
      panel.background      = element_rect(fill = "white", colour = NA),
      plot.background       = element_rect(fill = "white", colour = NA),
      plot.margin           = margin(3.0, 2.5, 2.5, 2.5, "mm")
    )
  if (grid == "x") {
    t <- t + theme(panel.grid.major.x = element_line(colour = "#E8ECEF", linewidth = 0.32))
  } else if (grid == "y") {
    t <- t + theme(panel.grid.major.y = element_line(colour = "#E8ECEF", linewidth = 0.32))
  } else if (grid == "xy") {
    t <- t + theme(
      panel.grid.major.x = element_line(colour = "#ECEFF2", linewidth = 0.28),
      panel.grid.major.y = element_line(colour = "#ECEFF2", linewidth = 0.28)
    )
  }
  t
}

add_tag <- function(p, tag, x = 0.004, y = 0.996) {
  ggdraw(p) +
    draw_label(toupper(tag), x = x, y = y, hjust = 0, vjust = 1,
               fontfamily = FONT_FAMILY, fontface = "bold", size = 10.8, colour = "#111111")
}

save_s8_figure <- function(plot_obj, stem, out_dir, width_mm = 180, height_mm = 218, dpi = 600) {
  w_in <- width_mm / 25.4
  h_in <- height_mm / 25.4
  f_pdf <- file.path(out_dir, paste0(stem, ".pdf"))
  f_svg <- file.path(out_dir, paste0(stem, ".svg"))
  f_png <- file.path(out_dir, paste0(stem, ".png"))

  grDevices::cairo_pdf(f_pdf, width = w_in, height = h_in, family = FONT_FAMILY, bg = "white")
  print(plot_obj)
  grDevices::dev.off()

  svglite::svglite(f_svg, width = w_in, height = h_in, system_fonts = list(sans = FONT_FAMILY), bg = "white")
  print(plot_obj)
  grDevices::dev.off()

  ragg::agg_png(f_png, width = width_mm, height = height_mm, units = "mm", res = dpi, background = "white")
  print(plot_obj)
  grDevices::dev.off()

  cat(sprintf("Saved %s [%.0f x %.0f mm @ %d dpi]: PDF + SVG + PNG\n", stem, width_mm, height_mm, dpi))
}
