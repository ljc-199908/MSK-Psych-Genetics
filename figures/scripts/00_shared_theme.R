# 00_shared_theme.R — manuscript figures Shared Theme & Export Backend
# 180 mm double-column width, editable PDF + live-text SVG + 600 dpi PNG, white background.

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
  library(ggrepel)
})

options(warn = 1, datatable.print.class = FALSE, device = function(...) grDevices::pdf(NULL))
cowplot::set_null_device("agg")

# Resolve self-contained release root from env var or script path
resolve_r1_root <- function() {
  env_r <- Sys.getenv("R1_FIG_ROOT", unset = "")
  if (nzchar(env_r) && dir.exists(env_r)) return(normalizePath(env_r, winslash = "/"))
  cmd <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(cmd) > 0) {
    sp <- normalizePath(sub("^--file=", "", cmd[1]), winslash = "/")
    return(dirname(dirname(sp)))
  }
  normalizePath(".", winslash = "/")
}

R1_ROOT   <- resolve_r1_root()
DIR_DATA  <- file.path(R1_ROOT, "04_SOURCE_DATA")
DIR_CODE  <- file.path(R1_ROOT, "scripts")
DIR_LAI   <- file.path(DIR_CODE, "Lai_2025")
OUT_MAIN  <- file.path(R1_ROOT, "01_MAIN_FIGURES")
OUT_SUPP  <- file.path(R1_ROOT, "02_SUPPLEMENTARY_FIGURES")
DIR_INT   <- file.path(R1_ROOT, "INTERNAL")

for (d in c(OUT_MAIN, OUT_SUPP, DIR_INT)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

rd_r1 <- function(fname, ...) {
  p <- file.path(DIR_DATA, fname)
  if (!file.exists(p)) stop("Missing verified R1 source table: ", p)
  fread(p, ...)
}

FONT_FAMILY <- "Arial"
TXT         <- 7.5 / .pt
TXT_SM      <- 7.5 / .pt
TXT_MD      <- 8.0 / .pt
TXT_LG      <- 8.5 / .pt

if (.Platform$OS.type == "windows") {
  try(grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial")), silent = TRUE)
}
# Prevent ComplexHeatmap internal font metric warnings while keeping live Arial on output devices
try(grDevices::pdfFonts(Arial = grDevices::pdfFonts("Helvetica")[[1]]), silent = TRUE)

# Semantic, colorblind-safe Okabe-Ito / Nature-aligned palette (consistent across all 12 figures)
DIM_COL <- c(
  MSKai = "#0072B2",   # Steel blue (Autoimmune)
  MSKbm = "#009E73",   # Teal green (Bone mass)
  MSKdg = "#D55E00"    # Vermilion (Degenerative)
)

PSY_COL <- c(
  F2 = "#3C5488",      # Slate indigo (SCZ/BIP)
  F3 = "#E69F00",      # Amber gold (Neurodev.)
  F4 = "#CC3311",      # Crimson coral (Internalizing)
  F5 = "#7A5195"       # Plum purple (Substance)
)

PAIN_COL <- c(
  Unprojected = "#4D4D4D",
  MCP         = "#0072B2",
  Mixed       = "#D55E00"
)

SIGN_COL <- c(
  Positive = "#C84B31",
  Negative = "#2B6CB0",
  Neutral  = "#94A3B8"
)

DIV_PAL <- c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B")

DIM_FULL  <- c(MSKai = "Autoimmune", MSKbm = "Bone mass", MSKdg = "Degenerative")
DIM_SHORT <- c(MSKai = "MSKai", MSKbm = "MSKbm", MSKdg = "MSKdg")
PSY_LAB   <- c(F2 = "SCZ/BIP", F3 = "Neurodev.", F4 = "Internalizing", F5 = "Substance")
PSY_SHORT <- c(F2 = "SCZ/BIP", F3 = "Neurodev.", F4 = "Internal.", F5 = "Substance")

DIAG_LAB <- c(
  KNEE = "Knee OA", KNEE_OA = "Knee OA", HIP = "Hip OA", HIP_OA = "Hip OA",
  DISC = "Disc disease", LDD = "Disc disease", SPONDYLOSIS = "Spondylosis",
  RA = "RA", PSA = "PsA", AS = "AS",
  OSTEOPOROSIS = "Osteoporosis", OP = "Osteoporosis",
  SCZ = "SCZ", BIP = "BIP", BIP_noUKB = "BIP",
  ADHD = "ADHD", MDD = "MDD", MDD_noUKBB = "MDD",
  ANX = "ANX", PTSD = "PTSD", PTSD_casecontrol_EUR = "PTSD",
  PAIN = "Mixed pain", MIXED = "Mixed pain", MCP = "MCP",
  M17 = "UKB M17", ICD_MDD = "UKB ICD-MDD"
)

DIAG_SHORT <- c(
  KNEE = "Knee OA", KNEE_OA = "Knee OA", HIP = "Hip OA", HIP_OA = "Hip OA",
  DISC = "Disc", LDD = "Disc", SPONDYLOSIS = "Spond.",
  RA = "RA", PSA = "PsA", AS = "AS", OSTEOPOROSIS = "Osteop.",
  SCZ = "SCZ", BIP = "BIP", ADHD = "ADHD", MDD = "MDD", MDD_noUKBB = "MDD",
  ANX = "ANX", PTSD = "PTSD", PTSD_casecontrol_EUR = "PTSD", PAIN = "Mixed"
)

safe_diag_lab   <- function(x) ifelse(x %in% names(DIAG_LAB), unname(DIAG_LAB[x]), x)
safe_diag_short <- function(x) ifelse(x %in% names(DIAG_SHORT), unname(DIAG_SHORT[x]), x)

MSK_DIM_OF <- c(
  KNEE = "MSKdg", KNEE_OA = "MSKdg", HIP = "MSKdg", HIP_OA = "MSKdg",
  DISC = "MSKdg", SPONDYLOSIS = "MSKdg",
  RA = "MSKai", PSA = "MSKai", AS = "MSKai",
  OSTEOPOROSIS = "MSKbm"
)

clean_outcome <- function(x) sub("^PSYCH_(F[2-5]).*$", "\\1", x)

theme_clean_pub <- function(base_size = 7.8, grid = "none") {
  t <- theme_classic(base_size = base_size, base_family = FONT_FAMILY) +
    theme(
      text                = element_text(family = FONT_FAMILY, colour = "#1A1A1A", size = base_size),
      plot.title          = element_blank(),
      plot.subtitle       = element_blank(),
      plot.caption        = element_blank(),
      axis.title          = element_text(family = FONT_FAMILY, size = 7.8, colour = "#1A1A1A", face = "plain"),
      axis.text           = element_text(family = FONT_FAMILY, size = 7.5, colour = "#222222"),
      axis.line           = element_line(colour = "#222222", linewidth = 0.42),
      axis.ticks          = element_line(colour = "#222222", linewidth = 0.38),
      axis.ticks.length   = unit(1.1, "mm"),
      legend.title        = element_text(family = FONT_FAMILY, size = 7.5, face = "bold", colour = "#1A1A1A"),
      legend.text         = element_text(family = FONT_FAMILY, size = 7.5, colour = "#222222"),
      legend.key.size     = unit(3.0, "mm"),
      legend.spacing.x    = unit(2.8, "mm"),
      legend.background   = element_rect(fill = "transparent", colour = NA),
      legend.box.background = element_blank(),
      legend.margin       = margin(0.5, 0.5, 0.5, 0.5, "mm"),
      strip.background    = element_rect(fill = "#F3F5F7", colour = "#D5DCE2", linewidth = 0.35),
      strip.text          = element_text(family = FONT_FAMILY, size = 7.6, face = "bold", colour = "#1A1A1A",
                                         margin = margin(1.2, 1.8, 1.2, 1.8, "mm")),
      panel.background    = element_rect(fill = "white", colour = NA),
      plot.background     = element_rect(fill = "white", colour = NA),
      plot.margin         = margin(2.5, 2.5, 2.5, 2.5, "mm")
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

add_panel_tag <- function(p, tag, x = 0.004, y = 0.996) {
  ggdraw(p) +
    draw_label(toupper(tag), x = x, y = y, hjust = 0, vjust = 1,
               fontfamily = FONT_FAMILY, fontface = "bold", size = 10.8, colour = "#111111")
}

circlize_to_grob <- function(plot_fun) {
  cowplot::as_grob(plot_fun)
}

save_pub_figure <- function(plot_obj, stem, out_dir = OUT_MAIN, width_mm = 180, height_mm = 238, dpi = 600) {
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

p_star <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", ""))))
}

fmt_sci <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p)))
}
