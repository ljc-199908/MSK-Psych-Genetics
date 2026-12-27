# Supplementary Figure S2 | Bidirectional Mendelian randomization (IVW) and overlap-aware MRlap sensitivity
# Sources: MR_DIAGNOSTIC_GRID.tsv (80 dirs: 32 nom, 28 BH80, 29 Q_P<.05, 2 Egger P<.05)
#          MRLAP_ALL80_ELIGIBILITY_AND_RESULTS.tsv (48 eligible, 46 est., 22 nom, 19 BH48, 2 timeout, 32 ineligible)
# Preserves distinct scales (IVW log-OR vs MRlap observed binary SD) and distinct multiplicity families.

source(file.path(Sys.getenv("R1_FIG_ROOT", "."),
                 "scripts", "00_shared_theme.R"))
suppressPackageStartupMessages({
  library(circlize)
  library(ComplexHeatmap)
})

mr <- rd_r1("MR_DIAGNOSTIC_GRID.tsv")
ml <- rd_r1("MRLAP_ALL80_ELIGIBILITY_AND_RESULTS.tsv")

stopifnot(nrow(mr) == 80L, nrow(ml) == 80L,
          sum(mr$P < 0.05) == 32L, sum(mr$q_BH80 < 0.05) == 28L,
          sum(ml$status == "ESTIMATED") == 46L,
          sum(ml$corrected_P < 0.05, na.rm = TRUE) == 22L,
          sum(ml$corrected_q_BH48 < 0.05, na.rm = TRUE) == 19L)

msk8 <- c("KNEE_OA", "HIP_OA", "DISC", "SPONDYLOSIS", "RA", "PSA", "AS", "OSTEOPOROSIS")
psy5 <- c("MDD_noUKBB", "ANX", "PTSD_casecontrol_EUR", "ADHD", "SCZ")
mr[, `:=`(
  dir   = fifelse(exposure %in% msk8, "MSK -> Psych", "Psych -> MSK"),
  msk_t = fifelse(exposure %in% msk8, exposure, outcome),
  psy_t = fifelse(exposure %in% psy5, exposure, outcome),
  tier  = factor(fcase(q_BH80 < 0.05, "BH80 q<0.05", P < 0.05, "Nominal P<0.05", default = "P >= 0.05"),
                 levels = c("BH80 q<0.05", "Nominal P<0.05", "P >= 0.05"))
)]
mr_w <- dcast(mr, psy_t + msk_t ~ dir, value.var = c("beta", "P", "q_BH80"))
mr_w[, `:=`(psy_o = match(psy_t, psy5), msk_o = match(msk_t, msk8))]
setorder(mr_w, psy_o, msk_o)

# PANEL A: Circular Bidirectional IVW Ring (80 Directions, 5 Psych Sectors)
draw_s2_a <- function() {
  par(mar = c(1.5, 0.1, 0.1, 0.1), family = FONT_FAMILY, bg = NA)
  circos.clear()
  xlim_m <- cbind(rep(0.3, 5), rep(8.7, 5))
  rownames(xlim_m) <- psy5
  circos.par(start.degree = 88, gap.after = c(6, 6, 6, 6, 22),
             track.margin = c(0.010, 0.010), cell.padding = c(0, 0, 0, 0),
             canvas.xlim = c(-1.14, 1.14), canvas.ylim = c(-1.16, 1.10),
             points.overflow.warning = FALSE)
  circos.initialize(factors = factor(psy5, levels = psy5), xlim = xlim_m)
  msk_s <- c(KNEE_OA = "Knee", HIP_OA = "Hip", DISC = "Disc", SPONDYLOSIS = "Spond.",
             RA = "RA", PSA = "PsA", AS = "AS", OSTEOPOROSIS = "Osteop.")
  circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.16, bg.border = NA, panel.fun = function(x, y) {
    for (i in seq_along(msk8)) {
      circos.text(i, 0.08, labels = unname(msk_s[msk8[i]]), facing = "clockwise", niceFacing = TRUE,
                  adj = c(0, 0.5), cex = 0.62, col = "#222222")
    }
  })
  p5_c <- c("#CC3311", "#D55E00", "#8E44AD", "#E69F00", "#3C5488"); names(p5_c) <- psy5
  circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.095, bg.border = "#444444", bg.lwd = 0.45,
                         bg.col = scales::alpha(p5_c, 0.22),
                         panel.fun = function(x, y) {
                           circos.text(CELL_META$xcenter, 0.5, labels = safe_diag_lab(CELL_META$sector.index),
                                       facing = "bending.inside", niceFacing = TRUE, cex = 0.64, font = 2, col = "#111111")
                         })
  circos.trackPlotRegion(ylim = c(-0.22, 0.60), track.height = 0.44, bg.border = "#CBD5E1", bg.lwd = 0.4, bg.col = "#FAFBFC",
                         panel.fun = function(x, y) {
                           sub <- mr_w[psy_t == CELL_META$sector.index]
                           circos.lines(CELL_META$xlim, c(0, 0), col = "#222222", lwd = 0.72)
                           for (i in seq_len(nrow(sub))) {
                             v1 <- sub$`beta_Psych -> MSK`[i]; q1 <- sub$`q_BH80_Psych -> MSK`[i] < 0.05; p1 <- sub$`P_Psych -> MSK`[i] < 0.05
                             c1 <- ifelse(q1, "#C84B31", ifelse(p1, "#F4A582", "#E2E8F0"))
                             circos.rect(i - 0.34, 0, i - 0.02, v1, col = c1, border = "#222222", lwd = 0.20)
                             v2 <- sub$`beta_MSK -> Psych`[i]; q2 <- sub$`q_BH80_MSK -> Psych`[i] < 0.05; p2 <- sub$`P_MSK -> Psych`[i] < 0.05
                             c2 <- ifelse(q2, "#0072B2", ifelse(p2, "#92C5DE", "#E2E8F0"))
                             circos.rect(i + 0.02, 0, i + 0.34, v2, col = c2, border = "#222222", lwd = 0.20)
                           }
                           if (CELL_META$sector.index == "MDD_noUKBB") {
                             circos.yaxis(side = "left", at = c(-0.2, 0, 0.2, 0.4), labels = c("-0.2", "0", "0.2", "0.4"),
                                          labels.cex = 0.56, col = "#444444", tick.length = convert_x(0.5, "mm"))
                           }
                         })
  legend("bottom", horiz = TRUE, inset = c(0, -0.10), xpd = TRUE,
         legend = c("Psych->MSK BH80", "MSK->Psych BH80", "Nom./NS"),
         fill = c("#C84B31", "#0072B2", "#E2E8F0"), border = "#222222", bty = "n", cex = 0.62)
  circos.clear()
}
g_A <- add_panel_tag(circlize_to_grob(draw_s2_a), "A")

# PANEL B: Directional Asymmetry Dumbbell (Top 14 IVW Pairs)
mr_w[, max_abs := pmax(abs(`beta_Psych -> MSK`), abs(`beta_MSK -> Psych`))]
mr_top <- mr_w[order(-max_abs)][1:14]
mr_top[, pair_lbl := paste0(safe_diag_short(msk_t), " - ", safe_diag_short(psy_t))]
setorder(mr_top, `beta_Psych -> MSK`)
mr_top[, pair_f := factor(pair_lbl, levels = pair_lbl)]

p_B <- ggplot(mr_top, aes(y = pair_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.40) +
  geom_segment(aes(x = `beta_MSK -> Psych`, xend = `beta_Psych -> MSK`, yend = pair_f), colour = "#94A3B8", linewidth = 0.80) +
  geom_point(aes(x = `beta_MSK -> Psych`, fill = "MSK -> Psych"), shape = 21, colour = "#111111", size = 2.15, stroke = 0.40) +
  geom_point(aes(x = `beta_Psych -> MSK`, fill = "Psych -> MSK"), shape = 24, colour = "#111111", size = 2.25, stroke = 0.40) +
  scale_fill_manual(values = c("MSK -> Psych" = "#0072B2", "Psych -> MSK" = "#C84B31"), name = NULL) +
  scale_x_continuous(limits = c(-0.14, 0.60), breaks = seq(0, 0.6, 0.2)) +
  labs(x = "IVW log-OR (top 14 pairs)", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 3, 1, 2, "mm"))
g_B <- add_panel_tag(p_B, "B")

# PANEL C: Complete MRlap Eligibility & Bias-Corrected Effect Matrix (8x10)
ml[, `:=`(
  dir   = fifelse(exposure %in% msk8, "MSK->Psych", "Psych->MSK"),
  msk_t = fifelse(exposure %in% msk8, exposure, outcome),
  psy_t = fifelse(exposure %in% psy5, exposure, outcome)
)]
col_k <- c(paste0("MP_", psy5), paste0("PM_", psy5))
col_l <- c(safe_diag_short(psy5), safe_diag_short(psy5))
ml_mat <- matrix(NA_real_, length(msk8), length(col_k), dimnames = list(safe_diag_short(msk8), col_k))
ml_txt <- matrix("", length(msk8), length(col_k), dimnames = dimnames(ml_mat))
for (k in seq_len(nrow(ml))) {
  r <- safe_diag_short(ml$msk_t[k])
  cc <- paste0(ifelse(ml$dir[k] == "MSK->Psych", "MP_", "PM_"), ml$psy_t[k])
  if (ml$status[k] == "ESTIMATED") {
    ml_mat[r, cc] <- ml$corrected[k]
    mk <- ifelse(ml$corrected_q_BH48[k] < 0.05, "**", ifelse(ml$corrected_P[k] < 0.05, "*", ""))
    ml_txt[r, cc] <- sprintf("%.2f%s", ml$corrected[k], mk)
  } else if (ml$status[k] == "NOT_ESTIMATED_TIME_LIMIT") {
    ml_txt[r, cc] <- "T"
  } else {
    ml_txt[r, cc] <- "\u2013"
  }
}
ht_ml <- Heatmap(
  ml_mat, name = "MRlap SD", col = colorRamp2(c(-0.15, 0, 0.20, 0.42), c("#2166AC", "#F7F7F7", "#F4A582", "#B2182B")),
  na_col = "#F1F5F9", cluster_rows = FALSE, cluster_columns = FALSE,
  column_split = factor(c(rep("MSK -> Psych", 5), rep("Psych -> MSK", 5)), levels = c("MSK -> Psych", "Psych -> MSK")),
  column_gap = unit(2.2, "mm"), column_labels = col_l, column_names_rot = 0, column_names_centered = TRUE,
  column_title_gp = gpar(fontfamily = FONT_FAMILY, fontsize = 7.5, fontface = "bold"),
  column_names_gp = gpar(fontfamily = FONT_FAMILY, fontsize = 7.5, fontface = "bold"),
  row_names_side = "left", row_names_gp = gpar(fontfamily = FONT_FAMILY, fontsize = 7.5, fontface = "bold"),
  rect_gp = gpar(col = "white", lwd = 0.50),
  heatmap_legend_param = list(title_gp = gpar(fontfamily = FONT_FAMILY, fontsize = 7.5, fontface = "bold"),
                              labels_gp = gpar(fontfamily = FONT_FAMILY, fontsize = 7.5),
                              at = c(-0.1, 0, 0.2, 0.4), direction = "horizontal", legend_width = unit(26, "mm")),
  cell_fun = function(j, i, x, y, width, height, fill) {
    tx <- ml_txt[i, j]
    v  <- ml_mat[i, j]
    grid.text(tx, x, y, gp = gpar(fontfamily = FONT_FAMILY, fontsize = 7.5,
                                  fontface = ifelse(grepl("\\*\\*", tx), "bold", "plain"),
                                  col = ifelse(!is.na(v) && v > 0.28, "white", ifelse(tx %in% c("\u2013", "T"), "#64748B", "#111111"))))
  }
)
g_C <- add_panel_tag(
  grid::grid.grabExpr(draw(ht_ml, heatmap_legend_side = "bottom", padding = unit(c(1, 2, 1, 2), "mm")), wrap.grobs = TRUE),
  "C"
)

# PANEL D: IVW Heterogeneity (Cochran Q) vs Pleiotropy (MR-Egger Intercept)
mr[, `:=`(q_nlp = pmin(-log10(pmax(Q_P, 1e-45)), 45),
          e_nlp = pmin(-log10(pmax(egger_intercept_P, 1e-4)), 2.5))]
tier_c <- c("BH80 q<0.05" = "#CC3311", "Nominal P<0.05" = "#0072B2", "P >= 0.05" = "#CBD5E1")

p_D <- ggplot(mr, aes(x = q_nlp, y = e_nlp, fill = tier, shape = tier, size = n)) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "#666666", linewidth = 0.38) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "#666666", linewidth = 0.38) +
  geom_point(colour = "#111111", stroke = 0.32, alpha = 0.85) +
  scale_fill_manual(values = tier_c, name = NULL) +
  scale_shape_manual(values = c("BH80 q<0.05" = 21, "Nominal P<0.05" = 21, "P >= 0.05" = 21), guide = "none") +
  scale_size_continuous(range = c(1.3, 3.6), guide = "none") +
  labs(x = "Cochran Q (-log10 P)", y = "Egger intercept (-log10 P)") +
  theme_clean_pub(base_size = 7.5, grid = "xy") +
  theme(legend.position = "bottom", plot.margin = margin(2, 1, 1, 2, "mm")) +
  guides(fill = guide_legend(nrow = 2, override.aes = list(shape = 21, size = 2.2)))
g_D <- add_panel_tag(p_D, "D")

# PANEL E: IVW vs Weighted Median Concordance with Leave-One-Out Ranges
p_E <- ggplot(mr, aes(x = beta, y = median_beta, colour = tier)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#555555", linewidth = 0.40) +
  geom_segment(aes(x = loo_min, xend = loo_max, yend = median_beta), linewidth = 0.45, alpha = 0.65) +
  geom_point(size = 1.85, alpha = 0.88) +
  scale_colour_manual(values = c("BH80 q<0.05" = "#CC3311", "Nominal P<0.05" = "#0072B2", "P >= 0.05" = "#94A3B8"), guide = "none") +
  labs(x = "IVW log-OR (LOO range)", y = "Weighted median") +
  theme_clean_pub(base_size = 7.5, grid = "xy") +
  theme(plot.margin = margin(2, 1, 1, 1, "mm"))
g_E <- add_panel_tag(p_E, "E")

# PANEL F: MRlap Observed vs Bias-Corrected Scatter (95% CIs; 46 Estimated)
ml_e <- ml[status == "ESTIMATED"]
ml_e[, m_tier := factor(fcase(corrected_q_BH48 < 0.05, "BH48 q<0.05",
                              corrected_P < 0.05, "Nominal P<0.05",
                              default = "P >= 0.05"),
                        levels = c("BH48 q<0.05", "Nominal P<0.05", "P >= 0.05"))]
p_F <- ggplot(ml_e, aes(x = observed, y = corrected, colour = m_tier)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#555555", linewidth = 0.40) +
  geom_linerange(aes(ymin = corrected_lo, ymax = corrected_hi), linewidth = 0.35, alpha = 0.55) +
  geom_point(size = 1.9, alpha = 0.88) +
  scale_colour_manual(values = c("BH48 q<0.05" = "#009E73", "Nominal P<0.05" = "#0072B2", "P >= 0.05" = "#94A3B8"), name = NULL) +
  labs(x = "MRlap observed (SD)", y = "MRlap corrected (SD)") +
  theme_clean_pub(base_size = 7.5, grid = "xy") +
  theme(legend.position = "bottom", plot.margin = margin(2, 2, 1, 1, "mm")) +
  guides(colour = guide_legend(nrow = 2))
g_F <- add_panel_tag(p_F, "F")

row1 <- plot_grid(g_A, g_B, ncol = 2, rel_widths = c(1.06, 0.94))
row3 <- plot_grid(g_D, g_E, g_F, ncol = 3, rel_widths = c(1.0, 0.98, 1.02))
fig_s2 <- plot_grid(row1, g_C, row3, nrow = 3, rel_heights = c(1.04, 0.92, 0.84))

save_pub_figure(fig_s2, "Figure_S2", out_dir = OUT_SUPP, width_mm = 180, height_mm = 242, dpi = 600)
