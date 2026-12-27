# Figure 2 | Pain phenotype definition reshapes musculoskeletal-psychiatric genetic correlations
# Source: 04_SOURCE_DATA/Pain_construct.tsv (368,255 common SNPs; 48 rows = 12 pairs x 4 estimands)
# Non-temporal model specifications; Mixed includes UKB MCP, MVP pain intensity & FinnGen registry pain; no mediation claims.

source(file.path(Sys.getenv("R1_FIG_ROOT", "."),
                 "scripts", "00_shared_theme.R"))
suppressPackageStartupMessages({
  library(circlize)
  library(ggdist)
  library(distributional)
})

pc <- rd_r1("Pain_construct.tsv")
stopifnot(nrow(pc) == 48L, all(pc$SNPs == 368255L),
          sum(pc$lhs == "change" & pc$p_value < 0.05) == 4L,
          sum(pc$lhs == "change" & pc$holm < 0.05, na.rm = TRUE) == 2L)

psy_ord <- c("F4", "F3", "F5", "F2")
msk_ord <- c("MSKdg", "MSKbm", "MSKai")

# PANEL A: Model-Specification Profile (Unproj. | MCP | Mixed) with 95% CI ribbons
st <- pc[lhs != "change", .(msk = trait1, psy = trait2,
                             state = unname(c(raw = "Unproj.", mcp = "MCP", mixed = "Mixed")[lhs]),
                             rg = estimate, se = SE, lo, hi, p = p_value)]
st[, `:=`(
  state    = factor(state, levels = c("Unproj.", "MCP", "Mixed")),
  msk_f    = factor(msk, levels = msk_ord, labels = unname(DIM_FULL[msk_ord])),
  psy_f    = factor(psy, levels = psy_ord),
  is_focus = (msk == "MSKdg" & psy == "F4")
)]

p_A <- ggplot(st, aes(x = state, y = rg, group = psy_f, colour = psy_f)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.40) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = psy_f), alpha = 0.13, colour = NA) +
  geom_line(aes(linewidth = ifelse(is_focus, 1.35, 0.72), linetype = psy_f), show.legend = FALSE) +
  geom_point(aes(size = ifelse(is_focus, 2.55, 1.90), shape = psy_f), fill = "white", stroke = 0.78) +
  geom_point(data = st[is_focus == TRUE], size = 2.35, shape = 19, show.legend = FALSE) +
  facet_wrap(~ msk_f, nrow = 1) +
  scale_colour_manual(values = PSY_COL, labels = PSY_LAB, name = NULL) +
  scale_fill_manual(values = PSY_COL, guide = "none") +
  scale_shape_manual(values = c(F4 = 21, F3 = 24, F5 = 22, F2 = 23), labels = PSY_LAB, name = NULL) +
  scale_linetype_manual(values = c(F4 = "solid", F3 = "dashed", F5 = "longdash", F2 = "dotted"), guide = "none") +
  scale_linewidth_identity() + scale_size_identity() +
  scale_y_continuous(limits = c(-0.31, 0.57), breaks = seq(-0.2, 0.4, 0.2)) +
  labs(x = NULL, y = "Genetic correlation (rg, 95% CI)") +
  theme_clean_pub(base_size = 7.6, grid = "y") +
  theme(legend.position = "bottom", axis.text.x = element_text(size = 7.6, face = "bold"),
        panel.spacing = unit(2.2, "mm"), plot.margin = margin(2, 2, 1, 2, "mm")) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.4, fill = unname(PSY_COL[psy_ord]))))
g_A <- add_panel_tag(p_A, "A")

# PANEL B: MCP vs Mixed Residual rg with 2D 95% CIs & Iso-Contrast Contours
w_pc <- dcast(pc, trait1 + trait2 ~ lhs, value.var = c("estimate", "lo", "hi", "SE", "p_value", "holm"))
w_pc[, `:=`(
  msk = trait1, psy = trait2,
  pair_lbl = paste0(trait1, "-", unname(PSY_SHORT[trait2])),
  sig_tier = fcase(
    holm_change < 0.05, "Holm-12",
    p_value_change < 0.05, "Nominal",
    default = "NS"
  )
)]

p_B <- ggplot(w_pc, aes(x = estimate_mixed, y = estimate_mcp, colour = psy, shape = msk)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#444444", linewidth = 0.45) +
  geom_abline(slope = 1, intercept = c(0.1, 0.2, 0.3), linetype = "dashed", colour = "#D5DCE2", linewidth = 0.35) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.35) +
  geom_linerange(aes(ymin = lo_mcp, ymax = hi_mcp), linewidth = 0.40, alpha = 0.65) +
  geom_linerange(aes(xmin = lo_mixed, xmax = hi_mixed), linewidth = 0.40, alpha = 0.65) +
  geom_point(aes(fill = ifelse(sig_tier == "Holm-12", unname(PSY_COL[psy]), "white")),
             size = 2.45, stroke = 0.78) +
  geom_label_repel(data = w_pc[p_value_change < 0.05 | (msk == "MSKdg" & psy == "F2")],
                   aes(label = pair_lbl), family = FONT_FAMILY, size = TXT, fontface = "bold",
                   fill = scales::alpha("white", 0.88), linewidth = 0, label.padding = unit(0.08, "lines"),
                   box.padding = 0.35, point.padding = 0.24, force = 5, min.segment.length = 0.05,
                   segment.size = 0.24, seed = 14, show.legend = FALSE) +
  scale_colour_manual(values = PSY_COL, guide = "none") +
  scale_fill_identity() +
  scale_shape_manual(values = c(MSKdg = 21, MSKbm = 24, MSKai = 22), labels = DIM_FULL, name = NULL) +
  scale_x_continuous(limits = c(-0.30, 0.20), breaks = seq(-0.2, 0.2, 0.1)) +
  scale_y_continuous(limits = c(-0.26, 0.20), breaks = seq(-0.2, 0.2, 0.1)) +
  labs(x = "Mixed-pain residual rg (95% CI)", y = "MCP residual rg (95% CI)") +
  theme_clean_pub(base_size = 7.6, grid = "xy") +
  theme(legend.position = "bottom", plot.margin = margin(2, 3, 1, 2, "mm")) +
  guides(shape = guide_legend(nrow = 1, override.aes = list(fill = "#444444", colour = "#111111")))
g_B <- add_panel_tag(p_B, "B")

# PANEL C: Circular Radial Model-State Ring (3 MSK sectors x 4 Psych pairs)
rad_dt <- copy(w_pc)
rad_dt[, `:=`(msk_i = match(msk, msk_ord), psy_i = match(psy, psy_ord))]
setorder(rad_dt, msk_i, psy_i)

draw_panel_c <- function() {
  par(mar = c(1.2, 0.1, 0.1, 0.1), family = FONT_FAMILY, bg = NA)
  circos.clear()
  xlim_mat <- cbind(rep(0.3, 3), rep(4.7, 3))
  rownames(xlim_mat) <- msk_ord
  circos.par(start.degree = 88, gap.after = c(10, 10, 26),
             track.margin = c(0.012, 0.012), cell.padding = c(0, 0, 0, 0),
             canvas.xlim = c(-1.08, 1.08), canvas.ylim = c(-1.14, 1.08),
             points.overflow.warning = FALSE)
  circos.initialize(factors = factor(msk_ord, levels = msk_ord), xlim = xlim_mat)

  # Outer sector labels (MSK dimensions)
  circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.11, bg.border = "#333333", bg.lwd = 0.55,
                         bg.col = scales::alpha(unname(DIM_COL[msk_ord]), 0.20),
                         panel.fun = function(x, y) {
                           s <- CELL_META$sector.index
                           circos.text(CELL_META$xcenter, 0.5, labels = unname(DIM_FULL[s]),
                                       facing = "bending.inside", niceFacing = TRUE, cex = 0.68, font = 2, col = "#111111")
                         })
  # Psych labels + significance mark track
  psy_arc <- c(F4 = "Int.", F3 = "ND", F5 = "Sub.", F2 = "SB")
  circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.13, bg.border = NA,
                         panel.fun = function(x, y) {
                           sub <- rad_dt[msk == CELL_META$sector.index]
                           for (i in seq_len(nrow(sub))) {
                             mk <- ifelse(sub$holm_change[i] < 0.05, "**", ifelse(sub$p_value_change[i] < 0.05, "*", ""))
                             circos.text(i, 0.5, labels = paste0(unname(psy_arc[sub$psy[i]]), mk),
                                         facing = "bending.inside", niceFacing = TRUE, cex = 0.62,
                                         font = ifelse(mk != "", 2, 1), col = unname(PSY_COL[sub$psy[i]]))
                           }
                         })
  # Radial 3-state range track
  circos.trackPlotRegion(ylim = c(-0.28, 0.54), track.height = 0.50, bg.border = "#CBD5E1", bg.lwd = 0.45, bg.col = "#FAFBFC",
                         panel.fun = function(x, y) {
                           sub <- rad_dt[msk == CELL_META$sector.index]
                           for (g in c(-0.2, 0, 0.2, 0.4)) {
                             circos.lines(CELL_META$xlim, c(g, g), col = ifelse(g == 0, "#333333", "#DDE3E8"),
                                          lwd = ifelse(g == 0, 0.85, 0.4), lty = ifelse(g == 0, 1, 3))
                           }
                           for (i in seq_len(nrow(sub))) {
                             vals <- c(sub$estimate_raw[i], sub$estimate_mcp[i], sub$estimate_mixed[i])
                             circos.segments(i, min(vals), i, max(vals), col = "#64748B", lwd = 1.15)
                             circos.points(i, sub$estimate_raw[i],   pch = 21, bg = "#4D4D4D", col = "#111111", cex = 0.85)
                             circos.points(i, sub$estimate_mcp[i],   pch = 21, bg = "#0072B2", col = "#111111", cex = 0.85)
                             circos.points(i, sub$estimate_mixed[i], pch = 21, bg = "#D55E00", col = "#111111", cex = 0.85)
                           }
                           if (CELL_META$sector.index == "MSKdg") {
                             circos.yaxis(side = "right", at = c(-0.2, 0, 0.2, 0.4), labels = c("-0.2", "0", "0.2", "0.4"),
                                          labels.cex = 0.63, col = "#444444", tick.length = convert_x(0.7, "mm"))
                           }
                         })
  legend("bottom", horiz = TRUE, inset = c(0, -0.09), xpd = TRUE,
         legend = c("Unproj.", "MCP", "Mixed"),
         pt.bg = c("#4D4D4D", "#0072B2", "#D55E00"), col = "#111111", pch = 21,
         pt.cex = 0.9, bty = "n", cex = 0.66)
  circos.clear()
}
g_C <- add_panel_tag(circlize_to_grob(draw_panel_c), "C")

# PANEL D: Within-Model Dependent Contrast Forest (MCP minus Mixed, 3-tier sig)
chg <- pc[lhs == "change"]
chg[, `:=`(
  pair_id = paste0(unname(DIM_SHORT[trait1]), " \u00d7 ", unname(PSY_SHORT[trait2])),
  sig_cat = factor(fcase(
    holm < 0.05, "Holm-12 P<0.05 (2)",
    p_value < 0.05, "Nominal P<0.05 (2)",
    default = "NS P>=0.05 (8)"
  ), levels = c("Holm-12 P<0.05 (2)", "Nominal P<0.05 (2)", "NS P>=0.05 (8)")),
  col_eff = ifelse(p_value < 0.05, unname(DIM_COL[trait1]), "#64748B"),
  fill_eff = fifelse(holm < 0.05, unname(DIM_COL[trait1]),
             fifelse(p_value < 0.05, "white", "#CBD5E1"))
)]
setorder(chg, estimate)
chg[, pair_f := factor(pair_id, levels = pair_id)]

p_D <- ggplot(chg, aes(y = pair_f, x = estimate)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = estimate, yend = pair_f, colour = col_eff), linewidth = 0.55, alpha = 0.45) +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = col_eff), linewidth = 0.72) +
  geom_point(aes(shape = sig_cat, colour = col_eff, fill = fill_eff, size = sig_cat), stroke = 0.78) +
  geom_text(data = chg[p_value < 0.05],
            aes(x = hi + 0.012, label = sprintf("+%.3f%s", estimate, ifelse(holm < 0.05, "**", "*"))),
            hjust = 0, family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#1A1A1A") +
  scale_colour_identity() +
  scale_fill_identity() +
  scale_shape_manual(values = c("Holm-12 P<0.05 (2)" = 21, "Nominal P<0.05 (2)" = 23, "NS P>=0.05 (8)" = 21), name = NULL) +
  scale_size_manual(values = c("Holm-12 P<0.05 (2)" = 2.6, "Nominal P<0.05 (2)" = 2.4, "NS P>=0.05 (8)" = 1.85), guide = "none") +
  scale_x_continuous(limits = c(-0.07, 0.46), breaks = seq(0, 0.3, 0.1)) +
  labs(x = "Within-model contrast (MCP minus Mixed, 95% CI)", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 3, 1, 2, "mm")) +
  guides(shape = guide_legend(nrow = 2, override.aes = list(
    fill = c("#D55E00", "white", "#CBD5E1"),
    colour = c("#D55E00", "#0072B2", "#64748B"),
    size = c(2.5, 2.3, 1.9)
  )))
g_D <- add_panel_tag(p_D, "D")

# PANEL E: Split-Triangle Residual Matrix (Upper-Left: MCP | Lower-Right: Mixed)
w_pc[, `:=`(xi = match(msk, msk_ord), yi = match(psy, rev(psy_ord)))]
tri_e <- rbindlist(lapply(seq_len(nrow(w_pc)), function(k) {
  x <- w_pc$xi[k]; y <- w_pc$yi[k]
  rbind(
    data.table(id = paste0(k, "_mcp"), x = c(x - 0.48, x + 0.48, x - 0.48), y = c(y + 0.48, y + 0.48, y - 0.48), val = w_pc$estimate_mcp[k]),
    data.table(id = paste0(k, "_mix"), x = c(x + 0.48, x + 0.48, x - 0.48), y = c(y + 0.48, y - 0.48, y - 0.48), val = w_pc$estimate_mixed[k])
  )
}))
w_pc[, `:=`(
  col_mcp = ifelse(abs(estimate_mcp) > 0.17, "white", "#111111"),
  col_mix = ifelse(abs(estimate_mixed) > 0.17, "white", "#111111")
)]

p_E <- ggplot() +
  geom_polygon(data = tri_e, aes(x = x, y = y, group = id, fill = pmax(pmin(val, 0.25), -0.25)),
               colour = "white", linewidth = 0.50) +
  geom_text(data = w_pc, aes(x = xi - 0.18, y = yi + 0.21, label = sprintf("%+.2f", estimate_mcp), colour = col_mcp),
            family = FONT_FAMILY, size = TXT) +
  geom_text(data = w_pc, aes(x = xi + 0.18, y = yi - 0.22, label = sprintf("%+.2f", estimate_mixed), colour = col_mix),
            family = FONT_FAMILY, size = TXT) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = DIV_PAL, limits = c(-0.25, 0.25), breaks = c(-0.2, 0, 0.2), name = "Res. rg") +
  scale_x_continuous(breaks = seq_along(msk_ord), labels = c("Degen.", "Bone", "Autoimm."),
                     position = "top", expand = c(0.01, 0.01)) +
  scale_y_continuous(breaks = seq_along(psy_ord), labels = unname(PSY_SHORT[rev(psy_ord)]), expand = c(0.01, 0.01)) +
  labs(x = "UL: MCP | LR: Mixed", y = NULL) +
  theme_clean_pub(base_size = 7.6) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(face = "bold", size = 7.5),
        axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", legend.key.width = unit(12, "mm"), legend.key.height = unit(2.2, "mm"),
        plot.margin = margin(2, 1, 1, 2, "mm"))
g_E <- add_panel_tag(p_E, "E")

# PANEL F: Contrast Volcano (MCP minus Mixed vs -log10 P, size = 1/SE)
chg[, `:=`(nlp = -log10(p_value), prec = 1 / SE)]
p_F <- ggplot(chg, aes(x = estimate, y = nlp, fill = trait1, size = prec)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.40) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", colour = "#475569", linewidth = 0.40) +
  geom_hline(yintercept = -log10(0.05 / 12), linetype = "dashed", colour = "#CC3311", linewidth = 0.42) +
  geom_point(shape = 21, colour = "#111111", stroke = 0.42, alpha = 0.90) +
  geom_label_repel(data = chg[p_value < 0.05],
                   aes(label = paste0(trait1, "-", unname(PSY_SHORT[trait2]))),
                   family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#111111",
                   fill = scales::alpha("white", 0.88), linewidth = 0, label.padding = unit(0.07, "lines"),
                   box.padding = 0.32, point.padding = 0.24, nudge_x = 0.035, force = 6, min.segment.length = 0.05,
                   segment.size = 0.24, seed = 5, show.legend = FALSE) +
  scale_fill_manual(values = DIM_COL, labels = DIM_SHORT, name = NULL) +
  scale_size_continuous(range = c(1.8, 4.2), guide = "none") +
  scale_x_continuous(limits = c(-0.04, 0.34), breaks = c(0, 0.1, 0.2, 0.3)) +
  scale_y_continuous(limits = c(0, 19.2), breaks = seq(0, 18, 6)) +
  labs(x = "MCP minus Mixed", y = "-log10(P)") +
  theme_clean_pub(base_size = 7.6, grid = "xy") +
  theme(legend.position = "bottom", plot.margin = margin(2, 1, 1, 1, "mm")) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 2.4)))
g_F <- add_panel_tag(p_F, "F")

# PANEL G: Half-Eye Sampling Distributions for Degenerative x 4 Spectra
dg_he <- st[msk == "MSKdg"]
dg_he[, psy_f := factor(psy, levels = rev(psy_ord), labels = unname(PSY_SHORT[rev(psy_ord)]))]
dg_he[, st_f  := factor(state, levels = c("Unproj.", "MCP", "Mixed"))]

p_G <- ggplot(dg_he, aes(y = psy_f, xdist = dist_normal(rg, se), fill = st_f, colour = st_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.42) +
  stat_halfeye(.width = c(0.66, 0.95), slab_alpha = 0.38, point_size = 1.45,
               interval_size_range = c(0.45, 1.0), position = position_dodge(width = 0.62), normalize = "groups") +
  scale_fill_manual(values = c("Unproj." = "#4D4D4D", "MCP" = "#0072B2", "Mixed" = "#D55E00"), name = NULL) +
  scale_colour_manual(values = c("Unproj." = "#222222", "MCP" = "#004C7A", "Mixed" = "#9E3C00"), guide = "none") +
  scale_x_continuous(limits = c(-0.34, 0.56), breaks = c(-0.2, 0, 0.2, 0.4)) +
  labs(x = "MSKdg rg density (66%/95% CI)", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 3, 1, 1, "mm")) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(alpha = 0.75)))
g_G <- add_panel_tag(p_G, "G")

# Compose Asymmetric 7-Panel Nature Figure 2 (180 x 238 mm)
row1 <- plot_grid(g_A, g_B, ncol = 2, rel_widths = c(1.20, 0.80))
row2 <- plot_grid(g_C, g_D, ncol = 2, rel_widths = c(0.92, 1.08))
row3 <- plot_grid(g_E, g_F, g_G, ncol = 3, rel_widths = c(0.66, 0.62, 0.72))
fig2 <- plot_grid(row1, row2, row3, nrow = 3, rel_heights = c(0.86, 1.12, 0.88))

save_pub_figure(fig2, "Figure_2", out_dir = OUT_MAIN, width_mm = 180, height_mm = 238, dpi = 600)
