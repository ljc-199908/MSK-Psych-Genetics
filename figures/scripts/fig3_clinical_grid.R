# Figure 3 | Clinical heterogeneity across musculoskeletal and psychiatric diagnoses
# Sources: 04_SOURCE_DATA/Pain_grid.tsv (354,697 SNPs; full 8x6 = 48 pairs incl. low-precision AS)
#          04_SOURCE_DATA/Six_clinical_priority_pairs.tsv (6 prespecified knee/hip pairs)

source(file.path(Sys.getenv("R1_FIG_ROOT", "."),
                 "scripts", "00_shared_theme.R"))
suppressPackageStartupMessages({
  library(circlize)
  library(ComplexHeatmap)
  library(ggridges)
})

pg <- rd_r1("Pain_grid.tsv")
s6 <- rd_r1("Six_clinical_priority_pairs.tsv")

chg <- pg[lhs == "change"]
raw <- pg[lhs == "raw"]
mcp <- pg[lhs == "mcp"]
mix <- pg[lhs == "mixed"]

stopifnot(nrow(pg) == 192L, nrow(chg) == 48L, nrow(s6) == 24L,
          all(pg$SNPs == 354697L),
          sum(chg$p_value < 0.05) == 29L,
          sum(chg$holm < 0.05, na.rm = TRUE) == 12L)

ms8 <- c("KNEE", "HIP", "DISC", "SPONDYLOSIS", "RA", "PSA", "AS", "OSTEOPOROSIS")
ms8_lbl <- c(KNEE = "Knee OA", HIP = "Hip OA", DISC = "Disc disease", SPONDYLOSIS = "Spondylosis",
             RA = "RA", PSA = "PsA", AS = "AS (low prec.)", OSTEOPOROSIS = "Osteoporosis")
ms8_sh  <- c(KNEE = "Knee", HIP = "Hip", DISC = "Disc", SPONDYLOSIS = "Spond.",
             RA = "RA", PSA = "PsA", AS = "AS*", OSTEOPOROSIS = "Osteop.")
ps6 <- c("MDD", "ANX", "PTSD", "ADHD", "SCZ", "BIP")

pg_w <- dcast(pg, trait1 + trait2 + precision ~ lhs, value.var = c("estimate", "lo", "hi", "SE", "p_value", "holm"))
pg_w[, msk_dim := unname(MSK_DIM_OF[trait1])]

# PANEL A: Clinical Bipartite Chord Diagram (29 nominal & 12 Holm-48 contrasts)
ch_df <- chg[p_value < 0.05, .(from = trait1, to = trait2, val = abs(estimate),
                               est = estimate, is_holm = holm < 0.05)]
# Ensure all 8 MSK and 6 Psych sectors appear even if 0 nominal links (AS, BIP)
pad_df <- data.table(from = c("AS", "OSTEOPOROSIS"), to = c("BIP", "BIP"), val = 0.001, est = 0, is_holm = FALSE, pad = TRUE)
ch_df[, pad := FALSE]
ch_all <- rbindlist(list(ch_df, pad_df))
ch_all[, col := fifelse(
  pad, scales::alpha("white", 0),
  fifelse(est >= 0,
          scales::alpha("#C84B31", fifelse(is_holm, 0.80, 0.34)),
          scales::alpha("#2B6CB0", 0.50))
)]
ch_all[, border := fifelse(pad, NA_character_, fifelse(is_holm, "#6E1A0C", NA_character_))]

ord_ch <- c(ms8, ps6)
col_ch <- c(
  KNEE = "#D55E00", HIP = "#E67E22", DISC = "#B91C1C", SPONDYLOSIS = "#991B1B",
  RA = "#0072B2", PSA = "#2E86C1", AS = "#94A3B8", OSTEOPOROSIS = "#009E73",
  MDD = "#CC3311", ANX = "#E06D53", PTSD = "#9E2A2B", ADHD = "#E69F00", SCZ = "#3C5488", BIP = "#64748B"
)
disp_ch <- c(ms8_sh, setNames(ps6, ps6))

draw_panel_a <- function() {
  par(mar = c(1.0, 0.1, 0.1, 0.1), family = FONT_FAMILY, bg = NA)
  circos.clear()
  circos.par(start.degree = 158, gap.after = c(rep(2.5, 7), 12, 2.5, 2.5, 2.5, 2.5, 5.5, 12),
             track.margin = c(0.008, 0.008), cell.padding = c(0, 0, 0, 0),
             canvas.xlim = c(-1.16, 1.16), canvas.ylim = c(-1.18, 1.14),
             points.overflow.warning = FALSE)
  chordDiagram(
    x = as.data.frame(ch_all[, .(from, to, val)]),
    order = ord_ch, grid.col = col_ch, col = ch_all$col,
    link.border = ch_all$border, link.lwd = ifelse(ch_all$is_holm, 0.72, 0.15),
    link.sort = TRUE, link.decreasing = TRUE, transparency = 0,
    annotationTrack = "grid", annotationTrackHeight = c(0.06),
    preAllocateTracks = list(list(track.height = 0.19, track.margin = c(0.004, 0.004)))
  )
  circos.trackPlotRegion(track.index = 1, ylim = c(0, 1), bg.border = NA, panel.fun = function(x, y) {
    sec <- CELL_META$sector.index
    circos.text(mean(CELL_META$xlim), 0.10, labels = unname(disp_ch[sec]),
                facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5),
                cex = 0.65, font = 2, col = ifelse(sec == "AS", "#64748B", "#1A1A1A"))
  })
  legend("bottom", horiz = TRUE, inset = c(0, -0.09), xpd = TRUE,
         legend = c("Holm-48 (+)", "Nominal (+)", "Nominal (-)"),
         fill = c("#C84B31", scales::alpha("#C84B31", 0.35), "#2B6CB0"),
         border = c("#6E1A0C", "#C84B31", "#1E3A8A"), bty = "n", cex = 0.63)
  circos.clear()
}
g_A <- add_panel_tag(circlize_to_grob(draw_panel_a), "A")

# PANEL B: Split-Cell Dual-Triangle 8x6 Matrix (UL: Marginal rg | LR: Mixed res.)
pg_w[, `:=`(xi = match(trait2, ps6), yi = match(trait1, rev(ms8)))]
tri_b <- rbindlist(lapply(seq_len(nrow(pg_w)), function(k) {
  x <- pg_w$xi[k]; y <- pg_w$yi[k]
  rbind(
    data.table(id = paste0(k, "_raw"), x = c(x - 0.48, x + 0.48, x - 0.48), y = c(y + 0.48, y + 0.48, y - 0.48), val = pg_w$estimate_raw[k]),
    data.table(id = paste0(k, "_mix"), x = c(x + 0.48, x + 0.48, x - 0.48), y = c(y + 0.48, y - 0.48, y - 0.48), val = pg_w$estimate_mixed[k])
  )
}))
holm_boxes <- pg_w[holm_change < 0.05]

p_B <- ggplot() +
  geom_polygon(data = tri_b, aes(x = x, y = y, group = id, fill = pmax(pmin(val, 0.48), -0.48)),
               colour = "white", linewidth = 0.38) +
  geom_rect(data = holm_boxes, aes(xmin = xi - 0.48, xmax = xi + 0.48, ymin = yi - 0.48, ymax = yi + 0.48),
            fill = NA, colour = "#111111", linewidth = 0.55) +
  geom_hline(yintercept = c(1.5, 4.5), colour = "#222222", linewidth = 0.65) +
  scale_fill_gradientn(colours = DIV_PAL, limits = c(-0.48, 0.48), breaks = c(-0.4, 0, 0.4), name = "rg") +
  scale_x_continuous(breaks = seq_along(ps6), labels = ps6, position = "top", expand = c(0.01, 0.01)) +
  scale_y_continuous(breaks = seq_along(ms8), labels = unname(ms8_lbl[rev(ms8)]), expand = c(0.01, 0.01)) +
  labs(x = "UL: unprojected rg | LR: Mixed residual rg (black box: Holm-48)", y = NULL) +
  theme_clean_pub(base_size = 7.6) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(face = "bold", size = 7.5),
        axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", legend.key.width = unit(16, "mm"), legend.key.height = unit(2.2, "mm"),
        plot.margin = margin(2, 2, 1, 2, "mm"))
g_B <- add_panel_tag(p_B, "B")

# PANEL C: Multi-Diagnosis 95% CI Effect-Interval Panel
# 48 MCP-minus-Mixed contrasts with 95% CIs across 6 psych cols
c_dt <- copy(chg)
c_dt[, `:=`(
  msk_f = factor(trait1, levels = rev(ms8), labels = unname(ms8_lbl[rev(ms8)])),
  psy_f = factor(trait2, levels = ps6),
  tier  = factor(fcase(
    holm < 0.05, "Holm-48 (12)",
    p_value < 0.05, "Nominal (17)",
    default = "NS (19)"
  ), levels = c("Holm-48 (12)", "Nominal (17)", "NS (19)")),
  col_t = fcase(holm < 0.05, "#B91C1C", p_value < 0.05, "#D55E00", default = "#64748B"),
  fil_t = fcase(holm < 0.05, "#B91C1C", p_value < 0.05, "white",   default = "#CBD5E1")
)]
# Add concise Holm/Nom hit counts directly into facet strip labels
cnt_ps <- c_dt[, .(nh = sum(holm < 0.05), nn = sum(p_value < 0.05)), by = trait2]
ps_strip <- setNames(sprintf("%s (%d/%d)", cnt_ps$trait2, cnt_ps$nh, cnt_ps$nn), cnt_ps$trait2)
c_dt[, psy_strip := factor(unname(ps_strip[trait2]), levels = unname(ps_strip[ps6]))]

p_C <- ggplot(c_dt, aes(x = estimate, y = msk_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#64748B", linewidth = 0.35) +
  geom_hline(yintercept = c(1.5, 4.5), colour = "#E2E8F0", linewidth = 0.55) +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = col_t), linewidth = 0.52) +
  geom_point(aes(shape = tier, colour = col_t, fill = fil_t, size = tier), stroke = 0.62) +
  facet_wrap(~ psy_strip, nrow = 1) +
  scale_colour_identity() +
  scale_fill_identity() +
  scale_shape_manual(values = c("Holm-48 (12)" = 21, "Nominal (17)" = 23, "NS (19)" = 21), name = NULL) +
  scale_size_manual(values = c("Holm-48 (12)" = 2.05, "Nominal (17)" = 1.85, "NS (19)" = 1.45), guide = "none") +
  scale_x_continuous(limits = c(-0.14, 0.34), breaks = c(0, 0.2)) +
  labs(x = "MCP minus Mixed (95% CI; strip: Holm-48 / nominal hits)", y = NULL) +
  theme_clean_pub(base_size = 7.4, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.2),
        axis.text.x = element_text(size = 7.0),
        strip.text = element_text(size = 6.9, face = "bold", margin = margin(1, 0.5, 1, 0.5, "mm")),
        panel.spacing = unit(1.0, "mm"),
        legend.position = "bottom", legend.margin = margin(-2, 0, 0, 0),
        plot.margin = margin(2, 1.5, 1, 1.5, "mm")) +
  guides(shape = guide_legend(nrow = 1, override.aes = list(
    fill = c("#B91C1C", "white", "#CBD5E1"),
    colour = c("#B91C1C", "#D55E00", "#64748B"),
    size = c(2.2, 2.0, 1.6)
  )))
g_C <- add_panel_tag(p_C, "C")

# PANEL D: Prespecified Six Knee & Hip Priority Pairs (States + Dependent Delta)
s6_ord <- paste(rep(c("Knee OA", "Hip OA"), each = 3), rep(c("MDD", "ANX", "PTSD"), 2), sep = " / ")
s6[, pair_f := factor(paste(safe_diag_lab(trait1), trait2, sep = " / "), levels = rev(s6_ord))]

s6_st <- s6[lhs != "change"]
s6_st[, st_f := factor(unname(c(raw = "Unproj.", mcp = "MCP", mixed = "Mixed")[lhs]),
                       levels = c("Unproj.", "MCP", "Mixed"))]
p_D1 <- ggplot(s6_st, aes(y = pair_f, x = estimate, colour = st_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.38) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.56), linewidth = 0.58) +
  geom_point(position = position_dodge(width = 0.56), size = 1.85) +
  scale_colour_manual(values = c("Unproj." = "#4D4D4D", "MCP" = "#0072B2", "Mixed" = "#D55E00"), name = NULL) +
  scale_x_continuous(limits = c(-0.32, 0.33), breaks = c(-0.2, 0, 0.2)) +
  labs(x = "State rg (95% CI)", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", legend.key.width = unit(2.5, "mm"),
        legend.spacing.x = unit(1.5, "mm"), plot.margin = margin(2, 1, 1, 2, "mm")) +
  guides(colour = guide_legend(nrow = 2))

s6_c <- s6[lhs == "change"]
p_D2 <- ggplot(s6_c, aes(y = pair_f, x = estimate, colour = trait1)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.38) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.72) +
  geom_point(aes(shape = holm < 0.05), size = 2.4, stroke = 0.85, fill = "white") +
  scale_colour_manual(values = c(KNEE = "#D55E00", HIP = "#0072B2"), guide = "none") +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 21), labels = c("TRUE" = "Holm-48", "FALSE" = "Nom."), name = NULL) +
  scale_x_continuous(limits = c(-0.01, 0.20), breaks = c(0, 0.1, 0.2)) +
  labs(x = "MCP - Mixed", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        legend.position = "bottom", legend.spacing.x = unit(1.5, "mm"), plot.margin = margin(2, 2, 1, 1, "mm")) +
  guides(shape = guide_legend(nrow = 2))

g_D <- add_panel_tag((p_D1 + p_D2 + plot_layout(widths = c(1.18, 0.88))), "D")

# PANEL E: Clinical Contrast Volcano (All 48 Pairs)
chg[, `:=`(
  nlp = -log10(p_value),
  grp = fcase(trait1 %in% c("KNEE", "HIP"), "Joint OA",
              trait1 %in% c("DISC", "SPONDYLOSIS"), "Spine degen.",
              trait1 %in% c("RA", "PSA", "AS"), "Autoimmune",
              default = "Bone"),
  low_p = precision != "adequate",
  lbl = paste0(unname(ms8_sh[trait1]), "-", trait2)
)]
grp_c4 <- c("Joint OA" = "#D55E00", "Spine degen." = "#991B1B", "Autoimmune" = "#0072B2", "Bone" = "#009E73")

p_E <- ggplot(chg, aes(x = estimate, y = nlp, fill = grp, shape = low_p)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.38) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", colour = "#475569", linewidth = 0.38) +
  geom_hline(yintercept = -log10(0.05 / 48), linetype = "dashed", colour = "#CC3311", linewidth = 0.42) +
  geom_point(size = 2.15, colour = "#111111", stroke = 0.35, alpha = 0.88) +
  geom_label_repel(data = chg[holm < 0.05 & (estimate >= 0.13 | trait1 == "KNEE")],
                   aes(label = lbl), family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#111111",
                   fill = scales::alpha("white", 0.88), linewidth = 0, label.padding = unit(0.06, "lines"),
                   box.padding = 0.36, point.padding = 0.22, force = 9, min.segment.length = 0.04,
                   segment.size = 0.22, max.overlaps = 15, seed = 14, show.legend = FALSE) +
  scale_fill_manual(values = grp_c4, name = NULL) +
  scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24), guide = "none") +
  scale_x_continuous(limits = c(-0.08, 0.28), breaks = seq(0, 0.2, 0.1)) +
  scale_y_continuous(limits = c(0, 12.8), breaks = seq(0, 12, 4)) +
  labs(x = "MCP minus Mixed (48 pairs)", y = "-log10(P)") +
  theme_clean_pub(base_size = 7.5, grid = "xy") +
  theme(legend.position = "bottom", plot.margin = margin(2, 1, 1, 2, "mm")) +
  guides(fill = guide_legend(nrow = 2, override.aes = list(shape = 21, size = 2.2)))
g_E <- add_panel_tag(p_E, "E")

# PANEL F: Ridgeline Distribution of MCP - Mixed Across 6 Psychiatric Diagnoses
chg[, psy_f := factor(trait2, levels = rev(ps6))]
p_F <- ggplot(chg, aes(x = estimate, y = psy_f, fill = after_stat(x))) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.42) +
  geom_density_ridges_gradient(scale = 1.32, rel_min_height = 0.02, bandwidth = 0.032,
                               colour = "#222222", linewidth = 0.35,
                               jittered_points = TRUE, position = position_points_jitter(width = 0.002, height = 0),
                               point_shape = "|", point_size = 2.2, point_alpha = 0.82, point_colour = "#111111") +
  scale_fill_gradient2(low = "#2B6CB0", mid = "#F5F5F5", high = "#C84B31", midpoint = 0, limits = c(-0.10, 0.25), guide = "none") +
  scale_x_continuous(limits = c(-0.09, 0.28), breaks = c(0, 0.1, 0.2)) +
  labs(x = "MCP minus Mixed dist.", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5), plot.margin = margin(2, 1, 1, 1, "mm"))
g_F <- add_panel_tag(p_F, "F")

# PANEL G: MCP vs Mixed Residual rg Scatter Across All 48 Clinical Pairs
pg_w[, psy_grp := fcase(trait2 %in% c("MDD", "ANX", "PTSD"), "Internal.",
                        trait2 == "ADHD", "Neurodev.",
                        default = "SCZ/BIP")]
p_G <- ggplot(pg_w, aes(x = estimate_mixed, y = estimate_mcp, fill = psy_grp, shape = holm_change < 0.05)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#444444", linewidth = 0.45) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.35) +
  geom_point(size = 2.15, colour = "#111111", stroke = 0.35, alpha = 0.86) +
  scale_fill_manual(values = c("Internal." = "#CC3311", "Neurodev." = "#E69F00", "SCZ/BIP" = "#3C5488"), name = NULL) +
  scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 23), labels = c("Other", "Holm-48"), name = NULL) +
  scale_x_continuous(limits = c(-0.28, 0.24), breaks = c(-0.2, 0, 0.2)) +
  scale_y_continuous(limits = c(-0.22, 0.24), breaks = c(-0.2, 0, 0.2)) +
  labs(x = "Mixed residual rg", y = "MCP residual rg") +
  theme_clean_pub(base_size = 7.5, grid = "xy") +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.2, "mm"),
        plot.margin = margin(2, 2, 1, 1, "mm")) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(shape = 21, size = 2.1)),
         shape = guide_legend(nrow = 1))
g_G <- add_panel_tag(p_G, "G")

# PANEL H: Compact 3-State Range Strip Across All 48 Clinical Pairs
pg_w[, `:=`(
  dim_f = factor(msk_dim, levels = c("MSKdg", "MSKai", "MSKbm"), labels = c("Degenerative", "Autoimmune (AS*: low prec.)", "Bone")),
  pair_s = paste0(unname(ms8_sh[trait1]), "-", trait2)
)]
setorder(pg_w, dim_f, -estimate_change)
pg_w[, pair_f := factor(pair_s, levels = pair_s)]

p_H <- ggplot(pg_w, aes(x = pair_f)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.38) +
  geom_segment(aes(y = pmin(estimate_raw, estimate_mcp, estimate_mixed),
                   yend = pmax(estimate_raw, estimate_mcp, estimate_mixed)), colour = "#94A3B8", linewidth = 0.52) +
  geom_point(aes(y = estimate_raw,   colour = "Unproj."), shape = 16, size = 1.45) +
  geom_point(aes(y = estimate_mcp,   colour = "MCP"),     shape = 17, size = 1.55) +
  geom_point(aes(y = estimate_mixed, colour = "Mixed"),   shape = 15, size = 1.45) +
  facet_grid(~ dim_f, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = c("Unproj." = "#4D4D4D", "MCP" = "#0072B2", "Mixed" = "#D55E00"), name = NULL) +
  scale_y_continuous(limits = c(-0.26, 0.50), breaks = c(-0.2, 0, 0.2, 0.4)) +
  labs(x = NULL, y = "Clinical rg") +
  theme_clean_pub(base_size = 7.5, grid = "y") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7.5),
        legend.position = "top", legend.margin = margin(0, 0, 0, 0, "mm"),
        panel.spacing = unit(1.8, "mm"), plot.margin = margin(1, 2, 1, 2, "mm")) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.2)))
g_H <- add_panel_tag(p_H, "H")

# Compose Asymmetric 8-Panel Nature Figure 3 (180 x 244 mm)
row1 <- plot_grid(g_A, g_B, ncol = 2, rel_widths = c(0.92, 1.08))
row2 <- plot_grid(g_C, g_D, ncol = 2, rel_widths = c(1.14, 0.86))
row3 <- plot_grid(g_E, g_F, g_G, ncol = 3, rel_widths = c(0.76, 0.60, 0.64))
fig3 <- plot_grid(row1, row2, row3, g_H, nrow = 4, rel_heights = c(0.95, 0.92, 0.78, 0.72))

save_pub_figure(fig3, "Figure_3", out_dir = OUT_MAIN, width_mm = 180, height_mm = 244, dpi = 600)
