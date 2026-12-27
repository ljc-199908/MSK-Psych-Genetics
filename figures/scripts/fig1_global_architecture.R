# Figure 1 | Differentiated genetic architecture of musculoskeletal and psychiatric dimensions
# Source: 04_SOURCE_DATA/Global_and_joint_paths.tsv (368,822 common SNPs; 56 rows)

source(file.path(Sys.getenv("R1_FIG_ROOT", "."),
                 "scripts", "00_shared_theme.R"))
suppressPackageStartupMessages({
  library(circlize)
})

gp <- rd_r1("Global_and_joint_paths.tsv")
stopifnot(nrow(gp) == 56L, all(gp$SNPs == 368822L))
gp[, psy := clean_outcome(outcome)]

marg <- gp[analysis == "marginal" & estimand == "marginal rg"]
diff <- gp[analysis == "marginal" & estimand == "dependent difference"]
path <- gp[analysis == "simultaneous" & estimand == "standardized path"]
resd <- gp[analysis == "simultaneous" & estimand == "residual"]
totv <- gp[analysis == "simultaneous" & estimand == "total"]
pred <- gp[analysis == "simultaneous" & estimand == "predictor correlation"]

stopifnot(nrow(marg) == 12L, nrow(diff) == 12L, nrow(path) == 12L,
          nrow(resd) == 4L, nrow(totv) == 4L, nrow(pred) == 12L,
          sum(marg$adjusted < 0.05) == 5L,
          sum(diff$adjusted < 0.05) == 6L,
          sum(path$adjusted < 0.05) == 5L)

psy_ord <- c("F4", "F3", "F5", "F2")
msk_ord <- c("MSKdg", "MSKbm", "MSKai")

# Predictor correlations (agree across all 4 models; take unique pair means — identical to 7+ decimals)
pred_u <- pred[, .(estimate = mean(estimate), lo = mean(lo), hi = mean(hi), p_value = mean(p_value)), by = metric]
pred_u[, c("from", "to") := tstrsplit(metric, " vs ", fixed = TRUE)]

# PANEL A: Signed Bipartite Chord Diagram (12 marginal rg + 3 MSK-MSK predictor r)
all_nodes <- c("MSKdg", "MSKbm", "MSKai", "F4", "F3", "F5", "F2")
node_disp <- c(MSKdg = "Degen.", MSKbm = "Bone", MSKai = "Autoimm.",
               F4 = "Internal.", F3 = "Neurodev.", F5 = "Substance", F2 = "SCZ/BIP")
node_col  <- c(DIM_COL[c("MSKdg", "MSKbm", "MSKai")], PSY_COL[c("F4", "F3", "F5", "F2")])

ch_biv <- marg[, .(from = metric, to = psy, rg = estimate, sig = adjusted < 0.05, kind = "cross")]
ch_pre <- pred_u[, .(from = from, to = to, rg = estimate, sig = p_value < 0.05, kind = "pred")]
chord_df <- rbindlist(list(ch_biv, ch_pre))
chord_df[, val := pmax(abs(rg), 0.018)]
chord_df[, col := fifelse(
  kind == "pred",
  fifelse(rg >= 0, scales::alpha("#64748B", 0.55), scales::alpha("#2B6CB0", 0.50)),
  fifelse(rg >= 0,
          scales::alpha("#C84B31", fifelse(sig & abs(rg) >= 0.25, 0.82, fifelse(sig, 0.58, 0.22))),
          scales::alpha("#2B6CB0", fifelse(abs(rg) >= 0.05, 0.52, 0.24)))
)]
chord_df[, border := fifelse(kind == "cross" & sig, "#6E1A0C", fifelse(kind == "pred", "#334155", NA_character_))]
chord_df[, lwd    := fifelse(kind == "cross" & sig, 0.80, fifelse(kind == "pred", 0.50, 0.15))]

# Outer track: explained variance (1 - residual) for psych spectra; total R^2 indicator NA for MSK
exp_map <- setNames(1 - resd$estimate, resd$psy)

draw_panel_a <- function() {
  par(mar = c(1.2, 0.1, 0.1, 0.1), family = FONT_FAMILY, bg = NA)
  circos.clear()
  circos.par(start.degree = 148, gap.after = c(3.5, 3.5, 14, 3.5, 3.5, 3.5, 14),
             track.margin = c(0.008, 0.008), cell.padding = c(0, 0, 0, 0),
             canvas.xlim = c(-1.14, 1.14), canvas.ylim = c(-1.18, 1.14),
             points.overflow.warning = FALSE)
  chordDiagram(
    x = as.data.frame(chord_df[, .(from, to, val)]),
    order = all_nodes, grid.col = node_col, col = chord_df$col,
    link.border = chord_df$border, link.lwd = chord_df$lwd,
    link.sort = TRUE, link.decreasing = TRUE, transparency = 0,
    annotationTrack = "grid", annotationTrackHeight = c(0.06),
    preAllocateTracks = list(
      list(track.height = 0.18, track.margin = c(0.004, 0.004)),
      list(track.height = 0.085, track.margin = c(0.006, 0.004))
    )
  )
  circos.trackPlotRegion(track.index = 1, ylim = c(0, 1), bg.border = NA, panel.fun = function(x, y) {
    sec <- CELL_META$sector.index
    circos.text(mean(CELL_META$xlim), 0.12, labels = unname(node_disp[sec]),
                facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5),
                cex = 0.68, font = 2, col = "#1A1A1A")
  })
  circos.trackPlotRegion(track.index = 2, ylim = c(0, 1), bg.border = NA, panel.fun = function(x, y) {
    sec <- CELL_META$sector.index
    xl  <- CELL_META$xlim
    if (sec %in% names(exp_map)) {
      ev <- exp_map[[sec]]
      circos.rect(xl[1], 0.1, xl[2], 0.9, col = "#E2E8F0", border = "#64748B", lwd = 0.35)
      circos.rect(xl[1], 0.1, xl[1] + diff(xl) * ev, 0.9,
                  col = unname(node_col[sec]), border = "#1A1A1A", lwd = 0.35)
    } else {
      circos.rect(xl[1], 0.25, xl[2], 0.75, col = scales::alpha(unname(node_col[sec]), 0.35),
                  border = unname(node_col[sec]), lwd = 0.45)
    }
  })
  legend("bottom", horiz = TRUE, inset = c(0, -0.09), xpd = TRUE,
         legend = c("Bonf.-12 rg+", "NS rg+/-", "MSK pred. r"),
         fill = c("#C84B31", "#CBD5E1", "#64748B"), border = c("#6E1A0C", "#94A3B8", "#334155"),
         bty = "n", cex = 0.65)
  circos.clear()
}
g_A <- add_panel_tag(circlize_to_grob(draw_panel_a), "A")

# PANEL B: Quantitative Genomic SEM Decomposition
# Top: 3-Pair MSK Predictor Genetic Correlations (95% CI Diverging Bar/Lollipop)
# Bottom: Mutually Adjusted Standardized Path Profile (95% CI) + True-Circle R^2 Rings
pred_b1 <- copy(pred_u)
pred_b1[, `:=`(
  pair_lbl = c("MSKai vs MSKdg" = "Autoimm. - Degen.",
               "MSKai vs MSKbm" = "Autoimm. - Bone",
               "MSKbm vs MSKdg" = "Bone - Degen.")[metric],
  sig = p_value < 0.05
)]
pred_b1[, pair_f := factor(pair_lbl, levels = c("Bone - Degen.", "Autoimm. - Bone", "Autoimm. - Degen."))]

p_B1 <- ggplot(pred_b1, aes(x = estimate, y = pair_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#64748B", linewidth = 0.38) +
  geom_segment(aes(x = 0, xend = estimate, yend = pair_f, colour = estimate > 0), linewidth = 1.0, alpha = 0.65) +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = estimate > 0), linewidth = 0.65) +
  geom_point(aes(colour = estimate > 0, fill = ifelse(sig, ifelse(estimate > 0, "#B2182B", "#2166AC"), "white")),
             shape = 21, size = 2.35, stroke = 0.72) +
  geom_text(aes(x = ifelse(estimate >= 0, hi + 0.015, lo - 0.015),
                hjust = ifelse(estimate >= 0, 0, 1),
                label = sprintf("%+.2f%s", estimate, ifelse(sig, "*", ""))),
            family = FONT_FAMILY, size = 7.2 / .pt, fontface = "bold", colour = "#1E293B") +
  scale_colour_manual(values = c("TRUE" = "#B2182B", "FALSE" = "#2166AC"), guide = "none") +
  scale_fill_identity() +
  scale_x_continuous(limits = c(-0.22, 0.32), breaks = c(-0.1, 0, 0.1, 0.2)) +
  labs(x = "MSK predictor rg (95% CI; simultaneous SEM)", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.4),
        plot.margin = margin(2, 2, 1, 2, "mm"))

# B2: Mutually Adjusted Path Coefficients (95% CI) + True-Circle R^2 Donut Rings
b2_dt <- copy(path)
b2_dt[, `:=`(
  psy_f = factor(psy, levels = rev(psy_ord), labels = unname(PSY_SHORT[rev(psy_ord)])),
  msk_f = factor(metric, levels = rev(msk_ord), labels = c("Autoimm.", "Bone", "Degen.")),
  sig   = adjusted < 0.05
)]

res_d <- copy(resd)
res_d[, `:=`(
  yi   = match(psy, rev(psy_ord)),
  expl = pmax(0, 1 - estimate),
  col  = unname(PSY_COL[psy])
)]
# True visual circle aspect ratio calibrated to panel width (~82mm) vs height (~38mm)
# dx_range = 0.90, dy_range = 4.55 -> visual_y/visual_x ratio ~ (4.55/38)/(0.90/82) = 10.9 -> y_scale = 10.2
make_ring <- function(xc, yc, r_out, r_in, frac, n_pts = 96, y_scale = 10.2) {
  th_all <- seq(0, 2 * pi, length.out = n_pts)
  bg <- data.table(
    x = c(xc + r_out * sin(th_all), xc + r_in * sin(rev(th_all))),
    y = c(yc + r_out * y_scale * cos(th_all), yc + r_in * y_scale * cos(rev(th_all))),
    part = "resid"
  )
  th_fg <- seq(0, 2 * pi * max(frac, 0.008), length.out = max(14, round(n_pts * frac)))
  fg <- data.table(
    x = c(xc + r_out * sin(th_fg), xc + r_in * sin(rev(th_fg))),
    y = c(yc + r_out * y_scale * cos(th_fg), yc + r_in * y_scale * cos(rev(th_fg))),
    part = "expl"
  )
  rbind(bg, fg)
}
ring_polys <- rbindlist(lapply(seq_len(nrow(res_d)), function(k) {
  d <- res_d[k]
  p <- make_ring(xc = 0.66, yc = d$yi, r_out = 0.038, r_in = 0.023, frac = d$expl, y_scale = 10.2)
  p[, `:=`(gid = paste0(d$psy, "_", part), fill_c = ifelse(part == "expl", d$col, "#E2E8F0"))]
  p
}))

p_B2 <- ggplot(b2_dt, aes(x = estimate, y = as.numeric(psy_f), colour = metric, group = msk_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#64748B", linewidth = 0.38) +
  geom_segment(aes(x = 0, xend = estimate, y = as.numeric(psy_f) + c(MSKai=-0.24, MSKbm=0, MSKdg=0.24)[metric],
                   yend = as.numeric(psy_f) + c(MSKai=-0.24, MSKbm=0, MSKdg=0.24)[metric]),
               linewidth = 0.72, alpha = 0.55) +
  geom_linerange(aes(xmin = lo, xmax = hi,
                     y = as.numeric(psy_f) + c(MSKai=-0.24, MSKbm=0, MSKdg=0.24)[metric]),
                 linewidth = 0.60) +
  geom_point(aes(y = as.numeric(psy_f) + c(MSKai=-0.24, MSKbm=0, MSKdg=0.24)[metric],
                 fill = ifelse(sig, unname(DIM_COL[metric]), "white")),
             shape = 21, size = 2.05, stroke = 0.72) +
  geom_polygon(data = ring_polys[part == "resid"], aes(x = x, y = y, group = gid),
               inherit.aes = FALSE, fill = "#E2E8F0", colour = "#94A3B8", linewidth = 0.20) +
  geom_polygon(data = ring_polys[part == "expl"], aes(x = x, y = y, group = gid, fill = fill_c),
               inherit.aes = FALSE, colour = "#1E293B", linewidth = 0.22) +
  geom_text(data = res_d, aes(x = 0.66, y = yi, label = sprintf("%.0f%%", 100 * expl)),
            inherit.aes = FALSE, family = FONT_FAMILY, size = 6.2 / .pt, fontface = "bold", colour = "#1E293B") +
  annotate("text", x = 0.66, y = 4.74, label = "R\u00b2", family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#334155") +
  scale_colour_manual(values = DIM_COL, labels = DIM_SHORT, name = NULL) +
  scale_fill_identity() +
  scale_x_continuous(limits = c(-0.14, 0.76), breaks = c(0, 0.25, 0.50)) +
  scale_y_continuous(breaks = 1:4, labels = unname(PSY_SHORT[rev(psy_ord)]), limits = c(0.42, 4.96)) +
  labs(x = "Joint path beta (95% CI; filled: Holm-12)", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", legend.margin = margin(-2, 0, 0, 0),
        plot.margin = margin(1, 2, 1, 1, "mm")) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(fill = unname(DIM_COL[c("MSKai","MSKbm","MSKdg")]))))

g_B <- add_panel_tag((p_B1 / p_B2 + plot_layout(heights = c(0.62, 1.38))), "B")

# PANEL C: Split-Triangle Matrix (Upper-Left = Marginal rg | Lower-Right = Joint Path)
mp <- merge(
  marg[, .(psy, msk = metric, rg = estimate, rg_lo = lo, rg_hi = hi, rg_adj = adjusted)],
  path[, .(psy, msk = metric, beta = estimate, b_lo = lo, b_hi = hi, b_adj = adjusted)],
  by = c("psy", "msk")
)
mp[, `:=`(xi = match(msk, msk_ord), yi = match(psy, rev(psy_ord)))]

tri_c <- rbindlist(lapply(seq_len(nrow(mp)), function(k) {
  x <- mp$xi[k]; y <- mp$yi[k]
  rbind(
    data.table(id = paste0(k, "_m"), x = c(x - 0.48, x + 0.48, x - 0.48), y = c(y + 0.48, y + 0.48, y - 0.48),
               val = mp$rg[k], sig = mp$rg_adj[k] < 0.05),
    data.table(id = paste0(k, "_j"), x = c(x + 0.48, x + 0.48, x - 0.48), y = c(y + 0.48, y - 0.48, y - 0.48),
               val = mp$beta[k], sig = mp$b_adj[k] < 0.05)
  )
}))
mp[, `:=`(
  lab_m = sprintf("%.2f%s", rg, ifelse(rg_adj < 0.05, "*", "")),
  lab_j = sprintf("%.2f%s", beta, ifelse(b_adj < 0.05, "*", "")),
  col_m = ifelse(abs(rg) > 0.34, "white", "#111111"),
  col_j = ifelse(abs(beta) > 0.34, "white", "#111111")
)]

p_C <- ggplot() +
  geom_polygon(data = tri_c, aes(x = x, y = y, group = id, fill = pmax(pmin(val, 0.52), -0.52)),
               colour = "white", linewidth = 0.55) +
  geom_text(data = mp, aes(x = xi - 0.19, y = yi + 0.21, label = lab_m, colour = col_m,
                           fontface = ifelse(rg_adj < 0.05, "bold", "plain")),
            family = FONT_FAMILY, size = TXT) +
  geom_text(data = mp, aes(x = xi + 0.20, y = yi - 0.22, label = lab_j, colour = col_j,
                           fontface = ifelse(b_adj < 0.05, "bold", "plain")),
            family = FONT_FAMILY, size = TXT) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = DIV_PAL, limits = c(-0.52, 0.52), breaks = c(-0.4, 0, 0.4), name = "Est.") +
  scale_x_continuous(breaks = seq_along(msk_ord), labels = c("Degenerative", "Bone mass", "Autoimmune"),
                     position = "top", expand = c(0.01, 0.01)) +
  scale_y_continuous(breaks = seq_along(psy_ord), labels = unname(PSY_LAB[rev(psy_ord)]), expand = c(0.01, 0.01)) +
  labs(x = "UL: marginal rg (Bonf.-12) | LR: joint path (Holm-12)", y = NULL) +
  theme_clean_pub(base_size = 7.6) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(face = "bold", size = 7.5),
        axis.text.y = element_text(face = "bold", size = 7.5),
        axis.title.x.bottom = element_text(size = 7.5, colour = "#333333", margin = margin(t = 2)),
        legend.position = "bottom", legend.key.width = unit(16, "mm"), legend.key.height = unit(2.2, "mm"),
        plot.margin = margin(2, 2, 1, 2, "mm"))
g_C <- add_panel_tag(p_C, "C")

# PANEL D: Marginal rg vs Joint Standardized Path Concordance (2D 95% CIs)
mp[, pair_lbl := paste0(msk, "-", unname(PSY_SHORT[psy]))]
mp_lab <- mp[(msk == "MSKdg" & psy %in% c("F4", "F3", "F5")) |
             (msk == "MSKai" & psy == "F4") |
             (msk == "MSKbm" & psy == "F4")]

p_D <- ggplot(mp, aes(x = rg, y = beta, colour = msk, shape = psy)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#666666", linewidth = 0.45) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.35) +
  geom_linerange(aes(ymin = b_lo, ymax = b_hi), linewidth = 0.45, alpha = 0.72) +
  geom_linerange(aes(xmin = rg_lo, xmax = rg_hi), linewidth = 0.45, alpha = 0.72) +
  geom_point(size = 2.4, stroke = 0.65, fill = "white") +
  geom_label_repel(data = mp_lab, aes(label = pair_lbl),
                   family = FONT_FAMILY, size = TXT, fontface = "bold",
                   fill = scales::alpha("white", 0.88), linewidth = 0, label.padding = unit(0.08, "lines"),
                   box.padding = 0.34, point.padding = 0.22, force = 5, min.segment.length = 0.05,
                   segment.size = 0.25, seed = 11, show.legend = FALSE) +
  scale_colour_manual(values = DIM_COL, labels = DIM_SHORT, name = NULL) +
  scale_shape_manual(values = c(F4 = 16, F3 = 17, F5 = 15, F2 = 18), labels = PSY_SHORT, name = NULL) +
  scale_x_continuous(limits = c(-0.14, 0.56), breaks = seq(0, 0.4, 0.2)) +
  scale_y_continuous(limits = c(-0.14, 0.56), breaks = seq(0, 0.4, 0.2)) +
  labs(x = "Marginal genetic correlation (95% CI)", y = "Joint standardized path (95% CI)") +
  theme_clean_pub(base_size = 7.6, grid = "xy") +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.5, "mm"),
        plot.margin = margin(2, 3, 1, 2, "mm")) +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))
g_D <- add_panel_tag(p_D, "D")

# PANEL E: Formal Dependent Dimension Contrasts (Native sign: first minus second)
diff[, psy_f := factor(psy, levels = rev(psy_ord), labels = unname(PSY_SHORT[rev(psy_ord)]))]
diff[, met_f := factor(metric, levels = c("MSKai-MSKdg", "MSKbm-MSKdg", "MSKai-MSKbm"),
                       labels = c("AI \u2212 DG", "BM \u2212 DG", "AI \u2212 BM"))]
diff[, sig := adjusted < 0.05]
diff_cols <- c("AI \u2212 DG" = "#D55E00", "BM \u2212 DG" = "#009E73", "AI \u2212 BM" = "#0072B2")

p_E <- ggplot(diff, aes(y = psy_f, x = estimate, colour = met_f, group = met_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.45) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.64), linewidth = 0.72) +
  geom_point(aes(fill = ifelse(sig, as.character(met_f), "white")),
             position = position_dodge(width = 0.64), shape = 21, size = 2.4, stroke = 0.75) +
  geom_text(data = diff[sig == TRUE],
            aes(x = lo - 0.016, label = sprintf("%.2f%s", estimate, p_star(adjusted))),
            position = position_dodge(width = 0.64), hjust = 1,
            family = FONT_FAMILY, size = TXT, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = diff_cols, name = NULL) +
  scale_fill_manual(values = c(diff_cols, white = "white"), guide = "none") +
  scale_x_continuous(limits = c(-0.62, 0.18), breaks = c(-0.4, -0.2, 0, 0.1)) +
  labs(x = "Dependent marginal contrast (Delta rg, 95% CI; Holm-12)", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 2, 1, 2, "mm")) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(fill = unname(diff_cols))))
g_E <- add_panel_tag(p_E, "E")

# PANEL F: Outcome Variance Partition (Explained vs Residual) + Total h2
vp <- merge(resd[, .(psy, resid = estimate, r_lo = lo, r_hi = hi)],
            totv[, .(psy, total = estimate, t_lo = lo, t_hi = hi)], by = "psy")
vp[, `:=`(expl = 1 - resid,
          psy_f = factor(psy, levels = rev(psy_ord), labels = unname(PSY_SHORT[rev(psy_ord)])))]

vp_long <- rbindlist(list(
  vp[, .(psy_f, psy, comp = "Explained", val = expl)],
  vp[, .(psy_f, psy, comp = "Residual",  val = resid)]
))
vp_long[, comp := factor(comp, levels = c("Residual", "Explained"))]

p_F1 <- ggplot() +
  geom_col(data = vp_long, aes(x = val, y = psy_f, fill = comp), width = 0.56, colour = "#222222", linewidth = 0.25) +
  geom_linerange(data = vp, aes(y = psy_f, xmin = pmax(0, 1 - r_hi), xmax = 1 - r_lo), linewidth = 0.65, colour = "#111111") +
  geom_text(data = vp, aes(x = 1.03, y = psy_f, label = sprintf("%.1f%%", 100 * expl)),
            hjust = 0, family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#1A1A1A") +
  scale_fill_manual(values = c(Explained = "#D55E00", Residual = "#E2E8F0"), name = NULL) +
  scale_x_continuous(limits = c(0, 1.32), breaks = c(0, 0.5, 1.0)) +
  labs(x = "Std. variance share", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 1, 1, 2, "mm"))

p_F2 <- ggplot(vp, aes(x = total, y = psy_f, colour = psy)) +
  geom_segment(aes(x = 0, xend = total, yend = psy_f), linewidth = 0.80, alpha = 0.50) +
  geom_linerange(aes(xmin = t_lo, xmax = t_hi), linewidth = 0.70) +
  geom_point(size = 2.2) +
  scale_colour_manual(values = PSY_COL, guide = "none") +
  scale_x_continuous(limits = c(0, 0.46), breaks = c(0, 0.2, 0.4)) +
  labs(x = "Total var. (95% CI)", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        plot.margin = margin(2, 2, 1, 1, "mm"))

g_F <- add_panel_tag((p_F1 + p_F2 + plot_layout(widths = c(1.25, 0.85))), "F")

# PANEL G: Full 12-Pair Marginal vs Joint 95% CI Dumbbell Strip
g_long <- rbindlist(list(
  marg[, .(psy, msk = metric, est = estimate, lo, hi, sig = adjusted < 0.05, kind = "Marginal rg")],
  path[, .(psy, msk = metric, est = estimate, lo, hi, sig = adjusted < 0.05, kind = "Joint path")]
))
g_long[, `:=`(
  psy_f = factor(psy, levels = psy_ord, labels = unname(PSY_LAB[psy_ord])),
  msk_f = factor(msk, levels = rev(msk_ord), labels = c("Autoimm.", "Bone", "Degen.")),
  kind  = factor(kind, levels = c("Marginal rg", "Joint path"))
)]

p_G <- ggplot(g_long, aes(x = est, y = msk_f, colour = msk, shape = kind, group = kind)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.40) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.56), linewidth = 0.62) +
  geom_point(aes(fill = ifelse(sig, msk, "white")),
             position = position_dodge(width = 0.56), size = 2.15, stroke = 0.68) +
  facet_wrap(~ psy_f, nrow = 1) +
  scale_colour_manual(values = DIM_COL, guide = "none") +
  scale_fill_manual(values = c(DIM_COL, white = "white"), guide = "none") +
  scale_shape_manual(values = c("Marginal rg" = 21, "Joint path" = 23), name = NULL) +
  scale_x_continuous(limits = c(-0.14, 0.56), breaks = c(0, 0.25, 0.50)) +
  labs(x = "Estimate & 95% CI (filled: adj. P < 0.05; open: NS)", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", panel.spacing = unit(2.2, "mm"),
        plot.margin = margin(1.5, 3, 1.5, 2, "mm")) +
  guides(shape = guide_legend(nrow = 1, override.aes = list(fill = "#333333", colour = "#333333")))
g_G <- add_panel_tag(p_G, "G")

# Compose Asymmetric 7-Panel Nature Figure 1 (180 x 238 mm)
row1 <- plot_grid(g_A, g_B, ncol = 2, rel_widths = c(0.96, 1.04))
row2 <- plot_grid(g_C, g_D, ncol = 2, rel_widths = c(1.04, 0.96))
row3 <- plot_grid(g_E, g_F, ncol = 2, rel_widths = c(1.06, 0.94))
fig1 <- plot_grid(row1, row2, row3, g_G, nrow = 4, rel_heights = c(1.08, 0.96, 0.86, 0.62))

save_pub_figure(fig1, "Figure_1", out_dir = OUT_MAIN, width_mm = 180, height_mm = 238, dpi = 600)
