# Supplementary Figure S3 | Complete LAVA regional testing coverage, denominators, and full 92-region alignment
# Sources: LAVA_factor_univariate.tsv, LAVA_factor_summary.tsv, LAVA_diagnoses_tested.tsv,
#          Diagnostic_region_coverage.tsv, Local_alignment.tsv

source(file.path(Sys.getenv("R1_FIG_ROOT", "."),
                 "scripts", "00_shared_theme.R"))
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

lu  <- rd_r1("LAVA_factor_univariate.tsv")
lfs <- rd_r1("LAVA_factor_summary.tsv")
ld  <- rd_r1("LAVA_diagnoses_tested.tsv")
drc <- rd_r1("Diagnostic_region_coverage.tsv")
la  <- rd_r1("Local_alignment.tsv")

# PANEL A: Univariate LAVA Coverage & Screening Pass Counts Across 2,495 Regions
tr7 <- c("MSKdg", "MSKbm", "MSKai", "F4", "F3", "F5", "F2")
tr7_l <- c(MSKdg = "Degenerative", MSKbm = "Bone mass", MSKai = "Autoimmune",
           F4 = "Internalizing", F3 = "Neurodev.", F5 = "Substance", F2 = "SCZ/BIP")
u_sum <- lu[, .(
  est    = sum(!is.na(p)),
  screen = sum(!is.na(p) & p < 0.05 / 2495)
), by = trait]
u_sum[, tr_f := factor(trait, levels = rev(tr7), labels = unname(tr7_l[rev(tr7)]))]

p_A <- ggplot(u_sum, aes(y = tr_f)) +
  geom_col(aes(x = 2495), fill = "#F1F5F9", width = 0.60) +
  geom_col(aes(x = est, fill = "Univariate est."), width = 0.60, colour = "#222222", linewidth = 0.25) +
  geom_col(aes(x = screen, fill = "Screen P<0.05/2495"), width = 0.60, colour = "#222222", linewidth = 0.25) +
  geom_text(aes(x = est + 40, label = sprintf("%d (%d)", est, screen)),
            hjust = 0, family = FONT_FAMILY, size = TXT, colour = "#111111") +
  scale_fill_manual(values = c("Univariate est." = "#60A5FA", "Screen P<0.05/2495" = "#1E3A8A"), name = NULL) +
  scale_x_continuous(limits = c(0, 3150), breaks = c(0, 1000, 2000, 2495)) +
  labs(x = "GRCh37 regions (n = 2,495)", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 2, 1, 2, "mm"))
g_A <- add_panel_tag(p_A, "A")

# PANEL B: Complete 12-Pair Factor LAVA Accounting Matrix (LAVA_factor_summary)
lfs[, pair_lbl := paste0(unname(DIM_SHORT[msk]), " \u00d7 ", unname(PSY_SHORT[psych]))]
p12_ord <- paste0(rep(c("MSKdg", "MSKbm", "MSKai"), each = 4), " \u00d7 ",
                  rep(c("Internal.", "SCZ/BIP", "Substance", "Neurodev."), 3))
lfs[, pair_f := factor(pair_lbl, levels = rev(p12_ord))]
m_lfs <- melt(lfs[, .(pair_f, Unavail. = unavailable, `Scr. fail` = screen_failed,
                      Tested = tested, NS = not_significant, `BH+` = positive, `BH-` = negative)],
              id.vars = "pair_f", variable.name = "col", value.name = "cnt")
m_lfs[, bg := fcase(col == "Unavail.", "#F1F5F9", col == "Scr. fail", "#E2E8F0",
                    col == "Tested", "#DBEAFE", col == "NS", "#E0E7FF",
                    col == "BH+" & cnt > 0, "#FECACA", col == "BH-" & cnt > 0, "#BFDBFE",
                    default = "#F8FAFC")]

p_B <- ggplot(m_lfs, aes(x = col, y = pair_f)) +
  geom_tile(aes(fill = bg), colour = "white", linewidth = 0.55) +
  geom_text(aes(label = cnt, fontface = ifelse(col %in% c("BH+", "BH-") & cnt > 0, "bold", "plain")),
            family = FONT_FAMILY, size = TXT, colour = "#111111") +
  scale_fill_identity() +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  theme_clean_pub(base_size = 7.5) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(face = "bold", size = 7.5),
        axis.text.y = element_text(face = "bold", size = 7.5),
        plot.margin = margin(2, 2, 1, 1, "mm"))
g_B <- add_panel_tag(p_B, "B")

# PANEL C: Diagnostic LAVA 8x6 Testing Opportunity & BH1636 Hit Matrix (178/1,636)
m8 <- c("KNEE_OA", "HIP_OA", "DISC", "SPONDYLOSIS", "RA", "PSA", "AS", "OSTEOPOROSIS")
p6 <- c("MDD_noUKBB", "ANX", "PTSD_casecontrol_EUR", "ADHD", "SCZ", "BIP_noUKB")
cov_s <- drc[, .(n_est = sum(status == "BIVARIATE_ESTIMATED")), by = .(trait1, trait2)]
hit_s <- ld[, .(n_hit = sum(q_native < 0.05)), by = .(trait1, trait2)]
dx_m  <- merge(CJ(trait1 = m8, trait2 = p6), cov_s, by = c("trait1", "trait2"), all.x = TRUE)
dx_m  <- merge(dx_m, hit_s, by = c("trait1", "trait2"), all.x = TRUE)
dx_m[is.na(n_est), n_est := 0L]; dx_m[is.na(n_hit), n_hit := 0L]
dx_m[, `:=`(
  r_f = factor(trait1, levels = rev(m8), labels = safe_diag_short(rev(m8))),
  c_f = factor(trait2, levels = p6, labels = safe_diag_lab(p6)),
  txt = ifelse(n_est == 0, "\u2013", sprintf("%d/%d", n_hit, n_est))
)]

p_C <- ggplot(dx_m, aes(x = c_f, y = r_f, fill = n_est)) +
  geom_tile(colour = "white", linewidth = 0.55) +
  geom_text(aes(label = txt, fontface = ifelse(n_hit > 0, "bold", "plain"),
                colour = ifelse(n_est > 85, "white", "#111111")),
            family = FONT_FAMILY, size = TXT) +
  scale_colour_identity() +
  scale_fill_gradient(low = "#F1F5F9", high = "#1D4ED8", name = "Tested", limits = c(0, 120)) +
  scale_x_discrete(position = "top") +
  labs(x = "Diagnostic BH1636 hits / tested (178 / 1,636)", y = NULL) +
  theme_clean_pub(base_size = 7.5) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(face = "bold", size = 7.5),
        axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "right", legend.key.height = unit(10, "mm"), legend.key.width = unit(2.5, "mm"),
        plot.margin = margin(2, 2, 1, 2, "mm"))
g_C <- add_panel_tag(p_C, "C")

# PANEL D: Regional rho Concordance (MSKdg x F4 vs 4 Diagnoses x MDD in 92 Regions)
la_l <- rbindlist(list(
  la[!is.na(KNEE_OA_MDD_rho),     .(LOC, f_rho = MSKdg_F4_rho, d_rho = KNEE_OA_MDD_rho,     hit = KNEE_OA_MDD_BH1636 < 0.05,     dx = "Knee OA")],
  la[!is.na(HIP_OA_MDD_rho),      .(LOC, f_rho = MSKdg_F4_rho, d_rho = HIP_OA_MDD_rho,      hit = HIP_OA_MDD_BH1636 < 0.05,      dx = "Hip OA")],
  la[!is.na(DISC_MDD_rho),        .(LOC, f_rho = MSKdg_F4_rho, d_rho = DISC_MDD_rho,        hit = DISC_MDD_BH1636 < 0.05,        dx = "Disc disease")],
  la[!is.na(SPONDYLOSIS_MDD_rho), .(LOC, f_rho = MSKdg_F4_rho, d_rho = SPONDYLOSIS_MDD_rho, hit = SPONDYLOSIS_MDD_BH1636 < 0.05, dx = "Spondylosis")]
))
dx4_c <- c("Knee OA" = "#D55E00", "Hip OA" = "#0072B2", "Disc disease" = "#009E73", "Spondylosis" = "#7A5195")

p_D <- ggplot(la_l, aes(x = f_rho, y = d_rho, colour = dx, shape = hit)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#666666", linewidth = 0.40) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.35) +
  geom_point(size = 2.0, stroke = 0.60, fill = "white", alpha = 0.85) +
  scale_colour_manual(values = dx4_c, name = NULL) +
  scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 16), labels = c("BH1636 NS", "BH1636 q<0.05"), name = NULL) +
  scale_x_continuous(limits = c(0.2, 1.02), breaks = seq(0.2, 1.0, 0.2)) +
  scale_y_continuous(limits = c(-0.35, 0.90), breaks = seq(-0.2, 0.8, 0.2)) +
  labs(x = "MSKdg x Internalizing local rho", y = "Diagnosis x MDD local rho") +
  theme_clean_pub(base_size = 7.5, grid = "xy") +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.2, "mm"),
        plot.margin = margin(2, 2, 1, 1, "mm")) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 1))
g_D <- add_panel_tag(p_D, "D")

# PANEL E: Full 92-Region x 5-Track Alignment Strip (Two 46-Column Blocks)
setorder(la, CHR, START_GRCh37)
la[, idx := .I]
la[, blk := ifelse(idx <= 46, "Regions 1-46 (chr1-8)", "Regions 47-92 (chr8-20)")]
tile_e <- rbindlist(list(
  la[, .(LOC, blk, idx, track = "DG-Int.",    state = "BH+")],
  la[, .(LOC, blk, idx, track = "Knee-MDD",   state = fifelse(is.na(KNEE_OA_MDD_rho), "NA", fifelse(KNEE_OA_MDD_BH1636 < 0.05, "BH+", "NS")))],
  la[, .(LOC, blk, idx, track = "Hip-MDD",    state = fifelse(is.na(HIP_OA_MDD_rho), "NA", fifelse(HIP_OA_MDD_BH1636 < 0.05, "BH+", "NS")))],
  la[, .(LOC, blk, idx, track = "Disc-MDD",   state = fifelse(is.na(DISC_MDD_rho), "NA", fifelse(DISC_MDD_BH1636 < 0.05, "BH+", "NS")))],
  la[, .(LOC, blk, idx, track = "Spond.-MDD", state = fifelse(is.na(SPONDYLOSIS_MDD_rho), "NA", fifelse(SPONDYLOSIS_MDD_BH1636 < 0.05, "BH+", "NS")))]
))
tile_e[, `:=`(
  track = factor(track, levels = rev(c("DG-Int.", "Knee-MDD", "Hip-MDD", "Disc-MDD", "Spond.-MDD"))),
  loc_f = factor(LOC, levels = la$LOC)
)]

p_E <- ggplot(tile_e, aes(x = loc_f, y = track, fill = state)) +
  geom_tile(colour = "white", linewidth = 0.30) +
  facet_wrap(~ blk, scales = "free_x", ncol = 1) +
  scale_fill_manual(values = c("BH+" = "#C84B31", "NS" = "#94A3B8", "NA" = "#ECEFF2"),
                    labels = c("BH+" = "BH q<0.05 (+)", "NS" = "Tested NS", "NA" = "Not estimable"), name = NULL) +
  labs(x = "Region ID (92 BH315-supported Degenerative x Internalizing regions)", y = NULL) +
  theme_clean_pub(base_size = 7.5) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7.5),
        axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", panel.spacing = unit(1.5, "mm"),
        plot.margin = margin(1, 2, 1, 2, "mm"))
g_E <- add_panel_tag(p_E, "E")

row1 <- plot_grid(g_A, g_B, ncol = 2, rel_widths = c(0.88, 1.12))
row2 <- plot_grid(g_C, g_D, ncol = 2, rel_widths = c(1.06, 0.94))
fig_s3 <- plot_grid(row1, row2, g_E, nrow = 3, rel_heights = c(0.82, 0.88, 1.18))

save_pub_figure(fig_s3, "Figure_S3", out_dir = OUT_SUPP, width_mm = 180, height_mm = 244, dpi = 600)
