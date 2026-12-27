# Supplementary Figure S1 | Input precision, four-diagnosis CFA limitation, and 1,072,880-SNP marginal source sensitivity
# Sources: QC_grid.tsv, native_cfa4.tsv, fit_cfa4.tsv, Gong_indicators.tsv, SOURCE_ENDPOINT_METADATA.tsv,
#          DISCOVERY_ANCHOR_SAME_SUPPORT.tsv, REPLICATION_RESULTS_ALL3.tsv

source(file.path(Sys.getenv("R1_FIG_ROOT", "."),
                 "scripts", "00_shared_theme.R"))

qcg  <- rd_r1("QC_grid.tsv")
cfa4 <- rd_r1("native_cfa4.tsv")
fcfa <- rd_r1("fit_cfa4.tsv")
gong <- rd_r1("Gong_indicators.tsv")
meta <- rd_r1("SOURCE_ENDPOINT_METADATA.tsv")
anch <- rd_r1("DISCOVERY_ANCHOR_SAME_SUPPORT.tsv")
rep3 <- rd_r1("REPLICATION_RESULTS_ALL3.tsv")

stopifnot(nrow(qcg) == 16L, nrow(anch) == 1L, nrow(rep3) == 3L,
          all(anch$common4_snps == 1072880L), all(rep3$common4_snps == 1072880L))

# PANEL A: Clinical-Grid Input Precision (16 Traits, 354,697 Common SNPs)
tr16_ord <- c("KNEE", "HIP", "DISC", "SPONDYLOSIS", "RA", "PSA", "AS", "OSTEOPOROSIS",
              "MDD", "ANX", "PTSD", "ADHD", "SCZ", "BIP", "PAIN", "MCP")
qcg[, `:=`(
  tr_f  = factor(trait, levels = rev(tr16_ord), labels = safe_diag_lab(rev(tr16_ord))),
  low_z = h2_Z_native_log < 4,
  grp   = fifelse(trait %in% c("PAIN", "MCP"), "Pain",
          fifelse(trait %in% c("MDD", "ANX", "PTSD", "ADHD", "SCZ", "BIP"), "Psych", "MSK"))
)]

p_A <- ggplot(qcg, aes(x = h2_Z_native_log, y = tr_f, colour = low_z)) +
  geom_vline(xintercept = 4, linetype = "dashed", colour = "#CC3311", linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = h2_Z_native_log, yend = tr_f), linewidth = 0.72) +
  geom_point(size = 2.2) +
  geom_text(aes(x = h2_Z_native_log + 0.8, label = sprintf("%.1f", h2_Z_native_log)),
            hjust = 0, family = FONT_FAMILY, size = TXT, colour = "#1A1A1A") +
  scale_colour_manual(values = c("FALSE" = "#2B6CB0", "TRUE" = "#CC3311"),
                      labels = c("Z >= 4 (adequate)", "Z < 4 (AS: 3.92)"), name = NULL) +
  scale_x_continuous(limits = c(0, 32), breaks = seq(0, 30, 10)) +
  labs(x = "SNP heritability Z (354,697 SNPs)", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 2, 1, 2, "mm"))
g_A <- add_panel_tag(p_A, "A")

# PANEL B: Four-Diagnosis CFA Loadings & Residuals vs Gong Pain-Symptom Loadings
ld4 <- cfa4[op == "=~", .(ind = safe_diag_lab(rhs), val = STD_All, metric = "CFA-4 loading", grp = "4-diagnosis CFA")]
rs4 <- cfa4[op == "~~" & lhs != "Dx", .(ind = safe_diag_lab(lhs), val = STD_All, metric = "CFA-4 residual", grp = "4-diagnosis CFA")]
gn3 <- gong[, .(ind = trait, val = published_loading, metric = "Gong 2026 loading", grp = "Omitted pain items")]
cfa_dt <- rbindlist(list(ld4, rs4, gn3))
ind_ord <- c("Spondylosis", "Hip OA", "Knee OA", "Disc disease", "Joint pain", "Limb pain", "Back pain")
cfa_dt[, ind_f := factor(ind, levels = rev(ind_ord))]

p_B <- ggplot(cfa_dt, aes(x = val, y = ind_f, fill = metric)) +
  geom_col(position = position_dodge(width = 0.65), width = 0.58, colour = "#222222", linewidth = 0.25) +
  geom_text(aes(x = val + 0.025, label = sprintf("%.2f", val)),
            position = position_dodge(width = 0.65), hjust = 0, family = FONT_FAMILY, size = TXT, colour = "#111111") +
  geom_hline(yintercept = 3.5, linetype = "dashed", colour = "#64748B", linewidth = 0.42) +
  annotate("label", x = 0.80, y = 1.05,
           label = sprintf("CFA-4 fit failed:\nCFI=%.3f, SRMR=%.3f", fcfa$CFI, fcfa$SRMR),
           hjust = 0, family = FONT_FAMILY, size = 7.2 / .pt, fontface = "bold",
           colour = "#991B1B", fill = "#FEF2F2", linewidth = 0.35, label.padding = unit(0.14, "lines")) +
  scale_fill_manual(values = c("CFA-4 loading" = "#D55E00", "CFA-4 residual" = "#CBD5E1", "Gong 2026 loading" = "#7A5195"), name = NULL) +
  scale_x_continuous(limits = c(0, 1.38), breaks = seq(0, 1, 0.25)) +
  labs(x = "Standardized loading / residual variance", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 3, 1, 2, "mm")) +
  guides(fill = guide_legend(nrow = 2))
g_B <- add_panel_tag(p_B, "B")

# PANEL C: Released Case & Control Counts for the 4 Source GWAS (Log10 Scale)
ep_s <- c(KNEE_OA = "FG Knee OA", M17 = "UKB M17", MDD_noUKBB = "PGC MDD", ICD_MDD = "UKB ICD-MDD")
m_long <- melt(meta[, .(endpoint, Cases = cases, Controls = controls)],
               id.vars = "endpoint", variable.name = "type", value.name = "n")
m_long[, ep_f := factor(endpoint, levels = rev(names(ep_s)), labels = unname(ep_s[rev(names(ep_s))]))]

p_C <- ggplot(m_long, aes(x = n, y = ep_f, colour = type)) +
  geom_line(aes(group = ep_f), colour = "#94A3B8", linewidth = 0.70) +
  geom_point(size = 2.6) +
  geom_text(aes(label = ifelse(n >= 1e6, sprintf("%.2fM", n / 1e6), sprintf("%.0fk", n / 1e3))),
            vjust = -0.85, family = FONT_FAMILY, size = TXT, colour = "#1A1A1A", show.legend = FALSE) +
  scale_colour_manual(values = c(Cases = "#CC3311", Controls = "#0072B2"), name = NULL) +
  scale_x_log10(limits = c(5e3, 2.2e6), breaks = c(1e4, 1e5, 1e6), labels = c("10k", "100k", "1M")) +
  labs(x = "Released participants (log10 scale)", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 2, 1, 2, "mm"))
g_C <- add_panel_tag(p_C, "C")

# PANEL D: Separate 1,072,880-SNP Bivariate LDSC Marginal rg (Anchor + 3 Repl.)
all4 <- rbindlist(list(anch, rep3), fill = TRUE)
p_map <- c(Anchor = "Original\n(Anchor)", A = "OA repl.\n(UKB M17)", B = "MDD repl.\n(UKB ICD)", C = "Both repl.\n(UKB/UKB)")
all4[, `:=`(
  p_f = factor(pair, levels = c("Anchor", "A", "B", "C"), labels = unname(p_map[c("Anchor", "A", "B", "C")])),
  ov  = ifelse(pair == "Anchor", "FinnGen in PGC", ifelse(pair == "C", "Same UKB", "Separate sources")),
  rx  = 1.96 * cross_trait_intercept_se
)]
ov_c <- c("FinnGen in PGC" = "#D55E00", "Separate sources" = "#0072B2", "Same UKB" = "#009E73")

p_D <- ggplot(all4, aes(x = p_f, y = rg, colour = ov)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.40) +
  geom_linerange(aes(ymin = ci_low, ymax = ci_high), linewidth = 0.80) +
  geom_point(size = 2.7) +
  geom_text(aes(y = ci_high + 0.025, label = sprintf("%.3f%s", rg, ifelse(pair == "Anchor", "\u2020", "*"))),
            family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#111111", show.legend = FALSE) +
  scale_colour_manual(values = ov_c, name = NULL) +
  scale_y_continuous(limits = c(0, 0.46), breaks = seq(0, 0.4, 0.1)) +
  labs(x = NULL, y = "Marginal rg (1,072,880 SNPs; 95% CI)") +
  theme_clean_pub(base_size = 7.6, grid = "y") +
  theme(axis.text.x = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 3, 1, 2, "mm")) +
  guides(colour = guide_legend(nrow = 1))
g_D <- add_panel_tag(p_D, "D")

# PANEL E: Cross-Trait LDSC Intercept vs Marginal rg (1,072,880 SNPs, 2D CIs)
anc_lo <- all4[pair == "Anchor"]$ci_low
anc_hi <- all4[pair == "Anchor"]$ci_high
all4[, sh := c(Anchor = "Original", A = "OA repl.", B = "MDD repl.", C = "Both repl.")[pair]]

p_E <- ggplot(all4) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = anc_lo, ymax = anc_hi, fill = "#E2E8F0", alpha = 0.55) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.42) +
  geom_errorbar(aes(x = cross_trait_intercept, ymin = ci_low, ymax = ci_high, colour = ov), width = 0.0012, linewidth = 0.55) +
  geom_errorbar(aes(y = rg, xmin = cross_trait_intercept - rx, xmax = cross_trait_intercept + rx, colour = ov), width = 0.006, linewidth = 0.55, orientation = "y") +
  geom_point(aes(x = cross_trait_intercept, y = rg, fill = ov), shape = 21, colour = "#111111", size = 2.6, stroke = 0.50) +
  geom_label_repel(aes(x = cross_trait_intercept, y = rg, label = sprintf("%s (%.2f)", sh, rg)),
                   family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#1A1A1A",
                   fill = scales::alpha("white", 0.88), linewidth = 0, label.padding = unit(0.08, "lines"),
                   box.padding = 0.45, point.padding = 0.28, force = 8, seed = 23) +
  scale_fill_manual(values = ov_c, guide = "none") +
  scale_colour_manual(values = ov_c, guide = "none") +
  scale_x_continuous(limits = c(-0.020, 0.050), breaks = seq(-0.01, 0.04, 0.01)) +
  scale_y_continuous(limits = c(0.08, 0.44), breaks = seq(0.1, 0.4, 0.1)) +
  labs(x = "Cross-trait LDSC intercept (95% CI)", y = "Marginal rg (1,072,880 SNPs)") +
  theme_clean_pub(base_size = 7.6, grid = "xy") +
  theme(plot.margin = margin(2, 2, 1, 2, "mm"))
g_E <- add_panel_tag(p_E, "E")

# PANEL F: 4x4 Split Matrix on 1,072,880 SNPs (Lo: rg | Up: Intercept | Diag: h2 Z)
eps4 <- c("KNEE_OA", "M17", "MDD_noUKBB", "ICD_MDD")
ep4_s <- c(KNEE_OA = "FG OA", M17 = "UKB M17", MDD_noUKBB = "PGC", ICD_MDD = "UKB MDD")
mat4 <- CJ(r = eps4, c = eps4, sorted = FALSE)
mat4[, `:=`(ri = match(r, eps4), ci = match(c, eps4),
            r_f = factor(r, levels = rev(eps4), labels = unname(ep4_s[rev(eps4)])),
            c_f = factor(c, levels = eps4, labels = unname(ep4_s[eps4])))]
plu <- rbindlist(list(
  all4[, .(a = endpoint_1, b = endpoint_2, rg = rg, ic = cross_trait_intercept)],
  all4[, .(a = endpoint_2, b = endpoint_1, rg = rg, ic = cross_trait_intercept)]
))
z1m <- c(KNEE_OA = anch$first_h2_Z[1], MDD_noUKBB = anch$second_h2_Z[1],
         M17 = rep3[pair == "A"]$first_h2_Z[1], ICD_MDD = rep3[pair == "B"]$second_h2_Z[1])
mat4[, `:=`(kind = "off", val = NA_real_, txt = "")]
for (k in seq_len(nrow(mat4))) {
  rr <- mat4$r[k]; cc <- mat4$c[k]; ri <- mat4$ri[k]; ci <- mat4$ci[k]
  if (ri == ci) {
    mat4[k, `:=`(kind = "diag", val = z1m[rr], txt = sprintf("Z=%.1f", z1m[rr]))]
  } else {
    h <- plu[a == rr & b == cc]
    if (nrow(h) == 1) {
      if (ri > ci) mat4[k, `:=`(kind = "rg", val = h$rg, txt = sprintf("%.2f", h$rg))]
      else         mat4[k, `:=`(kind = "ic", val = h$ic, txt = sprintf("%.3f", h$ic))]
    }
  }
}

p_F <- ggplot(mat4, aes(x = c_f, y = r_f)) +
  geom_tile(fill = "#FAFAFB", colour = "#DCE2E8", linewidth = 0.45) +
  geom_tile(data = mat4[kind == "diag"], fill = "#E2E8F0", colour = "white", linewidth = 0.55) +
  geom_point(data = mat4[kind == "rg"], aes(size = val), shape = 21, fill = "#C84B31", colour = "#111111", stroke = 0.45, alpha = 0.88) +
  geom_point(data = mat4[kind == "ic"], size = 9.2, shape = 23, fill = "#A7F3D0", colour = "#065F46", stroke = 0.50, alpha = 0.92) +
  geom_text(data = mat4[kind == "diag"], aes(label = txt), family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#1A1A1A") +
  geom_text(data = mat4[kind == "rg"],   aes(label = txt), family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "white") +
  geom_text(data = mat4[kind == "ic"],   aes(label = txt), family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#0F172A") +
  scale_size_continuous(range = c(7.2, 9.5), guide = "none") +
  labs(x = "Lo: rg | Up: int. | Diag: h2 Z (1.07M SNPs)", y = NULL) +
  theme_clean_pub(base_size = 7.5) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(face = "bold", size = 7.5, angle = 25, hjust = 1),
        axis.text.y = element_text(face = "bold", size = 7.5), plot.margin = margin(2, 3, 1, 1, "mm"))
g_F <- add_panel_tag(p_F, "F")

row1 <- plot_grid(g_A, g_B, ncol = 2, rel_widths = c(0.95, 1.05))
row2 <- plot_grid(g_C, g_D, ncol = 2, rel_widths = c(0.92, 1.08))
row3 <- plot_grid(g_E, g_F, ncol = 2, rel_widths = c(1.12, 0.88))
fig_s1 <- plot_grid(row1, row2, row3, nrow = 3, rel_heights = c(1.10, 0.88, 0.96))

save_pub_figure(fig_s1, "Figure_S1", out_dir = OUT_SUPP, width_mm = 180, height_mm = 232, dpi = 600)
