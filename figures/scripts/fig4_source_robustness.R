# Figure 4 | Robustness across disease definitions and GWAS sources (367,030 common SNPs)
# Sources: Pain_sources.tsv, QC_sources.tsv, SOURCE_ENDPOINT_METADATA.tsv,
#          SOURCE_ENDPOINT_PAIRWISE_MATRIX.tsv, SOURCE_COHORT_OVERLAP_MATRIX.tsv
# 367,030 common-SNP support (1,072,880-SNP marginal replication is kept separate in Fig. S1).

source(file.path(Sys.getenv("R1_FIG_ROOT", "."),
                 "scripts", "00_shared_theme.R"))
suppressPackageStartupMessages({
  library(ggdist)
  library(distributional)
})

ps   <- rd_r1("Pain_sources.tsv")
qcs  <- rd_r1("QC_sources.tsv")
meta <- rd_r1("SOURCE_ENDPOINT_METADATA.tsv")
ovm  <- rd_r1("SOURCE_COHORT_OVERLAP_MATRIX.tsv")

stopifnot(nrow(ps) == 16L, all(ps$SNPs == 367030L),
          sum(ps$lhs == "change" & ps$p_value < 0.05) == 1L,
          sum(ps$lhs == "change" & ps$holm < 0.05, na.rm = TRUE) == 1L)

src_ord <- c("sources_KNEE_OA_MDD_noUKBB", "sources_M17_MDD_noUKBB",
             "sources_KNEE_OA_ICD_MDD", "sources_M17_ICD_MDD")
src_lbl <- c(
  sources_KNEE_OA_MDD_noUKBB = "Original\n(FG OA / PGC)",
  sources_M17_MDD_noUKBB     = "OA replaced\n(UKB M17 / PGC)",
  sources_KNEE_OA_ICD_MDD    = "MDD replaced\n(FG OA / UKB ICD)",
  sources_M17_ICD_MDD        = "Both replaced\n(UKB M17 / UKB ICD)"
)
src_sh <- c(
  sources_KNEE_OA_MDD_noUKBB = "Original",
  sources_M17_MDD_noUKBB     = "OA repl.",
  sources_KNEE_OA_ICD_MDD    = "MDD repl.",
  sources_M17_ICD_MDD        = "Both repl."
)
src_cols <- c(
  sources_KNEE_OA_MDD_noUKBB = "#D55E00",
  sources_M17_MDD_noUKBB     = "#0072B2",
  sources_KNEE_OA_ICD_MDD    = "#009E73",
  sources_M17_ICD_MDD        = "#7A5195"
)

# PANEL A: Half-Eye Sampling-Distribution Intervals Across 4 Sources x 3 States
st <- ps[lhs != "change"]
st[, `:=`(
  src_f = factor(model_id, levels = rev(src_ord), labels = unname(src_lbl[rev(src_ord)])),
  st_f  = factor(unname(c(raw = "Unproj.", mcp = "MCP", mixed = "Mixed")[lhs]),
                 levels = c("Unproj.", "MCP", "Mixed"))
)]

p_A <- ggplot(st, aes(y = src_f, xdist = dist_normal(estimate, SE), fill = st_f, colour = st_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.42) +
  stat_halfeye(.width = c(0.66, 0.95), slab_alpha = 0.36, point_size = 1.65,
               interval_size_range = c(0.45, 1.05), position = position_dodge(width = 0.68), normalize = "groups") +
  geom_text(data = st[lhs == "raw"], aes(x = hi + 0.018, y = src_f, label = sprintf("%.2f", estimate)),
            position = position_nudge(y = -0.22), hjust = 0, family = FONT_FAMILY, size = TXT,
            fontface = "bold", colour = "#222222", inherit.aes = FALSE) +
  scale_fill_manual(values = c("Unproj." = "#4D4D4D", "MCP" = "#0072B2", "Mixed" = "#D55E00"), name = NULL) +
  scale_colour_manual(values = c("Unproj." = "#1A1A1A", "MCP" = "#004C7A", "Mixed" = "#9E3C00"), guide = "none") +
  scale_x_continuous(limits = c(-0.34, 0.60), breaks = seq(-0.2, 0.5, 0.2)) +
  labs(x = "Genetic correlation density (367,030 SNPs; 66%/95% CI)", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 2, 1, 2, "mm")) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(shape = 22, size = 3.2, colour = NA, alpha = 0.85)))
g_A <- add_panel_tag(p_A, "A")

# PANEL B: Within-Model Pain Contrast (MCP - Mixed) Half-Eye & Holm-4 Status
ch <- ps[lhs == "change"]
ch[, `:=`(
  src_f = factor(model_id, levels = rev(src_ord), labels = unname(src_sh[rev(src_ord)])),
  sig4  = holm < 0.05
)]

p_B <- ggplot(ch, aes(y = src_f, xdist = dist_normal(estimate, SE), fill = sig4, colour = sig4)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.45) +
  stat_halfeye(.width = c(0.66, 0.95), slab_alpha = 0.42, point_size = 2.1,
               interval_size_range = c(0.55, 1.25), normalize = "groups") +
  geom_text(aes(x = hi + 0.008, y = src_f,
                label = sprintf("%+.3f%s", estimate, ifelse(sig4, "*", ""))),
            hjust = 0, family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#1A1A1A", inherit.aes = FALSE) +
  scale_fill_manual(values = c("TRUE" = "#CC3311", "FALSE" = "#94A3B8"),
                    labels = c("TRUE" = "Holm-4 P<0.05", "FALSE" = "NS (P>=0.05)"), name = NULL) +
  scale_colour_manual(values = c("TRUE" = "#881337", "FALSE" = "#475569"), guide = "none") +
  scale_x_continuous(limits = c(-0.095, 0.245), breaks = c(-0.05, 0, 0.05, 0.10, 0.15)) +
  labs(x = "MCP minus Mixed (95% CI; Holm-4)", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 3, 1, 2, "mm")) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(shape = 22, size = 3.2, colour = NA, alpha = 0.85)))
g_B <- add_panel_tag(p_B, "B")

# PANEL C: 4x4 Endpoint & Overlap Matrix (367,030 SNPs: Lo=rg | Up=Overlap | Diag=h2 Z)
eps  <- c("KNEE_OA", "M17", "MDD_noUKBB", "ICD_MDD")
ep_s <- c(KNEE_OA = "FG OA", M17 = "UKB M17", MDD_noUKBB = "PGC", ICD_MDD = "UKB MDD")
mat_dt <- CJ(r = eps, c = eps, sorted = FALSE)
mat_dt[, `:=`(ri = match(r, eps), ci = match(c, eps))]
mat_dt[, `:=`(
  r_f = factor(r, levels = rev(eps), labels = unname(ep_s[rev(eps)])),
  c_f = factor(c, levels = eps, labels = unname(ep_s[eps]))
)]

raw_ps <- ps[lhs == "raw"]
rg_lu <- rbindlist(list(
  raw_ps[, .(a = trait1, b = trait2, rg = estimate)],
  raw_ps[, .(a = trait2, b = trait1, rg = estimate)]
))
z_lu <- setNames(qcs$h2_Z_native_log, qcs$trait)

ov_txt <- function(a, b) {
  s <- sort(c(a, b))
  if (identical(s, c("KNEE_OA", "MDD_noUKBB"))) return("FG in\nPGC")
  if (identical(s, c("M17", "MDD_noUKBB")))     return("No\nUKB")
  if (identical(s, c("ICD_MDD", "KNEE_OA")))    return("Sep.\ncoh.")
  if (identical(s, c("ICD_MDD", "M17")))        return("Same\nUKB*")
  if (identical(s, c("KNEE_OA", "M17")))        return("Sep.")
  if (identical(s, c("ICD_MDD", "MDD_noUKBB"))) return("No\nUKB")
  ""
}
ov_col <- function(a, b) {
  s <- sort(c(a, b))
  if (identical(s, c("ICD_MDD", "M17")))        return("#FDE68A")
  if (identical(s, c("KNEE_OA", "MDD_noUKBB"))) return("#FED7AA")
  "#DCFCE7"
}

mat_dt[, `:=`(kind = "off", val = NA_real_, txt = "", bg = "#FAFAFB")]
for (k in seq_len(nrow(mat_dt))) {
  rr <- mat_dt$r[k]; cc <- mat_dt$c[k]; ri <- mat_dt$ri[k]; ci <- mat_dt$ci[k]
  if (ri == ci) {
    mat_dt[k, `:=`(kind = "diag", val = z_lu[rr], txt = sprintf("Z=%.0f", z_lu[rr]), bg = "#E2E8F0")]
  } else if (ri > ci) {
    hit <- rg_lu[a == rr & b == cc]
    if (nrow(hit) == 1) mat_dt[k, `:=`(kind = "rg", val = hit$rg, txt = sprintf("%.2f", hit$rg))]
  } else {
    mat_dt[k, `:=`(kind = "ov", txt = ov_txt(rr, cc), bg = ov_col(rr, cc))]
  }
}

p_C <- ggplot(mat_dt, aes(x = c_f, y = r_f)) +
  geom_tile(aes(fill = bg), colour = "white", linewidth = 0.60) +
  scale_fill_identity() +
  geom_point(data = mat_dt[kind == "rg"], aes(size = val), shape = 21,
             fill = "#C84B31", colour = "#111111", stroke = 0.45, alpha = 0.88) +
  geom_text(data = mat_dt[kind == "diag"], aes(label = txt), family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#1E293B") +
  geom_text(data = mat_dt[kind == "rg"],   aes(label = txt), family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "white") +
  geom_text(data = mat_dt[kind == "ov"],   aes(label = txt), family = FONT_FAMILY, size = TXT, lineheight = 0.88, colour = "#1E293B") +
  scale_size_continuous(range = c(7.2, 9.8), guide = "none") +
  labs(x = "Lo: rg | Up: overlap | Diag: h2 Z", y = NULL) +
  theme_clean_pub(base_size = 7.5) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(face = "bold", size = 7.5, angle = 25, hjust = 1),
        axis.text.y = element_text(face = "bold", size = 7.5),
        plot.margin = margin(2, 1, 1, 2, "mm"))
g_C <- add_panel_tag(p_C, "C")

# PANEL D: Mirrored Bidirectional Working-N & h2 Z Profile (All 6 Source Inputs)
q6 <- copy(qcs)
ep6_ord <- c("KNEE_OA", "M17", "MDD_noUKBB", "ICD_MDD", "MIXED", "MCP")
ep6_lab <- c(KNEE_OA = "FG OA", M17 = "UKB M17", MDD_noUKBB = "PGC MDD",
             ICD_MDD = "UKB ICD", MIXED = "Mixed", MCP = "MCP")
q6[, `:=`(
  ep_f  = factor(trait, levels = rev(ep6_ord), labels = unname(ep6_lab[rev(ep6_ord)])),
  neff_k = maxN / 1000,
  grp    = fifelse(trait %in% c("MIXED", "MCP"), "Pain", fifelse(trait %in% c("KNEE_OA", "M17"), "OA", "MDD"))
)]

p_D1 <- ggplot(q6, aes(x = -neff_k, y = ep_f, fill = grp)) +
  geom_col(width = 0.60, colour = "#222222", linewidth = 0.25) +
  geom_text(aes(x = -neff_k - 55, label = ifelse(neff_k >= 1000, sprintf("%.2fM", neff_k / 1000), sprintf("%.0fk", neff_k))),
            hjust = 1, family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#1A1A1A") +
  scale_fill_manual(values = c(OA = "#D55E00", MDD = "#3C5488", Pain = "#009E73"), guide = "none") +
  scale_x_continuous(limits = c(-2050, 0), breaks = c(-1200, -600, 0), labels = c("1.2M", "0.6M", "0")) +
  labs(x = "Max working N", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5), plot.margin = margin(2, 0.5, 1, 1, "mm"))

p_D2 <- ggplot(q6, aes(x = h2_Z_native_log, y = ep_f, fill = grp)) +
  geom_vline(xintercept = 4, linetype = "dashed", colour = "#CC3311", linewidth = 0.40) +
  geom_col(width = 0.60, colour = "#222222", linewidth = 0.25) +
  geom_text(aes(x = h2_Z_native_log + 0.9, label = sprintf("%.1f", h2_Z_native_log)),
            hjust = 0, family = FONT_FAMILY, size = TXT, colour = "#1A1A1A") +
  scale_fill_manual(values = c(OA = "#D55E00", MDD = "#3C5488", Pain = "#009E73"), guide = "none") +
  scale_x_continuous(limits = c(0, 38), breaks = c(0, 15, 30)) +
  labs(x = "h2 Z (367k)", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        plot.margin = margin(2, 1, 1, 0.5, "mm"))

g_D <- add_panel_tag((p_D1 + p_D2 + plot_layout(widths = c(1.12, 0.95))), "D")

# PANEL E: PGC MDD 74-Cohort Concentration Lorenz Curve (Highlighting FinnGen)
pg74 <- ovm[row_type == "PGC_DISCOVERY_COMPONENT"]
setorder(pg74, -release_Neff)
pg74[, `:=`(
  rank        = .I,
  pct_cohorts = 100 * .I / .N,
  cum_neff    = 100 * cumsum(release_Neff) / sum(release_Neff),
  is_fg       = grepl("FINNGEN", within_pair_cohort_overlap, ignore.case = TRUE),
  tier        = factor(ifelse(.I <= 5, "Top 5", ifelse(.I <= 20, "6-20", "21-74")),
                       levels = c("Top 5", "6-20", "21-74"))
)]
fg_pt <- pg74[is_fg == TRUE]

p_E <- ggplot(pg74, aes(x = pct_cohorts, y = cum_neff)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#888888", linewidth = 0.42) +
  geom_area(fill = "#DBEAFE", alpha = 0.62) +
  geom_line(colour = "#1E3A8A", linewidth = 0.85) +
  geom_point(aes(fill = tier), shape = 21, colour = "#111111", size = 1.5, stroke = 0.28) +
  geom_point(data = fg_pt, shape = 23, fill = "#CC3311", colour = "#111111", size = 2.8, stroke = 0.55) +
  geom_label_repel(data = fg_pt, aes(label = sprintf("FinnGen\n(#%d)", rank)),
                   family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#991B1B",
                   fill = scales::alpha("white", 0.90), linewidth = 0, label.padding = unit(0.06, "lines"),
                   nudge_x = 26, nudge_y = -18, segment.size = 0.25, seed = 2) +
  annotate("text", x = 36, y = 26,
           label = sprintf("Top 5: %.0f%%\nTop 20: %.0f%%", pg74[rank == 5]$cum_neff, pg74[rank == 20]$cum_neff),
           hjust = 0, family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#1E3A8A") +
  scale_fill_manual(values = c("Top 5" = "#3C5488", "6-20" = "#56B4E9", "21-74" = "#CBD5E1"), name = NULL) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  scale_y_continuous(limits = c(0, 102), breaks = c(0, 50, 100)) +
  labs(x = "74 PGC MDD cohorts (%)", y = "Cum. Neff (%)") +
  theme_clean_pub(base_size = 7.5, grid = "xy") +
  theme(legend.position = "bottom", plot.margin = margin(2, 2, 1, 1, "mm")) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 2.0)))
g_E <- add_panel_tag(p_E, "E")

# PANEL F: MCP vs Mixed Residual rg 2D Crosshair Uncertainty (367,030 SNPs)
w_ps <- dcast(ps, model_id + source_pair ~ lhs, value.var = c("estimate", "lo", "hi", "SE", "holm"))
w_ps[, sh := unname(src_sh[model_id])]

p_F <- ggplot(w_ps, aes(x = estimate_mixed, y = estimate_mcp, colour = model_id)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#444444", linewidth = 0.45) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#94A3B8", linewidth = 0.35) +
  geom_linerange(aes(ymin = lo_mcp, ymax = hi_mcp), linewidth = 0.55, alpha = 0.72) +
  geom_linerange(aes(xmin = lo_mixed, xmax = hi_mixed), linewidth = 0.55, alpha = 0.72) +
  geom_point(aes(fill = ifelse(holm_change < 0.05, unname(src_cols[model_id]), "white")),
             shape = 21, size = 2.8, stroke = 0.85) +
  geom_label_repel(aes(label = sh), family = FONT_FAMILY, size = TXT, fontface = "bold",
                   fill = scales::alpha("white", 0.90), linewidth = 0, label.padding = unit(0.08, "lines"),
                   box.padding = 0.40, point.padding = 0.25, force = 5, seed = 7, show.legend = FALSE) +
  scale_colour_manual(values = src_cols, guide = "none") +
  scale_fill_identity() +
  scale_x_continuous(limits = c(-0.31, 0.24), breaks = seq(-0.2, 0.2, 0.2)) +
  scale_y_continuous(limits = c(-0.28, 0.24), breaks = seq(-0.2, 0.2, 0.2)) +
  labs(x = "Mixed residual rg (95% CI)", y = "MCP residual rg (95% CI)") +
  theme_clean_pub(base_size = 7.6, grid = "xy") +
  theme(plot.margin = margin(2, 2, 1, 2, "mm"))
g_F <- add_panel_tag(p_F, "F")

# PANEL G: Standard Error Scaling Across Estimands & Source Substitutions
se_dt <- copy(ps)
se_dt[, `:=`(
  src_f = factor(model_id, levels = src_ord, labels = unname(src_sh[src_ord])),
  est_f = factor(unname(c(raw = "Unproj.", mcp = "MCP", mixed = "Mixed", change = "MCP - Mixed")[lhs]),
                 levels = c("Unproj.", "MCP", "Mixed", "MCP - Mixed"))
)]

p_G <- ggplot(se_dt, aes(x = est_f, y = SE, colour = model_id, group = model_id)) +
  geom_line(linewidth = 0.80, alpha = 0.78) +
  geom_point(aes(shape = model_id), size = 2.35, fill = "white", stroke = 0.80) +
  scale_colour_manual(values = src_cols, labels = src_sh, name = NULL) +
  scale_shape_manual(values = c(sources_KNEE_OA_MDD_noUKBB = 16, sources_M17_MDD_noUKBB = 17,
                                sources_KNEE_OA_ICD_MDD = 15, sources_M17_ICD_MDD = 23),
                     labels = src_sh, name = NULL) +
  scale_y_continuous(limits = c(0, 0.138), breaks = seq(0, 0.12, 0.04)) +
  labs(x = NULL, y = "Standard error (367,030 SNPs)") +
  theme_clean_pub(base_size = 7.6, grid = "y") +
  theme(axis.text.x = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 3, 1, 2, "mm")) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
g_G <- add_panel_tag(p_G, "G")

# Compose Asymmetric 7-Panel Nature Figure 4 (180 x 232 mm)
row1 <- plot_grid(g_A, g_B, ncol = 2, rel_widths = c(1.18, 0.82))
row2 <- plot_grid(g_C, g_D, g_E, ncol = 3, rel_widths = c(0.68, 0.72, 0.60))
row3 <- plot_grid(g_F, g_G, ncol = 2, rel_widths = c(0.98, 1.02))
fig4 <- plot_grid(row1, row2, row3, nrow = 3, rel_heights = c(1.06, 0.96, 0.88))

save_pub_figure(fig4, "Figure_4", out_dir = OUT_MAIN, width_mm = 180, height_mm = 232, dpi = 600)
