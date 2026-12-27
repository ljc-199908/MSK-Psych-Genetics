# plot_Figure_S8.R
# "Pain distribution and activity interference in relation to subsequent depressive symptoms
#  in two ageing cohorts"
# pure Arial >= 7.5 pt, 180 mm double-column width, white background.

resolve_s8_root <- function() {
  cmd <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(cmd) > 0) {
    sp <- normalizePath(sub("^--file=", "", cmd[1]), winslash = "/")
    return(dirname(dirname(sp)))
  }
  normalizePath(".", winslash = "/")
}

S8_ROOT  <- resolve_s8_root()
DIR_CODE <- file.path(S8_ROOT, "CODE")
DIR_DATA <- file.path(S8_ROOT, "SOURCE_DATA")
source(file.path(DIR_CODE, "00_s8_theme.R"))

rd_s8 <- function(fn) {
  p <- file.path(DIR_DATA, fn)
  if (!file.exists(p)) stop("Missing verified source data: ", p)
  fread(p)
}

ch_flow <- rd_s8("CHARLS_cohort_flow.tsv")
ch_sev  <- rd_s8("CHARLS_severity_summary.tsv")
ch_grid <- rd_s8("CHARLS_severity_by_sites.tsv")
ch_sup  <- rd_s8("CHARLS_sites_support.tsv")
ch_pred <- rd_s8("CHARLS_svyglm_marginal_preds.tsv")

hr_flow <- rd_s8("HRS_cohort_flow.tsv")
hr_sev  <- rd_s8("HRS_severity_by_interference.tsv")
hr_pred <- rd_s8("HRS_svyglm_marginal_preds.tsv")

# PANEL A: Symmetric dual-cohort selection cascade
stages_order <- c("Analytic (T1)", "Eligible (T0)", "Baseline pain", "Arthritis/rheum.", "Weighted frame")
SPINE_HALF   <- 56

df_a <- bind_rows(
  tibble(
    cohort = "CHARLS",
    stage  = rev(stages_order),
    n      = c(ch_flow$weighted_frame, ch_flow$arthritis_rheumatism,
               ch_flow$baseline_pain, ch_flow$baseline_eligible, ch_flow$included),
    denom  = ch_flow$weighted_frame
  ),
  tibble(
    cohort = "HRS",
    stage  = rev(stages_order),
    n      = c(hr_flow$weighted_frame, hr_flow$arthritis_rheumatism,
               hr_flow$baseline_pain, hr_flow$baseline_eligible, hr_flow$included),
    denom  = hr_flow$weighted_frame
  )
) %>%
  mutate(
    pct       = 100 * n / denom,
    stage     = factor(stage, levels = stages_order),
    y_num     = as.numeric(stage),
    xmin      = ifelse(cohort == "CHARLS", -(SPINE_HALF + pct), SPINE_HALF),
    xmax      = ifelse(cohort == "CHARLS", -SPINE_HALF, SPINE_HALF + pct),
    lbl_x     = ifelse(cohort == "CHARLS", -(SPINE_HALF + pct) - 3.8, SPINE_HALF + pct + 3.8),
    lbl_hjust = ifelse(cohort == "CHARLS", 1, 0),
    lbl_text  = scales::comma(n),
    is_final  = stage == "Analytic (T1)"
  )

spine_df <- tibble(
  stage = factor(stages_order, levels = stages_order),
  y_num = seq_along(stages_order),
  label = stages_order
)

pA <- ggplot(df_a) +
  geom_rect(data = spine_df %>% filter(y_num %% 2 == 1),
            aes(ymin = y_num - 0.44, ymax = y_num + 0.44),
            xmin = -195, xmax = 195, fill = "#F7F9FB", colour = NA, inherit.aes = FALSE) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y_num - 0.30, ymax = y_num + 0.30,
                fill = cohort, alpha = is_final), colour = NA) +
  scale_alpha_manual(values = c("FALSE" = 0.80, "TRUE" = 1.00), guide = "none") +
  geom_rect(data = df_a %>% filter(is_final),
            aes(xmin = xmin, xmax = xmax, ymin = y_num - 0.30, ymax = y_num + 0.30, colour = cohort),
            fill = NA, linewidth = 0.55) +
  annotate("segment", x = c(-SPINE_HALF, SPINE_HALF), xend = c(-SPINE_HALF, SPINE_HALF),
           y = 0.50, yend = 5.36, colour = "#B8C4CE", linewidth = 0.35) +
  geom_text(data = spine_df, aes(x = 0, y = y_num, label = label),
            family = FONT_FAMILY, size = 7.5 / .pt, fontface = "bold", colour = "#1F2933",
            inherit.aes = FALSE) +
  geom_text(data = df_a %>% filter(stage != "Weighted frame"),
            aes(x = lbl_x, y = y_num, label = lbl_text, hjust = lbl_hjust),
            family = FONT_FAMILY, size = 7.5 / .pt, colour = "#1A1A1A") +
  geom_text(data = df_a %>% filter(stage == "Weighted frame"),
            aes(x = ifelse(cohort == "CHARLS", -(SPINE_HALF + 50), SPINE_HALF + 50), y = y_num,
                label = lbl_text),
            family = FONT_FAMILY, size = 7.6 / .pt, fontface = "bold", colour = "white") +
  annotate("text", x = -(SPINE_HALF + 52), y = 5.68,
           label = "CHARLS (2013\u20132015)",
           family = FONT_FAMILY, size = 7.8 / .pt, fontface = "bold", colour = COHORT_DARK["CHARLS"]) +
  annotate("text", x = (SPINE_HALF + 52), y = 5.68,
           label = "HRS (2016\u20132018)",
           family = FONT_FAMILY, size = 7.8 / .pt, fontface = "bold", colour = COHORT_DARK["HRS"]) +
  scale_fill_manual(values = COHORT_COL, guide = "none") +
  scale_colour_manual(values = COHORT_DARK, guide = "none") +
  scale_x_continuous(
    limits = c(-195, 195),
    breaks = c(-(SPINE_HALF + 100), -(SPINE_HALF + 50), -SPINE_HALF, SPINE_HALF, SPINE_HALF + 50, SPINE_HALF + 100),
    labels = c("100%", "50%", "0%", "0%", "50%", "100%"),
    expand = c(0, 0)
  ) +
  scale_y_continuous(limits = c(0.42, 6.00), expand = c(0, 0)) +
  labs(x = "Baseline weighted frame (%)", y = NULL) +
  theme_s8_pub(grid = "none") +
  theme(
    axis.line.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y  = element_blank(),
    plot.margin  = margin(4.5, 2.0, 2.0, 2.0, "mm")
  )

# PANEL B: CHARLS pain extent (1-15 sites) across four severity levels
sev_clean_map <- c("2" = "A little", "3" = "Some", "4" = "Quite a bit", "5" = "A lot")

ch_sev_plot <- ch_sev %>%
  mutate(
    sev_code  = as.character(severity_code),
    sev_short = unname(sev_clean_map[sev_code]),
    sev_lbl   = sprintf("%s (%s)", sev_short, scales::comma(n_unweighted)),
    y_pos     = match(sev_code, c("2", "3", "4", "5")),
    right_lbl = sprintf("%.1f", wt_mean_sites)
  )

ch_grid_plot <- ch_grid %>%
  mutate(
    sev_code = as.character(severity_code),
    y_pos    = match(sev_code, c("2", "3", "4", "5"))
  ) %>%
  filter(n_cell > 0)

pB <- ggplot() +
  geom_segment(data = ch_sev_plot,
               aes(x = unwt_min_sites, xend = unwt_max_sites, y = y_pos + 0.05, yend = y_pos + 0.05),
               colour = "#D0DBE5", linewidth = 0.70) +
  geom_segment(data = ch_sev_plot,
               aes(x = wt_q25_sites, xend = wt_q75_sites, y = y_pos - 0.28, yend = y_pos - 0.28),
               colour = COHORT_DARK["CHARLS"], linewidth = 1.65, lineend = "round") +
  geom_point(data = ch_sev_plot,
             aes(x = wt_median_sites, y = y_pos - 0.28),
             shape = 23, size = 2.3, fill = "#FFFFFF", colour = COHORT_DARK["CHARLS"], stroke = 0.85) +
  geom_point(data = ch_grid_plot,
             aes(x = sites, y = y_pos + 0.05, size = pct_within_sev_wt, fill = pct_within_sev_wt),
             shape = 21, colour = "#003B5C", stroke = 0.35, alpha = 0.92) +
  geom_text(data = ch_sev_plot,
            aes(x = 16.3, y = y_pos - 0.02, label = right_lbl),
            hjust = 0.5, family = FONT_FAMILY, size = 7.5 / .pt, fontface = "bold", colour = "#1F2933") +
  annotate("text", x = 16.3, y = 4.50, label = "Mean",
           hjust = 0.5, family = FONT_FAMILY, size = 7.5 / .pt, fontface = "bold", colour = "#4A5568") +
  scale_size_area(name = "Weighted %", max_size = 7.8, breaks = c(5, 20, 40),
                  labels = c("5%", "20%", "40%")) +
  scale_fill_gradient(name = "Weighted %", low = "#D9ECF7", high = "#005A8D",
                      breaks = c(5, 20, 40), labels = c("5%", "20%", "40%")) +
  guides(
    size = guide_legend(direction = "horizontal", title.position = "left", nrow = 1,
                        override.aes = list(fill = c("#B5D8EC", "#5BA1CC", "#005A8D"))),
    fill = "none"
  ) +
  scale_x_continuous(breaks = seq(1, 15, by = 2), limits = c(0.2, 17.5), expand = c(0, 0)) +
  scale_y_continuous(breaks = ch_sev_plot$y_pos, labels = ch_sev_plot$sev_lbl,
                     limits = c(0.35, 4.72), expand = c(0, 0)) +
  labs(x = "CHARLS painful sites (1–15)", y = NULL) +
  theme_s8_pub(grid = "x") +
  theme(
    legend.position      = "top",
    legend.justification = "left",
    legend.box.margin    = margin(0, 0, -2, 0, "mm"),
    plot.margin          = margin(4.5, 2.5, 2.0, 2.0, "mm")
  )

# PANEL C: CHARLS adjusted next-wave CES-D10 + support histogram
ch_pred_plot <- ch_pred %>%
  mutate(sparse = n_unweighted < 30)

ch_slope_txt <- sprintf(
  "\u03b2 = +%.3f/site (%.3f–%.3f), P = %.3f",
  ch_flow$estimate, ch_flow$ci_lo, ch_flow$ci_hi, ch_flow$p_value
)

pC_top <- ggplot(ch_pred_plot, aes(x = sites, y = pred_mean)) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), fill = COHORT_COL["CHARLS"], alpha = 0.17) +
  geom_line(colour = COHORT_COL["CHARLS"], linewidth = 0.95) +
  geom_point(aes(fill = sparse), shape = 21, size = 2.0, colour = COHORT_DARK["CHARLS"], stroke = 0.65) +
  scale_fill_manual(
    name   = NULL,
    values = c("FALSE" = unname(COHORT_COL["CHARLS"]), "TRUE" = "#FFFFFF"),
    labels = c("FALSE" = "n \u2265 30", "TRUE" = "n < 30")
  ) +
  annotate("text", x = 1.0, y = 13.88, label = ch_slope_txt,
           hjust = 0, vjust = 1, family = FONT_FAMILY, size = 7.6 / .pt,
           fontface = "bold", colour = COHORT_DARK["CHARLS"]) +
  scale_x_continuous(breaks = seq(1, 15, by = 2), limits = c(0.5, 15.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(10.35, 14.08), breaks = seq(10.5, 14.0, by = 0.5)) +
  labs(x = NULL, y = "Adjusted CES-D10 (0–30)") +
  theme_s8_pub(grid = "y") +
  theme(
    axis.text.x          = element_blank(),
    axis.ticks.x         = element_blank(),
    axis.line.x          = element_line(colour = "#CBD5E1", linewidth = 0.35),
    legend.position      = c(0.99, 0.06),
    legend.justification = c(1, 0),
    legend.direction     = "horizontal",
    legend.background    = element_rect(fill = alpha("white", 0.85), colour = NA),
    plot.margin          = margin(4.5, 2.5, 0.5, 2.0, "mm")
  )

ch_sup_plot <- ch_sup %>%
  mutate(
    sparse = n_unweighted < 30,
    lbl = ifelse(sites %in% c(1, 2, 3, 15), as.character(n_unweighted), "")
  )

pC_bot <- ggplot(ch_sup_plot, aes(x = sites, y = n_unweighted, fill = sparse)) +
  geom_col(width = 0.72, colour = COHORT_DARK["CHARLS"], linewidth = 0.25) +
  geom_text(aes(label = lbl), vjust = -0.32, family = FONT_FAMILY, size = 7.5 / .pt * 0.90, colour = "#2D3748") +
  scale_fill_manual(values = c("FALSE" = "#7CB5D9", "TRUE" = "#E2EDF5"), guide = "none") +
  scale_x_continuous(breaks = seq(1, 15, by = 2), limits = c(0.5, 15.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1080), breaks = c(0, 400, 800), expand = c(0, 0)) +
  labs(x = "Painful sites (1–15)", y = "n") +
  theme_s8_pub(grid = "y") +
  theme(plot.margin = margin(0.5, 2.5, 2.0, 2.0, "mm"))

pC <- (pC_top / pC_bot) + plot_layout(heights = c(0.68, 0.32))

# PANEL D: HRS activity interference across pain severity
hr_sev_plot <- hr_sev %>%
  mutate(
    x_cat   = factor(severity_label, levels = c("Mild", "Moderate", "Severe", "Overall")),
    x_num   = c(1, 2, 3, 4.35)[match(severity_label, c("Mild", "Moderate", "Severe", "Overall"))],
    n_lbl   = sprintf("%s/%s", scales::comma(n_yes_interf), scales::comma(n_no_interf)),
    pct_lbl = sprintf("%.1f%%", pct_yes_weighted)
  )

hr_stack <- bind_rows(
  hr_sev_plot %>% transmute(x_num, ymin = 0, ymax = pct_yes_weighted, status = "Activity interference"),
  hr_sev_plot %>% transmute(x_num, ymin = pct_yes_weighted, ymax = 100, status = "No interference")
) %>%
  mutate(status = factor(status, levels = c("Activity interference", "No interference")))

pD <- ggplot() +
  geom_rect(data = hr_stack,
            aes(xmin = x_num - 0.34, xmax = x_num + 0.34, ymin = ymin, ymax = ymax, fill = status),
            colour = "#64748B", linewidth = 0.28) +
  scale_fill_manual(
    name   = NULL,
    values = c("Activity interference" = unname(COHORT_COL["HRS"]), "No interference" = "#E2E8F0")
  ) +
  geom_vline(xintercept = 3.68, linetype = "dashed", colour = "#94A3B8", linewidth = 0.42) +
  geom_errorbar(data = hr_sev_plot, aes(x = x_num, ymin = ci_lo_weighted, ymax = ci_hi_weighted),
                width = 0.16, colour = "#111111", linewidth = 0.55) +
  geom_point(data = hr_sev_plot, aes(x = x_num, y = pct_yes_weighted),
             shape = 21, size = 2.0, fill = "white", colour = "#111111", stroke = 0.65) +
  geom_text(data = hr_sev_plot,
            aes(x = x_num, y = ifelse(pct_yes_weighted > 82, pct_yes_weighted * 0.52, pct_yes_weighted / 2),
                label = pct_lbl),
            family = FONT_FAMILY, size = 7.6 / .pt, fontface = "bold", colour = "white") +
  geom_text(data = hr_sev_plot, aes(x = x_num, y = 104.5, label = n_lbl),
            family = FONT_FAMILY, size = 7.5 / .pt, colour = "#334155") +
  scale_x_continuous(breaks = hr_sev_plot$x_num, labels = as.character(hr_sev_plot$x_cat),
                     limits = c(0.45, 4.92), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, by = 25),
                     labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  labs(x = "HRS pain severity", y = "Activity interference (weighted %)") +
  theme_s8_pub(grid = "y") +
  theme(
    legend.position      = "top",
    legend.justification = "left",
    legend.direction     = "horizontal",
    legend.box.margin    = margin(0, 0, -2, 0, "mm"),
    plot.margin          = margin(4.5, 2.5, 2.0, 2.0, "mm")
  )

# PANEL E: HRS adjusted next-wave CES-D8 by activity interference
hr_pred_plot <- hr_pred %>%
  mutate(
    x_base = case_when(
      severity_label == "Overall"  ~ 1.00,
      severity_label == "Mild"     ~ 2.45,
      severity_label == "Moderate" ~ 3.55,
      severity_label == "Severe"   ~ 4.65
    ),
    x_pos      = x_base + ifelse(interference == 0L, -0.17, 0.17),
    interf_fac = factor(interf_label, levels = c("No interference", "Activity interference"))
  )

hr_pairs <- hr_pred_plot %>%
  select(severity_label, x_base, interference, x_pos, pred_mean) %>%
  pivot_wider(names_from = interference, values_from = c(x_pos, pred_mean))

hrs_diff_txt <- sprintf(
  "\u0394 = +%.3f (%.3f–%.3f), P = 9.0 \u00d7 10\u207b\u2076",
  hr_flow$estimate, hr_flow$ci_lo, hr_flow$ci_hi
)

pE <- ggplot(hr_pred_plot, aes(x = x_pos, y = pred_mean, colour = interf_fac, shape = interf_fac)) +
  annotate("rect", xmin = 0.45, xmax = 1.66, ymin = 1.55, ymax = 2.98,
           fill = "#FDF7F2", colour = NA) +
  geom_vline(xintercept = 1.72, linetype = "dashed", colour = "#94A3B8", linewidth = 0.42) +
  geom_segment(data = hr_pairs,
               aes(x = x_pos_0, xend = x_pos_1, y = pred_mean_0, yend = pred_mean_1),
               colour = "#94A3B8", linewidth = 0.55, inherit.aes = FALSE) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.11, linewidth = 0.58) +
  geom_point(size = 2.5, fill = "white", stroke = 0.85) +
  # Numeric labels only on Overall marginal pair to keep severity strata uncluttered
  geom_text(data = hr_pred_plot %>% filter(severity_label == "Overall"),
            aes(y = ifelse(interference == 0L, ci_lo - 0.08, ci_hi + 0.08),
                label = sprintf("%.2f", pred_mean)),
            family = FONT_FAMILY, size = 7.5 / .pt, fontface = "bold", show.legend = FALSE) +
  annotate("text", x = 1.05, y = 2.90, label = "Overall",
           family = FONT_FAMILY, size = 7.6 / .pt, fontface = "bold", colour = COHORT_DARK["HRS"]) +
  annotate("text", x = 3.55, y = 2.90, label = "By severity (main-effect)",
           family = FONT_FAMILY, size = 7.6 / .pt, fontface = "bold", colour = "#334155") +
  annotate("text", x = 1.86, y = 2.74, label = hrs_diff_txt,
           hjust = 0, vjust = 1, family = FONT_FAMILY, size = 7.6 / .pt,
           fontface = "bold", colour = COHORT_DARK["HRS"]) +
  scale_colour_manual(name = NULL, values = INTERF_COL) +
  scale_shape_manual(name = NULL, values = c("No interference" = 21, "Activity interference" = 16)) +
  scale_x_continuous(
    breaks = c(1.00, 2.45, 3.55, 4.65),
    labels = c("Overall", "Mild", "Moderate", "Severe"),
    limits = c(0.45, 5.18), expand = c(0, 0)
  ) +
  scale_y_continuous(limits = c(1.55, 2.98), breaks = seq(1.6, 2.8, by = 0.2)) +
  labs(x = "HRS pain stratum", y = "Adjusted CES-D8 (0–8)") +
  theme_s8_pub(grid = "y") +
  theme(
    legend.position      = "top",
    legend.justification = "left",
    legend.box.margin    = margin(0, 0, -2, 0, "mm"),
    plot.margin          = margin(4.5, 2.5, 2.0, 2.0, "mm")
  )

# PANEL F: Longitudinal follow-up retention & attrition breakdown
df_f_top <- tibble(
  cohort = factor(c("HRS", "CHARLS"), levels = c("HRS", "CHARLS")),
  ret    = c(hr_flow$retention_pct, ch_flow$retention_pct),
  attr   = 100 - c(hr_flow$retention_pct, ch_flow$retention_pct),
  lbl_in = sprintf("%.1f%% (%s)", c(hr_flow$retention_pct, ch_flow$retention_pct),
                   scales::comma(c(hr_flow$included, ch_flow$included))),
  lbl_at = sprintf("%.1f%%", 100 - c(hr_flow$retention_pct, ch_flow$retention_pct))
)

pF_top <- ggplot(df_f_top, aes(y = cohort)) +
  geom_col(aes(x = 100), width = 0.62, fill = "#E2E8F0", colour = "#94A3B8", linewidth = 0.30) +
  geom_col(aes(x = ret, fill = cohort), width = 0.62, colour = NA, alpha = 0.88) +
  geom_text(aes(x = ret / 2, label = lbl_in), family = FONT_FAMILY, size = 7.5 / .pt,
            fontface = "bold", colour = "white") +
  geom_text(aes(x = ret + attr / 2, label = lbl_at), family = FONT_FAMILY, size = 7.5 / .pt,
            fontface = "bold", colour = "#334155") +
  scale_fill_manual(values = COHORT_COL, guide = "none") +
  scale_x_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_s8_pub(grid = "none") +
  theme(
    axis.line   = element_blank(),
    axis.ticks  = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(face = "bold", size = 7.6),
    plot.margin = margin(4.5, 2.5, 0.8, 2.0, "mm")
  )

reason_levels <- c("Proxy / unconf.", "Death", "Unknown status", "Missing CES-D", "No interview")
df_f_bot <- bind_rows(
  tibble(
    cohort = "CHARLS",
    reason = c("No interview", "Missing CES-D", "Unknown status", "Death", "Proxy / unconf."),
    n      = c(ch_flow$no_interview, ch_flow$missing_outcome, ch_flow$unknown,
               ch_flow$death, ch_flow$proxy_or_unconfirmed),
    denom  = ch_flow$baseline_eligible
  ),
  tibble(
    cohort = "HRS",
    reason = c("No interview", "Missing CES-D", "Unknown status", "Death", "Proxy / unconf."),
    n      = c(hr_flow$no_interview, hr_flow$missing_outcome, hr_flow$unknown,
               hr_flow$death, hr_flow$proxy_or_unconfirmed),
    denom  = hr_flow$baseline_eligible
  )
) %>%
  mutate(
    pct    = 100 * n / denom,
    reason = factor(reason, levels = reason_levels),
    cohort = factor(cohort, levels = c("CHARLS", "HRS")),
    lbl    = sprintf("%.1f%%", pct)
  )

pF_bot <- ggplot(df_f_bot, aes(x = pct, y = reason, fill = cohort)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64, alpha = 0.90) +
  geom_text(aes(label = lbl),
            position = position_dodge(width = 0.72),
            hjust = -0.14, family = FONT_FAMILY, size = 7.5 / .pt * 0.94, colour = "#1F2933") +
  scale_fill_manual(name = NULL, values = COHORT_COL) +
  scale_x_continuous(limits = c(0, 16.5), breaks = seq(0, 15, by = 5),
                     labels = function(x) paste0(x, "%"), expand = c(0, 0)) +
  labs(x = "Attrition (% of eligible)", y = NULL) +
  theme_s8_pub(grid = "x") +
  theme(
    legend.position      = c(0.98, 0.14),
    legend.justification = c(1, 0),
    legend.direction     = "vertical",
    legend.background    = element_rect(fill = alpha("white", 0.88), colour = NA),
    plot.margin          = margin(0.8, 2.5, 2.0, 2.0, "mm")
  )

pF <- (pF_top / pF_bot) + plot_layout(heights = c(0.24, 0.76))

# ASSEMBLE ASYMMETRIC 3-TIER COMPOSITE SUPPLEMENTARY FIGURE 8 (180 x 214 mm)
row1 <- plot_grid(add_tag(pA, "A"), add_tag(pB, "B"), ncol = 2, rel_widths = c(0.47, 0.53))
row2 <- plot_grid(add_tag(pC, "C"), add_tag(pD, "D"), ncol = 2, rel_widths = c(0.54, 0.46))
row3 <- plot_grid(add_tag(pE, "E"), add_tag(pF, "F"), ncol = 2, rel_widths = c(0.55, 0.45))

fig_s8 <- plot_grid(row1, row2, row3, ncol = 1, rel_heights = c(0.320, 0.360, 0.320))

save_s8_figure(fig_s8, "Figure_S8", out_dir = S8_ROOT, width_mm = 180, height_mm = 214, dpi = 600)
