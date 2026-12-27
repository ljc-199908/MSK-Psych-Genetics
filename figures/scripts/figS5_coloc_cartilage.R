# Supplementary Figure S5: Regional Pain Pairwise Colocalisation (178 LAVA Regions)
# and Cartilage eQTL Prior Sensitivity (35,937 Pairwise Models)
# Panels A-E | 180 x 246 mm | Arial >= 7.5 pt | PDF + SVG + 600 dpi PNG
root_dir <- Sys.getenv("R1_FIG_ROOT",
  unset = ".")
source(file.path(root_dir, "scripts", "00_shared_theme.R"))

rmp <- rd_r1("Regional_Mixed_pairwise_diagnoses.tsv")
cp  <- rd_r1("Cartilage_prior.tsv")
cpl <- rd_r1("Cartilage_pairwise_ledger.tsv")

# PANEL A: 178 diagnostic LAVA regions AP_PP4 vs BP_PP4 colored by AB_PP4 + bar
st_map <- c(
  "THREE_PAIRWISE_SCREENS_COMPATIBLE_WITH_SHARED_SIGNAL" = "All-3 >=0.8 & same peak (1)",
  "MSK_PSYCH_PAIRWISE_SUPPORT_PAIN_UNCERTAIN"            = "MSK-Psych >=0.8, pain unc. (6)",
  "PAIRWISE_SCREEN_SUPPORTS_DISTINCT_SIGNAL"             = "Distinct signal (53)",
  "UNRESOLVED_PAIRWISE_PATTERN"                          = "Unresolved (118)"
)
rmp[, st_lab := factor(st_map[status], levels = unname(st_map))]

pA_sc <- ggplot(rmp, aes(x = AP_PP4, y = BP_PP4)) +
  geom_vline(xintercept = 0.80, linetype = "dashed", colour = "#9CA3AF", linewidth = 0.35) +
  geom_hline(yintercept = 0.80, linetype = "dashed", colour = "#9CA3AF", linewidth = 0.35) +
  geom_point(aes(fill = AB_PP4, shape = st_lab), size = 2.0, colour = "#222222", stroke = 0.32, alpha = 0.90) +
  ggrepel::geom_text_repel(
    data = rmp[LOC == 2279 & pair == "SPONDYLOSIS|MDD_noUKBB"],
    label = "LOC2279\nSpond.-MDD",
    size = 2.55, family = "Arial", fontface = "bold", colour = "#B2182B",
    nudge_x = -0.34, nudge_y = -0.22, min.segment.length = 0, segment.size = 0.35
  ) +
  ggrepel::geom_text_repel(
    data = rmp[LOC == 2279 & pair == "DISC|MDD_noUKBB"],
    label = "LOC2279\nDisc-MDD",
    size = 2.55, family = "Arial", fontface = "bold", colour = "#1F2937",
    nudge_x = -0.45, nudge_y = 0.02, min.segment.length = 0, segment.size = 0.35
  ) +
  scale_fill_gradientn(colours = c("#E5E7EB", "#93C5FD", "#2563EB", "#B2182B"),
                       limits = c(0, 1), name = "AB PP4\n(MSK-Psych)") +
  scale_shape_manual(values = c(
    "All-3 >=0.8 & same peak (1)"   = 23,
    "MSK-Psych >=0.8, pain unc. (6)" = 24,
    "Distinct signal (53)"          = 22,
    "Unresolved (118)"              = 21
  ), name = NULL) +
  scale_x_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2)) +
  labs(x = "MSK-Mixed pain pairwise PP4 (AP)", y = "Psych-Mixed pain pairwise PP4 (BP)") +
  theme_clean_pub(base_size = 7.6) +
  theme(legend.position = "right",
        legend.key.height = unit(3.0, "mm"),
        legend.text = element_text(size = 7.0),
        legend.title = element_text(size = 7.2, face = "bold"))

# PANEL B: LOC 2279 (chr18) 4-pair PP4 tile matrix + exact shared top-variant pos
l2279 <- rmp[LOC == 2279]
l2279[, pair_lab := c(
  "SPONDYLOSIS|MDD_noUKBB" = "Spond.-MDD",
  "DISC|MDD_noUKBB"        = "Disc-MDD",
  "PSA|MDD_noUKBB"         = "PsA-MDD",
  "DISC|ADHD"              = "Disc-ADHD"
)[pair]]
l2279[, pair_lab := factor(pair_lab, levels = c("Disc-ADHD", "PsA-MDD", "Disc-MDD", "Spond.-MDD"))]

pp4_long <- melt(l2279, id.vars = "pair_lab",
                 measure.vars = c("AB_PP4", "AP_PP4", "BP_PP4"),
                 variable.name = "comp", value.name = "pp4")
pp4_long[, comp := factor(c("AB_PP4"="MSK-Psych", "AP_PP4"="MSK-Mixed", "BP_PP4"="Psych-Mixed")[as.character(comp)],
                          levels = c("MSK-Psych", "MSK-Mixed", "Psych-Mixed"))]

pB1 <- ggplot(pp4_long, aes(x = comp, y = pair_lab, fill = pp4)) +
  geom_tile(colour = "#FFFFFF", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", pp4),
                colour = ifelse(pp4 >= 0.70, "#FFFFFF", "#111111")),
            size = 2.75, family = "Arial", fontface = "bold") +
  scale_fill_gradientn(colours = c("#F3F4F6", "#93C5FD", "#2563EB", "#B2182B"),
                       limits = c(0, 1), guide = "none") +
  scale_colour_identity() +
  labs(x = "Pairwise PP4", y = NULL) +
  theme_clean_pub(base_size = 7.6) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 7.2),
        panel.border = element_blank(), axis.line = element_blank(), axis.ticks = element_blank())

parse_bp <- function(x) as.numeric(sub("^[0-9]+:([0-9]+):.*$", "\\1", x)) / 1e6
pos_long <- melt(l2279, id.vars = "pair_lab",
                 measure.vars = c("AB_shared_top", "AP_shared_top", "BP_shared_top"),
                 variable.name = "comp", value.name = "var")
pos_long[, pos_mb := parse_bp(var)]
pos_long[, comp := factor(c("AB_shared_top"="AB", "AP_shared_top"="AP", "BP_shared_top"="BP")[as.character(comp)],
                          levels = c("AB", "AP", "BP"))]

pB2 <- ggplot(pos_long, aes(x = pos_mb, y = pair_lab)) +
  geom_vline(xintercept = 50.807359, linetype = "dashed", colour = "#B2182B", linewidth = 0.40) +
  geom_line(aes(group = pair_lab), colour = "#9CA3AF", linewidth = 0.65) +
  geom_point(aes(colour = comp, shape = comp), size = 2.4, stroke = 0.4,
             position = position_dodge(width = 0.25)) +
  annotate("text", x = 50.807359, y = 4.44, label = "50.807 Mb (identical)",
           size = 2.50, family = "Arial", fontface = "bold", colour = "#B2182B", hjust = 0.85) +
  scale_colour_manual(values = c("AB"="#B2182B", "AP"="#0072B2", "BP"="#009E73"), name = NULL) +
  scale_shape_manual(values = c("AB"=16, "AP"=17, "BP"=15), name = NULL) +
  scale_x_continuous(limits = c(50.71, 50.875), breaks = c(50.72, 50.76, 50.80, 50.84)) +
  labs(x = "chr18 shared top variant (Mb)", y = NULL) +
  theme_clean_pub(base_size = 7.6) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(-2, 0, 0, 0),
        legend.text = element_text(size = 7.2))

pB <- cowplot::plot_grid(pB1, pB2, nrow = 1, rel_widths = c(0.95, 1.05), align = "h", axis = "tb")

# PANEL C: Cartilage pairwise eQTL ECDF across 3 priors (3,712 all-3 records)
cp_ok <- cp[all_three_estimable == TRUE]
cp_ecdf <- melt(cp_ok, id.vars = c("LOC","gene","p12"),
                measure.vars = c("pp4_gwas1_qtl","pp4_gwas2_qtl","pp4_gwas1_gwas2_qtlvariants"),
                variable.name = "pair_type", value.name = "pp4")
cp_ecdf[, pair_type := factor(c(
  "pp4_gwas1_qtl" = "MSK GWAS - QTL",
  "pp4_gwas2_qtl" = "Psych GWAS - QTL",
  "pp4_gwas1_gwas2_qtlvariants" = "MSK - Psych (QTL SNPs)"
)[as.character(pair_type)], levels = c("MSK GWAS - QTL", "Psych GWAS - QTL", "MSK - Psych (QTL SNPs)"))]
cp_ecdf[, prior_lab := factor(ifelse(p12 == 1e-6, "p12 = 1e-6",
                              ifelse(p12 == 1e-5, "p12 = 1e-5 (main)", "p12 = 1e-4")),
                              levels = c("p12 = 1e-6", "p12 = 1e-5 (main)", "p12 = 1e-4"))]

pC <- ggplot(cp_ecdf, aes(x = pp4, colour = prior_lab)) +
  stat_ecdf(linewidth = 0.72) +
  geom_vline(xintercept = 0.80, linetype = "dashed", colour = "#B2182B", linewidth = 0.35) +
  facet_wrap(~ pair_type, nrow = 1) +
  scale_colour_manual(values = c("p12 = 1e-6"="#64748B", "p12 = 1e-5 (main)"="#0072B2", "p12 = 1e-4"="#D55E00"), name = NULL) +
  scale_x_continuous(breaks = c(0, 0.4, 0.8)) +
  scale_y_continuous(limits = c(0.75, 1.005), breaks = c(0.8, 0.9, 1.0)) +
  labs(x = "Pairwise coloc PP4", y = "Empirical CDF (upper tail)") +
  theme_clean_pub(base_size = 7.6) +
  theme(legend.position = "top", legend.margin = margin(0, 0, -3, 0),
        strip.text = element_text(face = "bold", size = 7.2))

# PANEL D: Prior trajectory (1e-6 -> 1e-5 -> 1e-4) of min(3 PP4) for 24 records
cp_ok[, min_pp4 := pmin(pp4_gwas1_qtl, pp4_gwas2_qtl, pp4_gwas1_gwas2_qtlvariants)]
cp_ok[, rec_id := paste(LOC, layer, trait1, trait2, gene, sep = "|")]
hit24_ids <- cp_ok[p12 == 1e-4 & min_pp4 >= 0.80, unique(rec_id)]

# Summarize counts at each prior + plot all 24 crossing trajectories + top 40 non-crossing context
subD <- cp_ok[rec_id %in% hit24_ids]
subD[, prior_f := factor(ifelse(p12 == 1e-6, "1e-6\n(0/3,712)",
                         ifelse(p12 == 1e-5, "1e-5\n(0/3,712)", "1e-4\n(24/3,712)")),
                         levels = c("1e-6\n(0/3,712)", "1e-5\n(0/3,712)", "1e-4\n(24/3,712)"))]
subD[, loc_grp := ifelse(LOC %in% c(959, 960, 961, 962, 963, 964, 965, 966), "chr6 MHC",
                  ifelse(LOC %in% c(2197, 2198, 2199, 2200, 2201, 2202, 2203), "chr17", paste0("LOC ", LOC)))]
# Keep top 4 locus groups explicitly
top_locs <- subD[p12 == 1e-4, .N, by = LOC][order(-N)]
subD[, loc_cat := ifelse(LOC == top_locs$LOC[1], paste0("LOC ", top_locs$LOC[1], " (", top_locs$N[1], ")"),
                  ifelse(nrow(top_locs) >= 2 & LOC == top_locs$LOC[2], paste0("LOC ", top_locs$LOC[2], " (", top_locs$N[2], ")"),
                  ifelse(nrow(top_locs) >= 3 & LOC == top_locs$LOC[3], paste0("LOC ", top_locs$LOC[3], " (", top_locs$N[3], ")"),
                         "Other LOCs")))]

pD <- ggplot(subD, aes(x = prior_f, y = min_pp4, group = rec_id, colour = loc_cat)) +
  geom_hline(yintercept = 0.80, linetype = "dashed", colour = "#B2182B", linewidth = 0.40) +
  geom_line(alpha = 0.72, linewidth = 0.65) +
  geom_point(size = 1.65, alpha = 0.88) +
  scale_colour_manual(values = c("#B2182B", "#0072B2", "#009E73", "#6B7280"), name = "Clustered LOCs") +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2)) +
  labs(x = "Coloc prior p12 (all-3 >= 0.80 count)", y = "min(PP4_G1Q, PP4_G2Q, PP4_G1G2)") +
  theme_clean_pub(base_size = 7.6) +
  theme(legend.position = "bottom",
        legend.title = element_text(size = 7.0, face = "bold"),
        legend.text = element_text(size = 6.8),
        legend.key.height = unit(2.8, "mm"),
        legend.margin = margin(-2, 0, 0, 0)) +
  guides(colour = guide_legend(nrow = 2))

# PANEL E: 3-prior pairwise scatter + 35,937-row ledger status summary bar
cp_ok[, prior_lab := factor(ifelse(p12 == 1e-6, "p12 = 1e-6",
                            ifelse(p12 == 1e-5, "p12 = 1e-5 (main)", "p12 = 1e-4")),
                            levels = c("p12 = 1e-6", "p12 = 1e-5 (main)", "p12 = 1e-4"))]
# Plot high-PP4 points on top
setorder(cp_ok, pp4_gwas1_gwas2_qtlvariants)

pE1 <- ggplot(cp_ok, aes(x = pp4_gwas1_qtl, y = pp4_gwas2_qtl, colour = pp4_gwas1_gwas2_qtlvariants)) +
  geom_vline(xintercept = 0.80, linetype = "dashed", colour = "#9CA3AF", linewidth = 0.30) +
  geom_hline(yintercept = 0.80, linetype = "dashed", colour = "#9CA3AF", linewidth = 0.30) +
  geom_point(size = 0.85, alpha = 0.72) +
  facet_wrap(~ prior_lab, nrow = 1) +
  scale_colour_gradientn(colours = c("#D1D5DB", "#60A5FA", "#1D4ED8", "#B2182B"),
                         limits = c(0, 1), name = "PP4 G1-G2") +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = "PP4 (MSK GWAS - Cartilage QTL)", y = "PP4 (Psych GWAS - QTL)") +
  theme_clean_pub(base_size = 7.6) +
  theme(legend.position = "right",
        legend.key.height = unit(8, "mm"),
        legend.key.width = unit(2.6, "mm"),
        strip.text = element_text(face = "bold", size = 7.3))

led_sum <- cpl[, .(n = .N), by = status]
led_sum[, lab := c(
  "ESTIMATED_SINGLE_CAUSAL_MODEL" = "Estimated (33,942; 94.4%)",
  "INSUFFICIENT_COMMON_SNP"       = "Insufficient SNPs (1,989; 5.5%)",
  "NO_ELIGIBLE_QTL_GENES"         = "No eligible gene (6; 0.02%)"
)[status]]
led_sum[, lab := factor(lab, levels = c(
  "Estimated (33,942; 94.4%)",
  "Insufficient SNPs (1,989; 5.5%)",
  "No eligible gene (6; 0.02%)"
))]

pE2 <- ggplot(led_sum, aes(x = n, y = "Ledger\n(35,937)", fill = lab)) +
  geom_col(width = 0.52, colour = "#FFFFFF", linewidth = 0.4) +
  scale_fill_manual(values = c(
    "Estimated (33,942; 94.4%)"      = "#0072B2",
    "Insufficient SNPs (1,989; 5.5%)" = "#E69F00",
    "No eligible gene (6; 0.02%)"     = "#9CA3AF"
  ), name = NULL) +
  scale_x_continuous(labels = scales::comma, expand = c(0, 0)) +
  labs(x = "Pairwise cartilage eQTL models", y = NULL) +
  theme_clean_pub(base_size = 7.5) +
  theme(legend.position = "top",
        legend.margin = margin(0, 0, -2, 0),
        legend.text = element_text(size = 7.0),
        axis.text.y = element_text(size = 7.2, face = "bold"))

pE <- cowplot::plot_grid(pE1, pE2, ncol = 1, rel_heights = c(1.0, 0.48))

# Assemble Supplementary Figure S5 (180 x 246 mm)
row1 <- cowplot::plot_grid(
  pA_sc, pB, nrow = 1, rel_widths = c(1.08, 1.00),
  labels = c("A", "B"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)
row2 <- cowplot::plot_grid(
  pC, pD, nrow = 1, rel_widths = c(1.22, 0.85),
  labels = c("C", "D"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)
row3 <- cowplot::plot_grid(
  pE, labels = "E", label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)

figS5 <- cowplot::plot_grid(row1, row2, row3, ncol = 1, rel_heights = c(1.02, 0.96, 1.10))

save_pub_figure(figS5, "Figure_S5", out_dir = OUT_SUPP, width_mm = 180, height_mm = 246)
