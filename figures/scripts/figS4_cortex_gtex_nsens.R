# Supplementary Figure S4: Complete Cortical S-LDSC 84-Test Conditional Tau,
# Full 54-Tissue GTEx Atlas, and Sample-Size (N) Sensitivity
# Panels A-E | 180 x 248 mm | Arial >= 7.5 pt | PDF + SVG + 600 dpi PNG
root_dir <- Sys.getenv("R1_FIG_ROOT",
  unset = ".")
source(file.path(root_dir, "scripts", "00_shared_theme.R"))

library(ComplexHeatmap)
library(circlize)
library(grid)

ctau <- rd_r1("Cortical_tau84.tsv")
gtex_w <- rd_r1("GTEX54_TRAIT_ALL432.tsv")
gtex_n <- rd_r1("GTEX54_TRAIT_N_LIMIT_ALL432.tsv")
reac_w <- rd_r1("REACTOME_TRAIT_ALL.tsv")
reac_n <- rd_r1("REACTOME_TRAIT_N_LIMIT_ALL.tsv")
nstab  <- rd_r1("N_SENSITIVITY_STABILITY_ALL8.tsv")

# PANEL A: All 84 cortical conditional tau / SE with 95% CI (14 traits x 6 ann)
ann_map <- c(
  "neun__enhancers"   = "NeuN+",
  "olig2__enhancers"  = "OLIG2+",
  "rfx4__enhancers"   = "RFX4+",
  "pu1__enhancers"    = "PU.1+",
  "erg__enhancers"    = "ERG+",
  "notch3__enhancers" = "NOTCH3+"
)
trait_ord14 <- c("SCZ","MDD_noUKBB","ANX","PTSD_casecontrol_EUR","ADHD","PAIN",
                 "KNEE_OA","HIP_OA","DISC","SPONDYLOSIS","RA","PSA","AS","OSTEOPOROSIS")
trait_lab14 <- c(
  "SCZ"="SCZ","MDD_noUKBB"="MDD","ANX"="ANX","PTSD_casecontrol_EUR"="PTSD","ADHD"="ADHD","PAIN"="Mixed pain",
  "KNEE_OA"="Knee OA","HIP_OA"="Hip OA","DISC"="Disc disease","SPONDYLOSIS"="Spondylosis",
  "RA"="RA","PSA"="PsA","AS"="AS","OSTEOPOROSIS"="Osteoporosis"
)
dfA <- copy(ctau)
dfA[, ann_clean := ann_map[annotation]]
dfA[, ann_clean := factor(ann_clean, levels = unname(ann_map))]
dfA[, trait_clean := factor(trait_lab14[trait], levels = rev(unname(trait_lab14)))]
dfA[, z_val := tau / se]
dfA[, z_lo  := z_val - 1.96]
dfA[, z_hi  := z_val + 1.96]
dfA[, sig := factor(ifelse(BH84 < 0.05, "BH84 q<0.05 (12/84)", "NS (72/84)"),
                    levels = c("BH84 q<0.05 (12/84)", "NS (72/84)"))]

pA <- ggplot(dfA, aes(x = z_val, y = trait_clean)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#6B7280", linewidth = 0.35) +
  geom_errorbar(aes(xmin = z_lo, xmax = z_hi, colour = sig),
                width = 0, linewidth = 0.50, orientation = "y") +
  geom_point(aes(colour = sig, fill = ifelse(sig == "BH84 q<0.05 (12/84)", "#B2182B", "#FFFFFF")),
             shape = 21, size = 1.95, stroke = 0.60) +
  scale_colour_manual(values = c("BH84 q<0.05 (12/84)" = "#B2182B", "NS (72/84)" = "#7A8B9A"), name = NULL) +
  scale_fill_identity() +
  facet_wrap(~ ann_clean, nrow = 1, scales = "free_x") +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 3)) +
  labs(x = "Conditional tau / SE (95% CI across all 84 tests)", y = NULL) +
  theme_clean_pub(base_size = 7.6) +
  theme(
    legend.position = "top",
    legend.margin = margin(0, 0, -3, 0),
    strip.text = element_text(face = "bold", size = 7.6),
    axis.text.y = element_text(size = 7.5),
    axis.text.x = element_text(size = 7.2),
    panel.spacing = unit(2.2, "mm"),
    panel.grid.major.y = element_line(colour = "#F3F4F6", linewidth = 0.25)
  )

# PANEL B: Full 54-tissue x 8-trait GTEx ComplexHeatmap (organ-system grouped)
t_ord8 <- c("MSKdg","F4","PAIN","F2","F5","F3","MSKbm","MSKai")
t_lab8 <- c("MSKdg"="Degen.","F4"="Internal.","PAIN"="Mixed","F2"="SCZ/BIP",
            "F5"="Subst.","F3"="Neurodev.","MSKbm"="Bone","MSKai"="Autoimm.")

classify_organ <- function(nm) {
  ifelse(grepl("^Brain_", nm), "Brain/CNS",
  ifelse(grepl("Artery|Heart", nm), "Cardiovasc.",
  ifelse(grepl("Spleen|Whole_Blood|EBV|Lung", nm), "Immune/Lung",
  ifelse(grepl("Colon|Esophagus|Liver|Pancreas|Small_Intestine|Stomach|Minor_Salivary", nm), "Digestive",
  ifelse(grepl("Adipose|Muscle|Fibroblast|Skin|Nerve_Tibial", nm), "Stromal/Skin",
  ifelse(grepl("Breast|Cervix|Fallopian|Ovary|Prostate|Testis|Uterus|Vagina", nm), "Reprod.",
         "Endocr./Other"))))))
}

g_w <- copy(gtex_w)
g_n <- copy(gtex_n)
g_m <- merge(g_w[, .(trait, FULL_NAME, BETA, BH)],
             g_n[, .(trait, FULL_NAME, BETA_n = BETA, BH_n = BH)],
             by = c("trait", "FULL_NAME"))
g_m[, organ := classify_organ(FULL_NAME)]
g_m[, changed := (BH < 0.05) != (BH_n < 0.05)]

tissues54 <- unique(g_m[, .(FULL_NAME, organ)])
org_levels <- c("Brain/CNS","Cardiovasc.","Immune/Lung","Digestive","Stromal/Skin","Reprod.","Endocr./Other")
tissues54[, organ := factor(organ, levels = org_levels)]
setorder(tissues54, organ, FULL_NAME)

mat_b  <- matrix(NA_real_, nrow = nrow(tissues54), ncol = length(t_ord8),
                 dimnames = list(tissues54$FULL_NAME, unname(t_lab8[t_ord8])))
mat_bh <- matrix(NA_real_, nrow = nrow(tissues54), ncol = length(t_ord8),
                 dimnames = dimnames(mat_b))
mat_ch <- matrix(FALSE, nrow = nrow(tissues54), ncol = length(t_ord8),
                 dimnames = dimnames(mat_b))

for (i in seq_len(nrow(g_m))) {
  r <- g_m$FULL_NAME[i]
  c_nm <- t_lab8[g_m$trait[i]]
  mat_b[r, c_nm]  <- g_m$BETA[i]
  mat_bh[r, c_nm] <- g_m$BH[i]
  mat_ch[r, c_nm] <- g_m$changed[i]
}

short_tis <- gsub("^Brain_", "", rownames(mat_b))
short_tis <- gsub("_", " ", short_tis)
short_tis <- gsub("Anterior cingulate cortex BA24", "Ant. cingulate BA24", short_tis)
short_tis <- gsub("Nucleus accumbens basal ganglia", "N. accumbens", short_tis)
short_tis <- gsub("Spinal cord cervical c-1", "Spinal cord C1", short_tis)
short_tis <- gsub("Not Sun Exposed Suprapubic", "suprapubic", short_tis)
short_tis <- gsub("Sun Exposed Lower leg", "lower leg", short_tis)
short_tis <- gsub("Cultured fibroblasts", "Fibroblasts", short_tis)
short_tis <- gsub("EBV-transformed lymphocytes", "EBV lymph.", short_tis)
short_tis <- gsub("Gastroesophageal Junction", "GE junction", short_tis)
rownames(mat_b) <- short_tis
rownames(mat_bh) <- short_tis
rownames(mat_ch) <- short_tis

# Transpose: 8 rows (traits) x 54 columns (tissues grouped by organ) at 180 mm
mat_bt  <- t(mat_b)
mat_bht <- t(mat_bh)
mat_cht <- t(mat_ch)

col_org <- setNames(c("#B2182B","#E69F00","#0072B2","#009E73","#56B4E9","#CC79A7","#6B7280"), org_levels)
top_ha <- HeatmapAnnotation(
  System = tissues54$organ,
  col = list(System = col_org),
  show_annotation_name = FALSE,
  simple_anno_size = unit(2.3, "mm"),
  annotation_legend_param = list(
    System = list(nrow = 1, title = NULL,
                  labels_gp = gpar(fontfamily = "Arial", fontsize = 7.2))
  )
)

bh_counts_row <- rowSums(mat_bht < 0.05, na.rm = TRUE)
right_ha <- rowAnnotation(
  BH432 = anno_barplot(bh_counts_row, gp = gpar(fill = "#3B6E9C", col = NA),
                       border = FALSE, width = unit(11, "mm"),
                       axis_param = list(gp = gpar(fontfamily = "Arial", fontsize = 6.8), at = c(0, 20, 40))),
  annotation_name_gp = gpar(fontfamily = "Arial", fontsize = 7.2, fontface = "bold")
)

col_fun_b <- colorRamp2(c(-0.08, 0, 0.08), c("#2166AC", "#F7F7F7", "#B2182B"))

htB <- Heatmap(
  mat_bt,
  name = "MAGMA BETA",
  col = col_fun_b,
  cluster_rows = FALSE, cluster_columns = FALSE,
  column_split = tissues54$organ,
  column_title = NULL,
  column_gap = unit(1.2, "mm"),
  show_column_names = FALSE,
  row_names_side = "left",
  row_names_gp = gpar(fontfamily = "Arial", fontsize = 7.5, fontface = "bold"),
  top_annotation = top_ha,
  right_annotation = right_ha,
  rect_gp = gpar(col = "#FFFFFF", lwd = 0.25),
  layer_fun = function(j, i, x, y, width, height, fill) {
    v_bh <- pindex(mat_bht, i, j)
    v_ch <- pindex(mat_cht, i, j)
    sel_sig <- !is.na(v_bh) & v_bh < 0.05
    if (any(sel_sig)) {
      grid.points(x[sel_sig], y[sel_sig], pch = 16,
                  size = unit(1.0, "mm"), gp = gpar(col = "#111111"))
    }
    if (any(v_ch)) {
      grid.rect(x[v_ch], y[v_ch], width[v_ch], height[v_ch],
                gp = gpar(fill = NA, col = "#FDE047", lwd = 1.2))
    }
  },
  heatmap_legend_param = list(
    direction = "horizontal",
    title_gp = gpar(fontfamily = "Arial", fontsize = 7.4, fontface = "bold"),
    labels_gp = gpar(fontfamily = "Arial", fontsize = 7.2),
    legend_width = unit(28, "mm"),
    at = c(-0.08, 0, 0.08)
  )
)

gB <- grid::grid.grabExpr(
  draw(htB, heatmap_legend_side = "bottom", annotation_legend_side = "top",
       merge_legends = FALSE, padding = unit(c(1, 2, 1, 2), "mm")),
  wrap = TRUE
)

# PANEL C: GTEx BETA concordance (Working N vs N-limit 10^9) across 432 tests
g_m[, status_c := fifelse(changed, "BH432 changed (2 skin, Mixed)",
                   fifelse(BH < 0.05 & BH_n < 0.05, "BH432 in both (239)", "NS in both (191)"))]
g_m[, status_c := factor(status_c, levels = c("BH432 changed (2 skin, Mixed)", "BH432 in both (239)", "NS in both (191)"))]

pC <- ggplot(g_m, aes(x = BETA, y = BETA_n)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#6B7280", linewidth = 0.4) +
  geom_point(aes(colour = status_c, size = changed), alpha = 0.85) +
  scale_colour_manual(values = c(
    "BH432 changed (2 skin, Mixed)" = "#D55E00",
    "BH432 in both (239)"           = "#0072B2",
    "NS in both (191)"              = "#B0BEC5"
  ), name = NULL) +
  scale_size_manual(values = c("FALSE" = 1.2, "TRUE" = 2.6), guide = "none") +
  ggrepel::geom_text_repel(
    data = g_m[changed == TRUE],
    aes(label = ifelse(grepl("Lower_leg", FULL_NAME), "Skin (leg)", "Skin (suprap.)")),
    size = 2.65, family = "Arial", fontface = "bold", colour = "#D55E00",
    box.padding = 0.3, nudge_x = -0.025, nudge_y = 0.032, min.segment.length = 0, segment.size = 0.3
  ) +
  labs(x = "Working-N MAGMA BETA", y = "Limiting-N (10^9) BETA") +
  theme_clean_pub(base_size = 7.6) +
  theme(legend.position = "bottom",
        legend.direction = "vertical",
        legend.key.height = unit(2.8, "mm"),
        legend.margin = margin(-2, 0, 0, 0),
        legend.text = element_text(size = 7.1))

# PANEL D: Reactome Working-N vs Limiting-N hit counts (17 -> 18 / 13,768)
rc_w <- reac_w[, .(working = sum(BH < 0.05, na.rm = TRUE)), by = trait]
rc_n <- reac_n[, .(n_limit = sum(BH < 0.05, na.rm = TRUE)), by = trait]
rc_df <- merge(rc_w, rc_n, by = "trait")
rc_df[, trait_lab := factor(t_lab8[trait], levels = rev(unname(t_lab8[t_ord8])))]
rc_long <- melt(rc_df, id.vars = c("trait", "trait_lab"),
                measure.vars = c("working", "n_limit"),
                variable.name = "mode", value.name = "hits")
rc_long[, mode := factor(ifelse(mode == "working", "Working N (17)", "Limiting N (18)"),
                         levels = c("Working N (17)", "Limiting N (18)"))]

pD <- ggplot(rc_df, aes(y = trait_lab)) +
  geom_segment(aes(x = working, xend = n_limit, yend = trait_lab), colour = "#6B7280", linewidth = 0.9) +
  geom_point(data = rc_long, aes(x = hits, colour = mode, shape = mode), size = 2.5,
             position = position_dodge(width = 0.35)) +
  geom_text(data = rc_df[trait == "PAIN"], aes(x = 2.4, label = "+1: R-HSA-373753"),
            hjust = 0, size = 2.65, family = "Arial", fontface = "bold", colour = "#D55E00") +
  scale_colour_manual(values = c("Working N (17)" = "#0072B2", "Limiting N (18)" = "#D55E00"), name = NULL) +
  scale_shape_manual(values = c("Working N (17)" = 16, "Limiting N (18)" = 17), name = NULL) +
  scale_x_continuous(limits = c(-0.3, 8.2), breaks = seq(0, 8, 2)) +
  labs(x = "Reactome BH hits (13,768 tests)", y = NULL) +
  theme_clean_pub(base_size = 7.6) +
  theme(legend.position = "bottom",
        legend.direction = "vertical",
        legend.key.height = unit(2.8, "mm"),
        legend.margin = margin(-2, 0, 0, 0),
        legend.text = element_text(size = 7.1))

# PANEL E: Gene-level MAGMA N-sensitivity stability
ns_df <- copy(nstab)
ns_df[, trait_lab := factor(t_lab8[trait], levels = rev(unname(t_lab8[t_ord8])))]
ns_df[, k_val := genes / 1000]

pE <- ggplot(ns_df, aes(x = k_val, y = trait_lab)) +
  geom_segment(aes(x = 0, xend = k_val, yend = trait_lab), colour = "#93C5FD", linewidth = 1.6) +
  geom_point(shape = 21, fill = "#0072B2", colour = "#1E3A8A", size = 2.6, stroke = 0.55) +
  geom_text(aes(x = k_val + 0.8, label = sprintf("%.1fk", k_val)), hjust = 0, size = 2.6,
            family = "Arial", fontface = "bold", colour = "#1F2937") +
  scale_x_continuous(limits = c(0, 23.2), breaks = c(0, 10, 20)) +
  labs(x = "MAGMA genes (all r=1.0, J=1.0)", y = NULL) +
  theme_clean_pub(base_size = 7.6, grid = "x") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# Assemble Supplementary Figure S4 (180 x 248 mm)
row_bot <- cowplot::plot_grid(
  pC, pD, pE,
  nrow = 1, rel_widths = c(1.12, 0.98, 0.90),
  labels = c("C", "D", "E"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold",
  align = "h", axis = "tb"
)

figS4 <- cowplot::plot_grid(
  cowplot::plot_grid(pA, labels = "A", label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"),
  cowplot::plot_grid(gB, labels = "B", label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"),
  row_bot,
  ncol = 1, rel_heights = c(1.12, 1.05, 0.92)
)

save_pub_figure(figS4, "Figure_S4", out_dir = OUT_SUPP, width_mm = 180, height_mm = 248)
