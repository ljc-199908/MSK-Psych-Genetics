# Figure 6 | Tissue, regulatory and cellular context across brain and cartilage
# Sources: GTEX54_TRAIT_ALL432.tsv (54 tissues x 8 traits), Brain_all_GTex.tsv (13 brain/spinal tissues),
#          Cortical_tau84.tsv (ALL 84 conditional tau & 95% CIs, 12 BH84 hits, incl. NOTCH3 & ERG),
#          SCDRS_CELL_ASSOCIATION_ALL88.tsv (88 tests x 2 families; Lai 2025 licensed code),
#          REACTOME_TRAIT_ALL.tsv (17/13,768 BH hits).

source(file.path(Sys.getenv("R1_FIG_ROOT", "."),
                 "scripts", "00_shared_theme.R"))
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(tibble)
  library(tidyverse)
  library(magrittr)
})

g54  <- rd_r1("GTEX54_TRAIT_ALL432.tsv")
gbr  <- rd_r1("Brain_all_GTex.tsv")
ct84 <- rd_r1("Cortical_tau84.tsv")
sc88 <- rd_r1("SCDRS_CELL_ASSOCIATION_ALL88.tsv")
rx   <- rd_r1("REACTOME_TRAIT_ALL.tsv")

stopifnot(nrow(g54) == 432L, nrow(gbr) == 104L, nrow(ct84) == 84L,
          sum(ct84$BH84 < 0.05) == 12L, nrow(sc88) == 88L,
          sum(sc88$assoc_mcp_BH88 < 0.05) == 6L,
          sum(sc88$hetero_mcp_BH88 < 0.05) == 19L,
          nrow(rx) == 13768L, sum(rx$BH < 0.05) == 17L)

tr8_ord <- c("MSKdg", "F4", "PAIN", "F2", "F5", "F3", "MSKbm", "MSKai")
tr8_lbl <- c(MSKdg = "Degen.", F4 = "Internal.", PAIN = "Mixed", F2 = "SCZ/BIP",
             F5 = "Subst.", F3 = "Neurodev.", MSKbm = "Bone", MSKai = "Autoimm.")

# PANEL A: 54-Tissue Organ-Grouped GTEx Circular Heatmap (circlize::circos.heatmap)
assign_organ <- function(x) {
  fcase(
    grepl("^Brain_", x),                                            "Brain/CNS",
    grepl("^Artery_|^Heart_", x),                                   "Cardiovasc.",
    grepl("Spleen|Whole_Blood|EBV", x),                             "Immune",
    grepl("Colon|Esophagus|Small_Intestine|Stomach|Liver|Pancreas", x), "Digestive",
    grepl("Adipose|Breast|Muscle|Skin|Fibroblasts", x),             "Stromal/Adip.",
    grepl("Ovary|Uterus|Vagina|Cervix|Fallopian|Prostate|Testis", x), "Reprod.",
    default = "Endocr./Other"
  )
}
g54[, organ := assign_organ(FULL_NAME)]
org_ord <- c("Brain/CNS", "Cardiovasc.", "Immune", "Digestive", "Stromal/Adip.", "Reprod.", "Endocr./Other")
g54[, organ_f := factor(organ, levels = org_ord)]

g54_w <- dcast(g54, FULL_NAME + organ_f ~ trait, value.var = "BETA")
setorder(g54_w, organ_f, FULL_NAME)
g54_mat <- as.matrix(g54_w[, ..tr8_ord])
rownames(g54_mat) <- g54_w$FULL_NAME
colnames(g54_mat) <- unname(tr8_lbl[tr8_ord])

org_cols <- c("Brain/CNS" = "#CC3311", "Cardiovasc." = "#D55E00", "Immune" = "#0072B2",
              "Digestive" = "#009E73", "Stromal/Adip." = "#E69F00", "Reprod." = "#7A5195", "Endocr./Other" = "#64748B")

draw_panel_a <- function() {
  par(mar = c(1.1, 0.1, 0.1, 0.1), family = FONT_FAMILY, bg = NA)
  circos.clear()
  circos.par(start.degree = 90, gap.after = c(rep(3.5, 6), 34),
             track.margin = c(0.008, 0.008), cell.padding = c(0, 0, 0, 0),
             canvas.xlim = c(-1.12, 1.12), canvas.ylim = c(-1.14, 1.12),
             points.overflow.warning = FALSE)
  col_g <- colorRamp2(c(-0.10, -0.04, 0, 0.04, 0.10), DIV_PAL)
  circos.heatmap(g54_mat, split = g54_w$organ_f, col = col_g,
                 cluster = FALSE, track.height = 0.56, bg.border = "#475569", bg.lwd = 0.45,
                 cell.border = NA, show.sector.labels = FALSE)
  # Organ sector labels outside heatmap
  cn_short <- c("DG", "Int.", "Mix", "SB", "Sub.", "ND", "Bone", "AI")
  circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
    sec <- CELL_META$sector.index
    circos.rect(CELL_META$xlim[1], CELL_META$ylim[2] + 0.3, CELL_META$xlim[2], CELL_META$ylim[2] + 1.1,
                col = unname(org_cols[sec]), border = "#1A1A1A", lwd = 0.35)
    circos.text(CELL_META$xcenter, CELL_META$ylim[2] + 2.35, labels = sec,
                facing = "bending.outside", niceFacing = TRUE, cex = 0.63, font = 2, col = "#111111")
    if (sec == "Brain/CNS") {
      for (k in seq_along(cn_short)) {
        circos.text(CELL_META$xlim[1] - 0.6, length(cn_short) - k + 0.5, labels = cn_short[k],
                    facing = "inside", niceFacing = TRUE, adj = c(1, 0.5), cex = 0.56, font = 2, col = "#1A1A1A")
      }
    }
  }, bg.border = NA)
  legend("bottom", horiz = TRUE, inset = c(0, -0.09), xpd = TRUE,
         legend = c("BETA -0.10", "0", "+0.10"),
         fill = c("#2166AC", "#F7F7F7", "#B2182B"), border = "#333333", bty = "n", cex = 0.64)
  circos.clear()
}
g_A <- add_panel_tag(circlize_to_grob(draw_panel_a), "A")

# PANEL B: 13 Brain & Spinal Cord GTEx Opposing Multi-Trait Profile
# Shows dramatic positive CNS enrichment (Degen/Psych/Mixed) vs negative (Bone/Autoimm.)
br_clean <- c(
  Brain_Cortex = "Cortex", Brain_Frontal_Cortex_BA9 = "Frontal BA9",
  Brain_Anterior_cingulate_cortex_BA24 = "Cingulate BA24", Brain_Cerebellum = "Cerebellum",
  Brain_Cerebellar_Hemisphere = "Cerebel. hemi.", Brain_Nucleus_accumbens_basal_ganglia = "N. accumbens",
  Brain_Caudate_basal_ganglia = "Caudate", Brain_Hypothalamus = "Hypothalamus",
  Brain_Hippocampus = "Hippocampus", Brain_Putamen_basal_ganglia = "Putamen",
  Brain_Amygdala = "Amygdala", Brain_Substantia_nigra = "Subst. nigra",
  "Brain_Spinal_cord_cervical_c-1" = "Spinal cord C1"
)
br_dt <- copy(gbr)
br_dt[, `:=`(
  tis_f  = factor(unname(br_clean[FULL_NAME]), levels = rev(unname(br_clean))),
  tr_lbl = factor(unname(tr8_lbl[trait]), levels = unname(tr8_lbl[tr8_ord])),
  sig    = BH < 0.05
)]
setorder(br_dt, tr_lbl, tis_f)
tr8_cols <- c("Degen." = "#D55E00", "Internal." = "#B2182B", "Mixed" = "#7A5195",
              "SCZ/BIP" = "#3C5488", "Subst." = "#E69F00", "Neurodev." = "#F59E0B",
              "Bone" = "#009E73", "Autoimm." = "#0072B2")
br_rng <- br_dt[, .(xmin = min(BETA), xmax = max(BETA)), by = tis_f]

p_B <- ggplot(br_dt, aes(x = BETA, y = tis_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#334155", linewidth = 0.45) +
  geom_segment(data = br_rng, aes(x = xmin, xend = xmax, yend = tis_f), colour = "#E2E8F0", linewidth = 1.6) +
  geom_path(aes(group = tr_lbl, colour = tr_lbl), linewidth = 0.42, alpha = 0.55) +
  geom_point(aes(colour = tr_lbl, fill = ifelse(sig, unname(tr8_cols[as.character(tr_lbl)]), "white"),
                 size = sig), shape = 21, stroke = 0.62) +
  annotate("text", x = -0.088, y = 13.55, label = "Bone / Autoimm. (-)", hjust = 0,
           family = FONT_FAMILY, size = 6.9 / .pt, fontface = "bold", colour = "#0072B2") +
  annotate("text", x = 0.098, y = 13.55, label = "Degen. / Psych / Mixed (+)", hjust = 1,
           family = FONT_FAMILY, size = 6.9 / .pt, fontface = "bold", colour = "#B2182B") +
  scale_colour_manual(values = tr8_cols, name = NULL) +
  scale_fill_identity() +
  scale_size_manual(values = c("TRUE" = 2.0, "FALSE" = 1.35), guide = "none") +
  scale_x_continuous(limits = c(-0.095, 0.105), breaks = c(-0.08, -0.04, 0, 0.04, 0.08)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.1))) +
  labs(x = "Brain/CNS MAGMA BETA (filled: BH432 q<0.05)", y = NULL) +
  theme_clean_pub(base_size = 7.4, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.2),
        legend.position = "bottom", legend.margin = margin(-2, 0, 0, 0),
        legend.key.height = unit(2.6, "mm"), legend.text = element_text(size = 6.9),
        plot.margin = margin(2, 2, 1, 1, "mm")) +
  guides(colour = guide_legend(nrow = 2, override.aes = list(fill = unname(tr8_cols), size = 2.0)))
g_B <- add_panel_tag(p_B, "B")

# PANEL C: Cortical Enhancer Conditional S-LDSC Signal Plot (84 tests)
# Trait-grouped conditional tau/SE profile across all 6 enhancers (incl. NOTCH3 & ERG)
ann6 <- c("neun__enhancers", "olig2__enhancers", "rfx4__enhancers",
          "pu1__enhancers", "erg__enhancers", "notch3__enhancers")
ann6_lab <- c(neun__enhancers = "NeuN+", olig2__enhancers = "OLIG2+", rfx4__enhancers = "RFX4+",
              pu1__enhancers = "PU.1+", erg__enhancers = "ERG+", notch3__enhancers = "NOTCH3+")
tr14 <- c("SCZ", "MDD_noUKBB", "ANX", "PTSD_casecontrol_EUR", "ADHD", "PAIN",
          "KNEE_OA", "HIP_OA", "DISC", "SPONDYLOSIS", "RA", "PSA", "AS", "OSTEOPOROSIS")
tr14_grp <- setNames(c(rep("Psych", 5), "Pain", rep("MSK", 8)), tr14)

ct84[, `:=`(
  z_tau  = tau / se,
  ann_c  = factor(unname(ann6_lab[annotation]), levels = unname(ann6_lab)),
  tr_lbl = factor(safe_diag_short(trait), levels = safe_diag_short(tr14)),
  tr_grp = factor(unname(tr14_grp[trait]), levels = c("Psych", "Pain", "MSK")),
  sig84  = BH84 < 0.05
)]
ann6_all_cols <- c("NeuN+" = "#B2182B", "OLIG2+" = "#D55E00", "RFX4+" = "#009E73",
                   "PU.1+" = "#0072B2", "ERG+" = "#7A5195", "NOTCH3+" = "#64748B")
ann6_shapes   <- c("NeuN+" = 21, "OLIG2+" = 24, "RFX4+" = 23, "PU.1+" = 22, "ERG+" = 25, "NOTCH3+" = 21)

ct_ann_lbl <- ct84[(trait == "KNEE_OA" & annotation == "rfx4__enhancers") |
                   (trait == "MDD_noUKBB" & annotation == "rfx4__enhancers") |
                   (trait == "RA" & annotation == "pu1__enhancers") |
                   (trait %in% c("SCZ", "PAIN") & annotation == "neun__enhancers")]
ct_ann_lbl[, short_lbl := ifelse(trait == "PAIN", "NeuN+", paste0(safe_diag_short(trait), " ", as.character(ann_c)))]

p_C <- ggplot(ct84, aes(x = tr_lbl, y = z_tau, colour = ann_c, shape = ann_c)) +
  geom_hline(yintercept = 0, colour = "#334155", linewidth = 0.38) +
  geom_hline(yintercept = 2.60, linetype = "dashed", colour = "#B2182B", linewidth = 0.35) +
  geom_point(data = ct84[sig84 == FALSE], fill = "white", size = 1.45, stroke = 0.45, alpha = 0.72,
             position = position_jitter(width = 0.16, height = 0, seed = 3)) +
  geom_point(data = ct84[sig84 == TRUE], aes(fill = ann_c), colour = "#111111", size = 2.25, stroke = 0.50) +
  geom_text_repel(data = ct_ann_lbl, aes(label = short_lbl),
                  family = FONT_FAMILY, size = 6.7 / .pt, fontface = "bold", colour = "#111111",
                  box.padding = 0.24, min.segment.length = 0.04, segment.size = 0.22, seed = 9, show.legend = FALSE) +
  facet_grid(~ tr_grp, scales = "free_x", space = "free_x") +
  coord_cartesian(clip = "off") +
  scale_colour_manual(values = ann6_all_cols, name = NULL) +
  scale_fill_manual(values = ann6_all_cols, guide = "none") +
  scale_shape_manual(values = ann6_shapes, name = NULL) +
  scale_y_continuous(limits = c(-3.4, 9.6), breaks = c(-3, 0, 3, 6, 9)) +
  labs(x = NULL, y = "Conditional tau / SE (84 tests)") +
  theme_clean_pub(base_size = 7.4, grid = "y") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 7.0, face = "bold"),
        panel.spacing = unit(1.2, "mm"),
        legend.position = "bottom", legend.margin = margin(-2, 0, 0, 0),
        legend.text = element_text(size = 6.9),
        plot.margin = margin(2, 1, 1, 2, "mm")) +
  guides(colour = guide_legend(nrow = 2, override.aes = list(fill = unname(ann6_all_cols), size = 2.0)),
         shape  = guide_legend(nrow = 2))
g_C <- add_panel_tag(p_C, "C")

# PANEL D: 12 BH84 Cortical Conditional tau Hits + RFX4 & NOTCH3 Key Controls
ct_sub <- rbindlist(list(
  ct84[BH84 < 0.05][, grp := "BH84 q<0.05 (12)"],
  ct84[trait %in% c("HIP_OA", "PAIN") & annotation == "rfx4__enhancers"][, grp := "RFX4 ctrl (NS)"],
  ct84[trait %in% c("KNEE_OA", "MDD_noUKBB") & annotation == "notch3__enhancers"][, grp := "NOTCH3 ctrl (NS)"]
))
ct_sub[, `:=`(
  ann_c  = factor(unname(ann6_lab[annotation]), levels = c("NeuN+", "OLIG2+", "RFX4+", "PU.1+", "NOTCH3+")),
  hit_lb = paste0(safe_diag_short(trait), " (", unname(ann6_lab[annotation]), ")"),
  z_val  = tau / se,
  z_lo   = lo / se,
  z_hi   = hi / se
)]
setorder(ct_sub, z_val)
ct_sub[, hit_f := factor(hit_lb, levels = hit_lb)]
ann6_cols <- c("NeuN+" = "#B2182B", "OLIG2+" = "#D55E00", "RFX4+" = "#009E73",
               "PU.1+" = "#0072B2", "NOTCH3+" = "#64748B")

p_D <- ggplot(ct_sub, aes(x = z_val, y = hit_f, colour = ann_c)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.40) +
  geom_linerange(aes(xmin = z_lo, xmax = z_hi), linewidth = 0.65) +
  geom_point(aes(fill = ifelse(BH84 < 0.05, unname(ann6_cols[as.character(ann_c)]), "white")),
             shape = 21, size = 2.25, stroke = 0.72) +
  geom_text(data = ct_sub[trait %in% c("KNEE_OA", "MDD_noUKBB") & annotation == "rfx4__enhancers"],
            aes(x = z_hi + 0.25, label = sprintf("q=%.3f", BH84)),
            hjust = 0, family = FONT_FAMILY, size = TXT, fontface = "bold", colour = "#006B4E") +
  scale_colour_manual(values = ann6_cols, name = NULL) +
  scale_fill_identity() +
  scale_x_continuous(limits = c(-3.5, 11.2), breaks = c(-2, 0, 4, 8)) +
  labs(x = "Conditional tau / SE (95% CI; filled: BH84 q<0.05)", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 2, 1, 1, "mm")) +
  guides(colour = guide_legend(nrow = 2, override.aes = list(fill = unname(ann6_cols))))
g_D <- add_panel_tag(p_D, "D")

# PANEL E: Lai et al. (2025) Licensed Author Code -> 88 Cartilage scDRS
lai_src_code <- file.path(DIR_LAI, "author_source/src/plot-figure/analysis_TM_FACS_plot.R")
lai_pub_tsv  <- file.path(DIR_LAI, "original_scdrs_input_3510.tsv")
lai_int_dir  <- file.path(DIR_INT, "Lai_2025_reproduction")
dir.create(lai_int_dir, recursive = TRUE, showWarnings = FALSE)

all_lines <- readLines(lai_src_code, encoding = "UTF-8", warn = FALSE)
raw_block <- all_lines[255:271]

# Live upstream reproduction on Lai 2025 public 3,510-value table (saved in INTERNAL/)
pub_df <- fread(lai_pub_tsv)
stopifnot(nrow(pub_df) == 3510L)
e_pub <- new.env()
eval_pub <- function(first, last) eval(parse(text = all_lines[first:last], keep.source = TRUE), envir = e_pub)
eval_pub(28, 36)
map_pub <- e_pub$trait_meta
wide_pub <- as_tibble(pub_df) %>%
  mutate(trait = map_pub$trait_names[match(trait, map_pub$official_names)]) %>%
  select(cell_type, trait, p_value) %>%
  pivot_wider(names_from = trait, values_from = p_value) %>%
  mutate(cell_type = factor(cell_type, levels = sort(cell_type))) %>%
  arrange(cell_type)
e_pub$facs_scdrs_res <- wide_pub
e_pub$facs_res <- tibble(cell_type = wide_pub$cell_type)
eval_pub(73, 86)
e_pub$facs_fdr_mat <- matrix(NA_real_, nrow = nrow(map_pub), ncol = nrow(wide_pub),
                             dimnames = list(map_pub$official_names, as.character(wide_pub$cell_type)))
eval_pub(179, 180)
eval_pub(245, 253)
ragg::agg_png(file.path(lai_int_dir, "Lai_2025_SuppFig11_reproduced_3510.png"),
              width = 240, height = 115, units = "mm", res = 300, background = "white")
ht_pub <- eval_pub(255, 271)
draw(ht_pub, padding = unit(c(4, 4, 4, 4), "mm"))
invisible(dev.off())

# Adapt Lai 2025 heatmap block to 88 cartilage scDRS associations
exp_tr   <- c("MSKai", "MSKbm", "MSKdg", "F2", "F3", "F4", "F5", "PAIN")
disp_tr  <- c("Autoimm.", "Bone", "Degen.", "SCZ/BIP", "Neurodev.", "Internal.", "Subst.", "Mixed")
cart11   <- c("preFC", "FC", "HTC", "EC", "HomC", "RegC", "RepC", "ProC", "preHTC", "InfC", "preInfC")
qtab <- matrix(NA_real_, length(exp_tr), length(cart11), dimnames = list(disp_tr, cart11))
ix   <- cbind(match(sc88$trait, exp_tr), match(sc88$group, cart11))
qtab[ix] <- sc88$assoc_mcp_BH88

adapted_block <- raw_block
sub1 <- function(old, new) {
  stopifnot(sum(grepl(old, adapted_block, fixed = TRUE)) == 1L)
  adapted_block <<- sub(old, new, adapted_block, fixed = TRUE)
}
sub1('name = "-log10(FDR)"', 'name = "-log10(q)"')
sub1('col = col_fun,', 'col = col_fun, na_col = "#F3F4F6", heatmap_legend_param = list(title_gp = gpar(fontsize=7.5, fontface="bold"), labels_gp = gpar(fontsize=7.5), at = c(0, -log10(0.05), 2, 3), labels = c("0", "1.3", "2", "3"), direction = "horizontal", legend_width = unit(22, "mm")),')
sub1('levels = c("neuropsy", "immune", "others")', 'levels = c("MSK", "Psych", "Pain")')
sub1('row_names_side = "left",', 'row_names_side = "left", row_gap = unit(1.5, "mm"), row_title_rot = 0, row_title_gp = gpar(fontsize=7.5, fontface="bold"),')
sub1('column_title_rot = 30,', 'column_title_rot = 0,')
adapted_block <- gsub("fontsize\\s*=\\s*[0-9.]+", "fontsize = 7.5", adapted_block)
sub1('if (facs_scdrs_mat[i, j] < 1e-2) {', 'if (is.na(facs_scdrs_mat[i, j])) return(invisible(NULL))\n          if (facs_scdrs_mat[i, j] < 1e-2) {')
writeLines(raw_block,     file.path(lai_int_dir, "author_heatmap_block.R"))
writeLines(adapted_block, file.path(lai_int_dir, "adapted_heatmap_block.R"))

e_proj <- new.env()
e_proj$facs_scdrs_mat <- qtab
e_proj$facs_ct_meta   <- tibble(cell_type = cart11, tissue_new = "Cartilage scDRS (upper-tail)", ontology_new = cart11)
e_proj$trait_meta     <- tibble(official_names = disp_tr, trait_type = c(rep("MSK", 3), rep("Psych", 4), "Pain"))
e_proj$col_fun        <- colorRamp2(c(0, -log10(0.05), 2, 3), c("#EFF2F4", "#91AEC2", "#356C8A", "#15364C"))
e_proj$gpar           <- function(...) grid::gpar(fontfamily = FONT_FAMILY, ...)

ht_e <- eval(parse(text = adapted_block), envir = e_proj)
g_E <- add_panel_tag(
  grid::grid.grabExpr(draw(ht_e, heatmap_legend_side = "bottom", padding = unit(c(1, 1, 1, 2), "mm")), wrap.grobs = TRUE),
  "E"
)

# PANEL F: Cartilage scDRS Within-State Heterogeneity Bubble-Dot Profile
# Shows all 88 heterogeneity Z values, 19 BH88 hits (filled), sized by FDR<0.1 cells
hf_dt <- copy(sc88)
hf_dt[, `:=`(
  ct_f   = factor(group, levels = rev(cart11)),
  tr_lbl = factor(unname(tr8_lbl[trait]), levels = unname(tr8_lbl[tr8_ord])),
  sig_h  = hetero_mcp_BH88 < 0.05
)]
hf_rng <- hf_dt[, .(xmin = min(hetero_mcz), xmax = max(hetero_mcz)), by = ct_f]

p_F <- ggplot(hf_dt, aes(x = hetero_mcz, y = ct_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#64748B", linewidth = 0.38) +
  geom_segment(data = hf_rng, aes(x = xmin, xend = xmax, yend = ct_f), colour = "#E2E8F0", linewidth = 1.4) +
  geom_point(data = hf_dt[sig_h == FALSE], aes(colour = tr_lbl), fill = "white",
             shape = 21, size = 1.45, stroke = 0.45, alpha = 0.72) +
  geom_point(data = hf_dt[sig_h == TRUE], aes(fill = tr_lbl, size = pmax(n_fdr_0.1, 1)),
             shape = 21, colour = "#111111", stroke = 0.55) +
  scale_colour_manual(values = tr8_cols, guide = "none") +
  scale_fill_manual(values = tr8_cols, name = NULL) +
  scale_size_continuous(range = c(2.0, 4.4), breaks = c(1, 12, 30), name = "FDR<0.1") +
  scale_x_continuous(limits = c(-2.2, 6.6), breaks = c(-2, 0, 2, 4, 6)) +
  labs(x = "Cartilage scDRS heterogeneity Z (filled: 19/88 BH88)", y = NULL) +
  theme_clean_pub(base_size = 7.4, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.2),
        legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.5, "mm"),
        legend.margin = margin(-2, 0, 0, 0), legend.text = element_text(size = 6.8),
        plot.margin = margin(2, 2, 1, 1, "mm")) +
  guides(fill = guide_legend(nrow = 2, override.aes = list(size = 2.0)),
         size = guide_legend(nrow = 1))
g_F <- add_panel_tag(p_F, "F")

# PANEL G: Mirrored Cartilage State Profile (<- Heterogeneity | Association ->)
sc_s <- sc88[, .(
  max_assoc = max(-log10(pmax(assoc_mcp, 1e-4))),
  max_het   = max(-log10(pmax(hetero_mcp, 1e-4))),
  n_aq      = sum(assoc_mcp_BH88 < 0.05),
  n_hq      = sum(hetero_mcp_BH88 < 0.05)
), by = group]
setorder(sc_s, max_assoc, max_het)
sc_s[, grp_f := factor(group, levels = group)]

mir_g <- rbindlist(list(
  sc_s[, .(grp_f, arm = "Het.",   val = -max_het,   nh = n_hq)],
  sc_s[, .(grp_f, arm = "Assoc.", val =  max_assoc, nh = n_aq)]
))
p_G <- ggplot(mir_g, aes(y = grp_f, x = val, colour = arm)) +
  geom_vline(xintercept = 0, colour = "#222222", linewidth = 0.45) +
  geom_vline(xintercept = c(-log10(0.05), log10(0.05)), linetype = "dashed", colour = "#888888", linewidth = 0.35) +
  geom_segment(aes(x = 0, xend = val, yend = grp_f), linewidth = 0.85) +
  geom_point(aes(fill = ifelse(nh > 0, arm, "white")), shape = 21, size = 2.2, stroke = 0.72) +
  scale_colour_manual(values = c("Het." = "#7A5195", "Assoc." = "#15364C"), name = NULL) +
  scale_fill_manual(values = c("Het." = "#7A5195", "Assoc." = "#15364C", white = "white"), guide = "none") +
  scale_x_continuous(limits = c(-3.8, 3.8), breaks = c(-3, 0, 3), labels = c("3", "0", "3")) +
  labs(x = "<- Het. | Assoc. (-log10 P) ->", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 1, 1, 2, "mm"))
g_G <- add_panel_tag(p_G, "G")

# PANEL H: Competitive Reactome Pathway Enrichment (17/13,768 BH Hits + Null Controls)
rx_hit <- rx[BH < 0.05]
# Build full 8-trait summary showing 0-hit negative controls explicitly + top hits
rx_cnt <- rx[, .(n_hit = sum(BH < 0.05), max_nlp = max(-log10(pmax(P, 1e-10)))), by = trait]
rx_cnt[, tr_f := factor(trait, levels = rev(tr8_ord), labels = unname(tr8_lbl[rev(tr8_ord)]))]
rx_cnt[, bar_col := fcase(trait == "MSKai", "#0072B2", trait == "MSKbm", "#D55E00",
                          trait == "F2", "#3C5488", trait == "PAIN", "#009E73", default = "#94A3B8")]

p_H1 <- ggplot(rx_cnt, aes(x = n_hit, y = tr_f, fill = bar_col)) +
  geom_col(width = 0.58, colour = "#222222", linewidth = 0.25) +
  geom_text(aes(x = n_hit + 0.3, label = sprintf("%d", n_hit)), hjust = 0, family = FONT_FAMILY,
            size = TXT, fontface = "bold", colour = "#1A1A1A") +
  scale_fill_identity() +
  scale_x_continuous(limits = c(0, 9.2), breaks = c(0, 3, 6)) +
  labs(x = "Reactome BH hits", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.5), plot.margin = margin(2, 1, 1, 1, "mm"))

rx_hit[, `:=`(tr_lbl = unname(tr8_lbl[trait]), nlp = -log10(P))]
rx_nm  <- unique(rd_r1("REACTOME_NAMED_ALL13768.tsv")[, .(VARIABLE, NAME)])
rx_hit <- merge(rx_hit, rx_nm, by = "VARIABLE", all.x = TRUE)
short_rx <- c(
  "R-HSA-9942503" = "Th1 cell differentiation",
  "R-HSA-418885"  = "DCC attractive signaling",
  "R-HSA-195721"  = "Signaling by WNT",
  "R-HSA-112316"  = "Neuronal system",
  "R-HSA-449147"  = "Interleukin signaling",
  "R-HSA-9006925" = "Second-messenger signaling",
  "R-HSA-1059683" = "Interleukin-6 signaling",
  "R-HSA-5663202" = "GF receptor transduction",
  "R-HSA-9020958" = "Interleukin-21 signaling",
  "R-HSA-389359"  = "CD28-Vav1 signaling"
)
rx_hit[, disp_nm := ifelse(VARIABLE %in% names(short_rx), unname(short_rx[VARIABLE]), substr(NAME, 1, 26))]
setorder(rx_hit, nlp)
rx_hit[, id_f := factor(paste0(disp_nm, " (", tr_lbl, ")"), levels = paste0(disp_nm, " (", tr_lbl, ")"))]
rx_top <- tail(rx_hit, 10)

p_H2 <- ggplot(rx_top, aes(x = nlp, y = id_f, size = NGENES, fill = tr_lbl)) +
  geom_segment(aes(x = 0, xend = nlp, yend = id_f), colour = "#CBD5E1", linewidth = 0.55) +
  geom_point(shape = 21, colour = "#111111", stroke = 0.35) +
  scale_fill_manual(values = c("Autoimm." = "#0072B2", "Bone" = "#D55E00", "SCZ/BIP" = "#3C5488", "Mixed" = "#009E73"), name = NULL) +
  scale_size_continuous(range = c(1.5, 3.6), guide = "none") +
  scale_x_continuous(limits = c(0, 7.6), breaks = c(0, 3, 6)) +
  labs(x = "Top 10 hits (-log10 P)", y = NULL) +
  theme_clean_pub(base_size = 7.5, grid = "x") +
  theme(axis.text.y = element_text(size = 7.5),
        legend.position = "bottom", plot.margin = margin(2, 2, 1, 1, "mm")) +
  guides(fill = guide_legend(nrow = 2, override.aes = list(size = 2.1)))

g_H <- add_panel_tag((p_H1 + p_H2 + plot_layout(widths = c(0.62, 1.18))), "H")

# Compose Asymmetric 8-Panel Nature Figure 6 (180 x 248 mm)
row1 <- plot_grid(g_A, g_B, ncol = 2, rel_widths = c(0.94, 1.06))
row2 <- plot_grid(g_C, g_D, ncol = 2, rel_widths = c(1.04, 0.96))
row3 <- plot_grid(g_E, g_F, ncol = 2, rel_widths = c(0.95, 1.05))
row4 <- plot_grid(g_G, g_H, ncol = 2, rel_widths = c(0.76, 1.24))
fig6 <- plot_grid(row1, row2, row3, row4, nrow = 4, rel_heights = c(1.00, 1.02, 0.84, 0.78))

save_pub_figure(fig6, "Figure_6", out_dir = OUT_MAIN, width_mm = 180, height_mm = 248, dpi = 600)
