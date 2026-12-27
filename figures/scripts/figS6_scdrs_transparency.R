# Supplementary Figure S6: Cartilage scDRS Cell-Level Heterogeneity, 
# Upstream Author-Code Provenance, and Complete analysis coverage
# Panels A-D | 180 x 236 mm | Arial >= 7.5 pt | PDF + SVG + 600 dpi PNG
root_dir <- Sys.getenv("R1_FIG_ROOT",
  unset = ".")
source(file.path(root_dir, "scripts", "00_shared_theme.R"))

scdrs   <- rd_r1("SCDRS_CELL_ASSOCIATION_ALL88.tsv")
astat   <- rd_r1("Analysis_status.tsv")
lai_in  <- fread(file.path(DIR_LAI, "original_scdrs_input_3510.tsv"))

t_ord8 <- c("MSKdg","F4","PAIN","F2","F5","F3","MSKbm","MSKai")
t_lab8 <- c("MSKdg"="Degen.","F4"="Internal.","PAIN"="Mixed","F2"="SCZ/BIP",
            "F5"="Subst.","F3"="Neurodev.","MSKbm"="Bone","MSKai"="Autoimm.")

# PANEL A: Cartilage scDRS assoc_mcz vs hetero_mcz across all 88 tests
dfA <- copy(scdrs)
dfA[, bh_cat := fifelse(assoc_mcp_BH88 < 0.05 & hetero_mcp_BH88 < 0.05, "Both BH88",
                 fifelse(assoc_mcp_BH88 < 0.05, "Assoc. BH88 only",
                 fifelse(hetero_mcp_BH88 < 0.05, "Het. BH88 only", "Neither")))]
dfA[, bh_cat := factor(bh_cat, levels = c("Both BH88", "Assoc. BH88 only", "Het. BH88 only", "Neither"))]
dfA[, lbl := paste0(t_lab8[trait], "-", group)]

pA <- ggplot(dfA, aes(x = assoc_mcz, y = hetero_mcz)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#9CA3AF", linewidth = 0.35) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#9CA3AF", linewidth = 0.35) +
  geom_point(aes(fill = bh_cat, size = n_fdr_0.1 + 1), shape = 21, colour = "#1F2937", stroke = 0.35, alpha = 0.90) +
  ggrepel::geom_text_repel(
    data = dfA[assoc_mcp_BH88 < 0.05 | (hetero_mcp_BH88 < 0.05 & hetero_mcz > 4.2)],
    aes(label = lbl), size = 2.55, family = "Arial", fontface = "bold", colour = "#111111",
    box.padding = 0.30, max.overlaps = 20, min.segment.length = 0, segment.size = 0.28
  ) +
  scale_fill_manual(values = c(
    "Both BH88"        = "#B2182B",
    "Assoc. BH88 only" = "#0072B2",
    "Het. BH88 only"   = "#E69F00",
    "Neither"          = "#CBD5E1"
  ), name = "BH88 status") +
  scale_size_continuous(range = c(1.6, 4.4), breaks = c(1, 10, 30), name = "FDR<0.1 cells") +
  labs(x = "scDRS group association Z (upper-tail MCZ)", y = "scDRS within-state heterogeneity Z") +
  theme_clean_pub(base_size = 7.6) +
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.margin = margin(-2, 0, 0, 0),
        legend.key.height = unit(2.8, "mm"),
        legend.text = element_text(size = 7.0),
        legend.title = element_text(size = 7.1, face = "bold")) +
  guides(fill = guide_legend(nrow = 2, override.aes = list(size = 2.6)),
         size = guide_legend(nrow = 1))

# PANEL B: Cartilage 11-state atlas composition (n_cell) + per-trait FDR<0.1 cells
ct_meta <- unique(scdrs[, .(cell_type = group, n_cell)])
setorder(ct_meta, n_cell)
ct_ord <- ct_meta$cell_type

ct_meta[, ct_f := factor(cell_type, levels = ct_ord)]

pB1 <- ggplot(ct_meta, aes(x = n_cell, y = ct_f)) +
  geom_col(fill = "#93C5FD", colour = "#1E40AF", linewidth = 0.32, width = 0.65) +
  geom_text(aes(label = scales::comma(n_cell)), hjust = -0.12, size = 2.5, family = "Arial", colour = "#1F2937") +
  scale_x_continuous(limits = c(0, max(ct_meta$n_cell) * 1.65), breaks = c(0, 15000, 30000), labels = c("0", "15k", "30k")) +
  labs(x = "Atlas cells (n)", y = NULL) +
  theme_clean_pub(base_size = 7.6) +
  theme(axis.text.y = element_text(size = 7.4, face = "bold"))

dfB2 <- copy(scdrs)
dfB2[, ct_f := factor(group, levels = ct_ord)]
dfB2[, tr_f := factor(t_lab8[trait], levels = unname(t_lab8[t_ord8]))]

pB2 <- ggplot(dfB2, aes(x = tr_f, y = ct_f, fill = n_fdr_0.1)) +
  geom_tile(colour = "#FFFFFF", linewidth = 0.5) +
  geom_text(aes(label = ifelse(n_fdr_0.1 > 0, as.character(n_fdr_0.1), ""),
                colour = ifelse(n_fdr_0.1 >= 10, "#FFFFFF", "#111111")),
            size = 2.55, family = "Arial", fontface = "bold") +
  scale_fill_gradientn(colours = c("#F8FAFC", "#FDE68A", "#F59E0B", "#B45309"),
                       name = "FDR<0.1 cells",
                       guide = guide_colorbar(title.position = "top", title.hjust = 0.5, barwidth = unit(28, "mm"), barheight = unit(2.5, "mm"))) +
  scale_colour_identity() +
  labs(x = "Cells with single-cell FDR < 0.10", y = NULL) +
  theme_clean_pub(base_size = 7.6) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_text(angle = 35, hjust = 1, size = 7.2),
        legend.position = "bottom", legend.margin = margin(-2, 0, 0, 0),
        panel.border = element_blank(), axis.line = element_blank(), axis.ticks = element_blank())

pB <- cowplot::plot_grid(pB1, pB2, nrow = 1, rel_widths = c(0.85, 1.15), align = "h", axis = "tb")

# PANEL C: Author-Code Provenance verification (Lai 2025 vs study data)
# Inspect Lai 2025 original input published FDR distribution vs project 88-test BH88
lai_q   <- lai_in$q_published[is.finite(lai_in$q_published)]
lai_num <- -log10(pmax(lai_q, 1e-12))
proj_num <- -log10(pmax(scdrs$assoc_mcp_BH88, 1e-12))

dfC <- rbindlist(list(
  data.table(source = sprintf("Lai 2025 upstream\n(n = %s tests)", scales::comma(length(lai_q))),
             val = pmin(lai_num, 6), sig = lai_q < 0.05),
  data.table(source = sprintf("Project R1 cartilage\n(n = %d tests)", length(proj_num)),
             val = pmin(proj_num, 6), sig = scdrs$assoc_mcp_BH88 < 0.05)
))
dfC[, source := factor(source, levels = unique(source))]

sumC <- dfC[, .(
  n_total = .N,
  n_sig = sum(sig),
  pct_sig = 100 * mean(sig),
  max_val = max(val)
), by = source]

pC <- ggplot(dfC, aes(x = val, fill = source)) +
  geom_histogram(bins = 28, colour = "#FFFFFF", linewidth = 0.25, alpha = 0.88) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "#B2182B", linewidth = 0.45) +
  geom_text(data = sumC,
            aes(x = 3.2, y = Inf, label = sprintf("q<0.05: %d / %s (%.1f%%)", n_sig, scales::comma(n_total), pct_sig)),
            vjust = 1.6, hjust = 0.5, size = 2.6, family = "Arial", fontface = "bold", colour = "#1F2937") +
  facet_wrap(~ source, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("#4E79A7", "#009E73"), guide = "none") +
  scale_x_continuous(limits = c(0, 6.2), breaks = seq(0, 6, 1)) +
  labs(x = "-log10(FDR) capped at 6 (Level-A code check)", y = "Cell-trait tests") +
  theme_clean_pub(base_size = 7.6) +
  theme(strip.text = element_text(face = "bold", size = 7.4))

# PANEL D: Complete R1 Analysis-Status & Unestimated-Family Accounting
dfD <- copy(astat)
dfD[, not_est := pmax(0L, planned - estimated)]
dfD[, sig_n := ifelse(is.na(pass_adjustment), 0L, as.integer(pass_adjustment))]
dfD[, ns_n  := pmax(0L, estimated - sig_n)]

# Distinguish technical unestimated families clearly
dfD[, family_lab := factor(family, levels = rev(family))]
dfD[, pct_sig := 100 * sig_n / planned]
dfD[, pct_ns  := 100 * ns_n  / planned]
dfD[, pct_un  := 100 * not_est / planned]

d_long <- melt(dfD, id.vars = c("family_lab", "planned", "estimated", "sig_n", "other"),
               measure.vars = c("pct_sig", "pct_ns", "pct_un"),
               variable.name = "cat", value.name = "pct")
d_long[, cat := factor(c(
  "pct_sig" = "Adj. sig.",
  "pct_ns"  = "Est. NS / diag.",
  "pct_un"  = "Not est. / filtered"
)[as.character(cat)], levels = c("Not est. / filtered", "Est. NS / diag.", "Adj. sig."))]

fmt_k <- function(v) ifelse(v >= 10000, sprintf("%.1fk", v / 1000), scales::comma(v))
dfD[, right_lbl := ifelse(estimated == 0,
                          sprintf("0/%s", fmt_k(planned)),
                   ifelse(is.na(pass_adjustment),
                          sprintf("%s/%s (fail)", fmt_k(estimated), fmt_k(planned)),
                          sprintf("%s/%s (%s)", fmt_k(estimated), fmt_k(planned), fmt_k(sig_n))))]

pD <- ggplot(d_long, aes(x = pct, y = family_lab, fill = cat)) +
  geom_col(width = 0.68, colour = "#FFFFFF", linewidth = 0.30) +
  geom_text(data = dfD, aes(x = 103, y = family_lab, label = right_lbl),
            inherit.aes = FALSE, hjust = 0, size = 2.50, family = "Arial", colour = "#1F2937") +
  scale_fill_manual(values = c(
    "Adj. sig."           = "#B2182B",
    "Est. NS / diag."     = "#60A5FA",
    "Not est. / filtered" = "#D1D5DB"
  ), name = NULL) +
  scale_x_continuous(limits = c(0, 158), breaks = c(0, 25, 50, 75, 100),
                     labels = function(x) ifelse(x <= 100, paste0(x, "%"), "")) +
  labs(x = "Share of planned tests (% | est./plan (adj.))", y = NULL) +
  theme_clean_pub(base_size = 7.6) +
  theme(legend.position = "top",
        legend.margin = margin(0, 0, -3, 0),
        legend.text = element_text(size = 7.0),
        axis.text.y = element_text(size = 7.3)) +
  guides(fill = guide_legend(reverse = TRUE))

# Assemble Supplementary Figure S6 (180 x 236 mm)
top_row <- cowplot::plot_grid(
  pA, pB, nrow = 1, rel_widths = c(1.02, 1.08),
  labels = c("A", "B"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)
bot_row <- cowplot::plot_grid(
  pC, pD, nrow = 1, rel_widths = c(0.76, 1.34),
  labels = c("C", "D"), label_size = 11, label_fontfamily = "Arial", label_fontface = "bold"
)

figS6 <- cowplot::plot_grid(top_row, bot_row, ncol = 1, rel_heights = c(1.05, 1.05))

save_pub_figure(figS6, "Figure_S6", out_dir = OUT_SUPP, width_mm = 180, height_mm = 236)
