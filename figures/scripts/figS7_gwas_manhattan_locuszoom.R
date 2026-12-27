# Supplementary Figure S7 | Multi-Dimension Stacked Gene-Based GWAS Manhattan Plots
# (MSKdg, MSKbm, MSKai, Mixed Pain), Regional LocusZoom-Style Tracks (LOC 1764 SOX5 &
# LOC 2132 ZNF423), and Genome-Wide Shared Gene Architecture
# Sources: GENE_TRAIT_ALL.tsv.gz (bit-exact R1 native working_N/*.genes.out),
#          GENE_REFERENCE_COORDINATES.tsv, Local_alignment.tsv

source(file.path(Sys.getenv("R1_FIG_ROOT", "."),
                 "scripts", "00_shared_theme.R"))

gt  <- rd_r1("GENE_TRAIT_ALL.tsv.gz")
grf <- rd_r1("GENE_REFERENCE_COORDINATES.tsv")

chr_len <- c(
  249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
  159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
  115169878, 107349540, 102531392,  90354753,  81195210,  78077248,
   59128983,  63025520,  48129895,  51304566
)
chr_off <- c(0, cumsum(as.numeric(chr_len))[-22]); names(chr_off) <- as.character(1:22)
chr_bg  <- data.table(chr = 1:22, xmin = chr_off / 1e6, xmax = (chr_off + chr_len) / 1e6)
chr_bg[, `:=`(xmid = (xmin + xmax) / 2, odd = chr %% 2 == 1)]
chr_lab_idx <- c(1:14, 16, 18, 20, 22)

# PANEL A: 4-Track Stacked Gene-Based GWAS Manhattan (Gong 2026 Nat Commun Style)
# MSKdg (Degenerative) | MSKbm (Bone mass) | MSKai (Autoimmune) | Mixed pain
tr4 <- c("MSKdg", "MSKbm", "MSKai", "PAIN")
tr4_lab <- c(MSKdg = "MSKdg", MSKbm = "MSKbm", MSKai = "MSKai", PAIN = "Mixed pain")
g4 <- gt[trait %in% tr4 & CHR %in% 1:22]
g4[, `:=`(
  cum_mb = (chr_off[as.character(CHR)] + (START + STOP) / 2) / 1e6,
  nlp    = pmin(-log10(pmax(P, 1e-45)), 40),
  tr_f   = factor(trait, levels = tr4, labels = unname(tr4_lab[tr4])),
  col_g  = paste0(trait, "_", ifelse(CHR %% 2 == 1, "odd", "even"))
)]
top4 <- g4[, .SD[order(P)][1:5], by = trait]

p_A <- ggplot(g4, aes(x = cum_mb, y = nlp, colour = col_g)) +
  geom_hline(yintercept = -log10(2.8e-6), linetype = "dashed", colour = "#B2182B", linewidth = 0.30) +
  geom_point(size = 0.40, alpha = 0.72, stroke = 0) +
  geom_point(data = top4, shape = 23, fill = "#111111", colour = "#111111", size = 1.25) +
  geom_text_repel(data = top4, aes(label = SYMBOL), family = FONT_FAMILY, size = 6.6 / .pt,
                  fontface = "bold.italic", colour = "#111111", box.padding = 0.14,
                  min.segment.length = 0.04, segment.size = 0.22, max.overlaps = 10, seed = 7) +
  facet_wrap(~ tr_f, ncol = 1, scales = "free_y", strip.position = "right") +
  scale_colour_manual(values = c(
    MSKdg_odd = "#C84B31", MSKdg_even = "#E69F87",
    MSKbm_odd = "#0072B2", MSKbm_even = "#7DB8DA",
    MSKai_odd = "#009E73", MSKai_even = "#7CCBA2",
    PAIN_odd  = "#7A5195", PAIN_even  = "#B89CC9"
  ), guide = "none") +
  scale_x_continuous(breaks = chr_bg[chr %in% chr_lab_idx]$xmid, labels = chr_lab_idx, expand = c(0.004, 0.004)) +
  labs(x = "Chromosome (GRCh37; MAGMA gene-based GWAS across 17,762-18,420 genes)", y = "-log10(P) capped at 40") +
  theme_clean_pub(base_size = 7.4, grid = "y") +
  theme(strip.text.y = element_text(size = 7.1, face = "bold", angle = 270),
        panel.spacing = unit(1.0, "mm"), plot.margin = margin(2, 2, 1, 2, "mm"))
g_A <- add_panel_tag(p_A, "A")

# Regional LocusZoom-Style Helper for LOC 1764 (SOX5) & LOC 2132 (ZNF423)
build_reg_s7 <- function(chr_num, win_start, win_stop, lava_start, lava_stop, title_tag, hi_genes, ymax_cap) {
  sub_g <- gt[trait %in% c("MSKdg", "F4", "PAIN") & CHR == chr_num & STOP >= win_start & START <= win_stop]
  sub_g[, `:=`(
    mid_mb = (START + STOP) / 2e6,
    s_mb   = pmax(START, win_start) / 1e6,
    e_mb   = pmin(STOP,  win_stop)  / 1e6,
    nlp    = pmin(-log10(pmax(P, 1e-25)), ymax_cap),
    tr_f   = factor(trait, levels = c("MSKdg", "F4", "PAIN"), labels = c("MSKdg", "Internal.", "Mixed")),
    is_hi  = SYMBOL %in% hi_genes
  )]
  sub_g[, tier_c := factor(fcase(is_hi & P < 1e-5, "Lead", P < 2.8e-6, "Bonf.", P < 1e-3, "Sugg.", default = "Bg"),
                           levels = c("Lead", "Bonf.", "Sugg.", "Bg"))]
  p_tr <- ggplot(sub_g, aes(x = mid_mb, y = nlp)) +
    annotate("rect", xmin = lava_start / 1e6, xmax = lava_stop / 1e6, ymin = -Inf, ymax = Inf,
             fill = "#FEF9C3", alpha = 0.60) +
    geom_hline(yintercept = -log10(2.8e-6), linetype = "dashed", colour = "#B2182B", linewidth = 0.30) +
    geom_segment(aes(x = s_mb, xend = e_mb, y = nlp, yend = nlp, colour = tier_c), linewidth = 0.90) +
    geom_point(aes(fill = tier_c, shape = is_hi, size = is_hi), colour = "#111111", stroke = 0.30) +
    geom_text_repel(data = sub_g[is_hi == TRUE & nlp >= 4.5], aes(label = SYMBOL),
                    family = FONT_FAMILY, size = 6.9 / .pt, fontface = "bold.italic", colour = "#111111",
                    nudge_y = ymax_cap * 0.10, box.padding = 0.14, segment.size = 0.22, seed = 4) +
    facet_wrap(~ tr_f, ncol = 1, strip.position = "right") +
    scale_fill_manual(values = c(Lead = "#B91C1C", "Bonf." = "#F59E0B", "Sugg." = "#38BDF8", Bg = "#94A3B8"), guide = "none") +
    scale_colour_manual(values = c(Lead = "#B91C1C", "Bonf." = "#F59E0B", "Sugg." = "#38BDF8", Bg = "#CBD5E1"), guide = "none") +
    scale_shape_manual(values = c("TRUE" = 23, "FALSE" = 21), guide = "none") +
    scale_size_manual(values = c("TRUE" = 2.0, "FALSE" = 1.25), guide = "none") +
    scale_x_continuous(limits = c(win_start / 1e6, win_stop / 1e6), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0, ymax_cap * 1.15), breaks = scales::pretty_breaks(n = 3)) +
    labs(x = NULL, y = "-log10(P)") +
    theme_clean_pub(base_size = 7.4, grid = "y") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          strip.text.y = element_text(size = 6.9, face = "bold", angle = 270),
          panel.spacing = unit(0.8, "mm"), plot.margin = margin(2, 1.5, 0, 1.5, "mm"))

  g_win <- grf[CHR37 == chr_num & GENE_BODY_STOP_1BASED >= win_start & GENE_BODY_START_1BASED <= win_stop &
                 !grepl("^LOC[0-9]|^LINC|^MIR|^SNOR|^C[0-9]+orf", NCBI37_SYMBOL)]
  g_win <- unique(g_win, by = "NCBI37_SYMBOL")
  g_win[, `:=`(s_mb = pmax(GENE_BODY_START_1BASED, win_start) / 1e6,
               e_mb = pmin(GENE_BODY_STOP_1BASED,  win_stop)  / 1e6,
               is_hi = NCBI37_SYMBOL %in% hi_genes)]
  setorder(g_win, -is_hi, s_mb); g_win <- head(g_win, 9); setorder(g_win, s_mb)
  span_mb <- (win_stop - win_start) / 1e6
  lanes <- rep(-Inf, 3); g_win[, lane := 1L]
  for (i in seq_len(nrow(g_win))) {
    placed <- FALSE
    for (ln in 1:3) {
      if (g_win$s_mb[i] >= lanes[ln]) { g_win$lane[i] <- ln; lanes[ln] <- g_win$e_mb[i] + span_mb * 0.25; placed <- TRUE; break }
    }
    if (!placed) { ln <- which.min(lanes); g_win$lane[i] <- ln; lanes[ln] <- g_win$e_mb[i] + span_mb * 0.22 }
  }
  g_win[, lbl_x := pmin(pmax((s_mb + e_mb) / 2, win_start / 1e6 + span_mb * 0.09), win_stop / 1e6 - span_mb * 0.09)]
  p_gene <- ggplot(g_win) +
    annotate("rect", xmin = lava_start / 1e6, xmax = lava_stop / 1e6, ymin = 0.3, ymax = 3.7, fill = "#FEF9C3", alpha = 0.50) +
    geom_segment(aes(x = s_mb, xend = e_mb, y = lane, yend = lane, colour = is_hi), linewidth = ifelse(g_win$is_hi, 2.0, 1.0)) +
    geom_text(aes(x = lbl_x, y = lane + 0.38,
                  label = paste0(NCBI37_SYMBOL, ifelse(STRAND == "+", " >", " <")),
                  fontface = ifelse(is_hi, "bold.italic", "italic"), colour = is_hi),
              family = FONT_FAMILY, size = 6.5 / .pt) +
    scale_colour_manual(values = c("TRUE" = "#B91C1C", "FALSE" = "#334155"), guide = "none") +
    scale_x_continuous(limits = c(win_start / 1e6, win_stop / 1e6), expand = c(0.01, 0.01), breaks = scales::pretty_breaks(n = 4)) +
    scale_y_continuous(limits = c(0.3, 3.85)) +
    labs(x = sprintf("chr%d position (Mb; %s)", chr_num, title_tag), y = "Genes") +
    theme_clean_pub(base_size = 7.4) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          plot.margin = margin(0, 1.5, 1.5, 1.5, "mm"))

  p_tr / p_gene + plot_layout(heights = c(2.4, 0.95))
}

# PANEL B: LOC 1764 (chr12: SOX5 — sole 4/4 clinical convergent LAVA block)
g_B <- add_panel_tag(
  build_reg_s7(12, 22.8e6, 25.8e6, 23923799, 25058714, "LOC 1764: sole 4/4 Dx block", c("SOX5", "BCAT1"), 19),
  "B"
)

# PANEL C: LOC 2132 (chr16: ZNF423 — 3/4 clinical convergent LAVA block)
g_C <- add_panel_tag(
  build_reg_s7(16, 48.5e6, 51.0e6, 49010762, 50467033, "LOC 2132: 3/4 Dx block", c("ZNF423", "CBLN1", "BRD7"), 13),
  "C"
)

# PANEL D: Genome-Wide Gene-Level Z Concordance (MSKdg vs F4, colored by Mixed pain)
w_z <- dcast(gt[trait %in% c("MSKdg", "F4", "PAIN")], GENE + SYMBOL ~ trait, value.var = c("ZSTAT", "P"))
w_z <- w_z[is.finite(ZSTAT_MSKdg) & is.finite(ZSTAT_F4)]
w_z[, `:=`(
  both_bonf = P_MSKdg < 0.05 / 17762 & P_F4 < 0.05 / 17302,
  pain_z    = pmin(pmax(ZSTAT_PAIN, -2), 10)
)]
setorder(w_z, both_bonf, pain_z)
lab_d <- w_z[SYMBOL %in% c("DCC", "SOX5", "EYS", "NCAM1", "TRAIP", "MAML3", "FOXP2", "ZNF423")]

p_D <- ggplot(w_z, aes(x = ZSTAT_MSKdg, y = ZSTAT_F4)) +
  geom_vline(xintercept = qnorm(1 - 0.05 / 17762), linetype = "dashed", colour = "#B2182B", linewidth = 0.32) +
  geom_hline(yintercept = qnorm(1 - 0.05 / 17302), linetype = "dashed", colour = "#B2182B", linewidth = 0.32) +
  geom_point(data = w_z[both_bonf == FALSE], colour = "#CBD5E1", size = 0.55, alpha = 0.55) +
  geom_point(data = w_z[both_bonf == TRUE], aes(fill = pain_z), shape = 21, colour = "#111111", size = 1.9, stroke = 0.30) +
  geom_text_repel(data = lab_d, aes(label = SYMBOL), family = FONT_FAMILY, size = 7.0 / .pt,
                  fontface = "bold.italic", colour = "#111111", box.padding = 0.25, segment.size = 0.24, seed = 5) +
  scale_fill_gradientn(colours = c("#93C5FD", "#F59E0B", "#B91C1C"), name = "Mixed pain\nMAGMA Z") +
  labs(x = "Degenerative MSK (MSKdg) MAGMA Z", y = "Internalizing (F4) MAGMA Z") +
  theme_clean_pub(base_size = 7.4, grid = "xy") +
  theme(legend.position = "right", legend.key.height = unit(9, "mm"), legend.key.width = unit(2.6, "mm"),
        plot.margin = margin(2, 2, 1, 2, "mm"))
g_D <- add_panel_tag(p_D, "D")

# Compose Supplementary Figure S7 (180 x 248 mm)
row2 <- plot_grid(g_B, g_C, ncol = 2, rel_widths = c(1.0, 1.0))
figS7 <- plot_grid(g_A, row2, g_D, nrow = 3, rel_heights = c(1.22, 0.96, 0.72))

save_pub_figure(figS7, "Figure_S7", out_dir = OUT_SUPP, width_mm = 180, height_mm = 248, dpi = 600)
