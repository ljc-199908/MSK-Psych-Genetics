# Figure 5 | Genome-wide gene-based Miami Manhattan, multi-track regional LocusZoom-style
# architecture, LAVA autosomal Circos, and clinical diagnostic convergence
#   - GENE_TRAIT_ALL.tsv.gz
#   - GENE_REFERENCE_COORDINATES.tsv (GRCh37 gene body spans & strands)
#   - LAVA_factor_regions.tsv, LAVA_factor_summary.tsv, LAVA_diagnoses_tested.tsv
#   - Local_alignment.tsv, Regional_Mixed_pairwise_diagnoses.tsv

source(file.path(Sys.getenv("R1_FIG_ROOT", "."),
                 "scripts", "00_shared_theme.R"))
suppressPackageStartupMessages({
  library(circlize)
  library(ComplexHeatmap)
  library(ggridges)
})

gt  <- rd_r1("GENE_TRAIT_ALL.tsv.gz")
grf <- rd_r1("GENE_REFERENCE_COORDINATES.tsv")
lf  <- rd_r1("LAVA_factor_regions.tsv")
lfs <- rd_r1("LAVA_factor_summary.tsv")
ld  <- rd_r1("LAVA_diagnoses_tested.tsv")
la  <- rd_r1("Local_alignment.tsv")
rmp <- rd_r1("Regional_Mixed_pairwise_diagnoses.tsv")

lt <- lf[status == "tested"]
stopifnot(nrow(lf) == 29940L, nrow(lt) == 315L,
          sum(lt$q < 0.05) == 127L, uniqueN(lt[q < 0.05]$LOC) == 107L,
          nrow(la) == 92L, nrow(ld) == 1636L, sum(ld$q_native < 0.05) == 178L)

# GRCh37 autosome lengths & cumulative offsets (Mb)
chr_len <- c(
  249250621, 243199373, 198022430, 191154276, 180915260, 171115067,
  159138663, 146364022, 141213431, 135534747, 135006516, 133851895,
  115169878, 107349540, 102531392,  90354753,  81195210,  78077248,
   59128983,  63025520,  48129895,  51304566
)
chr_names <- paste0("chr", 1:22)
chr_xlim  <- cbind(rep(0, 22), chr_len); rownames(chr_xlim) <- chr_names
chr_off   <- c(0, cumsum(as.numeric(chr_len))[-22]); names(chr_off) <- as.character(1:22)
chr_bg    <- data.table(chr = 1:22, xmin = chr_off / 1e6, xmax = (chr_off + chr_len) / 1e6)
chr_bg[, `:=`(xmid = (xmin + xmax) / 2, odd = chr %% 2 == 1)]

lt[, `:=`(chr = paste0("chr", CHR), mid = (START + STOP) / 2,
          cum_mb = (chr_off[as.character(CHR)] + (START + STOP) / 2) / 1e6,
          sig = q < 0.05,
          pair_id = paste0(msk, " \u00d7 ", unname(PSY_SHORT[psych])))]

la[, `:=`(
  chr    = paste0("chr", CHR),
  mid    = (START_GRCh37 + STOP_GRCh37) / 2,
  cum_mb = (chr_off[as.character(CHR)] + (START_GRCh37 + STOP_GRCh37) / 2) / 1e6,
  k_hit  = !is.na(KNEE_OA_MDD_BH1636)     & KNEE_OA_MDD_BH1636 < 0.05,
  h_hit  = !is.na(HIP_OA_MDD_BH1636)      & HIP_OA_MDD_BH1636 < 0.05,
  d_hit  = !is.na(DISC_MDD_BH1636)        & DISC_MDD_BH1636 < 0.05,
  s_hit  = !is.na(SPONDYLOSIS_MDD_BH1636) & SPONDYLOSIS_MDD_BH1636 < 0.05
)]
la[, n_dx := as.integer(k_hit) + as.integer(h_hit) + as.integer(d_hit) + as.integer(s_hit)]
la20 <- la[n_dx >= 1]
stopifnot(nrow(la20) == 20L, la20[LOC == 1764]$n_dx == 4L)

# PANEL A (FULL-WIDTH HERO): Genome-Wide Gene-Based MIAMI MANHATTAN PLOT
# Top: Degenerative MSK (MSKdg, n=17,762) | Bottom: Internalizing (F4, n=17,302)
bonf_dg <- -log10(0.05 / 17762)
bonf_f4 <- -log10(0.05 / 17302)

g_dg <- gt[trait == "MSKdg" & CHR %in% 1:22, .(GENE, SYMBOL, CHR, pos = (START + STOP) / 2, P)]
g_f4 <- gt[trait == "F4"    & CHR %in% 1:22, .(GENE, SYMBOL, CHR, pos = (START + STOP) / 2, P)]
shared_genes <- intersect(g_dg[P < 0.05 / 17762]$GENE, g_f4[P < 0.05 / 17302]$GENE)

g_dg[, `:=`(
  cum_mb = (chr_off[as.character(CHR)] + pos) / 1e6,
  y      = pmin(-log10(pmax(P, 1e-26)), 25.5),
  shared = GENE %in% shared_genes,
  arm    = "top",
  col_k  = fifelse(GENE %in% shared_genes, "shared", ifelse(CHR %% 2 == 1, "dg_odd", "dg_even"))
)]
g_f4[, `:=`(
  cum_mb = (chr_off[as.character(CHR)] + pos) / 1e6,
  y      = -pmin(-log10(pmax(P, 1e-26)), 25.5),
  shared = GENE %in% shared_genes,
  arm    = "bot",
  col_k  = fifelse(GENE %in% shared_genes, "shared", ifelse(CHR %% 2 == 1, "f4_odd", "f4_even"))
)]
miami_dt <- rbindlist(list(g_dg, g_f4))

# Vertical highlight ribbons for top convergent LAVA blocks (20 regions, emphasis on key 5)
lava_bands <- la20[, .(
  LOC,
  xmin = (chr_off[as.character(CHR)] + START_GRCh37) / 1e6,
  xmax = (chr_off[as.character(CHR)] + STOP_GRCh37) / 1e6,
  key5 = LOC %in% c(464, 1719, 1764, 2132, 2279)
)]

# Landmark shared GWAS genes
top_sym <- c("DCC", "SOX5", "NCAM1", "TRAIP", "EYS", "MAML3", "FOXP2", "ZNF423", "ARHGAP15", "SEMA6D")
lab_top <- g_dg[SYMBOL %in% top_sym]
lab_bot <- g_f4[SYMBOL %in% c("DCC", "SOX5", "NCAM1", "DRD2", "TRAIP", "EYS", "PCDH9")]

chr_lab_idx <- c(1:14, 16, 18, 20, 22)

p_A <- ggplot() +
  # Alternating subtle chromosome backdrop
  geom_rect(data = chr_bg[odd == FALSE], aes(xmin = xmin, xmax = xmax, ymin = -26.5, ymax = 26.5),
            fill = "#F8FAFC", colour = NA) +
  # Convergent R1 LAVA region vertical bands
  geom_rect(data = lava_bands[key5 == TRUE],
            aes(xmin = xmin - 4, xmax = xmax + 4, ymin = -26.5, ymax = 26.5),
            fill = "#FEF08A", alpha = 0.55, colour = NA) +
  geom_hline(yintercept = 0, colour = "#1E293B", linewidth = 0.45) +
  geom_hline(yintercept = c(bonf_dg, -bonf_f4), linetype = "dashed", colour = "#B2182B", linewidth = 0.35) +
  # Background non-shared genes
  geom_point(data = miami_dt[shared == FALSE], aes(x = cum_mb, y = y, colour = col_k),
             size = 0.42, alpha = 0.68, stroke = 0) +
  # Shared genome-wide Bonferroni genes (121 genes)
  geom_point(data = miami_dt[shared == TRUE], aes(x = cum_mb, y = y),
             shape = 23, fill = "#F59E0B", colour = "#111111", size = 1.45, stroke = 0.28) +
  # Top gene labels (MSKdg)
  geom_label_repel(data = lab_top, aes(x = cum_mb, y = y, label = SYMBOL),
                   family = FONT_FAMILY, size = 7.0 / .pt, fontface = "bold.italic", colour = "#7C2D12",
                   fill = scales::alpha("white", 0.86), linewidth = 0, label.padding = unit(0.05, "lines"),
                   nudge_y = 2.4, box.padding = 0.18, point.padding = 0.12, max.overlaps = 15,
                   min.segment.length = 0.05, segment.size = 0.24, segment.colour = "#7C2D12", seed = 11) +
  # Bottom gene labels (Internalizing F4)
  geom_label_repel(data = lab_bot, aes(x = cum_mb, y = y, label = SYMBOL),
                   family = FONT_FAMILY, size = 7.0 / .pt, fontface = "bold.italic", colour = "#1E3A8A",
                   fill = scales::alpha("white", 0.86), linewidth = 0, label.padding = unit(0.05, "lines"),
                   nudge_y = -2.4, box.padding = 0.18, point.padding = 0.12, max.overlaps = 15,
                   min.segment.length = 0.05, segment.size = 0.24, segment.colour = "#1E3A8A", seed = 19) +
  # Direction annotations
  annotate("text", x = 25, y = 24.6, label = "Degenerative MSK (MSKdg; 17,762 genes)",
           hjust = 0, family = FONT_FAMILY, size = 7.5 / .pt, fontface = "bold", colour = "#B91C1C") +
  annotate("text", x = 25, y = -24.6, label = "Internalizing (F4; 17,302 genes)",
           hjust = 0, family = FONT_FAMILY, size = 7.5 / .pt, fontface = "bold", colour = "#1E3A8A") +
  annotate("text", x = 2380, y = 24.6,
           label = "Gold diamonds: 121 shared Bonferroni genes | Bands: key LAVA loci",
           hjust = 1, family = FONT_FAMILY, size = 6.9 / .pt, colour = "#334155") +
  scale_colour_manual(values = c(
    dg_odd = "#C84B31", dg_even = "#E69F87",
    f4_odd = "#2B4C7E", f4_even = "#7D9EC0"
  ), guide = "none") +
  scale_x_continuous(breaks = chr_bg[chr %in% chr_lab_idx]$xmid, labels = chr_lab_idx, expand = c(0.004, 0.004)) +
  scale_y_continuous(limits = c(-26.5, 26.5), breaks = c(-20, -10, 0, 10, 20),
                     labels = c("20", "10", "0", "10", "20")) +
  labs(x = "Chromosome (GRCh37)", y = "MAGMA -log10(P)") +
  theme_clean_pub(base_size = 7.5) +
  theme(plot.margin = margin(2, 2, 1, 2, "mm"))
g_A <- add_panel_tag(p_A, "A")

# HELPER: Stacked Multi-Track LocusZoom-Style Regional Association & Gene Track
# (Authentic MAGMA gene-based GWAS across MSKdg, F4, Mixed pain + GRCh37 genes)
build_locuszoom_stack <- function(chr_num, win_start, win_stop, lava_start, lava_stop,
                                  title_tag, highlight_genes, peak_df = NULL, ymax_cap = 26) {
  sub_g <- gt[trait %in% c("MSKdg", "F4", "PAIN") & CHR == chr_num & STOP >= win_start & START <= win_stop]
  sub_g[, `:=`(
    mid_mb   = (START + STOP) / 2e6,
    s_mb     = pmax(START, win_start) / 1e6,
    e_mb     = pmin(STOP,  win_stop)  / 1e6,
    nlp      = pmin(-log10(pmax(P, 1e-34)), ymax_cap),
    tr_f     = factor(trait, levels = c("MSKdg", "F4", "PAIN"),
                      labels = c("MSKdg", "F4", "Mixed")),
    is_hi    = SYMBOL %in% highlight_genes
  )]
  # Color points by signal tier (mimicking classic LocusZoom intensity gradient)
  sub_g[, tier_c := factor(fcase(
    is_hi & P < 1e-10, "Landmark (P<1e-10)",
    P < 2.8e-6,        "Bonferroni",
    P < 1e-3,          "Suggestive",
    default            = "Background"
  ), levels = c("Landmark (P<1e-10)", "Bonferroni", "Suggestive", "Background"))]

  # Top 3 stacked association tracks
  p_tr <- ggplot(sub_g, aes(x = mid_mb, y = nlp)) +
    annotate("rect", xmin = lava_start / 1e6, xmax = lava_stop / 1e6, ymin = -Inf, ymax = Inf,
             fill = "#FEF9C3", alpha = 0.60) +
    geom_hline(yintercept = -log10(2.8e-6), linetype = "dashed", colour = "#B2182B", linewidth = 0.30) +
    geom_segment(aes(x = s_mb, xend = e_mb, y = nlp, yend = nlp, colour = tier_c), linewidth = 0.90, alpha = 0.72) +
    geom_point(aes(fill = tier_c, shape = is_hi, size = is_hi), colour = "#111111", stroke = 0.30) +
    geom_text_repel(
      data = sub_g[is_hi == TRUE & nlp >= 5],
      aes(label = SYMBOL), family = FONT_FAMILY, size = 6.7 / .pt, fontface = "bold.italic",
      colour = "#111111", nudge_y = ymax_cap * 0.08,
      box.padding = 0.22, point.padding = 0.14, force = 4, min.segment.length = 0.04,
      segment.size = 0.22, max.overlaps = 10, seed = 17
    ) +
    facet_wrap(~ tr_f, ncol = 1, strip.position = "right") +
    scale_fill_manual(values = c("Landmark (P<1e-10)" = "#B91C1C", "Bonferroni" = "#F59E0B",
                                 "Suggestive" = "#38BDF8", "Background" = "#94A3B8"), guide = "none") +
    scale_colour_manual(values = c("Landmark (P<1e-10)" = "#B91C1C", "Bonferroni" = "#F59E0B",
                                   "Suggestive" = "#38BDF8", "Background" = "#CBD5E1"), guide = "none") +
    scale_shape_manual(values = c("TRUE" = 23, "FALSE" = 21), guide = "none") +
    scale_size_manual(values = c("TRUE" = 2.0, "FALSE" = 1.25), guide = "none") +
    scale_x_continuous(limits = c(win_start / 1e6, win_stop / 1e6), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0, ymax_cap * 1.12), breaks = scales::pretty_breaks(n = 3)) +
    labs(x = NULL, y = "-log10(P)") +
    theme_clean_pub(base_size = 7.4, grid = "y") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          strip.text.y = element_text(size = 6.9, face = "bold", angle = 270),
          panel.spacing = unit(0.8, "mm"),
          plot.margin = margin(2, 1.5, 0, 1.5, "mm"))

  if (!is.null(peak_df)) {
    p_tr <- p_tr +
      geom_vline(data = peak_df[pair == "Disc-MDD"], aes(xintercept = mb),
                 colour = "#0284C7", linetype = "dotted", linewidth = 0.45, inherit.aes = FALSE) +
      geom_vline(data = peak_df[pair == "Spond.-MDD"][1], aes(xintercept = mb),
                 colour = "#7C3AED", linetype = "solid", linewidth = 0.52, inherit.aes = FALSE)
  }

  # Bottom Track 4: Authentic GRCh37 Gene Body & Strand Track
  g_win <- grf[CHR37 == chr_num & GENE_BODY_STOP_1BASED >= win_start & GENE_BODY_START_1BASED <= win_stop &
                 !grepl("^LOC[0-9]|^LINC|^MIR|^SNOR|^C[0-9]+orf", NCBI37_SYMBOL)]
  g_win <- unique(g_win, by = "NCBI37_SYMBOL")
  g_win[, `:=`(
    s_mb  = pmax(GENE_BODY_START_1BASED, win_start) / 1e6,
    e_mb  = pmin(GENE_BODY_STOP_1BASED,  win_stop)  / 1e6,
    is_hi = NCBI37_SYMBOL %in% highlight_genes
  )]
  # Keep landmark genes + clean non-overlapping flanking genes
  setorder(g_win, -is_hi, s_mb)
  g_win <- head(g_win, 9)
  setorder(g_win, s_mb)
  span_mb <- (win_stop - win_start) / 1e6
  lanes <- rep(-Inf, 3)
  g_win[, lane := 1L]
  for (i in seq_len(nrow(g_win))) {
    placed <- FALSE
    for (ln in 1:3) {
      if (g_win$s_mb[i] >= lanes[ln]) {
        g_win$lane[i] <- ln
        lanes[ln] <- g_win$e_mb[i] + span_mb * 0.25
        placed <- TRUE; break
      }
    }
    if (!placed) {
      ln <- which.min(lanes); g_win$lane[i] <- ln
      lanes[ln] <- g_win$e_mb[i] + span_mb * 0.22
    }
  }
  g_win[, lbl_x := pmin(pmax((s_mb + e_mb) / 2, win_start / 1e6 + span_mb * 0.09), win_stop / 1e6 - span_mb * 0.09)]

  p_gene <- ggplot(g_win) +
    annotate("rect", xmin = lava_start / 1e6, xmax = lava_stop / 1e6, ymin = 0.3, ymax = 3.7,
             fill = "#FEF9C3", alpha = 0.50) +
    geom_segment(aes(x = s_mb, xend = e_mb, y = lane, yend = lane, colour = is_hi),
                 linewidth = ifelse(g_win$is_hi, 2.0, 1.05)) +
    geom_text(aes(x = lbl_x, y = lane + 0.38,
                  label = paste0(NCBI37_SYMBOL, ifelse(STRAND == "+", " >", " <")),
                  fontface = ifelse(is_hi, "bold.italic", "italic"),
                  colour = is_hi),
              family = FONT_FAMILY, size = 6.5 / .pt) +
    scale_colour_manual(values = c("TRUE" = "#B91C1C", "FALSE" = "#334155"), guide = "none") +
    scale_x_continuous(limits = c(win_start / 1e6, win_stop / 1e6), expand = c(0.01, 0.01),
                       breaks = scales::pretty_breaks(n = 4)) +
    scale_y_continuous(limits = c(0.3, 3.85)) +
    labs(x = sprintf("chr%d position (Mb; %s)", chr_num, title_tag), y = "Genes") +
    theme_clean_pub(base_size = 7.4) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          plot.margin = margin(0, 1.5, 1.5, 1.5, "mm"))

  if (!is.null(peak_df)) {
    p_gene <- p_gene +
      geom_point(data = peak_df[pair == "Spond.-MDD"][1], aes(x = mb, y = 0.62),
                 shape = 23, fill = "#7C3AED", colour = "#111111", size = 2.0) +
      geom_point(data = peak_df[pair == "Disc-MDD"], aes(x = mb, y = 0.62),
                 shape = 24, fill = "#0284C7", colour = "#111111", size = 1.65)
  }

  p_tr / p_gene + plot_layout(heights = c(2.45, 0.95))
}

# PANEL B: LOC 1719 (chr11: NCAM1-TTC12-ANKK1-DRD2) Multi-Track LocusZoom-Style Stack
p_B <- build_locuszoom_stack(
  chr_num = 11, win_start = 112.1e6, win_stop = 114.2e6,
  lava_start = 112755447, lava_stop = 113889019,
  title_tag = "LOC 1719 LAVA block",
  highlight_genes = c("NCAM1", "TTC12", "ANKK1", "DRD2"),
  ymax_cap = 16.5
)
g_B <- add_panel_tag(p_B, "B")

# PANEL C: LOC 2279 (chr18: DCC) Multi-Track LocusZoom-Style Stack + Exact Coloc Lead Pins
r2279 <- rmp[LOC == 2279 & trait1 %in% c("SPONDYLOSIS", "DISC") & trait2 == "MDD_noUKBB"]
parse_mb <- function(s) as.numeric(tstrsplit(s, ":", fixed = TRUE)[[2]]) / 1e6
pk2279 <- rbindlist(lapply(seq_len(nrow(r2279)), function(k) {
  d <- r2279[k]
  data.table(
    pair = ifelse(d$trait1 == "SPONDYLOSIS", "Spond.-MDD", "Disc-MDD"),
    mb   = c(parse_mb(d$AB_shared_top), parse_mb(d$AP_shared_top), parse_mb(d$BP_shared_top))
  )
}))
p_C <- build_locuszoom_stack(
  chr_num = 18, win_start = 49.4e6, win_stop = 51.9e6,
  lava_start = 50372824, lava_stop = 51060986,
  title_tag = "LOC 2279; purple: 50.807 Mb peak",
  highlight_genes = c("DCC"),
  peak_df = pk2279,
  ymax_cap = 33.5
)
g_C <- add_panel_tag(p_C, "C")

# PANEL D: 6-Track Autosomal LAVA Circos (chr1-22 GRCh37)
lt_f4  <- lt[msk == "MSKdg" & psych == "F4"]
lt_oth <- lt[!(msk == "MSKdg" & psych == "F4") & sig == TRUE]

draw_panel_d <- function() {
  par(mar = c(1.6, 0.1, 0.1, 0.1), family = FONT_FAMILY, bg = NA)
  circos.clear()
  circos.par(start.degree = 90, gap.after = c(rep(1.3, 21), 5.5),
             track.margin = c(0.010, 0.010), cell.padding = c(0, 0, 0, 0),
             canvas.xlim = c(-1.08, 1.08), canvas.ylim = c(-1.14, 1.08),
             points.overflow.warning = FALSE)
  circos.initialize(factors = factor(chr_names, levels = chr_names), xlim = chr_xlim)
  chr_cols <- rep(c("#334155", "#7F8C8D"), 11); names(chr_cols) <- chr_names
  circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.085, bg.border = "#1E293B", bg.lwd = 0.4, bg.col = chr_cols,
                         panel.fun = function(x, y) {
                           circos.text(CELL_META$xcenter, 0.5, labels = sub("^chr", "", CELL_META$sector.index),
                                       facing = "inside", niceFacing = TRUE, cex = 0.58, font = 2, col = "white")
                         })
  circos.trackPlotRegion(ylim = c(-0.2, 1.08), track.height = 0.22, bg.border = "#CBD5E1", bg.lwd = 0.35, bg.col = "#FAFBFC",
                         panel.fun = function(x, y) {
                           circos.lines(CELL_META$xlim, c(0, 0), col = "#94A3B8", lwd = 0.45, lty = 3)
                           sub <- lt_f4[chr == CELL_META$sector.index]
                           if (nrow(sub) > 0) {
                             for (i in seq_len(nrow(sub))) {
                               col_p <- ifelse(sub$sig[i], "#C84B31", "#CBD5E1")
                               circos.segments(sub$mid[i], 0, sub$mid[i], sub$rho[i], col = col_p, lwd = ifelse(sub$sig[i], 0.95, 0.35))
                               circos.points(sub$mid[i], sub$rho[i], pch = 16, col = col_p, cex = ifelse(sub$sig[i], 0.50, 0.28))
                             }
                             b145 <- sub[LOC == 145]
                             if (nrow(b145) == 1) circos.points(b145$mid, b145$rho, pch = 21, col = "#111111", bg = "#FDE047", cex = 0.85)
                           }
                         })
  circos.trackPlotRegion(ylim = c(-1.05, 1.05), track.height = 0.20, bg.border = "#CBD5E1", bg.lwd = 0.35, bg.col = "#FFFFFF",
                         panel.fun = function(x, y) {
                           circos.lines(CELL_META$xlim, c(0, 0), col = "#64748B", lwd = 0.45, lty = 2)
                           sub <- lt_oth[chr == CELL_META$sector.index]
                           if (nrow(sub) > 0) {
                             for (i in seq_len(nrow(sub))) {
                               col_p <- ifelse(sub$rho[i] >= 0, "#E69F00", "#0072B2")
                               circos.segments(sub$mid[i], 0, sub$mid[i], sub$rho[i], col = col_p, lwd = 0.95)
                               circos.points(sub$mid[i], sub$rho[i], pch = ifelse(sub$rho[i] >= 0, 17, 25),
                                             col = col_p, bg = col_p, cex = 0.48)
                             }
                           }
                         })
  circos.trackPlotRegion(ylim = c(0, 4.4), track.height = 0.16, bg.border = "#E2E8F0", bg.lwd = 0.35, bg.col = "#F8FAFC",
                         panel.fun = function(x, y) {
                           sub <- la20[chr == CELL_META$sector.index]
                           if (nrow(sub) > 0) {
                             for (i in seq_len(nrow(sub))) {
                               col_c <- ifelse(sub$LOC[i] == 1764, "#B91C1C", "#7A5195")
                               circos.segments(sub$mid[i], 0, sub$mid[i], sub$n_dx[i], col = col_c, lwd = 1.0)
                               circos.points(sub$mid[i], sub$n_dx[i], pch = ifelse(sub$LOC[i] == 1764, 18, 16), col = col_c, cex = 0.65)
                             }
                           }
                         })
  legend("bottom", ncol = 2, inset = c(0, -0.14), xpd = TRUE,
         legend = c("DG-Int. BH+", "Other BH (+)", "Other BH (-)", "20 Dx overlap"),
         pch = c(16, 17, 25, 18), col = c("#C84B31", "#E69F00", "#0072B2", "#7A5195"),
         pt.bg = c("#C84B31", "#E69F00", "#0072B2", "#7A5195"), bty = "n", cex = 0.56, pt.cex = 0.72)
  circos.clear()
}
g_D <- add_panel_tag(circlize_to_grob(draw_panel_d), "D")

# PANEL E: Ridgeline Density + Mirrored Signed Count Bar (6 BH315 Factor Pairs)
hit_pairs <- lfs[significant > 0]
hit_pairs[, pair_id := paste0(msk, " \u00d7 ", unname(PSY_SHORT[psych]))]
setorder(hit_pairs, significant)
pair_ord_e <- hit_pairs$pair_id
lt_e <- lt[pair_id %in% pair_ord_e]; lt_e[, pair_f := factor(pair_id, levels = pair_ord_e)]
hit_pairs[, pair_f := factor(pair_id, levels = pair_ord_e)]

p_E1 <- ggplot(lt_e, aes(x = rho, y = pair_f, fill = after_stat(x))) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.35) +
  geom_density_ridges_gradient(scale = 1.25, rel_min_height = 0.02, bandwidth = 0.16,
                               colour = "#222222", linewidth = 0.30,
                               jittered_points = TRUE, position = position_points_jitter(width = 0.01, height = 0),
                               point_shape = "|", point_size = 1.6, point_alpha = 0.70, point_colour = "#111111") +
  scale_fill_gradient2(low = "#2B6CB0", mid = "#F5F5F5", high = "#C84B31", midpoint = 0, limits = c(-1, 1), guide = "none") +
  scale_x_continuous(limits = c(-1.05, 1.05), breaks = c(-1, 0, 1)) +
  labs(x = "Local rho", y = NULL) +
  theme_clean_pub(base_size = 7.4, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.1), plot.margin = margin(2, 0.5, 1, 1, "mm"))

bar_e <- rbindlist(list(hit_pairs[, .(pair_f, dir = "Neg", n = -negative)],
                        hit_pairs[, .(pair_f, dir = "Pos", n =  positive)]))
p_E2 <- ggplot(bar_e, aes(x = n, y = pair_f, fill = dir)) +
  geom_vline(xintercept = 0, colour = "#222222", linewidth = 0.40) +
  geom_col(width = 0.58, colour = "#222222", linewidth = 0.22) +
  geom_text(data = hit_pairs, aes(x = positive + 4, y = pair_f, label = sprintf("%d/%d", significant, tested)),
            inherit.aes = FALSE, hjust = 0, family = FONT_FAMILY, size = 6.9 / .pt, colour = "#1A1A1A") +
  scale_fill_manual(values = c(Neg = "#2B6CB0", Pos = "#C84B31"), name = NULL) +
  scale_x_continuous(limits = c(-18, 228), breaks = c(0, 50, 100)) +
  labs(x = "BH315 (-/+)", y = NULL) +
  theme_clean_pub(base_size = 7.4, grid = "x") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        legend.position = "bottom", legend.margin = margin(-2, 0, 0, 0), plot.margin = margin(2, 1, 1, 0.5, "mm"))
g_E <- add_panel_tag((p_E1 + p_E2 + plot_layout(widths = c(0.95, 1.00))), "E")

# PANEL F: Factor LAVA Volcano (All 315 Tested) with Gene-Annotated Landmarks
lt[, `:=`(nlp = -log10(pmax(p, 1e-22)),
          dir_col = fcase(q < 0.05 & rho > 0, "BH315 +", q < 0.05 & rho < 0, "BH315 -", default = "NS"))]
vol_lab <- rbindlist(list(
  lt[LOC == 145  & msk == "MSKdg" & psych == "F4"][, lbl := "L145 (bound=1)"],
  lt[LOC == 2279 & msk == "MSKdg" & psych == "F4"][, lbl := "L2279 (DCC)"],
  lt[LOC == 1719 & msk == "MSKdg" & psych == "F4"][, lbl := "L1719 (NCAM1)"],
  lt[LOC == 1764 & msk == "MSKdg" & psych == "F4"][, lbl := "L1764 (SOX5)"]
))

p_F <- ggplot(lt, aes(x = rho, y = nlp, fill = dir_col, shape = msk)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555", linewidth = 0.35) +
  geom_point(size = 1.85, colour = "#111111", stroke = 0.28, alpha = 0.84) +
  geom_label_repel(data = vol_lab, aes(label = lbl), family = FONT_FAMILY, size = 6.9 / .pt, fontface = "bold",
                   colour = "#111111", fill = scales::alpha("white", 0.90), linewidth = 0,
                   label.padding = unit(0.05, "lines"), box.padding = 0.28, point.padding = 0.20,
                   force = 6, min.segment.length = 0.04, segment.size = 0.22, seed = 8, show.legend = FALSE) +
  scale_fill_manual(values = c("BH315 +" = "#C84B31", "BH315 -" = "#2B6CB0", "NS" = "#CBD5E1"), name = NULL) +
  scale_shape_manual(values = c(MSKdg = 21, MSKbm = 24, MSKai = 22), name = NULL) +
  scale_x_continuous(limits = c(-1.02, 1.08), breaks = c(-1, 0, 1)) +
  scale_y_continuous(limits = c(0, 24.0), breaks = seq(0, 20, 5)) +
  labs(x = "Local rho (315 tested)", y = "-log10(P)") +
  theme_clean_pub(base_size = 7.4, grid = "xy") +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.1, "mm"),
        legend.margin = margin(-2, 0, 0, 0), plot.margin = margin(2, 2, 1, 1, "mm")) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(shape = 21, size = 1.9)),
         shape = guide_legend(nrow = 1, override.aes = list(fill = "#555555")))
g_F <- add_panel_tag(p_F, "F")

# PANEL G: Exact-Set UpSet (20 Convergent Regions) + LOC 1764 (SOX5) 5-Way Zoom
ups <- la20[, .(count = .N), by = .(s_hit, d_hit, k_hit, h_hit)]
setorder(ups, -count, -s_hit, -d_hit, -k_hit, -h_hit)
ups[, comb_id := factor(seq_len(.N), levels = seq_len(.N))]

p_G1 <- ggplot(ups, aes(x = comb_id, y = count)) +
  geom_col(aes(fill = (s_hit & d_hit & k_hit & h_hit)), width = 0.62, colour = "#222222", linewidth = 0.22) +
  geom_text(aes(label = count), vjust = -0.35, family = FONT_FAMILY, size = 7.0 / .pt, fontface = "bold", colour = "#111111") +
  scale_fill_manual(values = c("FALSE" = "#475569", "TRUE" = "#C84B31"), guide = "none") +
  scale_y_continuous(limits = c(0, 6.5), breaks = c(0, 3, 6)) +
  labs(x = NULL, y = "Regions") +
  theme_clean_pub(base_size = 7.4, grid = "y") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        plot.margin = margin(2, 1, 0, 2, "mm"))

mat_ups <- melt(ups[, .(comb_id, Spond. = s_hit, Disc = d_hit, Knee = k_hit, Hip = h_hit)],
                id.vars = "comb_id", variable.name = "dx", value.name = "hit")
mat_ups[, dx := factor(dx, levels = rev(c("Spond.", "Disc", "Knee", "Hip")))]
seg_ups <- mat_ups[hit == TRUE, .(ymin = min(as.numeric(dx)), ymax = max(as.numeric(dx))), by = comb_id]

p_G2 <- ggplot(mat_ups, aes(x = comb_id, y = dx)) +
  geom_point(colour = "#E2E8F0", size = 1.9) +
  geom_segment(data = seg_ups, aes(x = comb_id, xend = comb_id, y = ymin, yend = ymax),
               inherit.aes = FALSE, colour = "#1E293B", linewidth = 0.65) +
  geom_point(data = mat_ups[hit == TRUE], colour = "#1E293B", size = 2.15) +
  labs(x = "Dx-MDD (S:12/27, D:12/30, K:7/37, H:3/26)", y = NULL) +
  theme_clean_pub(base_size = 7.4) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
        axis.text.y = element_text(face = "bold", size = 7.2), plot.margin = margin(0, 1, 1, 2, "mm"))

r1764 <- la[LOC == 1764]
dt1764 <- data.table(
  lab = factor(c("DG \u00d7 Int.", "Spond.-MDD", "Disc-MDD", "Knee-MDD", "Hip-MDD"),
               levels = rev(c("DG \u00d7 Int.", "Spond.-MDD", "Disc-MDD", "Knee-MDD", "Hip-MDD"))),
  rho = c(r1764$MSKdg_F4_rho, r1764$SPONDYLOSIS_MDD_rho, r1764$DISC_MDD_rho, r1764$KNEE_OA_MDD_rho, r1764$HIP_OA_MDD_rho),
  lo  = c(r1764$MSKdg_F4_CI_low, r1764$SPONDYLOSIS_MDD_CI_low, r1764$DISC_MDD_CI_low, r1764$KNEE_OA_MDD_CI_low, r1764$HIP_OA_MDD_CI_low),
  hi  = c(r1764$MSKdg_F4_CI_high, r1764$SPONDYLOSIS_MDD_CI_high, r1764$DISC_MDD_CI_high, r1764$KNEE_OA_MDD_CI_high, r1764$HIP_OA_MDD_CI_high),
  is_f = c(TRUE, FALSE, FALSE, FALSE, FALSE)
)
p_G3 <- ggplot(dt1764, aes(y = lab, x = rho, colour = is_f)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "#666666", linewidth = 0.35) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.72) +
  geom_point(size = 2.15) +
  scale_colour_manual(values = c("TRUE" = "#B91C1C", "FALSE" = "#D55E00"), guide = "none") +
  scale_x_continuous(limits = c(0, 0.85), breaks = c(0, 0.4, 0.8)) +
  labs(x = "LOC 1764 (SOX5) rho", y = NULL) +
  theme_clean_pub(base_size = 7.4, grid = "x") +
  theme(axis.text.y = element_text(face = "bold", size = 7.2), plot.margin = margin(2, 2, 1, 1, "mm"))

g_G <- add_panel_tag(((p_G1 / p_G2 + plot_layout(heights = c(1.0, 1.0))) | p_G3) + plot_layout(widths = c(1.08, 0.92)), "G")

# PANEL H: Gene-Annotated 20-Region Scaled Bubble-Dot Matrix
# Circle size = |local rho|, fill = signed rho, bold ring = BH315/BH1636, grey dot = NA
la20_o <- copy(la20)
top_gene_of <- sapply(seq_len(nrow(la20_o)), function(k) {
  r <- la20_o[k]
  sub <- gt[trait %in% c("MSKdg", "F4") & CHR == r$CHR & STOP >= r$START_GRCh37 & START <= r$STOP_GRCh37]
  if (nrow(sub) == 0) return("")
  sub[, .(sc = sum(-log10(pmax(P, 1e-300)))), by = SYMBOL][order(-sc)]$SYMBOL[1]
})
la20_o[, top_gene := ifelse(grepl("^LOC[0-9]", top_gene_of), "", top_gene_of)]
setorder(la20_o, -n_dx, -MSKdg_F4_rho)
la20_o[, row_lbl := ifelse(nzchar(top_gene), sprintf("L%d %s (c%d)", LOC, top_gene, CHR), sprintf("L%d (c%d)", LOC, CHR))]
row_ord_h <- rev(la20_o$row_lbl)

b_long <- rbindlist(list(
  la20_o[, .(row_lbl, col = "DG-Int.", rho = MSKdg_F4_rho,        sig = TRUE)],
  la20_o[, .(row_lbl, col = "Spond.",  rho = SPONDYLOSIS_MDD_rho, sig = s_hit)],
  la20_o[, .(row_lbl, col = "Disc",    rho = DISC_MDD_rho,        sig = d_hit)],
  la20_o[, .(row_lbl, col = "Knee",    rho = KNEE_OA_MDD_rho,     sig = k_hit)],
  la20_o[, .(row_lbl, col = "Hip",     rho = HIP_OA_MDD_rho,      sig = h_hit)]
))
b_long[, `:=`(
  row_f = factor(row_lbl, levels = row_ord_h),
  col_f = factor(col, levels = c("DG-Int.", "Spond.", "Disc", "Knee", "Hip"))
)]

p_H <- ggplot(b_long, aes(x = col_f, y = row_f)) +
  geom_point(data = b_long[is.na(rho)], shape = 16, size = 0.75, colour = "#CBD5E1") +
  geom_point(data = b_long[!is.na(rho) & !sig], aes(size = abs(rho), fill = pmax(pmin(rho, 0.90), -0.40)),
             shape = 21, colour = "#94A3B8", stroke = 0.35, alpha = 0.80) +
  geom_point(data = b_long[!is.na(rho) & sig], aes(size = abs(rho), fill = pmax(pmin(rho, 0.90), -0.40)),
             shape = 21, colour = "#111111", stroke = 0.78) +
  scale_fill_gradientn(colours = c("#2166AC", "#F7F7F7", "#F4A582", "#B2182B"),
                       values = scales::rescale(c(-0.4, 0, 0.45, 0.90)),
                       limits = c(-0.40, 0.90), breaks = c(-0.4, 0, 0.4, 0.8), name = "Local rho") +
  scale_size_continuous(range = c(1.5, 3.6), limits = c(0, 1.0), guide = "none") +
  scale_x_discrete(limits = c("DG-Int.", "Spond.", "Disc", "Knee", "Hip"), position = "top") +
  labs(x = "Ring: BH q<0.05 | Dot: not est.", y = NULL) +
  theme_clean_pub(base_size = 7.3, grid = "y") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(face = "bold", size = 7.2, angle = 25, hjust = 0),
        axis.text.y = element_text(size = 6.9),
        legend.position = "bottom", legend.key.width = unit(12, "mm"), legend.key.height = unit(2.2, "mm"),
        legend.margin = margin(-2, 4, 0, 0, "mm"),
        plot.margin = margin(1, 3, 1, 1, "mm"))
g_H <- add_panel_tag(p_H, "H")

# Compose Flagship 8-Panel Nature Genetics Figure 5 (180 x 252 mm)
# Row 1: Full-width Miami Manhattan (A)
# Row 2: Two 4-track LocusZoom-Style Regional Stacks (B: NCAM1-DRD2 | C: DCC)
# Row 3: 6-track Circos (D) | Signed Ridge+Bar (E) | Landmark Volcano (F)
# Row 4: UpSet + LOC1764 SOX5 Zoom (G) | Gene-Annotated 20-Region Heatmap (H)
row2 <- plot_grid(g_B, g_C, ncol = 2, rel_widths = c(1.0, 1.0))
row3 <- plot_grid(g_D, g_E, g_F, ncol = 3, rel_widths = c(0.74, 0.72, 0.64))
row4 <- plot_grid(g_G, g_H, ncol = 2, rel_widths = c(1.08, 0.92))
fig5 <- plot_grid(g_A, row2, row3, row4, nrow = 4, rel_heights = c(0.84, 0.96, 0.78, 0.94))

save_pub_figure(fig5, "Figure_5", out_dir = OUT_MAIN, width_mm = 180, height_mm = 252, dpi = 600)
