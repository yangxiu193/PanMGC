#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggforce)
  library(ggalluvial)
  library(ggnewscale)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
})

DATA_DIR <- Sys.getenv("PANMGC_DATA_DIR", "analysis/figure_data")
FIG_DIR  <- Sys.getenv("PANMGC_FIG_DIR", "figures")

FAM_PAL <- c(
  "Poaceae"       = "#0066FF",
  "Brassicaceae"  = "#00A86B",
  "Cucurbitaceae" = "#FF7F00",
  "Solanaceae"    = "#E6194B",
  "Fabaceae"      = "#7B2CBF",
  "Vitaceae"      = "#D9048E"
)

CX_FAM <- c(
  "rice" = "Poaceae", "barley" = "Poaceae", "sorghum" = "Poaceae",
  "arabidopsis" = "Brassicaceae", "b_rapa" = "Brassicaceae", "b_oleracea" = "Brassicaceae",
  "citrullus" = "Cucurbitaceae", "cucumber" = "Cucurbitaceae", "melon" = "Cucurbitaceae",
  "tomato" = "Solanaceae", "soybean" = "Fabaceae", "vitis" = "Vitaceae"
)

theme_nature <- function(base_size = 9.8) {
  theme_classic(base_size = base_size) +
    theme(
      axis.title = element_text(face = "bold", size = base_size, color = "#0F172A"),
      axis.text = element_text(color = "#0F172A", size = base_size - 0.8),
      axis.line = element_line(linewidth = 0.45, color = "#0F172A"),
      panel.grid.major = element_line(linewidth = 0.22, color = "#E2E8F0", linetype = "dotted"),
      legend.position = "top",
      legend.title = element_text(face = "bold", size = base_size - 1.0),
      legend.text = element_text(size = base_size - 1.2),
      legend.key.size = unit(0.34, "cm"),
      legend.margin = margin(0, 0, 2, 0),
      plot.margin = margin(3, 5, 3, 5)
    )
}

make_gene_arrow <- function(xmin, xmax, y, dir = 1, h = 0.28, grp_id = 1, fill_cat = "Anchor") {
  w <- xmax - xmin
  tip <- min(w * 0.36, 0.42)
  if (dir >= 0) {
    xs <- c(xmin, xmax - tip, xmax, xmax - tip, xmin)
    ys <- c(y - h/2, y - h/2, y, y + h/2, y + h/2)
  } else {
    xs <- c(xmax, xmin + tip, xmin, xmin + tip, xmax)
    ys <- c(y - h/2, y - h/2, y, y + h/2, y + h/2)
  }
  tibble(x = xs, y = ys, grp = grp_id, fill_cat = fill_cat)
}

# ==============================================================================
# FIGURE 1: Synteny Ribbon Principle + 2D Denoising Contour + Polar BGC Wheel
# ==============================================================================
# Panel 1a: Crisp Gene-Arrow Synteny & Bezier Collinearity Architecture
slots <- tibble(
  idx = 1:11,
  xmin = seq(1, 13.5, length.out = 11),
  xmax = seq(1, 13.5, length.out = 11) + 0.92,
  dir  = c(1, 1, -1,  1, -1, 1, 1, -1,  1, -1, 1),
  role = c(rep("Anchor", 3), "CYP450", "TPS/OSC", "BAHD", "UGT", "2OGD", rep("Anchor", 3))
)

hap_tracks <- list()
rib_polygons <- list()
gid_counter <- 1

add_ribbon <- function(x1a, x1b, y1, x2a, x2b, y2, r_id, col_hex) {
  t_seq <- seq(0, 1, length.out = 24)
  s_curve <- 3 * t_seq^2 - 2 * t_seq^3
  top_x <- x1a + (x2a - x1a) * s_curve
  bot_x <- rev(x1b + (x2b - x1b) * s_curve)
  yy <- c(y1 + (y2 - y1) * t_seq, rev(y1 + (y2 - y1) * t_seq))
  tibble(x = c(top_x, bot_x), y = yy, rib_id = r_id, col_hex = col_hex)
}

# 4 Haplotype rows: 4=Intact, 3=Nonsense LoF, 2=Flank-Verified Deletion, 1=Relocated
y_vals <- c(4.0, 3.0, 2.0, 1.0)
for (r_i in 1:4) {
  yv <- y_vals[r_i]
  for (k in 1:nrow(slots)) {
    sl <- slots[k, ]
    # Skip central enzymes 4..8 on row 3 (Deletion), skip enzyme 6 on row 4 (Relocated)
    if (r_i == 3 && k %in% 4:8) next
    if (r_i == 4 && k == 6) next
    fcat <- sl$role
    if (r_i == 2 && k == 6) fcat <- "LoF_Stop"
    gid_counter <- gid_counter + 1
    hap_tracks[[length(hap_tracks) + 1]] <- make_gene_arrow(sl$xmin, sl$xmax, yv, sl$dir, h = 0.34, grp_id = gid_counter, fill_cat = fcat)
  }
}
# Add unlinked relocated copy on Chr k at bottom right of row 4
gid_counter <- gid_counter + 1
hap_tracks[[length(hap_tracks) + 1]] <- make_gene_arrow(15.4, 16.35, 1.0, 1, h = 0.34, grp_id = gid_counter, fill_cat = "BAHD")

# Synteny ribbons between adjacent rows
rid <- 0
for (pair_i in 1:3) {
  y_hi <- y_vals[pair_i] - 0.18
  y_lo <- y_vals[pair_i + 1] + 0.18
  for (k in 1:nrow(slots)) {
    if (pair_i == 2 && k %in% 4:8) next
    if (pair_i == 3 && k %in% 4:8) next
    sl <- slots[k, ]
    rid <- rid + 1
    c_rib <- ifelse(sl$role == "Anchor", "#93C5FD", "#6EE7B7")
    rib_polygons[[rid]] <- add_ribbon(sl$xmin, sl$xmax, y_hi, sl$xmin, sl$xmax, y_lo, rid, c_rib)
  }
}
# Translocation arc from slot 6 (row 2 -> Chr k on row 4)
trans_arc <- tibble(
  x = c((slots$xmin[6] + slots$xmax[6])/2, 12.2, 15.88),
  y = c(2.82, 2.05, 1.22),
  grp = 1
)

polys_df <- bind_rows(hap_tracks)
ribs_df  <- bind_rows(rib_polygons)

GENE_COLS <- c(
  "Anchor"   = "#1E3A8A",
  "CYP450"   = "#E6194B",
  "TPS/OSC"  = "#00A86B",
  "BAHD"     = "#7B2CBF",
  "UGT"      = "#0077FF",
  "2OGD"     = "#00B4D8",
  "LoF_Stop" = "#FF7F00"
)

p1a <- ggplot() +
  geom_polygon(data = ribs_df, aes(x = x, y = y, group = rib_id, fill = col_hex), alpha = 0.36) +
  scale_fill_identity() +
  ggnewscale::new_scale_fill() +
  geom_segment(data = tibble(y = y_vals), aes(x = 0.6, xend = 14.7, y = y, yend = y), linewidth = 0.7, color = "#334155") +
  geom_segment(aes(x = 15.05, xend = 16.7, y = 1.0, yend = 1.0), linewidth = 0.7, color = "#7B2CBF", linetype = "solid") +
  ggforce::geom_bezier(data = trans_arc, aes(x = x, y = y, group = grp),
                       color = "#7B2CBF", linewidth = 0.9, linetype = "dashed",
                       arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_polygon(data = polys_df, aes(x = x, y = y, group = grp, fill = fill_cat), color = "#0F172A", linewidth = 0.28) +
  geom_point(aes(x = (slots$xmin[6] + slots$xmax[6])/2, y = 3.26), shape = 8, size = 2.6, stroke = 1.0, color = "#E6194B") +
  annotate("text", x = 0.4, y = y_vals, label = c("Intact", "LoF", "Absent", "Relocated"),
           hjust = 1, fontface = "bold", size = 3.1, color = "#0F172A") +
  annotate("text", x = c(2.6, 7.8, 13.0, 15.88), y = c(4.48, 4.48, 4.48, 0.50),
           label = c("-10 Syntenic Anchors", "Denoised Core Enzymes", "+10 Syntenic Anchors", "Distal / Ectopic"),
           fontface = "bold", size = 2.85, color = c("#1E3A8A", "#00A86B", "#1E3A8A", "#7B2CBF")) +
  scale_fill_manual(
    values = GENE_COLS,
    breaks = c("CYP450", "TPS/OSC", "BAHD", "UGT", "2OGD", "LoF_Stop", "Anchor"),
    labels = c("CYP450", "TPS", "BAHD", "UGT", "2OGD", "Premature Stop", "Anchor"),
    name = NULL,
    guide = guide_legend(nrow = 1)
  ) +
  coord_cartesian(xlim = c(-1.4, 16.9), ylim = c(0.35, 4.68), clip = "off") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 8.2, face = "bold"),
    legend.key.size = unit(0.32, "cm"),
    plot.margin = margin(2, 4, 2, 4)
  )

# Panel 1b: 2D Contour Landscape + Denoising Cloud (931 loci across 12 complexes)
den <- read_tsv(file.path(DATA_DIR, "fig1_denoise_benchmark.tsv"), show_col_types = FALSE) %>%
  mutate(family = CX_FAM[complex])

p1b <- ggplot(den, aes(x = n_union_fams, y = n_canon_members)) +
  annotate("rect", xmin = 16.2, xmax = 53, ymin = 2.0, ymax = 16.8,
           fill = "#FFE4E6", alpha = 0.52, color = "#E6194B", linetype = "dashed", linewidth = 0.4) +
  stat_density_2d_filled(
    aes(fill = after_stat(level)),
    contour_var = "ndensity",
    breaks = c(0.08, 0.22, 0.42, 0.65, 0.85, 1.01),
    alpha = 0.36,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = c("#BAE6FD", "#7DD3FC", "#38BDF8", "#0284C7", "#1D4ED8")) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#0F172A", linewidth = 0.55) +
  geom_jitter(aes(color = family), width = 0.24, height = 0.16, size = 1.9, alpha = 0.88) +
  annotate("text", x = 41.8, y = 14.9, label = "Chimera-inflated\n(\u226525% filter)", size = 2.8, fontface = "bold", color = "#B91C1C", lineheight = 0.92) +
  scale_color_manual(values = FAM_PAL, name = NULL, guide = guide_legend(nrow = 2)) +
  scale_x_continuous(limits = c(0.8, 53.5), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0.4, 17.5), expand = c(0.01, 0)) +
  labs(x = "Unfiltered Pan-Union Families", y = "Denoised Canonical Enzymes") +
  theme_nature()

# Panel 1c: Vivid Polar Nightingale / Sunburst Wheel of All 27 Validated Plant BGCs
ctl <- read_tsv(file.path(DATA_DIR, "fig1_positive_controls.tsv"), show_col_types = FALSE) %>%
  mutate(
    family = CX_FAM[complex],
    short_bgc = gsub("^CTRL_[a-z_]+_(BGC[0-9]+_)?", "", locus_id),
    short_bgc = ifelse(duplicated(short_bgc) | duplicated(short_bgc, fromLast = TRUE),
                       paste0(short_bgc, "_", toupper(substr(complex, 1, 2))), short_bgc)
  ) %>%
  arrange(family, desc(mean_cis)) %>%
  mutate(
    idx = row_number(),
    n_tot = n(),
    angle_deg = 90 - 360 * (idx - 0.5) / n_tot,
    hjust_v = ifelse(angle_deg < -90, 1, 0),
    angle_txt = ifelse(angle_deg < -90, angle_deg + 180, angle_deg)
  )

p1c <- ggplot(ctl, aes(x = idx)) +
  geom_hline(yintercept = c(50, 75, 100), color = "#CBD5E1", linetype = "dotted", linewidth = 0.35) +
  geom_col(aes(y = mean_cis * 100, fill = family), width = 0.84, color = "#0F172A", linewidth = 0.25, alpha = 0.92) +
  geom_segment(aes(x = idx, xend = idx, y = 0, yend = frac_intact * 100), color = "#0F172A", linewidth = 0.35) +
  geom_point(aes(y = frac_intact * 100), shape = 21, size = 2.1, fill = "#FFB703", color = "#0F172A", stroke = 0.55) +
  geom_text(aes(y = 107, label = short_bgc, angle = angle_txt, hjust = hjust_v),
            size = 2.45, fontface = "bold", color = "#0F172A") +
  annotate("text", x = 0.5, y = -34,
           label = sprintf("27 Validated\nPlant BGCs\n%.1f%% CIS", mean(ctl$mean_cis) * 100),
           fontface = "bold", size = 2.9, color = "#0F172A", lineheight = 0.92) +
  scale_fill_manual(values = FAM_PAL, name = NULL, guide = guide_legend(nrow = 2)) +
  scale_y_continuous(limits = c(-36, 136)) +
  coord_polar(start = 0, clip = "off") +
  theme_void() +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 8.0, face = "bold"),
    legend.key.size = unit(0.32, "cm"),
    plot.margin = margin(2, 6, 2, 6)
  )

fig1 <- ((p1a / p1b + plot_layout(heights = c(0.47, 0.53))) | p1c) +
  plot_layout(widths = c(1.08, 1.0)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 14, color = "#0F172A"))

ggsave(file.path(FIG_DIR, "Fig1_PanMGC_Framework_Benchmark.pdf"), fig1, width = 12.2, height = 7.6, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "Fig1_PanMGC_Framework_Benchmark.png"), fig1, width = 12.2, height = 7.6, dpi = 340)

# ==============================================================================
# FIGURE 2: Pure-Vector Multi-Ring Circos Chord Wheel + 4-Axis Alluvial + Sina
# ==============================================================================
sec <- read_tsv(file.path(DATA_DIR, "fig2_circos_sectors.tsv"), show_col_types = FALSE)
chd <- read_tsv(file.path(DATA_DIR, "fig2_circos_chords.tsv"), show_col_types = FALSE)
alv <- read_tsv(file.path(DATA_DIR, "fig2_alluvial_4axis.tsv"), show_col_types = FALSE)
loci <- read_tsv(file.path(DATA_DIR, "fig2_all_panmgc_loci.tsv"), show_col_types = FALSE) %>%
  mutate(family = CX_FAM[complex])

# Compute angular sectors around [0, 2*pi] with crisp gaps
gap_rad <- 0.045
usable_rad <- 2 * pi - nrow(sec) * gap_rad
tot_loci_sum <- sum(sec$n_tot)

sec <- sec %>%
  mutate(
    span = usable_rad * (n_tot / tot_loci_sum),
    cum_end = cumsum(span + gap_rad),
    a_start = cum_end - span - gap_rad,
    a_end   = cum_end - gap_rad,
    a_mid   = (a_start + a_end) / 2,
    a_split = a_start + span * (n_ref / pmax(n_tot, 1)),
    # Text orientation in standard radians (ggforce arc_bar: 0 is 12 o'clock clockwise!)
    deg_clock = a_mid * 180 / pi,
    ang_lbl = ifelse(deg_clock <= 180, 90 - deg_clock, 270 - deg_clock),
    hj_lbl  = ifelse(deg_clock <= 180, 0, 1),
    lx      = 1.21 * sin(a_mid),
    ly      = 1.21 * cos(a_mid),
    lbl_txt = ifelse(as.numeric(frac_missed) > 0,
                     sprintf("%s (%.0f%%)", short, as.numeric(frac_missed) * 100),
                     short)
  )

# Inner track segments: Ref GFF Captured vs Missed by Ref GFF
inner_ref <- sec %>% transmute(short, a0 = a_start, a1 = a_split, part = "Ref GFF Captured")
inner_non <- sec %>% filter(n_nonref > 0) %>% transmute(short, a0 = a_split, a1 = a_end, part = "Missed by Ref GFF")
inner_ring <- bind_rows(inner_ref, inner_non)

# Build quadratic Bezier chords through center (0, 0)
sec_ang <- setNames(sec$a_mid, sec$short)
PFAM_COLS <- c(
  "CYP450"     = "#E6194B",
  "TPS"        = "#00A86B",
  "UGT"        = "#0066FF",
  "BAHD/AcylT" = "#7B2CBF",
  "2OGD"       = "#00B4D8",
  "OMT"        = "#FF7F00",
  "PKS/CHS"    = "#D9048E",
  "SDR/Epim"   = "#FFB703"
)

set.seed(42)
bez_list <- list()
for (i in seq_len(nrow(chd))) {
  r <- chd[i, ]
  th1 <- sec_ang[[r$from_short]] + runif(1, -0.045, 0.045)
  th2 <- sec_ang[[r$to_short]]   + runif(1, -0.045, 0.045)
  r_c <- 0.81
  bez_list[[i]] <- tibble(
    x = c(r_c * sin(th1), 0, r_c * sin(th2)),
    y = c(r_c * cos(th1), 0, r_c * cos(th2)),
    cid = i,
    pfam_group = r$pfam_group,
    w = r$weight
  )
}
bez_df <- bind_rows(bez_list)

p2a <- ggplot() +
  ggforce::geom_bezier(
    data = bez_df,
    aes(x = x, y = y, group = cid, color = pfam_group, linewidth = w),
    alpha = 0.54
  ) +
  scale_linewidth_continuous(range = c(0.5, 1.7), guide = "none") +
  scale_color_manual(
    values = PFAM_COLS,
    name = "Shared Pfam",
    guide = guide_legend(nrow = 2, override.aes = list(linewidth = 1.8, alpha = 0.95))
  ) +
  ggforce::geom_arc_bar(
    data = sec,
    aes(x0 = 0, y0 = 0, r0 = 1.02, r = 1.16, start = a_start, end = a_end, fill = family),
    color = "#0F172A", linewidth = 0.28
  ) +
  scale_fill_manual(values = FAM_PAL, name = "Family", guide = guide_legend(nrow = 2)) +
  ggnewscale::new_scale_fill() +
  ggforce::geom_arc_bar(
    data = inner_ring,
    aes(x0 = 0, y0 = 0, r0 = 0.84, r = 0.98, start = a0, end = a1, fill = part),
    color = "#0F172A", linewidth = 0.2
  ) +
  scale_fill_manual(
    values = c("Ref GFF Captured" = "#003B99", "Missed by Ref GFF" = "#FF1E56"),
    name = "Track 2",
    guide = guide_legend(nrow = 1)
  ) +
  geom_text(
    data = sec,
    aes(x = lx, y = ly, label = lbl_txt, angle = ang_lbl, hjust = hj_lbl),
    size = 2.75, fontface = "bold", color = "#0F172A"
  ) +
  coord_fixed(xlim = c(-1.68, 1.68), ylim = c(-1.56, 1.62), clip = "off") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(0.14, "cm"),
    legend.margin = margin(1, 2, 1, 2),
    legend.title = element_text(size = 8.0, face = "bold"),
    legend.text = element_text(size = 7.6),
    legend.key.size = unit(0.28, "cm"),
    plot.margin = margin(2, 2, 2, 2)
  )

# Panel 2b: 4-Stage Alluvial Sankey Flow (Family -> Source -> Tier -> Class)
alv_plot <- alv %>%
  mutate(
    fam_lbl = recode(family, "Brassicaceae" = "Brassica.", "Cucurbitaceae" = "Cucurbit."),
    chem_lbl = recode(chem_class, "Phenylpropanoid" = "Phenolic"),
    tier = factor(tier, levels = c("Core", "Soft-core", "Shell", "Cloud")),
    source = factor(recode(source, "Non-Ref" = "Missed", "Ref" = "Ref GFF"), levels = c("Missed", "Ref GFF"))
  )

p2b <- ggplot(alv_plot, aes(axis1 = fam_lbl, axis2 = source, axis3 = tier, axis4 = chem_lbl, y = count)) +
  geom_alluvium(aes(fill = family), width = 0.31, alpha = 0.80, curve_type = "cubic", show.legend = FALSE) +
  geom_stratum(width = 0.31, fill = "#F8FAFC", color = "#0F172A", linewidth = 0.35) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.35, fontface = "bold", color = "#0F172A") +
  scale_fill_manual(values = FAM_PAL) +
  scale_x_discrete(limits = c("Family", "Origin", "Intact Tier", "Class"), expand = c(0.06, 0.04)) +
  labs(y = "Pan-MGC Loci (n = 931)", x = NULL) +
  theme_nature() +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank())

# Panel 2c: Vivid Sina + Violin Raincloud of Population CIS by Family & Origin
p2c <- ggplot(loci, aes(x = family, y = mean_cis * 100, fill = discovery_origin, color = discovery_origin)) +
  geom_violin(position = position_dodge(0.76), alpha = 0.38, trim = TRUE, linewidth = 0.35) +
  ggforce::geom_sina(position = position_dodge(0.76), size = 0.95, alpha = 0.72, maxwidth = 0.55) +
  geom_boxplot(position = position_dodge(0.76), width = 0.18, fill = "white", color = "#0F172A",
               outlier.shape = NA, linewidth = 0.35, show.legend = FALSE) +
  scale_fill_manual(
    values = c("Ref_Discovered" = "#0055D4", "NonRef_PanMGC" = "#FF1E56"),
    labels = c("Ref_Discovered" = "Ref GFF Captured", "NonRef_PanMGC" = "Missed by Ref GFF"),
    name = NULL
  ) +
  scale_color_manual(
    values = c("Ref_Discovered" = "#0055D4", "NonRef_PanMGC" = "#FF1E56"),
    labels = c("Ref_Discovered" = "Ref GFF Captured", "NonRef_PanMGC" = "Missed by Ref GFF"),
    name = NULL
  ) +
  labs(x = NULL, y = "Population CIS (%)") +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 22, hjust = 1, face = "bold"))

fig2 <- (p2a | (p2b / p2c + plot_layout(heights = c(0.54, 0.46)))) +
  plot_layout(widths = c(1.08, 1.0)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 14, color = "#0F172A"))

ggsave(file.path(FIG_DIR, "Fig2_SingleRef_BlindSpot_Atlas.pdf"), fig2, width = 12.8, height = 8.0, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "Fig2_SingleRef_BlindSpot_Atlas.png"), fig2, width = 12.8, height = 8.0, dpi = 340)
cat("Rendered Fig1 and Fig2!\n")
