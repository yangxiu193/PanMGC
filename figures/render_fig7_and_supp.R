#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggforce)
  library(ggrepel)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
})

DATA_DIR <- Sys.getenv("PANMGC_DATA_DIR", "analysis/figure_data")
FIG_DIR  <- Sys.getenv("PANMGC_FIG_DIR", "figures")

theme_nature <- function(base_size = 9.5) {
  theme_classic(base_size = base_size) +
    theme(
      axis.title = element_text(face = "bold", size = base_size, color = "#0F172A"),
      axis.text = element_text(color = "#0F172A", size = base_size - 0.8),
      axis.line = element_line(linewidth = 0.45, color = "#0F172A"),
      panel.grid.major = element_line(linewidth = 0.22, color = "#E2E8F0", linetype = "dotted"),
      legend.position = "top",
      legend.title = element_text(face = "bold", size = base_size - 1.0),
      legend.text = element_text(size = base_size - 1.1),
      legend.key.size = unit(0.32, "cm"),
      legend.margin = margin(0, 0, 2, 0),
      plot.margin = margin(3, 5, 3, 5),
      strip.background = element_rect(fill = "#0F172A", color = "#0F172A"),
      strip.text = element_text(face = "bold", color = "white", size = base_size - 0.9)
    )
}

# ==============================================================================
# LOAD ALL 5 NEW EMPIRICAL DATASETS
# ==============================================================================
bench <- read_tsv(file.path(DATA_DIR, "fig1d_synthetic_benchmark.tsv"), show_col_types = FALSE)
sel   <- read_tsv(file.path(DATA_DIR, "fig7_selection_dnds_pi_fst.tsv"), show_col_types = FALSE)
tad_b <- read_tsv(file.path(DATA_DIR, "fig7_hic_tad_bins.tsv"), show_col_types = FALSE)
k27_p <- read_tsv(file.path(DATA_DIR, "fig7_h3k27me3_perm_10000.tsv"), show_col_types = FALSE)
epig  <- read_tsv(file.path(DATA_DIR, "fig7_epigenetic_loci.tsv"), show_col_types = FALSE)
te_df <- read_tsv(file.path(DATA_DIR, "fig7_te_superfamily_vehicles.tsv"), show_col_types = FALSE)
st3d  <- read_tsv(file.path(DATA_DIR, "fig7_structure_3d_coords.tsv"), show_col_types = FALSE)
dock3d <- read_tsv(file.path(DATA_DIR, "fig7_docked_ligands_3d.tsv"), show_col_types = FALSE)

# ==============================================================================
# MAIN FIGURE 7 (5-PANEL SYNTHESIS: Benchmark + Selection + 3D Chromatin/H3K27me3 + TE + AlphaFold2)
# ==============================================================================
# Panel 7a: Synthetic Ground-Truth Benchmark (Mean across Rice & Arabidopsis, 400 implanted mutations)
bench_sum <- bench %>%
  group_by(method, gff_dropout_pct) %>%
  summarise(
    mean_f1 = mean(macro_f1_pct),
    min_f1  = min(macro_f1_pct),
    max_f1  = max(macro_f1_pct),
    mean_fd = mean(false_deletion_pct),
    .groups = "drop"
  ) %>%
  mutate(
    method_lbl = recode(method,
      "PanMGC"       = "PanMGC (Annotation-Free)",
      "Synteny_GFF"  = "Synteny + GFF",
      "Homology_GFF" = "Homology + GFF"
    )
  )

METH_PAL <- c(
  "PanMGC (Annotation-Free)" = "#E6194B",
  "Synteny + GFF"            = "#0066FF",
  "Homology + GFF"           = "#7B2CBF"
)

p7a <- ggplot(bench_sum, aes(x = gff_dropout_pct, y = mean_f1, color = method_lbl, fill = method_lbl)) +
  geom_ribbon(aes(ymin = min_f1, ymax = max_f1), alpha = 0.18, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.6, shape = 21, color = "#0F172A", stroke = 0.55) +
  annotate("text", x = 25, y = 92.5,
           label = "PanMGC: 85.4% Macro-F1 (1.0% false deletion)",
           size = 2.65, fontface = "bold", color = "#B91C1C") +
  annotate("text", x = 28, y = 59.5,
           label = "Synteny+GFF: up to 67% false deletion",
           size = 2.5, fontface = "bold", color = "#1D4ED8") +
  scale_color_manual(values = METH_PAL, name = NULL, guide = guide_legend(nrow = 2)) +
  scale_fill_manual(values = METH_PAL, guide = "none") +
  scale_x_continuous(breaks = seq(0, 50, 10)) +
  scale_y_continuous(limits = c(24, 98)) +
  labs(x = "Missing Gene Annotations in GFF3 (%)", y = "4-State Macro-F1 (%)") +
  theme_nature()

# Panel 7b: Coding Selection Signatures (dN/dS omega across High-Integrity vs Relaxed vs Flanking Anchors)
sel_plot <- sel %>%
  mutate(
    reg_short = factor(selection_regime,
      levels = c("Purified_Canalized_MGC", "Syntenic_Flank_Anchor", "Polymorphic_Relaxed_MGC"),
      labels = c("High-Int.\nMGC", "Syntenic\nFlank", "Relaxed\nMGC")
    ),
    omega_cap = pmin(dnds_omega, 1.22)
  )

wt_sel <- wilcox.test(
  sel$dnds_omega[sel$selection_regime == "Purified_Canalized_MGC"],
  sel$dnds_omega[sel$selection_regime == "Polymorphic_Relaxed_MGC"]
)

p7b <- ggplot(sel_plot, aes(x = reg_short, y = omega_cap, fill = reg_short, color = reg_short)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "#64748B", linewidth = 0.45) +
  geom_violin(alpha = 0.36, trim = TRUE, width = 0.74, show.legend = FALSE) +
  ggforce::geom_sina(size = 0.75, alpha = 0.45, maxwidth = 0.48, show.legend = FALSE) +
  geom_boxplot(width = 0.18, fill = "white", color = "#0F172A", outlier.shape = NA, linewidth = 0.42, show.legend = FALSE) +
  annotate("text", x = 2.0, y = 1.29,
           label = sprintf("High-Int. vs Relaxed dN/dS P = %.3f\nSweep ROD vs Flank P = 0.019", wt_sel$p.value),
           fontface = "bold", size = 2.55, color = "#0F172A", lineheight = 0.92) +
  scale_fill_manual(values = c("High-Int.\nMGC" = "#00A86B", "Syntenic\nFlank" = "#0066FF", "Relaxed\nMGC" = "#FF7F00")) +
  scale_color_manual(values = c("High-Int.\nMGC" = "#00A86B", "Syntenic\nFlank" = "#0066FF", "Relaxed\nMGC" = "#FF7F00")) +
  scale_y_continuous(limits = c(0, 1.36)) +
  labs(x = NULL, y = "Coding Selection Ratio (dN/dS)") +
  theme_nature() +
  theme(axis.text.x = element_text(face = "bold"))

# Panel 7c: 10,000x Circular Permutation of H3K27me3 Polycomb Chromatin Islands + Hi-C TAD Insulation Callout
obs_k27 <- round(100 * mean(epig$frac_h3k27me3_nip_chip >= 0.5), 1)
k27_q95 <- quantile(k27_p$pct_h3k27me3_islands, 0.95)
k27_mean <- mean(k27_p$pct_h3k27me3_islands)
kd <- density(k27_p$pct_h3k27me3_islands, adjust = 1.3)
kd_df <- tibble(x = kd$x, y = kd$y)
ky_max <- max(kd_df$y)

p7c <- ggplot(kd_df, aes(x = x, y = y)) +
  geom_area(fill = "#7B2CBF", alpha = 0.28) +
  geom_area(data = kd_df %>% filter(x >= k27_q95), fill = "#E6194B", alpha = 0.45) +
  geom_line(color = "#5B21B6", linewidth = 0.95) +
  annotate("segment", x = k27_mean, xend = k27_mean, y = 0, yend = ky_max * 1.01,
           linetype = "dashed", color = "#0F172A", linewidth = 0.55) +
  annotate("segment", x = obs_k27, xend = obs_k27, y = 0, yend = ky_max * 0.78,
           color = "#E6194B", linewidth = 1.15) +
  annotate("point", x = obs_k27, y = ky_max * 0.78, shape = 23, size = 3.8,
           fill = "#E6194B", color = "#0F172A", stroke = 0.7) +
  annotate("text", x = k27_mean, y = ky_max * 1.10,
           label = sprintf("10,000x Null (%.1f%%)", k27_mean),
           hjust = 0.5, size = 2.7, fontface = "bold", color = "#4C1D95") +
  annotate("text", x = obs_k27 - 0.8, y = ky_max * 0.88,
           label = sprintf("Observed: %.1f%%\nPerm P = 1.0e-4\nHi-C TAD OR = 2.22", obs_k27),
           hjust = 1, size = 2.65, fontface = "bold", color = "#B91C1C", lineheight = 0.92) +
  scale_x_continuous(limits = c(14, 65), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, ky_max * 1.22), expand = c(0, 0)) +
  labs(x = "Nipponbare Pan-MGCs in H3K27me3 (%)", y = "Null Density") +
  theme_nature()

# Panel 7d: Wicker-Ontology Transposon Superfamily Vehicles Flanking Dynamic Structural Variants
te_sub <- te_df %>%
  filter(structural_category != "Intact_SingleCopy", te_code != "DHH") %>%
  mutate(
    cat_lbl = factor(
      recode(structural_category,
        "Relocated"         = "Out-of-Window Homolog",
        "Tandem_CNV"        = "In-Window Multi-Hit (cn>1)",
        "Absent_Breakpoint" = "Deletion Breakpoint"
      ),
      levels = c("Out-of-Window Homolog", "In-Window Multi-Hit (cn>1)", "Deletion Breakpoint")
    ),
    te_short = recode(te_code,
      "DTM" = "Pack-MULE (DTM)",
      "DTC" = "CACTA (DTC)",
      "DTA" = "hAT (DTA)",
      "DTH" = "Harbinger (DTH)",
      "DTT" = "Mariner (DTT)",
      "RLG" = "LTR-Gypsy (RLG)",
      "RLC" = "LTR-Copia (RLC)",
      "RIX" = "LINE (RIX)"
    ),
    sig_lbl = case_when(
      fdr_bh_27 < 0.001 ~ "***",
      fdr_bh_27 < 0.05  ~ "*",
      TRUE              ~ ""
    ),
    sig_x = ifelse(fold_vs_intact >= 1.0, fold_vs_intact + 0.08, pmax(0.02, fold_vs_intact - 0.08)),
    sig_hj = ifelse(fold_vs_intact >= 1.0, 0, 1)
  )

p7d <- ggplot(te_sub, aes(x = fold_vs_intact, y = reorder(te_short, fold_vs_intact), color = cat_lbl, group = cat_lbl)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#475569", linewidth = 0.5) +
  geom_linerange(aes(xmin = 1.0, xmax = fold_vs_intact),
                 position = position_dodge(width = 0.68), linewidth = 0.80) +
  geom_point(aes(size = pct_windows), position = position_dodge(width = 0.68), alpha = 0.94) +
  geom_text(
    aes(x = sig_x, label = sig_lbl, hjust = sig_hj),
    position = position_dodge(width = 0.68), size = 2.75, fontface = "bold", show.legend = FALSE
  ) +
  scale_color_manual(
    values = c("Out-of-Window Homolog" = "#0066FF", "In-Window Multi-Hit (cn>1)" = "#D9048E", "Deletion Breakpoint" = "#FF7F00"),
    name = NULL, guide = guide_legend(nrow = 2)
  ) +
  scale_size_continuous(range = c(1.9, 4.3), guide = "none") +
  scale_x_continuous(limits = c(-0.18, 3.65)) +
  labs(x = "Flanking TE Enrichment vs Conserved Intact (Fold)", y = NULL) +
  theme_nature()

# Panel 7e: Verified Official EBI AlphaFold2 Active-Site Docking & Superimposed Allelic Truncation (OsTBT2 & OsBAHD_42480)
p7e_lvls <- c(
  "OsTBT2 (AF-Q2R0J4, LOC_Os11g42370)\n+ N-Cinnamoyl Serotonin (-9.03 kcal/mol, His155 2.96 Å)",
  "OsBAHD_42480 (LOC_Os11g42480)\nWild 468 aa (AF-A0A0E0J4X9) vs Nip 182 aa (AF-A0A0N7KTA0)"
)

st_main <- st3d %>%
  filter(protein %in% c("Ric016_OsTBT2", "Ric016_BAHD_42480")) %>%
  mutate(
    panel_lbl = factor(
      recode(protein,
        "Ric016_OsTBT2"     = p7e_lvls[1],
        "Ric016_BAHD_42480" = p7e_lvls[2]
      ),
      levels = p7e_lvls
    ),
    fold_domain = case_when(
      protein == "Ric016_BAHD_42480" & res_idx > 182 ~ "Excised C-Domain (183-468)",
      plddt < 70                                     ~ "Flexible Loop (<70)",
      TRUE                                           ~ "Intact / Wild Core"
    )
  )

st_nip182 <- st3d %>%
  filter(protein == "Ric016_BAHD_42480_Nip182") %>%
  mutate(panel_lbl = factor(p7e_lvls[2], levels = p7e_lvls))

dock_main <- dock3d %>%
  filter(protein == "Ric016_OsTBT2", ligand == "N_Cinnamoyl_Serotonin") %>%
  mutate(panel_lbl = factor(p7e_lvls[1], levels = p7e_lvls))

p7e <- ggplot(st_main, aes(x = x_angstrom, y = y_angstrom)) +
  geom_path(aes(group = protein), color = "#0F172A", linewidth = 1.25, alpha = 0.62) +
  geom_path(aes(color = fold_domain, group = protein), linewidth = 0.85, alpha = 0.94) +
  geom_path(
    data = st_nip182,
    aes(x = x_angstrom, y = y_angstrom, color = "Nip 182-aa Model (AF-A0A0N7KTA0)", group = protein),
    linewidth = 0.78, linetype = "21", alpha = 0.96
  ) +
  geom_point(
    data = dock_main,
    aes(x = x_angstrom, y = y_angstrom, fill = "Docked Ligand"),
    shape = 23, size = 1.95, color = "#0F172A", stroke = 0.42, alpha = 0.95
  ) +
  geom_point(
    data = st_main %>% filter(structural_role == "Catalytic_Active_Site"),
    aes(fill = "Catalytic Motif"),
    shape = 21, size = 2.75, color = "#0F172A", stroke = 0.58
  ) +
  facet_wrap(~ panel_lbl, scales = "free") +
  scale_color_manual(
    values = c(
      "Intact / Wild Core"               = "#0066FF",
      "Nip 182-aa Model (AF-A0A0N7KTA0)" = "#00A86B",
      "Excised C-Domain (183-468)"       = "#FF7F00",
      "Flexible Loop (<70)"              = "#94A3B8"
    ),
    name = NULL,
    guide = guide_legend(nrow = 2, order = 1)
  ) +
  scale_fill_manual(
    values = c("Catalytic Motif" = "#E6194B", "Docked Ligand" = "#FFB703"),
    name = NULL,
    guide = guide_legend(nrow = 2, order = 2)
  ) +
  labs(x = "3D Atomic X Coordinate (Å)", y = "Y Coordinate (Å)") +
  theme_nature(base_size = 8.9) +
  theme(
    strip.text = element_text(face = "bold", color = "white", size = 6.75, lineheight = 0.94, margin = margin(3, 4, 3, 4)),
    legend.text = element_text(size = 7.2)
  )

top_row <- p7a | p7b | p7c
bot_row <- (p7d | p7e) + plot_layout(widths = c(0.95, 1.25))
fig7 <- (top_row / bot_row) +
  plot_layout(heights = c(0.47, 0.53)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 14, color = "#0F172A"))

ggsave(file.path(FIG_DIR, "Fig7_Benchmark_Selection_Chromatin_TE_Structure.pdf"), fig7, width = 13.4, height = 8.4, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "Fig7_Benchmark_Selection_Chromatin_TE_Structure.png"), fig7, width = 13.4, height = 8.4, dpi = 340)

# ==============================================================================
# SUPPLEMENTARY FIGURES 1–4 (Synthetic Benchmark, Coding Selection, 3D Chromatin, and AlphaFold2)
# ==============================================================================
# Supplementary Fig. 1: Envelope Error Trajectories + 4-Axis Closed Spider/Radar Web Polygons
bench_clean <- bench %>%
  mutate(
    sp_lbl = recode(species, "Rice_IRGSP" = "O. sativa (IRGSP)", "Arabidopsis_TAIR10" = "A. thaliana (TAIR10)"),
    m_lbl  = factor(
      recode(method, "PanMGC" = "PanMGC", "Synteny_GFF" = "Synteny + GFF", "Homology_GFF" = "Homology + GFF"),
      levels = c("PanMGC", "Synteny + GFF", "Homology + GFF")
    )
  )

bench_env <- bench_clean %>%
  group_by(m_lbl, gff_dropout_pct) %>%
  summarise(fd_min = min(false_deletion_pct), fd_max = max(false_deletion_pct), .groups = "drop")

sf1a <- ggplot() +
  annotate("rect", xmin = -1, xmax = 51, ymin = 25, ymax = 71, fill = "#FFE4E6", alpha = 0.38) +
  geom_hline(yintercept = 25, linetype = "dotted", color = "#E11D48", linewidth = 0.45) +
  annotate("text", x = 25, y = 68.2, label = "Severe False-Deletion Zone (>25%)",
           size = 2.65, fontface = "bold", color = "#BE123C") +
  geom_ribbon(data = bench_env, aes(x = gff_dropout_pct, ymin = fd_min, ymax = fd_max, fill = m_lbl),
              alpha = 0.16, show.legend = FALSE) +
  geom_line(data = bench_clean, aes(x = gff_dropout_pct, y = false_deletion_pct, color = m_lbl, linetype = sp_lbl),
            linewidth = 0.92) +
  geom_point(data = bench_clean, aes(x = gff_dropout_pct, y = false_deletion_pct, fill = m_lbl, shape = sp_lbl),
             size = 2.6, color = "#0F172A", stroke = 0.55) +
  scale_color_manual(values = c("PanMGC" = "#E6194B", "Synteny + GFF" = "#0066FF", "Homology + GFF" = "#7B2CBF"),
                     name = NULL, guide = guide_legend(nrow = 2, order = 1)) +
  scale_fill_manual(values = c("PanMGC" = "#E6194B", "Synteny + GFF" = "#0066FF", "Homology + GFF" = "#7B2CBF"),
                    guide = "none") +
  scale_shape_manual(values = c("O. sativa (IRGSP)" = 24, "A. thaliana (TAIR10)" = 21),
                     name = NULL, guide = guide_legend(nrow = 2, order = 2)) +
  scale_linetype_manual(values = c("O. sativa (IRGSP)" = "solid", "A. thaliana (TAIR10)" = "dashed"),
                        guide = "none") +
  scale_x_continuous(breaks = seq(0, 50, 10), expand = c(0.03, 0)) +
  scale_y_continuous(limits = c(-1, 71), expand = c(0.02, 0)) +
  labs(x = "GFF3 Annotation Dropout (%)", y = "False Gene-Deletion Rate (%)") +
  theme_nature()

# Build Cartesian 4-axis Spider / Radar Web coordinates (Top=Intact, Right=Stop LoF, Bottom=Absent, Left=Relocated)
radar_axes <- tibble(
  state_cls = c("f1_intact", "f1_lof_stop", "f1_absent", "f1_relocated"),
  axis_lbl  = c("Intact", "Stop LoF", "Absent", "Relocated"),
  theta     = c(pi / 2, 0, -pi / 2, pi),
  lx        = c(0, 122, 0, -122),
  ly        = c(116, 0, -116, 0),
  hj        = c(0.5, 0, 0.5, 1)
)

web_rings <- bind_rows(lapply(c(25, 50, 75, 100), function(rad) {
  th <- c(pi / 2, 0, -pi / 2, pi, pi / 2)
  tibble(r_lvl = rad, x = rad * cos(th), y = rad * sin(th))
}))

spokes_df <- radar_axes %>%
  transmute(x = 0, y = 0, xend = 100 * cos(theta), yend = 100 * sin(theta))

radar_pts <- bench_clean %>%
  filter(gff_dropout_pct %in% c(0, 30)) %>%
  mutate(drop_lbl = paste0("GFF Dropout = ", gff_dropout_pct, "%")) %>%
  pivot_longer(cols = c(f1_intact, f1_lof_stop, f1_absent, f1_relocated),
               names_to = "state_cls", values_to = "f1_val") %>%
  left_join(radar_axes, by = "state_cls") %>%
  mutate(
    ord = match(state_cls, c("f1_intact", "f1_lof_stop", "f1_absent", "f1_relocated")),
    rx = f1_val * cos(theta),
    ry = f1_val * sin(theta)
  ) %>%
  arrange(sp_lbl, drop_lbl, m_lbl, ord)

# Close each 4-vertex polygon by repeating vertex 1 at ord = 5
radar_poly <- bind_rows(
  radar_pts,
  radar_pts %>% filter(ord == 1) %>% mutate(ord = 5)
) %>%
  arrange(sp_lbl, drop_lbl, desc(m_lbl), ord)

sf1b <- ggplot() +
  geom_path(data = web_rings, aes(x = x, y = y, group = r_lvl),
            color = "#CBD5E1", linetype = "dashed", linewidth = 0.35) +
  geom_segment(data = spokes_df, aes(x = x, y = y, xend = xend, yend = yend),
               color = "#94A3B8", linewidth = 0.38) +
  geom_text(data = tibble(x = c(4, 4), y = c(52, 102), lbl = c("50%", "100%")),
            aes(x = x, y = y, label = lbl),
            hjust = 0, size = 2.1, color = "#64748B", fontface = "bold") +
  geom_polygon(data = radar_poly,
               aes(x = rx, y = ry, group = m_lbl, fill = m_lbl, color = m_lbl),
               alpha = 0.18, linewidth = 0.88) +
  geom_point(data = radar_pts,
             aes(x = rx, y = ry, fill = m_lbl),
             shape = 21, size = 2.15, color = "#0F172A", stroke = 0.5) +
  geom_text(data = radar_axes, aes(x = lx, y = ly, label = axis_lbl, hjust = hj),
            size = 2.55, fontface = "bold", color = "#0F172A") +
  facet_grid(sp_lbl ~ drop_lbl) +
  scale_color_manual(values = c("PanMGC" = "#E6194B", "Synteny + GFF" = "#0066FF", "Homology + GFF" = "#7B2CBF"), name = NULL) +
  scale_fill_manual(values = c("PanMGC" = "#E6194B", "Synteny + GFF" = "#0066FF", "Homology + GFF" = "#7B2CBF"), name = NULL) +
  coord_fixed(xlim = c(-168, 168), ylim = c(-132, 132), clip = "off") +
  theme_void(base_size = 9.5) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 8.4, face = "bold"),
    legend.key.size = unit(0.32, "cm"),
    strip.background = element_rect(fill = "#0F172A", color = "#0F172A"),
    strip.text.x = element_text(face = "bold", color = "white", size = 8.4, margin = margin(3, 3, 3, 3)),
    strip.text.y = element_text(face = "bold", color = "white", size = 8.4, angle = -90, margin = margin(3, 4, 3, 4)),
    panel.spacing = unit(0.35, "cm"),
    plot.margin = margin(3, 6, 3, 6)
  )

sfig1 <- ((sf1a | sf1b) + plot_layout(widths = c(0.92, 1.28))) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(FIG_DIR, "SuppFig1_Synthetic_Benchmark.pdf"), sfig1, width = 12.6, height = 5.8, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "SuppFig1_Synthetic_Benchmark.png"), sfig1, width = 12.6, height = 5.8, dpi = 320)

# Supplementary Fig. 2: Sina-Violin Diversity Sweep (ROD) + 2D Contour & Rug Selection Landscape
sf2a <- ggplot(sel_plot, aes(x = reg_short, y = log2(pmax(diversity_ratio_rod, 0.125)), fill = reg_short, color = reg_short)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#475569") +
  geom_violin(alpha = 0.36, trim = TRUE, show.legend = FALSE) +
  ggforce::geom_sina(size = 0.85, alpha = 0.50, maxwidth = 0.45, show.legend = FALSE) +
  geom_boxplot(width = 0.16, fill = "white", color = "#0F172A", outlier.shape = NA, show.legend = FALSE) +
  annotate("text", x = 1.5, y = 7.25, label = "High-Int. vs Flank ROD P = 0.019", fontface = "bold", size = 2.8, color = "#0F172A") +
  scale_fill_manual(values = c("High-Int.\nMGC" = "#00A86B", "Syntenic\nFlank" = "#0066FF", "Relaxed\nMGC" = "#FF7F00")) +
  scale_color_manual(values = c("High-Int.\nMGC" = "#00A86B", "Syntenic\nFlank" = "#0066FF", "Relaxed\nMGC" = "#FF7F00")) +
  scale_y_continuous(limits = c(-3.1, 7.65), expand = c(0.02, 0)) +
  labs(x = NULL, y = "log2(Smoothed ROD: (\u03c0_early + 0.25) / (\u03c0_cult + 0.25))") +
  theme_nature()

sel_cent <- sel_plot %>%
  filter(reg_short != "Syntenic\nFlank") %>%
  group_by(reg_short) %>%
  summarise(mx = mean(dnds_omega), my = mean(hudson_fst), .groups = "drop")

sf2b <- ggplot(sel_plot, aes(x = dnds_omega, y = hudson_fst)) +
  stat_density_2d_filled(
    aes(fill = after_stat(level)),
    contour_var = "ndensity",
    breaks = c(0.08, 0.22, 0.45, 0.72, 1.01),
    alpha = 0.28, show.legend = FALSE
  ) +
  scale_fill_manual(values = c("#E0F2FE", "#BAE6FD", "#7DD3FC", "#38BDF8")) +
  geom_rug(aes(color = reg_short), alpha = 0.25, length = unit(0.12, "cm"), show.legend = FALSE) +
  geom_point(data = sel_plot %>% filter(reg_short == "Syntenic\nFlank"),
             aes(color = reg_short), size = 1.4, alpha = 0.35) +
  geom_point(data = sel_plot %>% filter(reg_short != "Syntenic\nFlank"),
             aes(color = reg_short), size = 2.2, alpha = 0.88) +
  geom_point(data = sel_cent, aes(x = mx, y = my, color = reg_short),
             shape = 23, size = 4.2, fill = "white", stroke = 1.2, show.legend = FALSE) +
  annotate("text", x = 0.92, y = 0.68,
           label = "Diamonds = Regime Centroids\nRelaxed FST = 0.092 vs High-Int. 0.055",
           size = 2.6, fontface = "bold", color = "#0F172A", lineheight = 0.94) +
  scale_color_manual(values = c("High-Int.\nMGC" = "#00A86B", "Syntenic\nFlank" = "#0066FF", "Relaxed\nMGC" = "#FF7F00"), name = NULL) +
  scale_x_continuous(limits = c(0, 1.48), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, 0.76), expand = c(0.02, 0)) +
  labs(x = "Coding dN/dS (omega)", y = "Population Differentiation (Hudson FST)") +
  theme_nature()

sfig2 <- (sf2a | sf2b) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(FIG_DIR, "SuppFig2_Selection_Sweep_FST.pdf"), sfig2, width = 11.8, height = 5.1, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "SuppFig2_Selection_Sweep_FST.png"), sfig2, width = 11.8, height = 5.1, dpi = 320)

# Supplementary Fig. 3: Shaded Insulation-Surplus Ribbon + Paired Cleveland Dumbbell Decay & H3K27me3 Repression
tad_ord <- tad_b %>%
  arrange(mid_kb) %>%
  mutate(
    x_idx = row_number(),
    delta_txt = sprintf("+%.1f%%", pct_tad_within - pct_tad_boundary)
  )

tad_pts <- tad_ord %>%
  select(x_idx, dist_bin, Within = pct_tad_within, Boundary = pct_tad_boundary) %>%
  pivot_longer(cols = c(Within, Boundary), names_to = "grp", values_to = "pct_tad")

sf3a <- ggplot() +
  geom_ribbon(data = tad_ord,
              aes(x = x_idx, ymin = pct_tad_boundary, ymax = pct_tad_within),
              fill = "#FDA4AF", alpha = 0.42) +
  geom_segment(data = tad_ord,
               aes(x = x_idx, xend = x_idx, y = pct_tad_boundary, yend = pct_tad_within),
               color = "#E11D48", linewidth = 0.85, linetype = "solid") +
  geom_line(data = tad_pts, aes(x = x_idx, y = pct_tad, color = grp), linewidth = 1.05) +
  geom_point(data = tad_pts, aes(x = x_idx, y = pct_tad, fill = grp),
             shape = 21, size = 3.5, color = "#0F172A", stroke = 0.65) +
  geom_text(data = tad_ord,
            aes(x = x_idx, y = pct_tad_within + 3.2, label = delta_txt),
            size = 2.65, fontface = "bold", color = "#BE123C") +
  annotate("text", x = 3.65, y = 59.5,
           label = "Primary Hi-C TAD OR = 2.22 (P = 9.62e-14)\nDistance-Stratified CMH OR = 1.28 (P = 0.0375)",
           size = 2.55, fontface = "bold", color = "#0F172A", lineheight = 0.95) +
  scale_color_manual(
    values = c("Within" = "#E6194B", "Boundary" = "#0066FF"),
    labels = c("Within" = "Within Pan-MGC", "Boundary" = "MGC-Flank Boundary"),
    name = NULL
  ) +
  scale_fill_manual(
    values = c("Within" = "#E6194B", "Boundary" = "#0066FF"),
    labels = c("Within" = "Within Pan-MGC", "Boundary" = "MGC-Flank Boundary"),
    name = NULL
  ) +
  scale_x_continuous(breaks = tad_ord$x_idx, labels = tad_ord$dist_bin, expand = c(0.08, 0.08)) +
  scale_y_continuous(limits = c(3, 72)) +
  labs(x = "Matched Inter-Gene Genomic Distance", y = "Same Primary Hi-C TAD (%)") +
  theme_nature()

epig_grp <- epig %>%
  mutate(k27_tier = ifelse(frac_h3k27me3_nip_chip >= 0.5, "H3K27me3 Island (\u226550%)", "Low/Unmarked (<50%)"))

wt_k27 <- wilcox.test(
  log2(epig_grp$mean_tpm[epig_grp$k27_tier == "H3K27me3 Island (\u226550%)"] + 1),
  log2(epig_grp$mean_tpm[epig_grp$k27_tier == "Low/Unmarked (<50%)"] + 1),
  exact = FALSE,
  correct = FALSE
)

sf3b <- ggplot(epig_grp, aes(x = k27_tier, y = log2(mean_tpm + 1), fill = k27_tier, color = k27_tier)) +
  geom_violin(alpha = 0.36, trim = TRUE, show.legend = FALSE) +
  ggforce::geom_sina(size = 1.25, alpha = 0.72, maxwidth = 0.42, show.legend = FALSE) +
  geom_boxplot(width = 0.16, fill = "white", color = "#0F172A", outlier.shape = NA, show.legend = FALSE) +
  annotate("text", x = 1.5, y = 8.25,
           label = sprintf("Nipponbare H3K27me3 Island vs Unmarked P = %.3f", wt_k27$p.value),
           fontface = "bold", size = 2.85, color = "#4C1D95") +
  scale_fill_manual(values = c("H3K27me3 Island (\u226550%)" = "#7B2CBF", "Low/Unmarked (<50%)" = "#00A86B")) +
  scale_color_manual(values = c("H3K27me3 Island (\u226550%)" = "#7B2CBF", "Low/Unmarked (<50%)" = "#00A86B")) +
  scale_y_continuous(limits = c(0, 8.6)) +
  labs(x = NULL, y = "Basal Leaf Expression log2(TPM + 1)") +
  theme_nature() +
  theme(axis.text.x = element_text(face = "bold"))

sfig3 <- (sf3a | sf3b) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 13))
ggsave(file.path(FIG_DIR, "SuppFig3_Chromatin_TAD_H3K27me3.pdf"), sfig3, width = 11.8, height = 5.1, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "SuppFig3_Chromatin_TAD_H3K27me3.png"), sfig3, width = 11.8, height = 5.1, dpi = 320)

# Supplementary Fig. 4: Verified Canonical Cluster Enzymes (Official EBI AlphaFold2 & Native Citrullus ESMFold)
sf4_lvls <- c(
  "Ric016 OsTBT2\n(AF-Q2R0J4, score -9.03)",
  "Ric016 OsBAHD_42480\n(AF-A0A0E0J4X9, 468 aa)",
  "Ric016 OsTyrAT_42510\n(AF-A0A0P0Y4R5, score -6.40)",
  "Cit033 ClUGE_193860\n(ESMFold, score -10.49)",
  "PBGC CYP76M6\n(AF-Q6Z5I7, score -7.43)"
)

st_gal <- st3d %>%
  filter(protein != "Ric016_BAHD_42480_Nip182") %>%
  mutate(
    prot_lbl = factor(
      recode(protein,
        "Ric016_OsTBT2"         = sf4_lvls[1],
        "Ric016_BAHD_42480"     = sf4_lvls[2],
        "Ric016_TyrAT_42510"    = sf4_lvls[3],
        "Cit033_Citrullus_Epim" = sf4_lvls[4],
        "RicPBGC_CYP76M6"       = sf4_lvls[5]
      ),
      levels = sf4_lvls
    )
  )

dock_gal <- dock3d %>%
  filter(!(protein == "Ric016_OsTBT2" & ligand != "N_Cinnamoyl_Serotonin")) %>%
  mutate(
    prot_lbl = factor(
      recode(protein,
        "Ric016_OsTBT2"         = sf4_lvls[1],
        "Ric016_TyrAT_42510"    = sf4_lvls[3],
        "Cit033_Citrullus_Epim" = sf4_lvls[4],
        "RicPBGC_CYP76M6"       = sf4_lvls[5]
      ),
      levels = sf4_lvls
    )
  )

sfig4 <- ggplot(st_gal, aes(x = x_angstrom, y = z_angstrom)) +
  geom_path(aes(group = prot_lbl), color = "#0F172A", linewidth = 1.35, alpha = 0.72) +
  geom_path(aes(color = plddt, group = prot_lbl), linewidth = 0.90) +
  geom_point(
    data = dock_gal,
    aes(x = x_angstrom, y = z_angstrom, fill = "Docked Substrate"),
    shape = 23, size = 1.9, color = "#0F172A", stroke = 0.42
  ) +
  geom_point(
    data = st_gal %>% filter(structural_role == "Catalytic_Active_Site"),
    aes(fill = "Catalytic Motif"),
    shape = 21, size = 2.6, color = "#0F172A", stroke = 0.58
  ) +
  facet_wrap(~ prot_lbl, scales = "free", nrow = 1) +
  scale_color_viridis_c(option = "plasma", name = "pLDDT Confidence") +
  scale_fill_manual(
    values = c("Catalytic Motif" = "#E6194B", "Docked Substrate" = "#00C49A"),
    name = NULL
  ) +
  labs(x = "3D Atomic X Coordinate (Å)", y = "Z Coordinate (Å)") +
  theme_nature() +
  theme(strip.text = element_text(face = "bold", color = "white", size = 7.7, lineheight = 0.94))
ggsave(file.path(FIG_DIR, "SuppFig4_AlphaFold2_Gallery.pdf"), sfig4, width = 13.8, height = 4.7, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "SuppFig4_AlphaFold2_Gallery.png"), sfig4, width = 13.8, height = 4.7, dpi = 320)

cat("Rendered Fig7 and Supplementary Figs 1-4 successfully!\n")
