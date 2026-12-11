#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggforce)
  library(ggalluvial)
  library(ggridges)
  library(ggrepel)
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
      plot.margin = margin(3, 5, 3, 5),
      strip.background = element_rect(fill = "#0F172A", color = "#0F172A"),
      strip.text = element_text(face = "bold", color = "white", size = base_size - 0.8)
    )
}

# ==============================================================================
# FIGURE 3: Hull Volcano + Real Synteny Ribbon Loci + Alluvial + GJ/XI Contour
# ==============================================================================
dom <- read_tsv(file.path(DATA_DIR, "fig3_domestication_volcano.tsv"), show_col_types = FALSE) %>%
  mutate(
    direction = ifelse(direction == "UP_Canalized", "UP_Elevated", direction),
    neg_fdr = pmin(-log10(pmax(fdr, 1e-15)), 15),
    delta_pct = delta_intact * 100,
    short_id = gsub("^PMGC_|^CTRL_", "", locus_id),
    short_id = gsub("citrullus_", "Cit", gsub("rice_", "Ric", gsub("tomato_", "Tom", gsub("vitis_", "Vit", gsub("barley_", "Bar", short_id))))),
    cx_short = sub(" \\(.*", "", label)
  )

top_dom <- dom %>%
  filter(short_id %in% c(
    "Cit033", "Cit066", "Cit028", "Cit024",
    "Ric028", "Ric077", "Ric042", "Ric051",
    "Vit093", "Vit007", "Tom036", "Tom110"
  ))

p3a <- ggplot(dom, aes(x = delta_pct, y = neg_fdr)) +
  ggforce::geom_mark_hull(
    data = dom %>% filter(direction != "Neutral"),
    aes(fill = direction, color = direction),
    concavity = 4, expand = unit(2.2, "mm"), radius = unit(2, "mm"), alpha = 0.14, linewidth = 0.4, show.legend = FALSE
  ) +
  geom_hline(yintercept = 2, linetype = "dashed", color = "#64748B", linewidth = 0.4) +
  geom_vline(xintercept = c(-10, 10), linetype = "dashed", color = "#64748B", linewidth = 0.4) +
  geom_point(aes(color = direction, shape = cx_short), size = 2.45, alpha = 0.9) +
  geom_text_repel(
    data = top_dom,
    aes(label = short_id, color = direction),
    nudge_x = case_when(
      top_dom$short_id == "Cit033" ~ -18,
      top_dom$short_id == "Cit066" ~ -20,
      top_dom$short_id == "Vit093" ~ -24,
      top_dom$short_id == "Tom036" ~ -24,
      top_dom$short_id == "Ric028" ~ -18,
      top_dom$short_id == "Ric077" ~ -38,
      top_dom$short_id == "Ric042" ~ -10,
      top_dom$short_id == "Ric051" ~  16,
      top_dom$short_id == "Cit028" ~  16,
      top_dom$short_id == "Cit024" ~  24,
      top_dom$short_id == "Vit007" ~  24,
      top_dom$short_id == "Tom110" ~  26,
      TRUE ~ ifelse(top_dom$delta_pct < 0, -14, 14)
    ),
    nudge_y = case_when(
      top_dom$short_id == "Cit033" ~  2.4,
      top_dom$short_id == "Cit066" ~ -1.8,
      top_dom$short_id == "Vit093" ~  0.9,
      top_dom$short_id == "Tom036" ~ -0.4,
      top_dom$short_id == "Ric028" ~  1.6,
      top_dom$short_id == "Ric077" ~ -0.3,
      top_dom$short_id == "Ric042" ~  1.7,
      top_dom$short_id == "Ric051" ~  1.6,
      top_dom$short_id == "Cit028" ~  0.8,
      top_dom$short_id == "Cit024" ~  1.4,
      top_dom$short_id == "Vit007" ~ -0.4,
      top_dom$short_id == "Tom110" ~ -2.0,
      TRUE ~ 0.5
    ),
    size = 2.75, fontface = "bold", max.overlaps = 30,
    box.padding = 0.35, point.padding = 0.30, min.segment.length = 0.05,
    segment.size = 0.35, force = 2.5, seed = 42,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = c("DOWN_Dismantled" = "#0055D4", "Neutral" = "#94A3B8", "UP_Elevated" = "#E6194B"),
    labels = c(
      "DOWN_Dismantled" = sprintf("Crop-Decreased (%d)", sum(dom$direction == "DOWN_Dismantled")),
      "Neutral"         = "Neutral",
      "UP_Elevated"     = sprintf("Crop-Elevated (%d)", sum(dom$direction == "UP_Elevated"))
    ),
    name = NULL
  ) +
  scale_fill_manual(values = c("DOWN_Dismantled" = "#0055D4", "UP_Elevated" = "#E6194B")) +
  scale_shape_manual(values = c(16, 17, 15, 18, 8, 3, 7), name = NULL) +
  scale_x_continuous(limits = c(-112, 114)) +
  scale_y_continuous(limits = c(-0.4, 17.6)) +
  labs(x = "Crop minus Wild Intact (%)", y = expression(-log[10](FDR)~"(capped at 15)")) +
  theme_nature() +
  theme(legend.box = "vertical", legend.spacing.y = unit(0.03, "cm"))

# Panel 3b: Real Gene-Arrow + Bezier Synteny Ribbons on Flagship DOWN (Cit033) & UP (Ric051)
sg <- read_tsv(file.path(DATA_DIR, "fig3_synteny_genes.tsv"), show_col_types = FALSE)
sl <- read_tsv(file.path(DATA_DIR, "fig3_synteny_links.tsv"), show_col_types = FALSE)

build_locus_synteny_df <- function(lid_target, panel_tag) {
  g_sub <- sg %>% filter(locus_id == lid_target)
  l_sub <- sl %>% filter(locus_id == lid_target)
  polys <- list()
  for (i in seq_len(nrow(g_sub))) {
    r <- g_sub[i, ]
    yv <- ifelse(r$track == "Wild", 2.0, 1.0)
    w <- r$x_end - r$x_start
    tip <- min(w * 0.36, 0.9)
    if (r$strand >= 0) {
      xs <- c(r$x_start, r$x_end - tip, r$x_end, r$x_end - tip, r$x_start)
    } else {
      xs <- c(r$x_end, r$x_start + tip, r$x_start, r$x_start + tip, r$x_end)
    }
    ys <- c(yv - 0.18, yv - 0.18, yv, yv + 0.18, yv + 0.18)
    polys[[i]] <- tibble(panel = panel_tag, grp = paste0(lid_target, "_", i),
                         x = xs, y = ys, state = r$visual_state)
  }
  ribs <- list()
  for (j in seq_len(nrow(l_sub))) {
    lr <- l_sub[j, ]
    xm <- lr$x_mid
    t_s <- seq(0, 1, length.out = 18)
    yy <- c(1.80 - 0.62 * t_s, rev(1.80 - 0.62 * t_s))
    xx <- c(rep(xm - 0.85, 18), rep(xm + 0.85, 18))
    ribs[[j]] <- tibble(panel = panel_tag, rgrp = paste0(lid_target, "_r", j),
                        x = xx, y = yy, rrole = lr$role)
  }
  list(polys = bind_rows(polys), ribs = bind_rows(ribs))
}

syn1 <- build_locus_synteny_df("PMGC_citrullus_033", "Cit033 (DOWN: 78.6% \u2192 0% Intact)")
syn2 <- build_locus_synteny_df("PMGC_rice_051",      "Ric051 (UP: 50.3% \u2192 100% Intact)")
syn_polys <- bind_rows(syn1$polys, syn2$polys)
syn_ribs  <- bind_rows(syn1$ribs, syn2$ribs)

p3b <- ggplot() +
  geom_polygon(data = syn_ribs, aes(x = x, y = y, group = rgrp, fill = rrole), alpha = 0.28, show.legend = FALSE) +
  scale_fill_manual(values = c("Anchor" = "#93C5FD", "Enzyme" = "#6EE7B7")) +
  ggnewscale::new_scale_fill() +
  geom_hline(yintercept = c(1.0, 2.0), color = "#334455", linewidth = 0.55) +
  geom_polygon(data = syn_polys, aes(x = x, y = y, group = grp, fill = state), color = "#0F172A", linewidth = 0.26) +
  facet_wrap(~ panel, ncol = 1, scales = "free_x") +
  scale_fill_manual(
    values = c(
      "Anchor"        = "#1E3A8A",
      "Intact_Enzyme" = "#00A86B",
      "LoF_Enzyme"    = "#FF7F00",
      "Wild_Partial"  = "#D9048E"
    ),
    labels = c("Anchor" = "Anchor", "Intact_Enzyme" = "Intact Enzyme",
               "LoF_Enzyme" = "Nonsense LoF", "Wild_Partial" = "Segregating PAV"),
    name = NULL,
    guide = guide_legend(nrow = 1)
  ) +
  scale_y_continuous(breaks = c(1.0, 2.0), labels = c("Crop", "Wild"), limits = c(0.65, 2.35)) +
  labs(x = "Ordered Syntenic Gene Track (Anchors + Core Cluster; Not to Physical Scale)", y = NULL) +
  theme_nature() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank())

# Panel 3c: Smooth Alluvial State-Transition Flows (Wild -> Domesticated across DOWN vs UP Cohorts)
sh <- read_tsv(file.path(DATA_DIR, "fig3_showcase_haplotypes.tsv"), show_col_types = FALSE) %>%
  mutate(direction = ifelse(direction == "UP_Canalized", "UP_Elevated", direction)) %>%
  group_by(direction, population, state) %>%
  summarise(mean_pct = mean(fraction) * 100, .groups = "drop") %>%
  mutate(
    cohort = ifelse(
      direction == "UP_Elevated",
      sprintf("Crop-Elevated (n = %d)", sum(dom$direction == "UP_Elevated")),
      sprintf("Crop-Decreased (n = %d)", sum(dom$direction == "DOWN_Dismantled"))
    ),
    population = factor(population, levels = c("Wild", "Domesticated"), labels = c("Wild", "Crop")),
    state = factor(state, levels = c("intact", "lof", "partial", "absent"))
  )

p3c <- ggplot(sh, aes(x = population, stratum = state, alluvium = state, y = mean_pct, fill = state)) +
  geom_flow(alpha = 0.78, curve_type = "cubic", width = 0.36) +
  geom_stratum(width = 0.36, color = "#0F172A", linewidth = 0.3) +
  facet_wrap(~ cohort) +
  scale_fill_manual(
    values = c("intact" = "#00A86B", "lof" = "#FF7F00", "partial" = "#7B2CBF", "absent" = "#00B4D8"),
    labels = c("intact" = "Intact", "lof" = "LoF", "partial" = "Partial", "absent" = "Absent"),
    name = NULL
  ) +
  scale_x_discrete(expand = c(0.12, 0.12)) +
  labs(x = NULL, y = "Mean Haplotype Share (%)") +
  theme_nature()

# Panel 3d: 2D Density Contour + Japonica vs Indica Mirror-Symmetric Partitioning
subp <- read_tsv(file.path(DATA_DIR, "fig3_rice_gj_xi_divergence.tsv"), show_col_types = FALSE) %>%
  mutate(
    delta_pct = delta_gj_minus_xi * 100,
    bias = case_when(
      fdr < 0.01 & delta_pct > 15  ~ "Japonica (15)",
      fdr < 0.01 & delta_pct < -15 ~ "Indica (14)",
      TRUE                         ~ "Shared"
    ),
    short_r = gsub("^PMGC_rice_|^CTRL_rice_", "", locus_id)
  )

top_sub <- subp %>% filter(bias != "Shared") %>% slice_max(order_by = abs(delta_pct), n = 8)

p3d <- ggplot(subp, aes(x = xi_frac * 100, y = gj_frac * 100)) +
  stat_density_2d_filled(
    aes(fill = after_stat(level)),
    contour_var = "ndensity",
    breaks = c(0.10, 0.25, 0.45, 0.70, 1.01),
    alpha = 0.36,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = c("#E0F2FE", "#BAE6FD", "#7DD3FC", "#38BDF8")) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#0F172A", linewidth = 0.5) +
  geom_point(aes(color = bias), size = 2.4, alpha = 0.92) +
  geom_text_repel(
    data = top_sub, aes(label = short_r, color = bias),
    size = 2.7, fontface = "bold", max.overlaps = 18,
    box.padding = 0.38, point.padding = 0.28, seed = 42, show.legend = FALSE
  ) +
  scale_color_manual(
    values = c("Japonica (15)" = "#00A86B", "Indica (14)" = "#E6194B", "Shared" = "#64748B"),
    name = NULL
  ) +
  scale_x_continuous(limits = c(-3, 103)) +
  scale_y_continuous(limits = c(-3, 104)) +
  labs(x = "Indica (XI) Intact (%)", y = "Japonica (GJ) Intact (%)") +
  theme_nature()

fig3 <- (p3a | p3b) / (p3c | p3d) +
  plot_layout(heights = c(0.52, 0.48)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 14, color = "#0F172A"))

ggsave(file.path(FIG_DIR, "Fig3_Bidirectional_Domestication.pdf"), fig3, width = 12.6, height = 8.2, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "Fig3_Bidirectional_Domestication.png"), fig3, width = 12.6, height = 8.2, dpi = 340)

# ==============================================================================
# FIGURE 4: Ternary Simplex Phase Space + Subtelomere Ridges + Tandem-CNV Quadrant
# ==============================================================================
tern <- read_tsv(file.path(DATA_DIR, "fig4_ternary_12cx.tsv"), show_col_types = FALSE)

# Equilateral ternary coordinates:
# Bottom-left (0, 0) = Local Deletion (A = p_absent)
# Bottom-right (1, 0) = Nonsense LoF + Truncation (B = p_lof_trunc)
# Top Apex (0.5, sqrt(3)/2) = Inter-Chromosomal Relocation (C = p_reloc)
h_tri <- sqrt(3) / 2
tri_xy <- function(a, b, c) {
  tibble(x = 0.5 * (2 * b + c), y = h_tri * c)
}

tern <- tern %>%
  mutate(
    tx = 0.5 * (2 * p_lof_trunc + p_reloc),
    ty = h_tri * p_reloc
  )

# Build 20% internal gridlines for ternary triangle
grid_segs <- list()
for (f in c(0.2, 0.4, 0.6, 0.8)) {
  # Constant C = f: from (A=1-f, B=0, C=f) to (A=0, B=1-f, C=f)
  p1 <- tri_xy(1 - f, 0, f); p2 <- tri_xy(0, 1 - f, f)
  # Constant A = f: from (A=f, B=1-f, C=0) to (A=f, B=0, C=1-f)
  p3 <- tri_xy(f, 1 - f, 0); p4 <- tri_xy(f, 0, 1 - f)
  # Constant B = f: from (A=1-f, B=f, C=0) to (A=0, B=f, C=1-f)
  p5 <- tri_xy(1 - f, f, 0); p6 <- tri_xy(0, f, 1 - f)
  grid_segs[[length(grid_segs) + 1]] <- bind_rows(
    tibble(x = p1$x, y = p1$y, xend = p2$x, yend = p2$y),
    tibble(x = p3$x, y = p3$y, xend = p4$x, yend = p4$y),
    tibble(x = p5$x, y = p5$y, xend = p6$x, yend = p6$y)
  )
}
grid_df <- bind_rows(grid_segs)
tri_border <- tibble(x = c(0, 1, 0.5, 0), y = c(0, 0, h_tri, 0))

REGIME_COLS <- c(
  "Out-of-Window Homolog" = "#0066FF",
  "Natural Deletion"      = "#7B2CBF",
  "Bottleneck Nonsense"   = "#E6194B"
)

p4a <- ggplot() +
  geom_polygon(data = tri_border, aes(x = x, y = y), fill = "#F8FAFC", color = "#0F172A", linewidth = 0.8) +
  geom_segment(data = grid_df, aes(x = x, y = y, xend = xend, yend = yend),
               color = "#CBD5E1", linetype = "dashed", linewidth = 0.35) +
  ggforce::geom_mark_hull(
    data = tern %>% filter(macro_regime == "Out-of-Window Homolog"),
    aes(x = tx, y = ty), fill = "#0066FF", color = "#0066FF",
    concavity = 5, expand = unit(3, "mm"), alpha = 0.14, linewidth = 0.45
  ) +
  geom_point(
    data = tern,
    aes(x = tx, y = ty, fill = family, size = log10(total_calls)),
    shape = 21, color = "#0F172A", stroke = 0.65, alpha = 0.94
  ) +
  geom_text_repel(
    data = tern,
    aes(x = tx, y = ty, label = short),
    nudge_x = case_when(
      tern$short == "Soybean"     ~ -0.38,
      tern$short == "Melon"       ~ -0.34,
      tern$short == "B. oleracea" ~ -0.39,
      tern$short == "Rice"        ~ -0.40,
      tern$short == "Barley"      ~ -0.38,
      tern$short == "Tomato"      ~ -0.42,
      tern$short == "B. rapa"     ~  0.32,
      tern$short == "Vitis"       ~  0.36,
      tern$short == "Cucumber"    ~  0.24,
      tern$short == "Sorghum"     ~  0.46,
      TRUE ~ 0.0
    ),
    nudge_y = case_when(
      tern$short == "Soybean"     ~  0.05,
      tern$short == "Melon"       ~  0.03,
      tern$short == "B. oleracea" ~  0.03,
      tern$short == "Rice"        ~ -0.02,
      tern$short == "Barley"      ~ -0.07,
      tern$short == "Tomato"      ~ -0.03,
      tern$short == "Sorghum"     ~  0.01,
      tern$short %in% c("Arabidopsis", "Watermelon") ~ 0.06,
      TRUE ~ 0.01
    ),
    size = 2.95, fontface = "bold", color = "#0F172A",
    box.padding = 0.25, point.padding = 0.30, force = 1.6,
    min.segment.length = 0.02, segment.color = "#475569", segment.size = 0.35,
    seed = 42, max.overlaps = 30
  ) +
  annotate("text", x = 0.5, y = h_tri + 0.055, label = "Out-of-Window Homolog (100%)",
           fontface = "bold", size = 3.2, color = "#0055D4") +
  annotate("text", x = -0.04, y = -0.055, label = "Local Deletion (100%)",
           hjust = 0, fontface = "bold", size = 3.1, color = "#7B2CBF") +
  annotate("text", x = 1.04, y = -0.055, label = "Nonsense LoF / Trunc (100%)",
           hjust = 1, fontface = "bold", size = 3.1, color = "#E6194B") +
  scale_fill_manual(values = FAM_PAL, name = "Family", guide = guide_legend(nrow = 2, override.aes = list(size = 3.5))) +
  scale_size_continuous(range = c(3.2, 6.8), guide = "none") +
  coord_fixed(xlim = c(-0.28, 1.24), ylim = c(-0.09, h_tri + 0.09), clip = "off") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 8.4, face = "bold"),
    legend.text = element_text(size = 8.0),
    legend.key.size = unit(0.32, "cm"),
    plot.margin = margin(4, 6, 4, 6)
  )

# Panel 4b: Saturated Horizon Ridge Curves of Subtelomeric Enrichment
st_df <- read_tsv(file.path(DATA_DIR, "fig4_subtelomere_te.tsv"), show_col_types = FALSE) %>%
  mutate(
    cx_short = sub(" \\(.*", "", label),
    category = factor(category, levels = c("Genome_Background", "Conserved_MGC", "Polymorphic_MGC"))
  )

p4b <- ggplot(st_df, aes(x = rel_dist_from_telomere, y = cx_short, fill = category, color = category)) +
  geom_density_ridges(alpha = 0.56, scale = 1.15, rel_min_height = 0.01, linewidth = 0.45) +
  geom_vline(xintercept = 0.20, linetype = "dashed", color = "#E6194B", linewidth = 0.5) +
  scale_fill_manual(
    values = c("Genome_Background" = "#94A3B8", "Conserved_MGC" = "#00A86B", "Polymorphic_MGC" = "#E6194B"),
    labels = c("Genome_Background" = "Genome Non-TE", "Conserved_MGC" = "Conserved MGC", "Polymorphic_MGC" = "Polymorphic MGC"),
    name = NULL
  ) +
  scale_color_manual(
    values = c("Genome_Background" = "#475569", "Conserved_MGC" = "#065F46", "Polymorphic_MGC" = "#991B1B"),
    guide = "none"
  ) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0)) +
  labs(x = "Relative Telomere Distance (0 = Tip, 1 = Center)", y = NULL) +
  theme_nature()

# Panel 4c: 2D Bubble Quadrant — Relocation (%) vs Within-Cluster Tandem CNV Amplification (%)
p4c <- ggplot(tern, aes(x = p_reloc * 100, y = tandem_cnv_pct)) +
  annotate("rect", xmin = 45, xmax = 80, ymin = 6.5, ymax = 11.2,
           fill = "#FCE7F3", alpha = 0.55, color = "#D9048E", linetype = "dashed", linewidth = 0.4) +
  geom_point(aes(fill = life_ploidy, size = n_dedup), shape = 21, color = "#0F172A", stroke = 0.6, alpha = 0.92) +
  geom_text_repel(
    aes(label = short), size = 2.85, fontface = "bold", color = "#0F172A",
    box.padding = 0.45, point.padding = 0.35, force = 3.5, min.segment.length = 0.08, seed = 42, max.overlaps = 24
  ) +
  scale_fill_manual(
    values = c(
      "Perennial Clonal"   = "#D9048E",
      "Paleohexaploid"     = "#00A86B",
      "Paleotetraploid"    = "#7B2CBF",
      "Annual Diploid"     = "#0066FF",
      "Bottleneck Diploid" = "#FF7F00",
      "Natural Selfing"    = "#FFB703"
    ),
    name = NULL,
    guide = guide_legend(nrow = 2, override.aes = list(size = 3.4))
  ) +
  scale_size_continuous(range = c(2.8, 6.5), guide = "none") +
  scale_x_continuous(limits = c(-2, 92)) +
  scale_y_continuous(limits = c(-0.4, 11.6)) +
  labs(x = "Out-of-Window Homologs (%)", y = "In-Window Multi-Hit (%)") +
  theme_nature()

fig4 <- (p4a | (p4b / p4c + plot_layout(heights = c(0.48, 0.52)))) +
  plot_layout(widths = c(1.08, 1.0)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 14, color = "#0F172A"))

ggsave(file.path(FIG_DIR, "Fig4_Chromosomal_Turnover_Mechanisms.pdf"), fig4, width = 12.6, height = 7.4, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "Fig4_Chromosomal_Turnover_Mechanisms.png"), fig4, width = 12.6, height = 7.4, dpi = 340)
cat("Rendered Fig3 and Fig4!\n")
