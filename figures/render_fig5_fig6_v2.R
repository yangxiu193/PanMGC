#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggforce)
  library(ggalluvial)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
})

DATA_DIR <- Sys.getenv("PANMGC_DATA_DIR", "analysis/figure_data")
res_cand <- list.dirs("analysis", full.names = TRUE, recursive = FALSE)
res_def  <- if ("analysis/results" %in% res_cand) "analysis/results" else c(grep("^analysis/results", res_cand, value = TRUE), "analysis/results")[1]
RES_DIR  <- Sys.getenv("PANMGC_RES_DIR", res_def)
FIG_DIR  <- Sys.getenv("PANMGC_FIG_DIR", "figures")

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
      strip.text = element_text(face = "bold", color = "white", size = base_size - 1.0)
    )
}

# ==============================================================================
# FIGURE 5: Curved S-Bezier Bipartite Network + 10,000x Null Curve + 4-Species ECDF
# ==============================================================================
bip <- read_tsv(file.path(DATA_DIR, "fig5_bipartite_arcs.tsv"), show_col_types = FALSE) %>%
  mutate(
    chem_class = tools::toTitleCase(chem_class),
    chem_grp = case_when(
      grepl("Flavonoid", chem_class, ignore.case = TRUE)   ~ "Flavonoid",
      grepl("Phenolamine", chem_class, ignore.case = TRUE) ~ "Phenolamine",
      grepl("Polyphenol", chem_class, ignore.case = TRUE)  ~ "Polyphenol",
      TRUE                                                 ~ "Alkaloid / Hormone"
    )
  )

left_nodes <- bip %>% distinct(locus_short) %>% mutate(ly = seq(1, 0, length.out = n()))
right_nodes <- bip %>% arrange(chem_grp, metabolite_short, metabolite_id) %>%
  distinct(metabolite_id, metabolite_short, chem_grp) %>%
  mutate(ry = seq(1, 0, length.out = n()))

bip_coords <- bip %>%
  left_join(left_nodes, by = "locus_short") %>%
  left_join(right_nodes %>% select(metabolite_id, ry), by = "metabolite_id") %>%
  mutate(eid = row_number())

# Build 4-control-point cubic S-Bezier curves from x=0 to x=1
s_bez <- bind_rows(lapply(seq_len(nrow(bip_coords)), function(i) {
  r <- bip_coords[i, ]
  tibble(
    x = c(0.02, 0.42, 0.58, 0.98),
    y = c(r$ly, r$ly, r$ry, r$ry),
    eid = r$eid,
    chem_grp = r$chem_grp
  )
}))

CHEM_PAL <- c(
  "Flavonoid"          = "#FF7F00",
  "Phenolamine"        = "#E6194B",
  "Polyphenol"         = "#7B2CBF",
  "Alkaloid / Hormone" = "#00A86B"
)

p5a <- ggplot() +
  ggforce::geom_bezier(
    data = s_bez,
    aes(x = x, y = y, group = eid, color = chem_grp),
    linewidth = 0.95, alpha = 0.72
  ) +
  geom_point(data = left_nodes, aes(x = 0, y = ly), shape = 21, size = 3.6, fill = "#0055D4", color = "#0F172A", stroke = 0.6) +
  geom_text(data = left_nodes, aes(x = -0.05, y = ly, label = locus_short),
            hjust = 1, size = 2.75, fontface = "bold", color = "#0F172A") +
  geom_point(data = right_nodes, aes(x = 1, y = ry, fill = chem_grp), shape = 21, size = 3.5, color = "#0F172A", stroke = 0.55) +
  geom_text(data = right_nodes, aes(x = 1.05, y = ry, label = metabolite_short, color = chem_grp),
            hjust = 0, size = 2.55, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = CHEM_PAL, name = "mGWAS Class", guide = guide_legend(nrow = 2)) +
  scale_fill_manual(values = CHEM_PAL, guide = "none") +
  coord_cartesian(xlim = c(-0.34, 1.88), ylim = c(-0.04, 1.04), clip = "off") +
  theme_void() +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 8.4, face = "bold"),
    legend.text = element_text(size = 8.0),
    legend.key.size = unit(0.32, "cm"),
    plot.margin = margin(3, 6, 3, 6)
  )

# Panel 5b: 10,000x Circular Chromosome-Shift Permutation Null Bell Curve
perm <- read_tsv(file.path(DATA_DIR, "fig5_perm_null_10000.tsv"), show_col_types = FALSE)
q95 <- quantile(perm$pct_hit_loci, 0.95)
null_mean <- mean(perm$pct_hit_loci)
dens_obj <- density(perm$pct_hit_loci, adjust = 1.25)
dens_df <- tibble(x = dens_obj$x, y = dens_obj$y)
max_y <- max(dens_df$y)

p5b <- ggplot(dens_df, aes(x = x, y = y)) +
  geom_area(fill = "#0066FF", alpha = 0.30) +
  geom_area(data = dens_df %>% filter(x >= q95), fill = "#E6194B", alpha = 0.45) +
  geom_line(color = "#0044BB", linewidth = 0.95) +
  annotate("segment", x = null_mean, xend = null_mean, y = 0, yend = max_y * 1.01,
           linetype = "dashed", color = "#0F172A", linewidth = 0.55) +
  annotate("segment", x = 41.8, xend = 41.8, y = 0, yend = max_y * 0.80,
           color = "#E6194B", linewidth = 1.15) +
  annotate("point", x = 41.8, y = max_y * 0.80, shape = 23, size = 3.8,
           fill = "#E6194B", color = "#0F172A", stroke = 0.7) +
  annotate("text", x = 42.35, y = max_y * 0.78,
           label = "Locus: 41.8% (Perm P = 0.023)\nGene-level OR = 1.66",
           hjust = 0, size = 2.55, fontface = "bold", color = "#B91C1C", lineheight = 0.92) +
  annotate("text", x = null_mean, y = max_y * 1.10,
           label = sprintf("10,000x Null (%.1f%%)", null_mean),
           hjust = 0.5, size = 2.7, fontface = "bold", color = "#1E3A8A") +
  scale_x_continuous(limits = c(21.5, 53.5), expand = c(0.01, 0)) +
  scale_y_continuous(limits = c(0, max_y * 1.20), expand = c(0, 0)) +
  labs(x = "Pan-MGC Loci Hitting mGWAS QTLs (%)", y = "Null Density") +
  theme_nature()

# Panel 5c: 4-Species Multi-Omics Co-Regulation ECDF Shift Curves (Including Barley 297-lib!)
co_other <- read_tsv(file.path(RES_DIR, "multiomics_coexp_pairs.tsv"), show_col_types = FALSE) %>%
  filter(is_expressed == 1, dataset != "Rice_GSE316765_18lib") %>%
  mutate(sp = case_when(
    grepl("Rice", dataset)       ~ "Rice (24 libs)",
    grepl("Tomato", dataset)     ~ "Tomato (52 libs)",
    grepl("Watermelon", dataset) ~ "Watermelon (30 libs)"
  )) %>%
  select(sp, pair_type, pearson_r)

co_bar <- read_tsv(file.path(DATA_DIR, "fig6_panbart20_coexp.tsv"), show_col_types = FALSE) %>%
  filter(is_expressed == 1) %>%
  transmute(sp = "Barley (297 libs)", pair_type, pearson_r)

co_all4 <- bind_rows(co_bar, co_other) %>%
  mutate(sp = factor(sp, levels = c("Barley (297 libs)", "Rice (24 libs)", "Watermelon (30 libs)", "Tomato (52 libs)")))

p5c <- ggplot(co_all4, aes(x = pearson_r, color = pair_type)) +
  annotate("rect", xmin = 0.5, xmax = 1.0, ymin = 0, ymax = 1, fill = "#FFE4E6", alpha = 0.48) +
  geom_vline(xintercept = 0.5, linetype = "dotted", color = "#E6194B", linewidth = 0.5) +
  stat_ecdf(geom = "step", linewidth = 0.85) +
  facet_wrap(~ sp, nrow = 2) +
  scale_color_manual(
    values = c("Within_MGC" = "#E6194B", "Syntenic_Flank" = "#0055D4"),
    labels = c("Within_MGC" = "Within Pan-MGC", "Syntenic_Flank" = "Syntenic Flank"),
    name = NULL
  ) +
  scale_x_continuous(limits = c(-0.6, 1.0), breaks = c(-0.5, 0, 0.5, 1.0)) +
  labs(x = "Pairwise Co-Expression (Pearson r)", y = "Cumulative Fraction") +
  theme_nature(base_size = 9.2)

fig5 <- (p5a | (p5b / p5c + plot_layout(heights = c(0.42, 0.58)))) +
  plot_layout(widths = c(1.06, 1.0)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 14, color = "#0F172A"))

ggsave(file.path(FIG_DIR, "Fig5_MultiOmics_Functional_Triangulation.pdf"), fig5, width = 12.8, height = 8.0, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "Fig5_MultiOmics_Functional_Triangulation.png"), fig5, width = 12.8, height = 8.0, dpi = 340)

# ==============================================================================
# FIGURE 6: 3-Stage Alluvial + Polar 5-Organ Rose Star Wheel + Sina Rainclouds
# ==============================================================================
st3 <- read_tsv(file.path(DATA_DIR, "fig6_barley_3stage_progression.tsv"), show_col_types = FALSE) %>%
  filter(locus_id %in% c("PMGC_barley_081", "PMGC_barley_082", "PMGC_barley_084", "PMGC_barley_092")) %>%
  mutate(
    short = gsub("PMGC_barley_", "Bar", locus_id),
    short = ifelse(short == "Bar092", "Bar092 (DOWN)", paste0(short, " (UP)")),
    stage = factor(stage, levels = c("wild", "landrace", "cultivar"), labels = c("Wild", "Landrace", "Cultivar")),
    state = factor(state, levels = c("intact", "lof", "partial", "absent"))
  )

p6a <- ggplot(st3, aes(x = stage, stratum = state, alluvium = state, y = fraction * 100, fill = state)) +
  geom_flow(alpha = 0.80, curve_type = "cubic", width = 0.34) +
  geom_stratum(width = 0.34, color = "#0F172A", linewidth = 0.28) +
  facet_wrap(~ short, nrow = 2) +
  scale_fill_manual(
    values = c("intact" = "#00A86B", "lof" = "#FF7F00", "partial" = "#7B2CBF", "absent" = "#00B4D8"),
    labels = c("intact" = "Intact", "lof" = "LoF", "partial" = "Partial", "absent" = "Absent"),
    name = NULL
  ) +
  scale_x_discrete(expand = c(0.10, 0.10)) +
  labs(x = NULL, y = "HiFi Haplotype (%)") +
  theme_nature(base_size = 9.2)

# Panel 6b: Circular Polar 5-Organ Nightingale Rose Wheel (PanBaRT20, 297 libs)
oh <- read_tsv(file.path(DATA_DIR, "fig6_panbart20_organ_heatmap.tsv"), show_col_types = FALSE)
top_b_loci <- oh %>%
  group_by(locus_id) %>%
  summarise(mx = max(log2_tpm), is_ctrl = grepl("^CTRL_", first(locus_id)), .groups = "drop") %>%
  filter(mx >= 1.2) %>%
  arrange(desc(is_ctrl), desc(mx)) %>%
  head(18) %>%
  pull(locus_id)

oh_rose <- oh %>%
  filter(locus_id %in% top_b_loci) %>%
  mutate(short = gsub("^CTRL_barley_|^PMGC_barley_", "", locus_id))

rose_order <- oh_rose %>%
  group_by(short) %>%
  summarise(dom_org = organ_name[which.max(log2_tpm)], tot_e = sum(log2_tpm), .groups = "drop") %>%
  arrange(dom_org, desc(tot_e)) %>%
  mutate(
    idx = row_number(),
    n_tot = n(),
    ang = 90 - 360 * (idx - 0.5) / n_tot,
    hj = ifelse(ang < -90, 1, 0),
    ang_t = ifelse(ang < -90, ang + 180, ang)
  )

oh_rose <- oh_rose %>%
  left_join(rose_order %>% select(short, idx, tot_e), by = "short")

ORGAN_PAL <- c(
  "Caryopsis"          = "#FFB703",
  "Germinating embryo" = "#00A86B",
  "Inflorescence"      = "#D9048E",
  "Root"               = "#7B2CBF",
  "Shoot"              = "#0066FF"
)

max_stack <- max(rose_order$tot_e)
p6b <- ggplot(oh_rose, aes(x = idx, y = log2_tpm, fill = organ_name)) +
  geom_col(width = 0.82, color = "#0F172A", linewidth = 0.22, alpha = 0.92) +
  geom_text(
    data = rose_order,
    aes(x = idx, y = tot_e + 1.35, label = short, angle = ang_t, hjust = hj),
    inherit.aes = FALSE, size = 2.65, fontface = "bold", color = "#0F172A"
  ) +
  annotate("text", x = 0.5, y = -max_stack * 0.38, label = "5 Organs\n297 Libs",
           fontface = "bold", size = 2.8, color = "#0F172A", lineheight = 0.92) +
  scale_fill_manual(values = ORGAN_PAL, name = NULL, guide = guide_legend(nrow = 2)) +
  scale_y_continuous(limits = c(-max_stack * 0.38, max_stack * 1.18)) +
  coord_polar(start = 0, clip = "off") +
  theme_void() +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 8.0, face = "bold"),
    legend.key.size = unit(0.30, "cm"),
    plot.margin = margin(2, 6, 2, 6)
  )

# Panel 6c: Sina + Violin Raincloud of Multi-Organ Co-Regulation (297 Libraries)
co_b <- read_tsv(file.path(DATA_DIR, "fig6_panbart20_coexp.tsv"), show_col_types = FALSE) %>%
  filter(is_expressed == 1) %>%
  mutate(grp = ifelse(pair_type == "Within_MGC", "Within Pan-MGC", "Syntenic Flank"))

p6c <- ggplot(co_b, aes(x = grp, y = pearson_r, fill = grp, color = grp)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "#E6194B", linewidth = 0.5) +
  geom_violin(alpha = 0.36, trim = TRUE, width = 0.68, show.legend = FALSE) +
  ggforce::geom_sina(size = 1.15, alpha = 0.65, maxwidth = 0.46, show.legend = FALSE) +
  geom_boxplot(width = 0.16, fill = "white", color = "#0F172A", outlier.shape = NA, linewidth = 0.4, show.legend = FALSE) +
  annotate("text", x = 1.5, y = 0.96, label = "P = 2.73e-5 | OR = 1.83", fontface = "bold", size = 3.0, color = "#0F172A") +
  scale_fill_manual(values = c("Syntenic Flank" = "#0055D4", "Within Pan-MGC" = "#E6194B")) +
  scale_color_manual(values = c("Syntenic Flank" = "#0055D4", "Within Pan-MGC" = "#E6194B")) +
  labs(x = NULL, y = "Multi-Organ Correlation (r)") +
  theme_nature() +
  theme(axis.text.x = element_text(face = "bold"))

# Panel 6d: Sina + Violin Raincloud of Exact 20-Cultivar Genotype-to-Expression Coupling
al_df <- read_tsv(file.path(DATA_DIR, "fig6_panbart20_allele_coupling.tsv"), show_col_types = FALSE) %>%
  mutate(
    agrp = ifelse(state == "intact", "Intact Allele", "Disrupted Allele"),
    agrp = factor(agrp, levels = c("Intact Allele", "Disrupted Allele")),
    rel_pct = rel_expr * 100
  )

# Dynamically compute 38-locus equal-weighted stratified 10,000-permutation P & pooled MWU P
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261201)
loc_split <- split(al_df, al_df$locus_id)
obs_loc_diffs <- vapply(loc_split, function(d) {
  mean(d$rel_pct[d$state == "intact"]) - mean(d$rel_pct[d$state != "intact"])
}, numeric(1))
obs_mean_6d <- mean(obs_loc_diffs)
n_perm_6d <- 10000L
perm_means_6d <- replicate(n_perm_6d, {
  mean(vapply(loc_split, function(d) {
    v <- sample(d$rel_pct)
    n1 <- sum(d$state == "intact")
    mean(v[seq_len(n1)]) - mean(v[(n1 + 1L):length(v)])
  }, numeric(1)))
})
perm_p_6d <- (sum(abs(perm_means_6d) >= abs(obs_mean_6d)) + 1.0) / (n_perm_6d + 1.0)
wt_6d <- wilcox.test(al_df$rel_pct[al_df$state == "intact"], al_df$rel_pct[al_df$state != "intact"], correct = FALSE)

p6d <- ggplot(al_df, aes(x = agrp, y = rel_pct, fill = agrp, color = agrp)) +
  geom_violin(alpha = 0.38, trim = TRUE, width = 0.66, show.legend = FALSE) +
  ggforce::geom_sina(size = 1.15, alpha = 0.68, maxwidth = 0.44, show.legend = FALSE) +
  geom_boxplot(width = 0.16, fill = "white", color = "#0F172A", outlier.shape = NA, linewidth = 0.4, show.legend = FALSE) +
  annotate("text", x = 1.5, y = 109.5,
           label = sprintf("Within-Locus +%0.1f pp (Perm P = %.1e)\nMWU P = %.2e (20 Cultivars)", obs_mean_6d, perm_p_6d, wt_6d$p.value),
           fontface = "bold", size = 2.55, color = "#0F172A", lineheight = 0.94) +
  scale_fill_manual(values = c("Intact Allele" = "#00A86B", "Disrupted Allele" = "#FF7F00")) +
  scale_color_manual(values = c("Intact Allele" = "#00A86B", "Disrupted Allele" = "#FF7F00")) +
  scale_y_continuous(limits = c(0, 118), breaks = c(0, 30, 60, 90)) +
  labs(x = NULL, y = "Peak-Organ Expression (%)") +
  theme_nature() +
  theme(axis.text.x = element_text(face = "bold"))

fig6 <- (p6a | p6b) / (p6c | p6d) +
  plot_layout(heights = c(0.54, 0.46)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 14, color = "#0F172A"))

ggsave(file.path(FIG_DIR, "Fig6_Barley76_PanBaRT20_Coupling.pdf"), fig6, width = 12.6, height = 8.2, device = cairo_pdf)
ggsave(file.path(FIG_DIR, "Fig6_Barley76_PanBaRT20_Coupling.png"), fig6, width = 12.6, height = 8.2, dpi = 340)
cat("Rendered v2 Fig5 and Fig6!\n")
