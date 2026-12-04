#!/usr/bin/env Rscript
# Standalone verification of Fig. 6d within-locus 10,000-label permutation test in R 4.4.1
# Mirrors render_fig5_fig6_v2.R lines 278-295 verbatim:
#   RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(20261201)
args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args[grep("^--file=", args)])
root_dir <- if (length(script_path) > 0) dirname(dirname(normalizePath(script_path))) else getwd()
tsv_path <- file.path(root_dir, "analysis", "figure_data", "fig6_panbart20_allele_coupling.tsv")
if (!file.exists(tsv_path)) tsv_path <- file.path(dirname(normalizePath(script_path)), "fig6_panbart20_allele_coupling.tsv")

al_df <- read.delim(tsv_path, stringsAsFactors = FALSE)
al_df$rel_pct <- al_df$rel_expr * 100.0

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(20261201)
loc_split <- split(al_df, al_df$locus_id)
obs_loc_diffs <- vapply(loc_split, function(d) {
  mean(d$rel_pct[d$state == "intact"]) - mean(d$rel_pct[d$state != "intact"])
}, numeric(1))
obs_mean_6d <- mean(obs_loc_diffs)
obs_med_6d <- median(obs_loc_diffs)
n_perm_6d <- 10000L
perm_means_6d <- replicate(n_perm_6d, {
  mean(vapply(loc_split, function(d) {
    v <- sample(d$rel_pct)
    n1 <- sum(d$state == "intact")
    mean(v[seq_len(n1)]) - mean(v[(n1 + 1L):length(v)])
  }, numeric(1)))
})
n_ext <- sum(abs(perm_means_6d) >= abs(obs_mean_6d))
perm_p_6d <- (n_ext + 1.0) / (n_perm_6d + 1.0)
cat(sprintf(
  "R 4.4 exact permutation (RNGkind=Mersenne-Twister/Inversion/Rejection, seed=20261201, n=%d): mean=%+.2f pp, median=%+.2f pp, positive=%d/%d, extremes=%d/%d, P=%.5f\n",
  n_perm_6d, obs_mean_6d, obs_med_6d, sum(obs_loc_diffs > 0), length(obs_loc_diffs), n_ext, n_perm_6d, perm_p_6d
))
