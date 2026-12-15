# Collate task results and plot the generation time x swabbing interval grid.

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (length(file_arg) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_arg)))
} else {
  "data-raw/gen_swab_bias"
}
options(gsb_dir = script_dir)
source(file.path(script_dir, "setup.R"))
suppressPackageStartupMessages(library(ggplot2))

cfg <- gsb_config()
files <- list.files(cfg$out_dir, pattern = "^task_\\d+\\.rds$", full.names = TRUE)
if (length(files) == 0) {
  stop("No results in ", cfg$out_dir)
}
res <- bind_rows(lapply(files, readRDS))

n_expected <- nrow(gsb_tasks(cfg))
message(sprintf("%d / %d tasks complete", length(unique(res$task_id)), n_expected))
if ("error" %in% names(res) && any(!is.na(res$error))) {
  message("Failed tasks: ", paste(unique(res$task_id[!is.na(res$error)]), collapse = ", "))
}
res <- filter(res, !is.na(variable))

fig_dir <- file.path(cfg$out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(res, file.path(cfg$out_dir, "all_results.csv"), row.names = FALSE)

# Facet labels in grid order: generation time shortening left -> right,
# swabbing interval lengthening top -> bottom. Column labels carry the true
# ih_prob, which varies by column when cfg$hold == "sar".
gen_ih <- distinct(gsb_tasks(cfg), gen_time, ih_true)
gen_lab <- function(x) {
  ih <- gen_ih$ih_true[match(x, gen_ih$gen_time)]
  sprintf("Gen. time %s d\n(ih_prob %.3f)", x, ih)
}
swab_lab <- function(x) paste0("Swab every ", x, " d")
param_levels <- c("ih_prob", "eh_prob", "sar", "gamma")
res <- res |>
  mutate(
    gen_f = factor(gen_lab(gen_time), levels = gen_lab(cfg$gen_times)),
    swab_f = factor(swab_lab(swab_interval), levels = swab_lab(cfg$swab_intervals)),
    variable = factor(variable, levels = param_levels)
  )

q_true <- sar_from_ih(cfg$ih_prob, 1 / cfg$ref_gen_time)
hold_txt <- if (cfg$hold == "sar") {
  sprintf("Household attack rate per contact held at q = %.3f; ih_prob varies by column.", q_true)
} else {
  sprintf("ih_prob held at %s; household attack rate falls as generation time shortens.", cfg$ih_prob)
}

# Convergence flag.
bad <- filter(res, rhat > 1.05 | ess_bulk < 100)
if (nrow(bad) > 0) {
  message(nrow(bad), " parameter summaries with rhat > 1.05 or ess_bulk < 100 (outlined)")
}

# Symmetric colour limits on log2(median / truth): at least 2-fold, capped at 4-fold.
lim <- min(2, max(abs(res$log2_ratio), 1, na.rm = TRUE))
ratio_breaks <- log2(c(0.25, 0.5, 1, 2, 4))
ratio_labels <- c("1/4", "1/2", "1", "2", "4")
err_scale <- scale_colour_gradient2(
  name = "Posterior median\n/ truth",
  low = "#2166ac",
  mid = "grey85",
  high = "#b2182b",
  midpoint = 0,
  limits = c(-lim, lim),
  oob = scales::squish,
  breaks = ratio_breaks,
  labels = ratio_labels
)
grid_theme <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 8))

main_params <- c("ih_prob", "eh_prob", "sar")

cell <- res |>
  group_by(fit_mode, variable, gen_time, swab_interval, gen_f, swab_f) |>
  summarise(
    mean_log2 = mean(log2_ratio),
    coverage = mean(covered),
    n = n(),
    .groups = "drop"
  )
write.csv(cell, file.path(cfg$out_dir, "cell_summary.csv"), row.names = FALSE)

for (fm in unique(res$fit_mode)) {
  rf <- filter(res, fit_mode == fm)
  sfx <- if (grepl("fixed", fm)) "_gamma_fixed" else "_gamma_est"

  # 1. Main grid: every cohort, ih_prob / eh_prob / sar side by side ---------
  p_grid <- rf |>
    filter(variable %in% main_params) |>
    ggplot(aes(x = variable, y = ratio, colour = log2_ratio)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_linerange(
      aes(ymin = q2.5 / truth, ymax = q97.5 / truth),
      position = position_jitter(width = 0.2, seed = 1),
      alpha = 0.35
    ) +
    geom_point(size = 1.8, position = position_jitter(width = 0.2, seed = 1)) +
    facet_grid(swab_f ~ gen_f) +
    scale_y_log10() +
    err_scale +
    labs(
      title = paste0("Bias in household transmission estimates (", fm, ")"),
      subtitle = paste0(
        "Each point is one simulated cohort (posterior median / true value, 95% CrI). ",
        hold_txt,
        " eh_prob = ",
        cfg$eh_prob,
        "."
      ),
      x = NULL,
      y = "Estimate / truth (log scale)"
    ) +
    grid_theme
  ggsave(
    file.path(fig_dir, paste0("grid_ih_eh", sfx, ".png")),
    p_grid,
    width = 13,
    height = 10,
    dpi = 200
  )

  # 2. One grid per parameter -----------------------------------------------
  for (v in intersect(param_levels, as.character(unique(rf$variable)))) {
    p <- rf |>
      filter(variable == v) |>
      ggplot(aes(x = rep, y = median, colour = log2_ratio)) +
      geom_hline(aes(yintercept = truth), linetype = "dashed", colour = "grey40") +
      geom_linerange(aes(ymin = q2.5, ymax = q97.5), alpha = 0.5) +
      geom_point(size = 2) +
      geom_point(
        data = \(d) filter(d, rhat > 1.05 | ess_bulk < 100),
        shape = 21,
        size = 3.5,
        colour = "black",
        fill = NA
      ) +
      facet_grid(swab_f ~ gen_f, scales = "free_y") +
      err_scale +
      labs(
        title = paste0("Estimates of ", v, " by simulated cohort (", fm, ")"),
        subtitle = "Dashed line = true value; bars = 95% CrI; circled = poor convergence",
        x = "Simulated cohort",
        y = v
      ) +
      grid_theme
    ggsave(
      file.path(fig_dir, paste0("grid_", v, sfx, ".png")),
      p,
      width = 13,
      height = 10,
      dpi = 200
    )
  }

  # 3. Summary heatmap: mean bias per cell ----------------------------------
  p_heat <- cell |>
    filter(fit_mode == fm, variable %in% main_params) |>
    ggplot(aes(x = factor(gen_time, levels = cfg$gen_times), y = factor(swab_interval))) +
    geom_tile(aes(fill = mean_log2), colour = "white") +
    geom_text(
      aes(label = sprintf("%.2fx\ncov %.0f%%", 2^mean_log2, 100 * coverage)),
      size = 2.8
    ) +
    facet_wrap(~variable) +
    scale_y_discrete(limits = rev) +
    scale_fill_gradient2(
      name = "Mean estimate\n/ truth",
      low = "#2166ac",
      mid = "white",
      high = "#b2182b",
      midpoint = 0,
      limits = c(-lim, lim),
      oob = scales::squish,
      breaks = ratio_breaks,
      labels = ratio_labels
    ) +
    labs(
      title = paste0("Mean bias per scenario (", fm, ")"),
      subtitle = paste0(
        "Geometric mean of median / truth; cov = proportion of cohorts whose ",
        "95% CrI contains the truth"
      ),
      x = "Generation time (days)",
      y = "Swabbing interval (days)"
    ) +
    theme_minimal(base_size = 11)
  ggsave(
    file.path(fig_dir, paste0("heatmap_bias", sfx, ".png")),
    p_heat,
    width = 13,
    height = 5,
    dpi = 200
  )
}

# 4. Fit-mode comparison: does fixing gamma remove the bias? -----------------
if (length(unique(res$fit_mode)) > 1) {
  p_cmp <- cell |>
    filter(variable %in% c("ih_prob", "eh_prob")) |>
    ggplot(aes(x = factor(gen_time, levels = cfg$gen_times), y = 2^mean_log2)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_line(aes(colour = fit_mode, group = fit_mode)) +
    geom_point(aes(colour = fit_mode)) +
    facet_grid(variable ~ swab_f, scales = "free_y") +
    scale_y_log10() +
    scale_colour_manual(values = c("#1b9e77", "#7570b3"), name = NULL) +
    labs(
      title = "Mean bias with gamma estimated vs fixed at truth",
      subtitle = "Bias that persists with gamma fixed is not explained by gamma's identifiability",
      x = "Generation time (days)",
      y = "Geometric mean of median / truth"
    ) +
    theme_bw(base_size = 10) +
    theme(legend.position = "top", panel.grid.minor = element_blank())
  ggsave(file.path(fig_dir, "fit_mode_comparison.png"), p_cmp, width = 12, height = 6, dpi = 200)
}

# 5. Mechanism: how many infections the swab schedule actually catches -------
p_mech <- res |>
  distinct(task_id, gen_time, swab_interval, prop_inf_pcr_pos) |>
  group_by(gen_time, swab_interval) |>
  summarise(prop = mean(prop_inf_pcr_pos), .groups = "drop") |>
  ggplot(aes(x = factor(gen_time, levels = cfg$gen_times), y = factor(swab_interval))) +
  geom_tile(aes(fill = prop), colour = "white") +
  geom_text(aes(label = sprintf("%.0f%%", 100 * prop)), size = 3.2) +
  scale_y_discrete(limits = rev) +
  scale_fill_viridis_c(name = "Infections with\n>=1 positive PCR", limits = c(0, 1)) +
  labs(
    title = "Share of true infections detected by PCR on swab days",
    x = "Generation time (days)",
    y = "Swabbing interval (days)"
  ) +
  theme_minimal(base_size = 11)
ggsave(file.path(fig_dir, "heatmap_detection.png"), p_mech, width = 6, height = 5, dpi = 200)

message("Figures written to ", fig_dir)
