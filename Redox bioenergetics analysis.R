# ============================================================
# Redox and bioenergetics analysis — cross-species comparison
# ============================================================
#
# Author:
#   MATTEO BOZZO matteo.bozzo@unige.it
#   THE DEUTERONOISE CONSORTIUM - JPI OCEAN 2022-2025
#
# Description:
#   This script processes raw biochemical measurements from a
#   multi-species experiment testing the effects of two acoustic
#   treatments (DB-S and MSFD-S) at two time points (1h and 24h)
#   on redox and bioenergetic endpoints.
#
#   Main steps:
#     1. Average technical replicates within each biological sample
#     2. Normalize to batch-matched control means (fold change)
#     3. Compare treatments vs control via t-tests on log2(FC)
#        using emmeans
#     4. Generate dot plots (per assay and per species overview)
#        saved as PDF and PNG
#
# Input:
#   redox_bioenergetics_template.xlsx  (sheet: DataEntry)
#   Required columns: sample_id, species, treatment, time_h,
#                     assay, value, unit, replicate_id, batch
#   Expected treatment levels: Control, DB-S, MSFD-S
#   Expected time levels:      1, 24
#
# Output:
#   01_data_technical_replicates_averaged.csv
#   02_data_normalized_log2FC_biological_means.csv
#   02b_data_normalized_log2FC_technical_points.csv
#   03_control_reference_audit.csv
#   04_stats_treatment_vs_control_NO_adjustment.csv
#   06_sessionInfo.txt
#   figures_all/  (PDF and PNG plots)
#
# R version: 4.4.1
# Key packages: tidyverse, readxl, ggplot2, emmeans, broom

# ============================================================

# ------------------------------------------------------------
# 0. Setup
# ------------------------------------------------------------

# Set your working directory to the folder containing the
# input Excel file before running this script.
# Example: setwd("/path/to/your/data/folder")

fig_width  <- 8.2
fig_height <- 3.6
fig_dpi    <- 600

packages <- c("tidyverse", "readxl", "ggplot2", "emmeans", "broom")

for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

library(tidyverse)
library(readxl)
library(ggplot2)
library(emmeans)
library(broom)

# ------------------------------------------------------------
# 1. Load and clean data
# ------------------------------------------------------------

file_path <- "redox_bioenergetics_template.xlsx"
data_raw <- read_excel(file_path, sheet = "DataEntry")

data <- data_raw %>%
  mutate(
    value     = as.numeric(value),
    treatment = factor(treatment, levels = c("Control", "DB-S", "MSFD-S")),
    time_h    = factor(time_h, levels = c(1, 24)),
    species   = as.character(species),
    assay     = as.character(assay),
    batch     = as.factor(batch)
  ) %>%
  filter(!is.na(value))

# ------------------------------------------------------------
# 2. Average technical replicates → one value per biological sample
# ------------------------------------------------------------
# Grouping by sample_id collapses all technical replicates
# (multiple readings of the same biological sample) into a
# single mean, avoiding pseudoreplication in downstream stats.

data_avg <- data %>%
  group_by(species, assay, time_h, treatment, batch, sample_id) %>%
  summarise(
    value       = mean(value, na.rm = TRUE),
    n_technical = n(),
    .groups     = "drop"
  )

write.csv(data_avg, "01_data_technical_replicates_averaged.csv", row.names = FALSE)

# ------------------------------------------------------------
# 3. Compute control reference means
# ------------------------------------------------------------
# Primary reference: mean of controls in the same batch
# (batch-matched normalization).
# Fallback: pooled control mean across all batches, used only
# when no batch-matched control is available.

controls_batch <- data_avg %>%
  filter(treatment == "Control") %>%
  group_by(species, assay, time_h, batch) %>%
  summarise(
    ctrl_mean_batch = mean(value, na.rm = TRUE),
    n_ctrl_batch    = n(),
    .groups         = "drop"
  )

controls_pooled <- data_avg %>%
  filter(treatment == "Control") %>%
  group_by(species, assay, time_h) %>%
  summarise(
    ctrl_mean_pooled = mean(value, na.rm = TRUE),
    n_ctrl_pooled    = n(),
    .groups          = "drop"
  )

# ------------------------------------------------------------
# 4. Normalize — biological level (used for stats and SEM)
# ------------------------------------------------------------

data_norm <- data_avg %>%
  left_join(controls_batch,  by = c("species", "assay", "time_h", "batch")) %>%
  left_join(controls_pooled, by = c("species", "assay", "time_h")) %>%
  mutate(
    ctrl_ref   = if_else(!is.na(ctrl_mean_batch), ctrl_mean_batch, ctrl_mean_pooled),
    ctrl_type  = if_else(!is.na(ctrl_mean_batch), "batch_matched", "pooled"),
    fc         = value / ctrl_ref,
    log2_fc    = log2(fc),
    log2_value = if_else(value > 0, log2(value), NA_real_)
  ) %>%
  filter(!is.na(ctrl_ref), is.finite(fc), is.finite(log2_fc))

write.csv(data_norm, "02_data_normalized_log2FC_biological_means.csv", row.names = FALSE)

# ------------------------------------------------------------
# 5. Normalize — technical level (used ONLY for plotting points)
# ------------------------------------------------------------

data_tech_norm <- data %>%
  left_join(controls_batch,  by = c("species", "assay", "time_h", "batch")) %>%
  left_join(controls_pooled, by = c("species", "assay", "time_h")) %>%
  mutate(
    ctrl_ref   = if_else(!is.na(ctrl_mean_batch), ctrl_mean_batch, ctrl_mean_pooled),
    ctrl_type  = if_else(!is.na(ctrl_mean_batch), "batch_matched", "pooled"),
    fc         = value / ctrl_ref,
    log2_fc    = log2(fc),
    log2_value = if_else(value > 0, log2(value), NA_real_)
  ) %>%
  filter(!is.na(ctrl_ref), is.finite(fc), is.finite(log2_fc))

write.csv(data_tech_norm, "02b_data_normalized_log2FC_technical_points.csv", row.names = FALSE)

# Audit file: records which control reference was used for each comparison
control_audit <- data_norm %>%
  distinct(
    species, assay, time_h, treatment, batch,
    ctrl_type, ctrl_ref, n_ctrl_batch, n_ctrl_pooled
  )

write.csv(control_audit, "03_control_reference_audit.csv", row.names = FALSE)

# ------------------------------------------------------------
# 6. Statistics: t-tests on log2(FC) via emmeans
# ------------------------------------------------------------
# For each species x assay x time_h combination, a linear model
# is fitted on log2_fc ~ treatment. Pairwise contrasts of DB-S
# and MSFD-S vs Control are extracted using emmeans (equivalent
# to two-sample t-tests). No correction for multiple comparisons
# is applied, as each combination is treated as an independent
# biological question.

stats <- data_norm %>%
  group_by(species, assay, time_h) %>%
  group_modify(~ {
    df <- .x
    
    if (n_distinct(df$treatment) < 2) {
      return(tibble())
    }
    
    model <- lm(log2_fc ~ treatment, data = df)
    emm   <- emmeans(model, ~ treatment)
    
    contrast(emm, method = "trt.vs.ctrl", ref = "Control", adjust = "none") %>%
      broom::tidy()
  }) %>%
  ungroup() %>%
  mutate(
    treatment = case_when(
      str_detect(contrast, "DB-S")   ~ "DB-S",
      str_detect(contrast, "MSFD-S") ~ "MSFD-S",
      TRUE                           ~ NA_character_
    ),
    significance = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""
    )
  )

write.csv(stats, "04_stats_treatment_vs_control_NO_adjustment.csv", row.names = FALSE)

# ------------------------------------------------------------
# 7. Plot settings
# ------------------------------------------------------------

output_folder <- "figures_all"
dir.create(output_folder, showWarnings = FALSE)

palette_treatment <- c(
  "Control" = "grey80",
  "DB-S"    = "#3B6FB6",
  "MSFD-S"  = "#8B2F2F"
)

# Internal species codes used as short labels in plots
species_labels <- c(
  "Blanceolatum"  = "Blanc",
  "Clepadiformis" = "Clepa",
  "Crobusta"      = "Crob",
  "Bschlosseri"   = "Bsch",
  "Cintestinalis" = "Cint"
)

# Full italic species names for facet labels (parsed as expressions)
species_full_labels <- c(
  "Blanc" = "italic('B. lanceolatum')",
  "Clepa" = "italic('C. lepadiformis')",
  "Crob"  = "italic('C. robusta')",
  "Bsch"  = "italic('B. schlosseri')",
  "Cint"  = "italic('Ciona intestinalis')"
)

species_facet_labels <- as_labeller(species_full_labels, label_parsed)

# Helper: returns mean as a flat errorbar (used for the mean tick mark)
mean_line <- function(x) {
  m <- mean(x, na.rm = TRUE)
  data.frame(y = m, ymin = m, ymax = m)
}

prepare_plot_data <- function(df_source, include_control = FALSE) {
  df <- df_source
  
  if (!include_control) {
    df <- df %>% filter(treatment != "Control")
  }
  
  df %>%
    mutate(
      species_short = recode(species, !!!species_labels, .default = species),
      time_label    = factor(paste0(as.character(time_h), " h"), levels = c("1 h", "24 h")),
      treatment     = factor(treatment, levels = c("Control", "DB-S", "MSFD-S"))
    )
}

prepare_sig_data <- function(plot_df) {
  stats %>%
    filter(!is.na(treatment), significance != "") %>%
    mutate(
      species_short = recode(species, !!!species_labels, .default = species),
      time_label    = factor(paste0(as.character(time_h), " h"), levels = c("1 h", "24 h")),
      treatment     = factor(treatment, levels = c("Control", "DB-S", "MSFD-S"))
    ) %>%
    semi_join(
      plot_df %>% distinct(assay, species_short, time_label, treatment),
      by = c("assay", "species_short", "time_label", "treatment")
    )
}

# ------------------------------------------------------------
# 8. Per-assay dot plots
# ------------------------------------------------------------
# Points  = individual technical replicates (data_tech_norm)
# Mean ± SEM = computed from biological means (data_norm)
# Asterisks = significance from stats table

plot_assay_dot <- function(assay_name, y_var, y_label, include_control, baseline = NULL) {
  
  df_summary <- prepare_plot_data(data_norm, include_control = include_control) %>%
    filter(assay == assay_name, !is.na(.data[[y_var]]), is.finite(.data[[y_var]]))
  
  df_points <- prepare_plot_data(data_tech_norm, include_control = include_control) %>%
    filter(assay == assay_name, !is.na(.data[[y_var]]), is.finite(.data[[y_var]]))
  
  if (nrow(df_summary) == 0 || nrow(df_points) == 0) {
    message("Skipping ", assay_name, ": no data for ", y_var)
    return(NULL)
  }
  
  sig_df <- prepare_sig_data(df_summary) %>%
    filter(assay == assay_name) %>%
    left_join(
      df_summary %>%
        group_by(assay, species_short, time_label, treatment) %>%
        summarise(y_group_max = max(.data[[y_var]], na.rm = TRUE), .groups = "drop"),
      by = c("assay", "species_short", "time_label", "treatment")
    ) %>%
    filter(is.finite(y_group_max))
  
  y_vals    <- df_points[[y_var]]
  y_max_data <- max(y_vals, na.rm = TRUE)
  y_min_data <- min(y_vals, na.rm = TRUE)
  y_range    <- y_max_data - y_min_data
  
  if (!is.finite(y_range) || y_range == 0) {
    y_range <- max(abs(y_max_data), 1) * 0.2
  }
  
  sig_df <- sig_df %>%
    mutate(y_sig = y_group_max + 0.07 * y_range)
  
  y_max <- max(c(y_vals, sig_df$y_sig), na.rm = TRUE)
  y_min <- min(y_vals, na.rm = TRUE)
  
  p <- ggplot(
    df_points,
    aes(
      x     = time_label,
      y     = .data[[y_var]],
      color = treatment,
      group = treatment
    )
  )
  
  if (!is.null(baseline)) {
    p <- p +
      geom_hline(
        yintercept = baseline,
        linetype   = "dashed",
        linewidth  = 0.3,
        color      = "grey70"
      )
  }
  
  p +
    geom_jitter(
      position = position_jitterdodge(jitter.width = 0.07, dodge.width = 0.55),
      size     = 2.2,
      shape    = 16,
      alpha    = 0.55
    ) +
    
    stat_summary(
      data      = df_summary,
      fun.data  = mean_se,
      geom      = "errorbar",
      aes(group = treatment),
      position  = position_dodge(width = 0.55),
      width     = 0.12,
      linewidth = 0.4,
      color     = "black",
      inherit.aes = TRUE
    ) +
    
    stat_summary(
      data      = df_summary,
      fun.data  = mean_line,
      geom      = "errorbar",
      aes(group = treatment),
      position  = position_dodge(width = 0.55),
      width     = 0.32,
      linewidth = 1.0,
      color     = "black",
      inherit.aes = TRUE
    ) +
    
    geom_text(
      data        = sig_df,
      aes(x = time_label, y = y_sig, label = significance, group = treatment),
      inherit.aes = FALSE,
      position    = position_dodge(width = 0.55),
      size        = 4.2,
      fontface    = "bold",
      vjust       = 0
    ) +
    
    facet_grid(. ~ species_short, labeller = labeller(species_short = species_facet_labels)) +
    
    scale_color_manual(
      values = palette_treatment,
      breaks = if (include_control) c("Control", "DB-S", "MSFD-S") else c("DB-S", "MSFD-S")
    ) +
    
    coord_cartesian(
      ylim = c(
        y_min - max(0.03 * abs(y_min), 0.05 * y_range),
        y_max + max(0.05 * abs(y_max), 0.10 * y_range)
      ),
      clip = "off"
    ) +
    
    labs(title = assay_name, x = NULL, y = y_label, color = "Treatment") +
    
    theme_classic(base_size = 12) +
    theme(
      plot.title           = element_text(face = "bold", size = 15, hjust = 0),
      axis.text.x          = element_text(color = "black", size = 10.5),
      axis.text.y          = element_text(color = "black", size = 10.5),
      axis.title.y         = element_text(size = 12),
      strip.background     = element_blank(),
      strip.text           = element_text(size = 12),
      legend.position      = "right",
      legend.title         = element_text(face = "bold"),
      panel.grid.major.y   = element_line(color = "grey93", linewidth = 0.25),
      panel.grid.major.x   = element_blank(),
      panel.grid.minor     = element_blank(),
      panel.spacing.x      = unit(1.0, "lines"),
      plot.margin          = margin(6, 12, 6, 6)
    )
}

save_figure_set <- function(prefix, y_var, y_label, include_control, baseline = NULL) {
  plot_df <- prepare_plot_data(data_norm, include_control = include_control)
  assays  <- unique(plot_df$assay)
  
  for (a in assays) {
    safe_name <- gsub("[^A-Za-z0-9_\\-]", "_", a)
    
    p <- plot_assay_dot(
      assay_name      = a,
      y_var           = y_var,
      y_label         = y_label,
      include_control = include_control,
      baseline        = baseline
    )
    
    if (is.null(p)) next
    
    ggsave(
      filename = file.path(output_folder, paste0(prefix, "_", safe_name, ".pdf")),
      plot     = p,
      width    = fig_width,
      height   = fig_height,
      device   = "pdf"
    )
    
    ggsave(
      filename = file.path(output_folder, paste0(prefix, "_", safe_name, ".png")),
      plot     = p,
      width    = fig_width,
      height   = fig_height,
      dpi      = fig_dpi
    )
  }
}

# ------------------------------------------------------------
# 9. Per-species overview plots (all assays on one panel)
# ------------------------------------------------------------

assay_order <- c(
  "NADPHOX",
  "CAT",
  "GR",
  "MDA",
  "Nitrotyrosine",
  "8-OHdG",
  "OCR",
  "OxPhos efficiency",
  "ATP synthesis"
)

plot_species_overview <- function(species_name, y_var, y_label, baseline) {
  
  df_summary <- prepare_plot_data(data_norm, include_control = FALSE) %>%
    filter(species_short == species_name, !is.na(.data[[y_var]]), is.finite(.data[[y_var]])) %>%
    mutate(assay = factor(assay, levels = assay_order)) %>%
    filter(!is.na(assay))
  
  df_points <- prepare_plot_data(data_tech_norm, include_control = FALSE) %>%
    filter(species_short == species_name, !is.na(.data[[y_var]]), is.finite(.data[[y_var]])) %>%
    mutate(assay = factor(assay, levels = assay_order)) %>%
    filter(!is.na(assay))
  
  if (nrow(df_summary) == 0 || nrow(df_points) == 0) {
    message("Skipping ", species_name, ": no data available for ", y_var)
    return(NULL)
  }
  
  sig_df <- prepare_sig_data(df_summary) %>%
    filter(species_short == species_name) %>%
    mutate(assay = factor(assay, levels = assay_order)) %>%
    filter(!is.na(assay)) %>%
    left_join(
      df_summary %>%
        group_by(assay, time_label, treatment) %>%
        summarise(y_group_max = max(.data[[y_var]], na.rm = TRUE), .groups = "drop"),
      by = c("assay", "time_label", "treatment")
    ) %>%
    filter(is.finite(y_group_max))
  
  y_vals     <- df_points[[y_var]]
  y_max_data <- max(y_vals, na.rm = TRUE)
  y_min_data <- min(y_vals, na.rm = TRUE)
  y_range    <- y_max_data - y_min_data
  
  if (!is.finite(y_range) || y_range == 0) {
    y_range <- max(abs(y_max_data), 1) * 0.2
  }
  
  sig_df <- sig_df %>%
    mutate(y_sig = y_group_max + 0.07 * y_range)
  
  y_max <- max(c(y_vals, sig_df$y_sig), na.rm = TRUE)
  y_min <- min(y_vals, na.rm = TRUE)
  
  species_title <- species_full_labels[[species_name]]
  if (is.null(species_title)) species_title <- species_name
  
  ggplot(
    df_points,
    aes(
      x     = assay,
      y     = .data[[y_var]],
      color = treatment,
      group = treatment
    )
  ) +
    geom_hline(
      yintercept = baseline,
      linetype   = "dashed",
      linewidth  = 0.3,
      color      = "grey70"
    ) +
    
    geom_jitter(
      position = position_jitterdodge(jitter.width = 0.07, dodge.width = 0.55),
      size     = 2.1,
      shape    = 16,
      alpha    = 0.55
    ) +
    
    stat_summary(
      data      = df_summary,
      fun.data  = mean_se,
      geom      = "errorbar",
      aes(group = treatment),
      position  = position_dodge(width = 0.55),
      width     = 0.12,
      linewidth = 0.4,
      color     = "black",
      inherit.aes = TRUE
    ) +
    
    stat_summary(
      data      = df_summary,
      fun.data  = mean_line,
      geom      = "errorbar",
      aes(group = treatment),
      position  = position_dodge(width = 0.55),
      width     = 0.32,
      linewidth = 1.0,
      color     = "black",
      inherit.aes = TRUE
    ) +
    
    geom_text(
      data        = sig_df,
      aes(x = assay, y = y_sig, label = significance, group = treatment),
      inherit.aes = FALSE,
      position    = position_dodge(width = 0.55),
      size        = 3.8,
      fontface    = "bold",
      vjust       = 0
    ) +
    
    facet_grid(. ~ time_label) +
    
    scale_color_manual(values = palette_treatment, breaks = c("DB-S", "MSFD-S")) +
    
    coord_cartesian(
      ylim = c(
        y_min - max(0.03 * abs(y_min), 0.05 * y_range),
        y_max + max(0.05 * abs(y_max), 0.12 * y_range)
      ),
      clip = "off"
    ) +
    
    labs(title = NULL, x = NULL, y = y_label, color = "Treatment") +
    
    annotate(
      "text",
      x     = -Inf, y = Inf,
      label = species_title,
      parse = species_name %in% names(species_full_labels),
      hjust = -0.05,
      vjust = 1.2,
      size  = 5
    ) +
    
    theme_classic(base_size = 12) +
    theme(
      axis.text.x        = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", size = 9.5),
      axis.text.y        = element_text(color = "black", size = 10.5),
      axis.title.y       = element_text(size = 12),
      strip.background   = element_blank(),
      strip.text         = element_text(face = "bold", size = 12),
      legend.position    = "right",
      legend.title       = element_text(face = "bold"),
      panel.grid.major.y = element_line(color = "grey93", linewidth = 0.25),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.spacing.x    = unit(1.0, "lines"),
      plot.margin        = margin(6, 12, 6, 6)
    )
}

save_species_overviews <- function(y_var, y_label, baseline, prefix) {
  species_to_plot <- prepare_plot_data(data_norm, include_control = FALSE) %>%
    distinct(species_short) %>%
    pull(species_short)
  
  for (sp in species_to_plot) {
    p <- plot_species_overview(
      species_name = sp,
      y_var        = y_var,
      y_label      = y_label,
      baseline     = baseline
    )
    
    if (is.null(p)) next
    
    ggsave(
      filename = file.path(output_folder, paste0(prefix, "_", sp, ".pdf")),
      plot     = p,
      width    = 9.5,
      height   = fig_height,
      device   = "pdf"
    )
    
    ggsave(
      filename = file.path(output_folder, paste0(prefix, "_", sp, ".png")),
      plot     = p,
      width    = 9.5,
      height   = fig_height,
      dpi      = fig_dpi
    )
  }
}

# ------------------------------------------------------------
# 10. Generate all figures
# ------------------------------------------------------------

save_figure_set(
  prefix          = "log2FC",
  y_var           = "log2_fc",
  y_label         = expression(log[2]~"fold change"),
  include_control = FALSE,
  baseline        = 0
)

save_figure_set(
  prefix          = "FC",
  y_var           = "fc",
  y_label         = "fold change",
  include_control = FALSE,
  baseline        = 1
)

save_figure_set(
  prefix          = "log2raw",
  y_var           = "log2_value",
  y_label         = expression(log[2]~"raw value"),
  include_control = TRUE,
  baseline        = NULL
)

save_figure_set(
  prefix          = "raw",
  y_var           = "value",
  y_label         = "raw value",
  include_control = TRUE,
  baseline        = NULL
)

save_species_overviews(
  y_var    = "log2_fc",
  y_label  = expression(log[2]~"fold change"),
  baseline = 0,
  prefix   = "log2FC"
)

save_species_overviews(
  y_var    = "fc",
  y_label  = "fold change",
  baseline = 1,
  prefix   = "FC"
)

# ------------------------------------------------------------
# 11. Session info
# ------------------------------------------------------------

message("All figures saved to: ", normalizePath(output_folder))
writeLines(capture.output(sessionInfo()), "06_sessionInfo.txt")