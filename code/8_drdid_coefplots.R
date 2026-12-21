#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Replication package: Decree 3973 and fire in Bolivia
# Purpose: Coefficient plots of the pooled and by-tenure estimates. Reads the
#          estimates written by scripts 3 and 4; no estimation here.
#
# Inputs:
#   output/estimates/drdid_pooled_atts.csv (3_drdid_main.R)
#   output/estimates/drdid_byland_atts.csv (4_drdid_byland.R)
#
# Outputs:
#   output/figures/did_drdid_fire_where_coefplot.pdf (Fig. 5)
#   output/figures/did_drdid_aftermath_coefplot.pdf (Fig. 6)
#   output/figures/did_drdid_landuse_coefplot.pdf (SI Fig. S15)
#   output/figures/did_drdid_fireforest_coefplot.pdf, did_drdid_fireforest_h1_coefplot.pdf (SI Fig. S16)
#
# Run from the root of the replication package.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

library(data.table)
library(ggplot2)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 1. Paths and settings -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# Same paths as 1_shared_prep.R (not sourced: it loads the full panel)
data_root     <- "data"
estimates_dir <- file.path("output", "estimates")
fig_dir       <- file.path("output", "figures")

# Tenure order = column order of the by-tenure tables (tenure_labels in
# 4_drdid_byland.R); the pooled estimate is drawn above them
tenure_order <- c("Lg. private", "Sm. private", "Communal", "Untitled public",
                  "Indigenous", "Protected")
pooled_label <- "All cells (pooled)"

# Outcome sets (same as ff_main_idx / ff_h1_idx in 1_shared_prep.R)
ff_main <- c("fburn_ha", "fburn_ag_h3_ha", "fburn_soy_h3_ha", "fburn_grazing_h3_ha")
ff_h1   <- c("fburn_ag_h1_ha", "fburn_soy_h1_ha", "fburn_grazing_h1_ha")

col_pooled <- "#2166AC"
col_tenure <- "black"
col_pct    <- "#B5471B"  # percent labels and the note that explains them

# Main-text figures: outcome = panel title, in panel order. Tenure names
# are written out in these figures (the CSVs carry the table abbreviations).
fire_where <- c(
  n_fires               = "Fire detections: all",
  n_fires_other_natural = "Fire detections: forest & other natural veg.",
  n_fires_grassland     = "Fire detections: natural grassland",
  n_fires_agricultural  = "Fire detections: agricultural land"
)
aftermath <- c(
  fburn_ha            = "Forest burned (ha)",
  fburn_ag_h3_ha      = "Burned forest to agriculture, t+3 (ha)",
  fburn_grazing_h3_ha = "Burned forest to grazing land, t+3 (ha)"
)
landuse <- c(
  primary_loss_ha = "Primary forest loss",
  forest_ha       = "Forest cover",
  all_ag_ha       = "Agriculture (total)",
  pasture_ha      = "Pasture",
  soy_area_ha     = "Soy",
  burned_mb_ha    = "Burned area, all cover types"
)
tenure_full <- c("Lg. private" = "Large private", "Sm. private" = "Small private")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 2. Load estimates -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

pooled <- fread(file.path(estimates_dir, "drdid_pooled_atts.csv"))
byland <- fread(file.path(estimates_dir, "drdid_byland_atts.csv"))

all_outs <- c(ff_main, ff_h1, names(fire_where), names(aftermath), names(landuse))
stopifnot(
  all(all_outs %in% pooled$outcome),
  all(all_outs %in% byland$outcome),
  setequal(unique(byland$tenure_label), tenure_order),
  !anyDuplicated(pooled$outcome),
  !anyDuplicated(byland[, paste(tenure, outcome)])
)
message("Pooled estimates: ", nrow(pooled), " rows; by-tenure: ", nrow(byland), " rows")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 3. Plot function -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# Adapted from coefplot_byland() in 4_drdid_byland.R: estimates on x, groups on
# y, one facet per outcome with its own x scale. The pooled row is added on
# top in a different colour and shape, separated by a dotted line.
# Optional arguments:
#   panel_titles  named vector outcome = panel title; NULL = labels of the CSVs
#   xlab          x-axis title
#   pct_labels    TRUE = write ATT as a percent of the treated pre-decree mean
#                 to the right of each interval, faded when |ATT / SE| < 1.96,
#                 and spell out the tenure names
coefplot_combined <- function(outs, filename, ncol, width, height,
                              panel_titles = NULL,
                              xlab = "ATT (ha per cell-year, 95% CI)",
                              pct_labels = FALSE) {
  plot_dt <- rbind(
    pooled[outcome %in% outs, .(group = pooled_label, outcome, label, att, se,
                                pre = treated_mean_pre)],
    byland[outcome %in% outs, .(group = tenure_label, outcome, label, att, se,
                                pre = treated_mean_pre)]
  )[!is.na(att)]
  if (nrow(plot_dt) == 0) {
    message("  Skipping ", filename, " — no estimates")
    return(invisible(NULL))
  }
  # Labels in the CSVs are already math-free; one label per outcome
  lab_map <- unique(plot_dt[, .(outcome, label)])
  stopifnot(nrow(lab_map) == length(outs), !anyDuplicated(lab_map$outcome))
  lab_map <- setNames(lab_map$label, lab_map$outcome)
  if (!is.null(panel_titles)) {
    stopifnot(setequal(names(panel_titles), outs))
    lab_map <- panel_titles
  }

  plot_dt[, `:=`(
    ci_low  = att - 1.96 * se,
    ci_high = att + 1.96 * se,
    pooled  = group == pooled_label
  )]
  plot_dt[, outcome_label := factor(lab_map[outcome], levels = lab_map[outs])]
  group_levels <- c(pooled_label, tenure_order)
  if (pct_labels) {
    # one row per panel and group, with a usable pre-decree mean
    stopifnot(nrow(plot_dt) == length(outs) * length(group_levels),
              all(is.finite(plot_dt$pre)), all(plot_dt$pre > 0))
    # no label when it would print as 0% (as in the coauthor's draft)
    plot_dt[, `:=`(
      pct_lab = fifelse(abs(100 * att / pre) >= 0.5,
                        sprintf("%+.0f%%", 100 * att / pre), ""),
      sig     = abs(att / se) >= 1.96
    )]
    is_abbr <- plot_dt$group %in% names(tenure_full)
    plot_dt[is_abbr, group := tenure_full[group]]
    is_abbr <- group_levels %in% names(tenure_full)
    group_levels[is_abbr] <- tenure_full[group_levels[is_abbr]]
  }
  plot_dt[, group := factor(group, levels = rev(group_levels))]
  stopifnot(!anyNA(plot_dt$group), !anyNA(plot_dt$outcome_label))

  p <- ggplot(plot_dt, aes(x = att, y = group, colour = pooled, shape = pooled)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    # dotted separator between the pooled row (top) and the tenure rows
    geom_hline(yintercept = length(tenure_order) + 0.5,
               linetype = "dotted", colour = "grey70") +
    geom_pointrange(aes(xmin = ci_low, xmax = ci_high), size = 0.45,
                    linewidth = 0.5, show.legend = FALSE) +
    facet_wrap(~ outcome_label, scales = "free_x", ncol = ncol) +
    scale_colour_manual(values = c(`TRUE` = col_pooled, `FALSE` = col_tenure)) +
    scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16)) +
    labs(x = xlab, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )

  if (pct_labels) {
    p <- p +
      geom_text(aes(x = ci_high, label = pct_lab, alpha = sig), hjust = -0.15,
                size = 2.8, colour = col_pct, fontface = "italic",
                show.legend = FALSE) +
      scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.45)) +
      # room on the right for the labels; no 5e-04 ticks
      scale_x_continuous(labels = scales::label_number(),
                         expand = expansion(mult = c(0.06, 0.26))) +
      labs(caption = paste("Percentages: effect as % of the pre-decree mean in",
                           "treated cells (faded if not significant at 5%)")) +
      theme(
        panel.grid.major.y = element_blank(),
        axis.title.x = element_text(size = 9.5),
        plot.caption = element_text(colour = col_pct, face = "italic",
                                    size = 9, hjust = 0.5)
      )
  } else {
    p <- p + scale_x_continuous(labels = scales::label_number())  # no 5e-04 ticks
  }

  ggsave(file.path(fig_dir, filename), p, width = width, height = height,
         device = cairo_pdf)
  message("Exported: ", file.path(fig_dir, filename))
}

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 4. Figures -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

coefplot_combined(ff_main, "did_drdid_fireforest_coefplot.pdf",
                  ncol = 2, width = 9, height = 6)
coefplot_combined(ff_h1, "did_drdid_fireforest_h1_coefplot.pdf",
                  ncol = 3, width = 10, height = 3.8)

# Main-text Figs. 5 and 6, SI Fig. S15
coefplot_combined(names(fire_where), "did_drdid_fire_where_coefplot.pdf",
                  ncol = 2, width = 8.4, height = 5.8,
                  panel_titles = fire_where, pct_labels = TRUE,
                  xlab = paste("Effect of the decree (ATT, 95% CI): fire",
                               "detections per 2 km cell per fire-season month"))
coefplot_combined(names(aftermath), "did_drdid_aftermath_coefplot.pdf",
                  ncol = 3, width = 9.6, height = 3.5,
                  panel_titles = aftermath, pct_labels = TRUE,
                  xlab = paste("Effect of the decree (ATT, 95% CI): hectares",
                               "per 2 km cell per year"))
coefplot_combined(names(landuse), "did_drdid_landuse_coefplot.pdf",
                  ncol = 3, width = 9.6, height = 5.8,
                  panel_titles = landuse, pct_labels = TRUE,
                  xlab = paste("Effect of the decree (ATT, 95% CI): hectares",
                               "per 2 km cell per year"))

message("\n=== Script 8_drdid_coefplots.R complete ===")
