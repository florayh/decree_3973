#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Replication package: Decree 3973 and fire in Bolivia
# Purpose: Descriptive figures: annual burned area by tenure, what burned forest
#          became, and the most affected protected areas and Indigenous territories.
#
# Inputs:
#   data/fire_tenure_long.rds
#   data/pa_ti_fire_summary.csv
#
# Outputs:
#   output/figures/annual_burned_lines_by_tenure.pdf, annual_burned_by_tenure.pdf (Fig. 1)
#   output/figures/transition_by_tenure.pdf (Fig. 3)
#   output/figures/top10_pa_ti.pdf (SI Fig. S1), event_time_conversion.pdf (SI Fig. S2)
#
# Run from the root of the replication package.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

library(data.table)
library(ggplot2)
source("code/names_helpers.R")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 0. Setup -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

data_root <- "data"
zone_dir  <- data_root
fig_dir   <- file.path("output", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cl   <- readRDS(file.path(zone_dir, "fire_tenure_long.rds"))
summ <- fread(file.path(zone_dir, "pa_ti_fire_summary.csv"))
# Tenure names shown in the paper. Only the labels used for
# display change here; fire_tenure_long.rds keeps the names set in
# 2_clean_fire_tenure.R. Keep in sync with 14_descriptive_tables.R.
TENURE_DISPLAY <- c("Campesino" = "Communal", "Tierra fiscal" = "Untitled public")
stopifnot(all(names(TENURE_DISPLAY) %in% cl$tenure_labels))
cl$tenure_labels <- ifelse(cl$tenure_labels %in% names(TENURE_DISPLAY),
                           TENURE_DISPLAY[cl$tenure_labels], cl$tenure_labels)
DECREE_YEAR <- cl$decree_year
END_YEAR    <- cl$end_year
AG_CODES    <- cl$ag_codes
HORIZONS    <- cl$horizons
Y_FIRST     <- min(cl$fire_years)
N_TOP <- 10
TRANS_H <- 3L   # horizon (years after the fire) for the transition figure
EN <- "\u2013"   # en dash for year ranges (cairo_pdf embeds it)
PRE_LAB  <- sprintf("Fires %d%s%d (pre-decree)", Y_FIRST, EN, DECREE_YEAR - 1)
POST_LAB <- sprintf("Fires %d%s%d (post-decree)", DECREE_YEAR, EN, END_YEAR - 1)

cover_levels <- cl$cover_labels   # Forest, Natural grass/shrub, Pasture, Soy, Other cropland, Mosaic, Other
# Natural grass/shrub and pasture share one hue (light vs dark gold/ochre)
# because both are grazing land; the shade separates natural from planted.
# Palette checked for colour-vision separation: all adjacent-pair checks pass
# on a light surface; contrast of the two light fills is below 3:1, covered by the legend
# and the white gaps between segments.
cover_cols <- c("Forest" = "#008300", "Natural grass/shrub" = "#d9a93a",
                "Pasture" = "#8c5a12", "Soy" = "#e87ba4", "Other cropland" = "#4a3aa7",
                "Mosaic" = "#eb6834", "Other" = "#3b6fb6")
period_cols <- c("#6b7280", "#c2410c")   # pre-decree grey, post-decree rust
# One colour per tenure group for the line figure, checked the same way.
group_cols <- c("Protected lands" = "#008300", "Indigenous territories" = "#2a78d6",
                "Private small" = "#b8860b", "Private large" = "#c2410c",
                "Communal" = "#7c3aed", "Untitled public" = "#d6336c")

theme_set(theme_minimal(base_size = 11) +
            theme(panel.grid.minor = element_blank(),
                  panel.grid.major.x = element_blank(),
                  strip.text = element_text(face = "bold"),
                  legend.position = "bottom",
                  plot.title = element_text(face = "bold")))

# Tenure groups used in figures 1, 1b, 3, 4, 5: the six grid dominant-tenure
# classes (paper definition; protected lands = PAs + forest reserves). Mixed
# (code 7) is left out of the figures. PA/TI polygons appear only in figure 2.
group_levels <- cl$tenure_labels[c(5, 4, 1, 2, 3, 6)]
stopifnot(identical(group_levels, names(group_cols)))
group_of <- function(dt) {
  dt <- dt[zone_type == "TENURE"]
  dt[, group := cl$tenure_labels[as.integer(sub("TEN_", "", zone_id))]]
  dt[group %in% group_levels]
}
GRID_NOTE <- "Tenure: dominant class of 2 km grid cells (plurality >= 40%); protected lands = protected areas + forest reserves."
period_of <- function(y) factor(fifelse(y < DECREE_YEAR, PRE_LAB, POST_LAB), levels = c(PRE_LAB, POST_LAB))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 1. Annual burned area by tenure, stacked by pre-fire cover -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("=== Figure 1: annual burned area ===")
ann <- group_of(copy(cl$annual))[, .(area_kha = sum(area_ha) / 1e3), by = .(group, year, pre_label)]
ann[, group := factor(group, levels = group_levels)]
ann[, pre_label := factor(pre_label, levels = rev(cover_levels))]

p1 <- ggplot(ann, aes(x = year, y = area_kha, fill = pre_label)) +
  geom_col(width = 0.8, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = DECREE_YEAR - 0.5, linetype = "dashed", colour = "grey30", linewidth = 0.4) +
  facet_wrap(~ group, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = cover_cols, breaks = cover_levels, name = "Cover the year before the fire") +
  scale_x_continuous(breaks = seq(Y_FIRST, END_YEAR, 2)) +
  labs(x = NULL, y = "Burned area (thousand ha)",
       caption = sprintf("MapBiomas Fire Collection 1 and land cover Collection 4. Dashed line: Supreme Decree 3973 (July %d).\n%s", DECREE_YEAR, GRID_NOTE)) +
  guides(fill = guide_legend(nrow = 1))
ggsave(file.path(fig_dir, "annual_burned_by_tenure.pdf"), p1, width = 9, height = 8, device = cairo_pdf)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 1b. Annual burned area, one line per tenure group -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Same quantity as Figure 1 summed over pre-fire cover (gross burned area:
# a pixel burned in k years counts k times), all groups on one axis.
# Point shapes are a second encoding so the lines are legible without colour.

message("=== Figure 1b: annual burned area, lines ===")
ann_tot <- ann[, .(area_kha = sum(area_kha)), by = .(group, year)]
setorder(ann_tot, group, year)
stopifnot(ann_tot[, .N, by = group][, all(N == length(cl$fire_years))])

p1b <- ggplot(ann_tot, aes(x = year, y = area_kha, colour = group, shape = group)) +
  geom_vline(xintercept = DECREE_YEAR - 0.5, linetype = "dashed", colour = "grey30", linewidth = 0.4) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.2, fill = "white") +
  scale_colour_manual(values = group_cols, breaks = group_levels, name = NULL) +
  scale_shape_manual(values = c(16, 17, 15, 18, 21, 25), breaks = group_levels, name = NULL) +
  scale_x_continuous(breaks = seq(Y_FIRST, END_YEAR, 1)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Burned area (thousand ha)",
       caption = sprintf("MapBiomas Fire Collection 1. Gross burned area (re-burns counted each year). Dashed line: Supreme Decree 3973 (July %d).\n%s", DECREE_YEAR, GRID_NOTE)) +
  guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
  theme(panel.grid.major.x = element_line())
ggsave(file.path(fig_dir, "annual_burned_lines_by_tenure.pdf"), p1b, width = 9, height = 5, device = cairo_pdf)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 2. Top-10 PAs and TIs -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("=== Figure 2: top-10 ===")
top <- summ[, .SD[order(-gross_post_ha)][seq_len(min(N_TOP, .N))], by = zone_type]
top[, name := display_name(zone_name)]
# PA names repeat across categories (e.g. Kaa-Iya PN and ANMI): make labels unique
top[zone_type == "PA", name := paste0(name, " (", sub("^(.*) \\((.*)\\)$", "\\1, \\2", pa_cat_short(category, jurisdiction)), ")")]
stopifnot(!anyDuplicated(top[, .(zone_type, name)]))
top_long <- melt(top[, .(zone_type, zone_id, name, area_ha, gross_pre_ha, gross_post_ha)],
                 id.vars = c("zone_type", "zone_id", "name", "area_ha"),
                 measure.vars = c("gross_pre_ha", "gross_post_ha"), variable.name = "period", value.name = "burned_ha")
top_long[, burned_kha := burned_ha / 1e3]
top_long[, period := factor(period, levels = c("gross_pre_ha", "gross_post_ha"),
                            labels = c(sprintf("%d%s%d", Y_FIRST, EN, DECREE_YEAR - 1), sprintf("%d%s%d", DECREE_YEAR, EN, END_YEAR)))]
top_long[, zone_type := factor(zone_type, levels = c("PA", "TI"),
                               labels = c("Protected areas", "Indigenous territories"))]
# order bars by post-decree burned area within panel
ord <- top[order(zone_type, gross_post_ha)]
top_long[, name := factor(name, levels = unique(ord$name))]

p2 <- ggplot(top_long, aes(x = name, y = burned_kha, fill = period)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  coord_flip() +
  facet_wrap(~ zone_type, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = period_cols, name = "Fire years") +
  labs(x = NULL, y = "Gross burned area (thousand ha; re-burns counted each year)",
       caption = sprintf("Top 10 lowland polygons by burned area %d%s%d. Polygon areas differ (see tables); shares of area burned are in the top-10 tables.", DECREE_YEAR, EN, END_YEAR)) +
  theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line())
ggsave(file.path(fig_dir, "top10_pa_ti.pdf"), p2, width = 10, height = 5, device = cairo_pdf)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 3. Transition: pre-fire cover -> cover at t+TRANS_H, by tenure and period -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("=== Figure 3: transitions at t+", TRANS_H, " ===")
# Event-time data at a fixed horizon so every cohort has had the same time to
# convert; cohorts with fire_year + TRANS_H > END_YEAR are absent by construction.
# Burned forest only. The grassland panel was dropped: savanna
# that burns every year or two got its first in-window fire in 2015-2016 by
# construction under the first-fire definition then in use. Cohorts are yearly
# (a pixel is in every year it burns), so the panel could be
# restored (pre == 2).
#
# transition_fig(): absolute area (kha) rather than shares -- bar length is the
# extent of burned forest in the cohort group, segments its cover at t+TRANS_H.
# Area axis shared across the pre/post panels (same number of cohorts in each).
#   ev      event rows already restricted to the groups to plot, with `group`
#   levels  group order (top to bottom)
#   note    extra caption line describing the tenure source
transition_fig <- function(ev, levels, note) {
  tr <- ev[horizon == as.character(TRANS_H) & pre == 1]
  tr[, period := period_of(fire_year)]
  tr_cohorts <- tr[, .(lo = min(fire_year), hi = max(fire_year)), by = period][order(period)]
  # Facet labels name the cohorts actually present at this horizon
  tr_cohorts[, label := sprintf("Fires %d%s%d (%s)", lo, EN, hi,
                                fifelse(lo < DECREE_YEAR, "pre-decree", "post-decree"))]
  tr[, period := factor(period, levels = tr_cohorts$period, labels = tr_cohorts$label)]
  trs <- tr[, .(area_kha = sum(area_ha) / 1e3), by = .(group, period, post_label)]
  trs[, total_kha := sum(area_kha), by = .(group, period)]
  trs[, group := factor(group, levels = rev(levels))]
  trs[, post_label := factor(post_label, levels = rev(cover_levels))]
  lab <- unique(trs[, .(group, period, total_kha)])

  ggplot(trs, aes(x = group, y = area_kha, fill = post_label)) +
    geom_col(width = 0.75, colour = "white", linewidth = 0.2) +
    geom_text(data = lab, aes(x = group, y = total_kha, label = formatC(total_kha, format = "f", digits = 0, big.mark = ",")),
              inherit.aes = FALSE, hjust = -0.15, size = 2.8, colour = "grey30") +
    coord_flip(clip = "off") +
    facet_wrap(~ period, ncol = 2) +
    scale_fill_manual(values = cover_cols, breaks = cover_levels, name = sprintf("Cover %d years after the fire", TRANS_H)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12)), labels = scales::comma) +
    labs(x = NULL, y = sprintf("Burned forest (thousand ha), by cover at t+%d", TRANS_H),
         caption = sprintf("Yearly cohorts %s: pixels that were forest the year before a fire, by cover %d years later.\nA pixel burning in several years is in each year's cohort. Labels: total burned forest in the group (kha).\n%s",
                           paste(sprintf("%d%s%d", tr_cohorts$lo, EN, tr_cohorts$hi), collapse = " and "),
                           TRANS_H,
                           note)) +
    guides(fill = guide_legend(nrow = 1)) +
    theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line())
}

p3 <- transition_fig(group_of(copy(cl$event)), group_levels, GRID_NOTE)
ggsave(file.path(fig_dir, "transition_by_tenure.pdf"), p3, width = 10, height = 4, device = cairo_pdf)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 4. Event-time: share of burned forest in agriculture at t+h -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("=== Figure 4: event-time ===")
ev <- group_of(copy(cl$event))[pre == 1]
ev[, h := as.integer(horizon)]
by_cohort <- ev[, .(share_ag = 100 * sum(area_ha[post %in% AG_CODES]) / sum(area_ha),
                    area_ha = sum(area_ha)), by = .(group, fire_year, h)]
by_cohort[, period := period_of(fire_year)]
# Pooled pre / post: balanced panel of cohorts observed at every horizon
# (fire_year + max(HORIZONS) <= END_YEAR), weighted by burned-forest area
MAX_H <- max(HORIZONS)
pooled <- ev[fire_year + MAX_H <= END_YEAR,
             .(share_ag = 100 * sum(area_ha[post %in% AG_CODES]) / sum(area_ha)),
             by = .(group, period = period_of(fire_year), h)]
pooled_cohorts <- ev[fire_year + MAX_H <= END_YEAR, .(lo = min(fire_year), hi = max(fire_year)), by = period_of(fire_year)]
by_cohort[, group := factor(group, levels = group_levels)]
pooled[, group := factor(group, levels = group_levels)]

p4 <- ggplot() +
  geom_line(data = by_cohort, aes(x = h, y = share_ag, group = fire_year, colour = period),
            alpha = 0.35, linewidth = 0.5) +
  geom_line(data = pooled, aes(x = h, y = share_ag, colour = period), linewidth = 1.4) +
  geom_point(data = pooled, aes(x = h, y = share_ag, colour = period), size = 2) +
  facet_wrap(~ group, ncol = 3) +
  scale_colour_manual(values = period_cols, name = NULL) +
  scale_x_continuous(breaks = HORIZONS, labels = paste0("t+", HORIZONS)) +
  labs(x = "Years after the fire", y = "Share of burned forest in pasture, crops, soy or mosaic (%)",
       caption = sprintf("Thin lines: fire-year cohorts (observed through %d). Bold: cohorts with full %d-year windows (%s), pooled and weighted by burned forest area.",
                         END_YEAR, MAX_H,
                         paste(sprintf("%d%s%d", pooled_cohorts$lo, EN, pooled_cohorts$hi), collapse = " and "))) +
  theme(panel.grid.major.x = element_line())
ggsave(file.path(fig_dir, "event_time_conversion.pdf"), p4, width = 10, height = 6, device = cairo_pdf)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 5. Event-time: area of burned forest in agriculture at t+h (kha) -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("=== Figure 5: event-time, area ===")
# Per cohort: ha of burned forest in agriculture at t+h (thin lines);
# per period: sum over the balanced cohorts (bold)
area_cohort <- ev[, .(ag_kha = sum(area_ha[post %in% AG_CODES]) / 1e3), by = .(group, fire_year, h)]
area_cohort[, period := period_of(fire_year)]
area_pooled <- ev[fire_year + MAX_H <= END_YEAR,
                  .(ag_kha = sum(area_ha[post %in% AG_CODES]) / 1e3),
                  by = .(group, period = period_of(fire_year), h)]
area_cohort[, group := factor(group, levels = group_levels)]
area_pooled[, group := factor(group, levels = group_levels)]

p5 <- ggplot() +
  geom_line(data = area_cohort, aes(x = h, y = ag_kha, group = fire_year, colour = period),
            alpha = 0.35, linewidth = 0.5) +
  geom_line(data = area_pooled, aes(x = h, y = ag_kha, colour = period), linewidth = 1.4) +
  geom_point(data = area_pooled, aes(x = h, y = ag_kha, colour = period), size = 2) +
  facet_wrap(~ group, ncol = 3, scales = "free_y") +
  scale_colour_manual(values = period_cols, name = NULL) +
  scale_x_continuous(breaks = HORIZONS, labels = paste0("t+", HORIZONS)) +
  labs(x = "Years after the fire", y = "Burned forest in pasture, crops, soy or mosaic (thousand ha)",
       caption = sprintf("Thin lines: fire-year cohorts (observed through %d). Bold: sum over cohorts with full %d-year windows (%s).",
                         END_YEAR, MAX_H,
                         paste(sprintf("%d%s%d", pooled_cohorts$lo, EN, pooled_cohorts$hi), collapse = " and "))) +
  theme(panel.grid.major.x = element_line())
ggsave(file.path(fig_dir, "event_time_conversion_area.pdf"), p5, width = 10, height = 6, device = cairo_pdf)

message("Done. Figures in ", fig_dir)
