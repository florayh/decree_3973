#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Replication package: Decree 3973 and fire in Bolivia
# Purpose: Descriptive tables: land cover of burned forest three years after the fire
#          by tenure, and the most fire-affected protected areas and Indigenous
#          territories.
#
# Inputs:
#   data/fire_tenure_long.rds
#   data/pa_ti_fire_summary.csv
#   data/zones_ti_lookup.csv
#   data/within_layer_overlap.csv
#
# Outputs:
#   output/tables/fire_conversion_by_tenure.tex (SI Table S1)
#   output/tables/pa_fire_top10.tex (S2), ti_fire_top10.tex (S3)
#
# Run from the root of the replication package.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

library(data.table)
source("code/names_helpers.R")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 0. Setup -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

data_root <- "data"
zone_dir  <- data_root
tab_dir   <- file.path("output", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

N_TOP <- 10

cl   <- readRDS(file.path(zone_dir, "fire_tenure_long.rds"))
summ <- fread(file.path(zone_dir, "pa_ti_fire_summary.csv"))
# Tenure names shown in the paper. Only the labels used for
# display change here; fire_tenure_long.rds keeps the names set in
# 2_clean_fire_tenure.R. Keep in sync with 15_descriptive_figures.R.
TENURE_DISPLAY <- c("Campesino" = "Communal", "Tierra fiscal" = "Untitled public")
stopifnot(all(names(TENURE_DISPLAY) %in% cl$tenure_labels))
cl$tenure_labels <- ifelse(cl$tenure_labels %in% names(TENURE_DISPLAY),
                           TENURE_DISPLAY[cl$tenure_labels], cl$tenure_labels)
DECREE_YEAR <- cl$decree_year
END_YEAR    <- cl$end_year
YEAR0       <- cl$year0        # base year for pre-period forest (2014)
AG_CODES    <- cl$ag_codes
Y_FIRST     <- min(cl$fire_years)
PRE_LAB  <- sprintf("%d--%d", Y_FIRST, DECREE_YEAR - 1)
POST_LAB <- sprintf("%d--%d", DECREE_YEAR, END_YEAR - 1)   # cohorts with a post year
# Within-layer overlaps (PA-PA, TI-TI) from 0b_within_layer_overlap.R, for footnotes
ovl_file <- file.path(zone_dir, "within_layer_overlap.csv")
within_ovl <- if (file.exists(ovl_file)) fread(ovl_file) else NULL

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 1. Helpers -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fmt_kha <- function(x) formatC(x / 1e3, format = "f", digits = 1, big.mark = ",")
fmt_pct  <- function(x) fifelse(is.na(x), "--", formatC(x, format = "f", digits = 1))
fmt_year <- function(x) fifelse(is.na(x), "--", as.character(x))

write_tex <- function(lines, file) {
  writeLines(lines, file)
  message("  wrote ", file)
}

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 2. Top-10 tables -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

top_table <- function(zt, file, caption, label) {
  d <- summ[zone_type == zt][order(-gross_post_ha)][seq_len(min(N_TOP, .N))]
  d[, name := tex_escape(display_name(zone_name))]
  if (zt == "PA") {
    d[, cat_col := pa_cat_short(category, jurisdiction)]
  } else {
    lk <- fread(file.path(zone_dir, "zones_ti_lookup.csv"))[, .(zone_id, first_title_year)]
    d <- merge(d, lk, by = "zone_id", sort = FALSE)
    d[, cat_col := as.character(first_title_year)]
    setorder(d, -gross_post_ha)
  }
  cat_hdr <- if (zt == "PA") "Category" else "First title"

  rows <- d[, sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
                      name, cat_col, fmt_kha(area_ha),
                      fmt_kha(gross_pre_ha), fmt_kha(gross_post_ha), fmt_pct(pct_burned_any),
                      fmt_kha(forest_burned_ha), fmt_pct(pct_forest_burned),
                      fmt_year(worst_year), fmt_pct(share_all_ag))]
  n_all <- summ[zone_type == zt, .N]
  tot <- summ[zone_type == zt, .(area = sum(area_ha), pre = sum(gross_pre_ha), post = sum(gross_post_ha),
                                 any = 100 * sum(burned_any_ha) / sum(area_ha),
                                 fb = sum(forest_burned_ha),
                                 fbp = 100 * sum(forest_burned_ha) / sum(forest_2014_ha),
                                 # share_all_ag is NA where forest_burned_ha == 0, so dropping NA terms is exact
                                 ag = 100 * sum(forest_burned_ha * share_all_ag / 100, na.rm = TRUE) / sum(forest_burned_ha))]
  ovl_note <- if (!is.null(within_ovl) && nrow(within_ovl[zone_type == zt])) {
    o <- within_ovl[zone_type == zt]
    sprintf("The total row sums zones; %d pairs of %s overlap (nested or shared boundaries), %s kha in all, counted in both members.",
            nrow(o), if (zt == "PA") "PAs" else "TIs", formatC(sum(o$overlap_ha) / 1e3, format = "f", digits = 1, big.mark = ","))
  } else ""
  tot_row <- sprintf("\\midrule All %d lowland %s & & %s & %s & %s & %s & %s & %s & & %s \\\\",
                     n_all, if (zt == "PA") "PAs" else "TIs",
                     fmt_kha(tot$area), fmt_kha(tot$pre), fmt_kha(tot$post), fmt_pct(tot$any),
                     fmt_kha(tot$fb), fmt_pct(tot$fbp), fmt_pct(tot$ag))

  lines <- c(
    "\\begin{table}[htbp]\\centering",
    sprintf("\\caption{%s}", caption),
    sprintf("\\label{%s}", label),
    "\\footnotesize",
    "\\setlength{\\tabcolsep}{3pt}",  # local to the table environment
    "\\begin{tabular}{llrrrrrrcr}",
    "\\toprule",
    # Two header rows so no single column is wider than its numbers
    sprintf(" & & Area & \\multicolumn{2}{c}{Burned (kha)} & \\%% & \\multicolumn{2}{c}{Forest burned} & Worst & \\%% ag. \\\\"),
    "\\cmidrule(lr){4-5}\\cmidrule(lr){7-8}",
    sprintf("Name & %s & (kha) & %d--%02d & %d--%02d & burned & kha & \\%% of %d & year & by %d \\\\",
            cat_hdr, Y_FIRST, (DECREE_YEAR - 1) %% 100, DECREE_YEAR, END_YEAR %% 100, YEAR0, END_YEAR),
    "\\midrule",
    rows,
    tot_row,
    "\\bottomrule",
    "\\end{tabular}",
    "\\begin{minipage}{\\textwidth}\\scriptsize",
    sprintf(paste(
      "\\emph{Notes:} MapBiomas Fire Bolivia Collection 1 (30 m Landsat) and MapBiomas land cover Collection 4.",
      "Zones are whole polygons that touch the lowland 2 km grid (mean elevation $\\leq$ 1800 m), ranked by gross burned area %d--%d.",
      "Burned (kha) sums annual burned area, so land burned in several years is counted each time; \\%% burned is the share of the polygon burned at least once in %d--%d.",
      "Forest burned: pixels classified as forest the year before a fire, summed over fire years %d--%d (a pixel burning in several years counts each year), in kha and as a share of the polygon's forest in %d, which can exceed 100; -- where the polygon had no forest or no fire.",
      "\\%% ag.: share of that burned forest classified as pasture, cropland, soy (Song et al.) or mosaic in %d.",
      "%s %s"),
      DECREE_YEAR, END_YEAR, Y_FIRST, END_YEAR, Y_FIRST, END_YEAR - 1, YEAR0, END_YEAR,
      if (zt == "PA") "PN: parque nacional; ANMI: \\'area natural de manejo integrado. Jurisdiction in parentheses."
      else "TIs are INRA-titled TCO/TIOC parcels (2018 cadastre) dissolved by title holder; first title year shown.",
      ovl_note),
    "\\end{minipage}",
    "\\end{table}")
  write_tex(lines, file)
}

message("=== Top-10 tables ===")
top_table("PA", file.path(tab_dir, "pa_fire_top10.tex"),
          sprintf("Most fire-affected protected areas in lowland Bolivia, %d--%d", Y_FIRST, END_YEAR),
          "tab:pa_fire_top10")
top_table("TI", file.path(tab_dir, "ti_fire_top10.tex"),
          sprintf("Most fire-affected indigenous territories in lowland Bolivia, %d--%d", Y_FIRST, END_YEAR),
          "tab:ti_fire_top10")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 3. Conversion by tenure x decree period, cover at t+TRANS_H -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Same horizon as the transition figure: every cohort is observed the same
# number of years after each fire, so pre- and post-decree shares are
# comparable. Cohorts with fire_year + TRANS_H > END_YEAR are absent from the
# event export by construction (post-decree block = DECREE_YEAR..END_YEAR-TRANS_H).

TRANS_H <- 3L   # years after the fire (keep equal to TRANS_H in 15_descriptive_figures.R)
stopifnot(as.character(TRANS_H) %in% cl$horizons)

message("=== Conversion by tenure at t+", TRANS_H, " ===")
ev <- copy(cl$event)[horizon == as.character(TRANS_H)]
# Period labels from the cohorts actually present at this horizon
pre_yrs  <- range(ev[fire_year <  DECREE_YEAR, fire_year])
post_yrs <- range(ev[fire_year >= DECREE_YEAR, fire_year])
PRE_LAB_H  <- sprintf("%d--%d", pre_yrs[1],  pre_yrs[2])
POST_LAB_H <- sprintf("%d--%d", post_yrs[1], post_yrs[2])
ev[, period := fifelse(fire_year < DECREE_YEAR, PRE_LAB_H, POST_LAB_H)]
# Groups: the grid dominant-tenure classes (paper definition; protected lands =
# PAs + forest reserves) plus their sum. PA/TI polygons are used only in the
# per-zone top-10 tables.
ev <- ev[zone_type == "TENURE"]
stopifnot(nrow(ev) > 0)
ev[, group := cl$tenure_labels[as.integer(sub("TEN_", "", zone_id))]]
ev <- rbind(ev, copy(ev)[, group := "All lowlands"])
group_order <- c(cl$tenure_labels[c(5, 4, 1, 2, 3, 6, 7)], "All lowlands")
stopifnot(all(ev$group %in% group_order))

conv_block <- function(pre_code) {
  b <- ev[pre == pre_code, .(burned_kha = sum(area_ha) / 1e3,
                             forest  = 100 * sum(area_ha[post == 1]) / sum(area_ha),
                             grass   = 100 * sum(area_ha[post == 2]) / sum(area_ha),
                             pasture = 100 * sum(area_ha[post == 3]) / sum(area_ha),
                             soy     = 100 * sum(area_ha[post == 4]) / sum(area_ha),
                             crop    = 100 * sum(area_ha[post == 5]) / sum(area_ha),
                             mosaic  = 100 * sum(area_ha[post == 6]) / sum(area_ha),
                             other   = 100 * sum(area_ha[post == 7]) / sum(area_ha),
                             all_ag  = 100 * sum(area_ha[post %in% AG_CODES]) / sum(area_ha)),
         by = .(group, period)]
  b[, group := factor(group, levels = group_order)]
  setorder(b, group, period)
  b
}
block_rows <- function(b) {
  b[, sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s & \\textbf{%s} \\\\",
              ifelse(duplicated(group), "", as.character(group)), period,
              formatC(burned_kha, format = "f", digits = 1, big.mark = ","),
              fmt_pct(forest), fmt_pct(grass), fmt_pct(pasture), fmt_pct(soy), fmt_pct(crop),
              fmt_pct(mosaic), fmt_pct(other), fmt_pct(all_ag))]
}
bf <- conv_block(1)   # burned forest only; the grassland block was dropped
                      # when cohorts were still first-fire (left-censored savanna). Under the
                      # yearly-cohort definition it could be restored (conv_block(2)).

lines <- c(
  "\\begin{table}[htbp]\\centering",
  sprintf("\\caption{Land cover of burned forest %d years after the fire, by tenure and fire period}", TRANS_H),
  "\\label{tab:fire_conversion_by_tenure}",
  "\\footnotesize",
  "\\setlength{\\tabcolsep}{3pt}",
  "\\begin{tabular}{llrrrrrrrrr}",
  "\\toprule",
  sprintf(" & & & \\multicolumn{8}{c}{Share of burned forest by cover at $t+%d$ (\\%%)} \\\\", TRANS_H),
  "\\cmidrule(lr){4-11}",
  # Two header rows so no single column is wider than its numbers
  " & Fire & Burned & & Nat. & & & Other & & & All \\\\",
  "Tenure & years & (kha) & Forest & grass & Pasture & Soy & crop & Mosaic & Other & ag. \\\\",
  "\\midrule",
  block_rows(bf),
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{minipage}{\\textwidth}\\scriptsize",
  sprintf(paste(
    "\\emph{Notes:} Yearly fire cohorts: every 30 m pixel classified as forest the year before a fire in %d--%d enters the cohort of that fire year, with its MapBiomas Collection 4 cover %d years after the fire; a pixel that burns in several years is in each year's cohort (cover in %d is the latest available, so fire years after %d are not observed at $t+%d$).",
    "Soy follows Song et al. and overrides MapBiomas cropland; All ag. = pasture + soy + other crop + mosaic.",
    "Tenure is the dominant class of the pixel's 2 km grid cell (INRA 2019 property types, protected areas and forest reserves; plurality $\\geq$ 40\\%%, Mixed otherwise), the categories used in the paper:",
    "Protected lands = protected areas + forest reserves; Indigenous territories = titled TCO/TIOC; Communal = \\emph{campesino} titles; Untitled public = residual untitled land (\\emph{tierra fiscal}). All lowlands sums the classes. Fire years split at Supreme Decree 3973 (July %d)."),
    pre_yrs[1], post_yrs[2], TRANS_H, END_YEAR, END_YEAR - TRANS_H, TRANS_H, DECREE_YEAR),
  "\\end{minipage}",
  "\\end{table}")
write_tex(lines, file.path(tab_dir, "fire_conversion_by_tenure.tex"))

message("Done. Tables in ", tab_dir)
