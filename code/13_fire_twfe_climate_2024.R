#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Replication package: Decree 3973 and fire in Bolivia
# Purpose: Two-way fixed effects event study by fire-season year, 2015-2024, with
#          climate and drought controls.
#
# Inputs:
#   data/grid_month_panel_2km.rds
#   output/estimates/drdid_pooled_atts.csv (3_drdid_main.R)
#
# Outputs:
#   output/figures/did_fire_twfe_climate_by_year_2024.pdf (SI Fig. S18)
#   output/estimates/twfe_climate_2024.csv, twfe_climate_by_year_2024.csv,
#     did_fire_twfe_climate_2024.tex
#
# Run from the root of the replication package.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

source("code/1_shared_prep.R")

message("Package versions: fixest ", packageVersion("fixest"),
        ", data.table ", packageVersion("data.table"))
options(warn = 1)   # print each warning in the log when it occurs

end_year      <- 2024L
main_end_year <- 2022L   # last year of the main tables (scripts 3 to 11)

rm(dt, dt_fire)          # the prep's 2015-2022 copies are not used here
invisible(gc())
dt <- readRDS(file.path(data_root, "grid_month_panel_2km.rds"))
setDT(dt)
stopifnot(max(dt$year) >= end_year)
dt <- dt[year <= end_year]
stopifnot(setequal(unique(dt$year), 2015:end_year))
message("Panel 2015-", end_year, ": ", format(nrow(dt), big.mark = ","), " rows")

# Sample size and treated pre-decree mean of the main fire table
main_est <- fread(file.path(estimates_dir, "drdid_pooled_atts.csv"))
main_est <- main_est[panel == "fire_season" & outcome == "n_fires"]
stopifnot(nrow(main_est) == 1L, !anyNA(main_est$treated_mean_pre))
main_sample <- c(treated = as.integer(main_est$n_treated),
                 control = as.integer(main_est$n_control))

out_dir <- estimates_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# Remove this script's own earlier outputs first, so that a run which stops
# part-way cannot leave files from a previous run beside its own
out_files <- file.path(out_dir, c("twfe_climate_2024.csv",
                                  "twfe_climate_by_year_2024.csv",
                                  "did_fire_twfe_climate_2024.tex"))
fig_file <- file.path(fig_dir, "did_fire_twfe_climate_by_year_2024.pdf")
unlink(c(out_files, fig_file))
stopifnot(!any(file.exists(c(out_files, fig_file))))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 1. Sample: elevation filter and propensity-score trimming -----
#    (same steps as 3_drdid_main.R, section 1-PS)
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== Sample ===")

dt <- dt[treated == 1 | elevation <= 1800]
message("After elevation filter: ", uniqueN(dt$ID), " grids")

# Pre-treatment climate (all months before July 2019), one row per grid
grid_covs <- dt[event_time < 0, .(
  mean_temp_pre   = mean(temperature_2m, na.rm = TRUE),
  mean_precip_pre = mean(chirps_precip_mm, na.rm = TRUE)
), by = ID]

grid_static <- dt[, .(
  treated        = treated[1],
  elevation      = elevation[1],
  slope          = slope[1],
  pct_forest2014 = pct_forest2014[1],
  log_pop        = log1p(population[1])
), by = ID]

grid_ps <- merge(grid_static, grid_covs, by = "ID", all.x = TRUE)

ps_model <- glm(treated ~ elevation + slope + pct_forest2014 + log_pop +
                  mean_precip_pre + mean_temp_pre,
                data = grid_ps, family = binomial(link = "logit"))
grid_ps[, ps := predict(ps_model, newdata = grid_ps, type = "response")]

ps_threshold <- 0.01
drop_ctrl  <- grid_ps[treated == 0 & (is.na(ps) | ps < ps_threshold), ID]
drop_treat <- grid_ps[treated == 1 & (is.na(ps) | ps > (1 - ps_threshold)), ID]
drop_ids   <- c(drop_ctrl, drop_treat)
dt <- dt[!(ID %in% drop_ids)]

n_sample <- c(treated = uniqueN(dt$ID[dt$treated == 1]),
              control = uniqueN(dt$ID[dt$treated == 0]))
message("PS trimming: dropped ", length(drop_ctrl), " control and ",
        length(drop_treat), " treated grids")
message("Trimmed sample: ", n_sample[["treated"]], " treated + ",
        n_sample[["control"]], " control grids")
if (!identical(n_sample, main_sample))
  stop("The trimmed sample differs from the main tables (",
       main_sample[["treated"]], " treated, ", main_sample[["control"]],
       " control in drdid_pooled_atts.csv). Check the panel.")
rm(grid_covs, grid_static, grid_ps, ps_model, drop_ctrl, drop_treat, drop_ids)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 2. Drought index and the fire-season panel, 2015-2024 -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== Climate and fire-season panel ===")

clim_vars <- trimws(strsplit(climate_controls, "+", fixed = TRUE)[[1]])
stopifnot(identical(clim_vars,
                    c("temperature_2m", "chirps_precip_mm", "wind_speed_10m")))

# The monthly panel must be complete, since the 6-month sum uses the 5
# preceding rows of each grid
n_months <- 12L * (end_year - 2015L + 1L)
setorder(dt, ID, month_index)
stopifnot(nrow(dt) == uniqueN(dt$ID) * n_months,
          dt[, all(month_index == (year - 2015L) * 12L + month - 1L)],
          identical(dt$month_index,
                    rep(0:(n_months - 1L), times = uniqueN(dt$ID))))

# Last year with complete climate. The project panel is complete to 2024; a
# shorter panel is reported here and in every output, never trimmed silently.
clim_ok <- dt[, .(complete = !anyNA(.SD)), by = year, .SDcols = clim_vars]
setorder(clim_ok, year)
first_gap <- which(!clim_ok$complete)[1]
climate_end_year <- if (is.na(first_gap)) end_year else clim_ok$year[first_gap] - 1L
message("Climate controls complete through: ", climate_end_year)
stopifnot(climate_end_year >= main_end_year)

# 6-month precipitation total ending in the current month (mm)
dt[, precip_6m := frollsum(chirps_precip_mm, n = 6L, align = "right",
                           algo = "exact"), by = ID]

keep_cols <- c("ID", "year", "month", "year_month", "month_index", "event_time",
               "treated", "ADM3_PCODE", "n_fires", clim_vars, "precip_6m")
dt_fs <- dt[month %in% 7:10 & year %in% 2015:end_year, ..keep_cols]
rm(dt)   # free memory
stopifnot(!anyNA(dt_fs[, .(ID, year_month, treated, ADM3_PCODE, n_fires)]))

# The treated pre-decree mean must equal the one behind the main fire table
tw_pre <- dt_fs[treated == 1 & event_time < 0, mean(n_fires)]
if (abs(tw_pre - main_est$treated_mean_pre) > 1e-8)
  stop("Treated pre-decree mean of n_fires differs from drdid_pooled_atts.csv: ",
       "the fire counts or the sample are not those of the main tables.")

# Drought index: minus the standardized anomaly of precip_6m within grid and
# calendar month, over the years with complete climate. Positive = drier than
# that grid's normal for that month.
stopifnot(!anyNA(dt_fs[year <= climate_end_year, precip_6m]))
ref <- dt_fs[year <= climate_end_year,
             .(p6_mean = mean(precip_6m), p6_sd = sd(precip_6m)),
             by = .(ID, month)]
stopifnot(!anyNA(ref$p6_mean), !anyNA(ref$p6_sd))
n_sd0 <- ref[p6_sd == 0, .N]
message("Grid x calendar-month series with no variation in precip_6m ",
        "(index set to 0): ", n_sd0, " of ", nrow(ref))
dt_fs <- merge(dt_fs, ref, by = c("ID", "month"))
dt_fs[, drought_index := fifelse(p6_sd > 0, -(precip_6m - p6_mean) / p6_sd, 0)]
dt_fs[year > climate_end_year, drought_index := NA_real_]
dt_fs[, c("p6_mean", "p6_sd") := NULL]
rm(ref)
stopifnot(!anyNA(dt_fs[year <= climate_end_year, drought_index]))

message("Fire-season panel: ", uniqueN(dt_fs$ID), " grids x ",
        uniqueN(dt_fs$year_month), " months = ",
        format(nrow(dt_fs), big.mark = ","), " obs")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 3. TWFE with climate and drought controls: table -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== TWFE: total fires with climate and drought controls ===")

tw_windows <- list("2019_20" = 2019:2020, "2021_22" = 2021:2022,
                   "2023_24" = 2023:2024)
stopifnot(identical(sort(unlist(tw_windows, use.names = FALSE)), 2019:end_year))
for (nm in names(tw_windows))
  dt_fs[, (paste0("treat_", nm)) := as.integer(treated == 1 & year %in% tw_windows[[nm]])]

# Specifications with climate use the windows that climate covers in full.
# With the project panel that is all three.
win_all  <- paste0("treat_", names(tw_windows))
win_clim <- win_all[sapply(tw_windows, function(w) max(w) <= climate_end_year)]
tw_clim_end_year <- max(unlist(tw_windows[sub("treat_", "", win_clim)]))
stopifnot(length(win_clim) >= 2, tw_clim_end_year <= climate_end_year)
if (tw_clim_end_year < end_year)
  message("NOTE: climate ends in ", climate_end_year, "; specifications (2) and ",
          "(3) use 2015-", tw_clim_end_year, " only.")
dt_clim <- dt_fs[year <= tw_clim_end_year]

tw_fml <- function(terms) as.formula(paste("n_fires ~", paste(terms, collapse = " + "),
                                           "| ID + year_month"))
tw_mods <- list(
  "(1)" = feols(tw_fml(win_all), data = dt_fs, cluster = ~ADM3_PCODE),
  "(2)" = feols(tw_fml(c(win_clim, clim_vars)), data = dt_clim,
                cluster = ~ADM3_PCODE),
  "(3)" = feols(tw_fml(c(win_clim, clim_vars, "drought_index")), data = dt_clim,
                cluster = ~ADM3_PCODE)
)
# No observation may be dropped for missing values
stopifnot(nobs(tw_mods[["(1)"]]) == nrow(dt_fs),
          nobs(tw_mods[["(2)"]]) == nrow(dt_clim),
          nobs(tw_mods[["(3)"]]) == nrow(dt_clim))

tw_coefs <- rbindlist(lapply(names(tw_mods), function(nm) {
  ct <- coeftable(tw_mods[[nm]])
  data.table(spec = nm, term = rownames(ct), estimate = ct[, "Estimate"],
             se = ct[, "Std. Error"], p_value = ct[, "Pr(>|t|)"],
             n_obs = nobs(tw_mods[[nm]]),
             last_year = if (nm == "(1)") end_year else tw_clim_end_year)
}))
fwrite(tw_coefs, file.path(out_dir, "twfe_climate_2024.csv"))
print(tw_coefs)

etable(tw_mods,
       tex = TRUE,
       file = file.path(out_dir, "did_fire_twfe_climate_2024.tex"),
       replace = TRUE,
       digits = 3,
       title = "TWFE: Total Fire Count with Climate and Drought Controls",
       label = "tab:did_fire_twfe_climate_2024",
       dict = c(
         "treat_2019_20"    = "Treated $\\times$ 2019--2020",
         "treat_2021_22"    = "Treated $\\times$ 2021--2022",
         "treat_2023_24"    = "Treated $\\times$ 2023--2024",
         "temperature_2m"   = "Temperature (K)",
         "chirps_precip_mm" = "Precipitation (mm)",
         "wind_speed_10m"   = "Wind speed (m/s)",
         "drought_index"    = "Drought index",
         "n_fires"          = "Fire detections",
         "ID"               = "Grid cell",
         "year_month"       = "Year-month"
       ),
       fitstat = ~ n + r2,
       style.tex = style.tex("aer",
                             depvar.title = "",
                             fixef.title = "",
                             fixef.suffix = " FE",
                             yesNo = c("Yes", "No")),
       signif.code = c("***" = 0.001, "**" = 0.01, "*" = 0.05, "+" = 0.1),
       postprocess.tex = function(x) sub("\\\\centering", "\\\\centering\n\\\\small", x),
       extralines = list(
         "Treated mean (pre)" = rep(sprintf("%.3f", tw_pre), 3),
         "Last year"          = as.character(c(end_year, tw_clim_end_year,
                                               tw_clim_end_year))
       ),
       notes = paste("Suomi NPP detections per 2 km grid cell, fire-season months",
                     "(Jul--Oct), on the PS-trimmed sample of the DR-DID.",
                     "The sample, the years and the three period terms differ",
                     "from the TWFE table on the full and matched samples, so",
                     "the columns are not comparable with that table.",
                     "The reference period is 2015--2018. SE clustered at the",
                     "municipality level. The drought index is minus the",
                     "standardized 6-month CHIRPS precipitation anomaly within",
                     "grid cell and calendar month (positive = drier),",
                     sprintf("standardized over 2015--%d.", climate_end_year)))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 4. Yearly coefficients, same three specifications: figure -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

dt_fs[, event_time_year := year - 2019L]
dt_clim <- dt_fs[year <= tw_clim_end_year]
es_fml <- function(extra = NULL) as.formula(paste(
  "n_fires ~ i(event_time_year, treated, ref = -1)",
  if (length(extra)) paste("+", paste(extra, collapse = " + ")) else "",
  "| ID + year_month"))
es_mods <- list(
  "No controls"                 = feols(es_fml(), data = dt_fs,
                                        cluster = ~ADM3_PCODE),
  "Climate controls"            = feols(es_fml(clim_vars), data = dt_clim,
                                        cluster = ~ADM3_PCODE),
  "Climate and drought controls" = feols(es_fml(c(clim_vars, "drought_index")),
                                         data = dt_clim, cluster = ~ADM3_PCODE)
)
stopifnot(nobs(es_mods[[1]]) == nrow(dt_fs),
          nobs(es_mods[[2]]) == nrow(dt_clim),
          nobs(es_mods[[3]]) == nrow(dt_clim))

tw_es <- rbindlist(lapply(names(es_mods), function(nm) {
  es <- extract_es(es_mods[[nm]], ref_value = -1)   # helper of the shared prep
  es[, `:=`(spec = nm, year = as.integer(event_time) + 2019L)]
  es[, is_reference := term == "ref"]
  es
}))
stopifnot(tw_es[is_reference == TRUE, all(year == 2018L)],
          tw_es[, sum(is_reference)] == length(es_mods))
stopifnot(tw_es[spec == "No controls", setequal(year, 2015:end_year)],
          tw_es[spec != "No controls", all(year <= tw_clim_end_year)])
tw_es[, spec := factor(spec, levels = names(es_mods))]
fwrite(tw_es[, .(spec, year, estimate, se, ci_low, ci_high, is_reference)],
       file.path(out_dir, "twfe_climate_by_year_2024.csv"))

p_tw <- ggplot(tw_es, aes(x = year, y = estimate, color = spec, shape = spec)) +
  geom_hline(yintercept = 0, linetype = "solid", color = "grey50") +
  geom_vline(xintercept = 2018.5, linetype = "dashed", color = "red", alpha = 0.7) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0,
                position = position_dodge(width = 0.45)) +
  geom_point(size = 2, position = position_dodge(width = 0.45)) +
  scale_x_continuous(breaks = 2015:end_year) +
  scale_color_manual(values = c("#1f77b4", "#ff7f0e", "#2ca02c")) +
  labs(title = "TWFE Event Study by Fire-Season Year: Total fires",
       x = "Fire-season year (reference 2018)",
       y = "Treated x year coefficient", color = NULL, shape = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12),
        legend.position = "bottom")
ggsave(fig_file, p_tw, width = 9, height = 5, device = cairo_pdf)
stopifnot(file.exists(fig_file))

message("\nFigure written to: ", fig_file)
message("Estimates and table written to: ", out_dir)
message("\n=== Script 13 complete ===")
