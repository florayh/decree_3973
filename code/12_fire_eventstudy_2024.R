#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Replication package: Decree 3973 and fire in Bolivia
# Purpose: Event studies of fire detections with the panel extended to 2024. The
#          script first checks that it reproduces the main 2015-2022 estimates.
#
# Inputs:
#   data/grid_month_panel_2km.rds
#   output/estimates/drdid_pooled_atts.csv (3_drdid_main.R)
#
# Outputs:
#   output/figures/did_drdid_eventstudy_2024_n_fires.pdf (Fig. 4)
#   output/figures/did_drdid_eventstudy_2024_n_fires_{grassland,other_natural,agricultural}.pdf (SI Fig. S17)
#   output/estimates/drdid_dynamic_2024.csv, drdid_by_year_2024.csv,
#     drdid_reproduction_check_2024.csv, did_drdid_fire_by_year_2024.tex
#
# Run from the root of the replication package.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

source("code/1_shared_prep.R")
library(did)

set.seed(20261217)
message("Package versions: did ", packageVersion("did"), ", DRDID ",
        packageVersion("DRDID"))
options(warn = 1)   # print each warning in the log when it occurs
# Clustered standard errors differ across versions of did (cluster means of
# the influence function before 2.5, cluster sums from 2.5). The paper's
# standard errors come from did 2.5.1.
if (packageVersion("did") < "2.5.1")
  stop("did >= 2.5.1 is required (found ", packageVersion("did"),
       "): older versions give different clustered standard errors.")

end_year <- 2024L

rm(dt, dt_fire)          # the prep's 2015-2022 copies are not used here
invisible(gc())
dt <- readRDS(file.path(data_root, "grid_month_panel_2km.rds"))
setDT(dt)
stopifnot(max(dt$year) >= end_year)
dt <- dt[year <= end_year]
stopifnot(setequal(unique(dt$year), 2015:end_year))
message("Panel 2015-", end_year, ": ", format(nrow(dt), big.mark = ","), " rows")

# Main-table values this script must reproduce, read at full precision from
# the estimates file that 3_drdid_main.R writes
main_est <- fread(file.path(estimates_dir, "drdid_pooled_atts.csv"))
main_est <- main_est[panel == "fire_season"][match(fire_outcomes, outcome)]
stopifnot(nrow(main_est) == length(fire_outcomes), !anyNA(main_est$att),
          uniqueN(main_est$n_treated) == 1L, uniqueN(main_est$n_control) == 1L)
main_sample  <- c(treated = as.integer(main_est$n_treated[1]),
                  control = as.integer(main_est$n_control[1]))
main_att     <- setNames(main_est$att, main_est$outcome)
main_att_tol <- 1e-8
message("Main estimates to reproduce: ",
        paste(sprintf("%s %.5f", names(main_att), main_att), collapse = "; "))

out_dir <- estimates_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# Remove this script's own earlier outputs first, so that a run which stops
# part-way cannot leave files from a previous run beside its own
out_files <- file.path(out_dir, c("drdid_dynamic_2024.csv", "drdid_by_year_2024.csv",
                                  "drdid_reproduction_check_2024.csv",
                                  "did_drdid_fire_by_year_2024.tex"))
fig_files <- file.path(fig_dir, paste0("did_drdid_eventstudy_2024_",
                                       fire_outcomes, ".pdf"))
unlink(c(out_files, fig_files))
stopifnot(!any(file.exists(c(out_files, fig_files))))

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
# 2. Fire-season panel, 2015-2024 -----
#    (consecutive periods as in 3_drdid_main.R, section 1a)
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

keep_cols <- c("ID", "year", "month", "month_index", "event_time",
               "treated", "ADM3_PCODE", fire_outcomes,
               "elevation", "slope", "pct_forest2014", "population")
dt_fs <- dt[month %in% 7:10 & year %in% 2015:end_year, ..keep_cols]
rm(dt)   # free memory

setorder(dt_fs, ID, month_index)
fire_month_indices <- sort(unique(dt_fs$month_index))
n_periods <- length(fire_month_indices)
dt_fs[, fire_period := match(month_index, fire_month_indices)]
treatment_fire_period <- match(54L, fire_month_indices)   # July 2019
stopifnot(n_periods == 4L * (end_year - 2015L + 1L),
          treatment_fire_period == 17L,
          dt_fs[, .N, by = ID][, all(N == n_periods)])
dt_fs[, treatment_period := fifelse(treated == 1,
                                    as.numeric(treatment_fire_period), 0)]
dt_fs[, log_pop := log1p(population)]

message("Fire-season panel: ", uniqueN(dt_fs$ID), " grids x ", n_periods,
        " months = ", format(nrow(dt_fs), big.mark = ","), " obs")
message("Fire-season detections by year, treated / control grids:")
print(dt_fs[, .(treated = sum(n_fires[treated == 1]),
                control = sum(n_fires[treated == 0])), by = year])

# Calendar year and month of an event time (0 = July 2019; 4 months per year)
e_year  <- function(e) 2019L + as.integer(floor(e / 4))
e_month <- function(e) 7L + as.integer(e %% 4)
stopifnot(e_year(c(-16, -1, 0, 3, 4, 23)) == c(2015, 2018, 2019, 2019, 2020, 2024),
          e_month(c(-16, -1, 0, 3, 4, 23)) == c(7, 10, 7, 10, 7, 10))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 3. DR-DID event study, 2015-2024 -----
#    (att_gt() call as in 3_drdid_main.R, section 2)
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== DR-DID: fire outcomes, 2015-", end_year, " ===")

xformla_fire <- ~ elevation + slope + pct_forest2014 + log_pop
did_cols <- c("ID", "fire_period", "treatment_period", "ADM3_PCODE",
              fire_outcomes, all.vars(xformla_fire))
df_fire <- as.data.frame(dt_fs[, ..did_cols])
# att_gt() drops incomplete rows with a warning only; none may exist
stopifnot(!anyNA(df_fire))

# Windows reported next to the event study: each fire-season year, the two
# years beyond the main tables, and the window of the main tables
post_years <- 2019:end_year
windows <- rbind(
  data.table(window = as.character(post_years),
             e_min = 4L * (post_years - 2019L),
             e_max = 4L * (post_years - 2019L) + 3L),
  data.table(window = c("2023-2024", "2019-2022 (main tables)"),
             e_min = c(16L, 0L), e_max = c(23L, 15L))
)
stopifnot(e_year(windows$e_min[seq_along(post_years)]) == post_years,
          e_year(windows$e_max[seq_along(post_years)]) == post_years,
          max(windows$e_max) == n_periods - treatment_fire_period)

# Average of the event-study estimates over event times e_min..e_max, with
# its standard error (aggte() restricted to those event times)
agg_window <- function(attgt, es, e_min, e_max) {
  a <- aggte(attgt, type = "dynamic", min_e = e_min, max_e = e_max)
  stopifnot(setequal(a$egt, e_min:e_max))
  by_hand <- es[event_time >= e_min & event_time <= e_max, mean(estimate)]
  stopifnot(abs(a$overall.att - by_hand) < 1e-8)
  data.table(att = a$overall.att, se = a$overall.se)
}

dyn_list  <- list()
year_list <- list()

for (i in seq_along(fire_outcomes)) {
  y <- fire_outcomes[i]
  message("  Estimating att_gt for: ", y)

  attgt <- att_gt(
    yname         = y,
    tname         = "fire_period",
    idname        = "ID",
    gname         = "treatment_period",
    xformla       = xformla_fire,
    control_group = "nevertreated",
    anticipation  = 0,
    est_method    = "dr",
    clustervars   = "ADM3_PCODE",
    data          = df_fire,
    print_details = FALSE
  )
  # 39 estimates, none missing; an exact zero would be a failed 2x2 estimate
  stopifnot(length(attgt$att) == n_periods - 1L, !anyNA(attgt$att),
            all(attgt$att != 0))

  agg_dyn <- aggte(attgt, type = "dynamic")
  es <- extract_drdid_es(agg_dyn)
  # Record which critical value the band uses (same rule as the helper: the
  # bootstrap value of aggte(), or 1.96 where it is missing)
  cval <- agg_dyn$crit.val.egt
  if (is.null(cval) || !is.finite(cval)) cval <- 1.96
  stopifnot(isTRUE(all.equal(es$ci_high, es$estimate + cval * es$se)))
  es[, crit_val := cval]
  es[, band := if (abs(cval - qnorm(0.975)) < 1e-3) "pointwise" else "simultaneous"]
  rm(agg_dyn)
  stopifnot(identical(as.integer(es$event_time),
                      (2L - treatment_fire_period):(n_periods - treatment_fire_period)))
  es[, `:=`(outcome = y, label = fire_labels[i],
            year = e_year(event_time), month = e_month(event_time),
            # varying base period of att_gt(): see caveat (3) in the header
            compared_with = fifelse(event_time >= 0, "October 2018",
                                    "previous fire-season month"))]
  dyn_list[[y]] <- es

  pre_mean <- dt_fs[treated == 1 & event_time < 0, mean(get(y))]
  # the treated pre-decree mean must equal the one behind the main tables
  if (abs(pre_mean - main_est[outcome == y, treated_mean_pre]) > 1e-8)
    stop("Treated pre-decree mean of ", y, " differs from drdid_pooled_atts.csv: ",
         "the fire counts or the sample are not those of the main tables.")
  w <- rbindlist(lapply(seq_len(nrow(windows)), function(k)
    cbind(windows[k], agg_window(attgt, es, windows$e_min[k], windows$e_max[k]))))
  w[, `:=`(outcome = y, label = fire_labels[i], treated_mean_pre = pre_mean,
           pct_of_pre = 100 * att / pre_mean,
           p_value = 2 * pnorm(-abs(att / se)))]
  year_list[[y]] <- w

  n_sig <- es[event_time < 0, sum(abs(estimate) > 1.96 * se, na.rm = TRUE)]
  message(sprintf("    %d/%d pre-treatment coefficients significant at 5%%",
                  n_sig, es[event_time < 0, .N]))
  message(sprintf("    band: %s (critical value %.3f)", es$band[1], cval))
  message(sprintf("    ATT 2019-2022: %.4f (SE %.4f) | 2023-2024: %.4f (SE %.4f)",
                  w[window == "2019-2022 (main tables)", att],
                  w[window == "2019-2022 (main tables)", se],
                  w[window == "2023-2024", att], w[window == "2023-2024", se]))
  rm(attgt)
}

drdid_dyn  <- rbindlist(dyn_list)
drdid_year <- rbindlist(year_list)
drdid_year[, did_version := as.character(packageVersion("did"))]
setcolorder(drdid_dyn, c("outcome", "label", "event_time", "year", "month"))
stopifnot(!anyNA(drdid_dyn$se), !anyNA(drdid_year$se))
setcolorder(drdid_year, c("outcome", "label", "window", "e_min", "e_max"))

# Reproduction check against the main tables, all four outcomes
repro <- drdid_year[window == "2019-2022 (main tables)"][match(fire_outcomes, outcome)]
repro[, `:=`(main_att = unname(main_att[outcome]),
             diff = att - unname(main_att[outcome]),
             main_se = main_est$se[match(outcome, main_est$outcome)])]
# The standard error comes from a new bootstrap draw, so it need not equal the
# main one, but it must be of the same size
repro[, se_ratio := se / main_se]
message("Average over 2019-2022 against the main tables:")
print(repro[, .(outcome, att = round(att, 5), main_att, diff = round(diff, 5),
                se = round(se, 4), main_se = round(main_se, 4),
                se_ratio = round(se_ratio, 2))])
fwrite(repro[, .(outcome, att, se, main_att, diff, main_se, se_ratio)],
       file.path(out_dir, "drdid_reproduction_check_2024.csv"))
if (repro[, any(abs(diff) > main_att_tol)])
  stop("The 2019-2022 averages do not reproduce the main fire ATTs in ",
       "drdid_pooled_atts.csv. Check the panel.")
if (repro[, any(se_ratio < 0.8 | se_ratio > 1.25)])
  stop("The 2019-2022 standard errors differ from the main run by more than ",
       "a new bootstrap draw explains. Check the did version and the clusters.")

# For the window of the main tables, keep the paper's own estimate and
# standard error beside this run's (att, se): the table shows the paper's
# values for 2019-2022
drdid_year[, `:=`(paper_att = NA_real_, paper_se = NA_real_)]
drdid_year[window == "2019-2022 (main tables)",
           `:=`(paper_att = main_est$att[match(outcome, main_est$outcome)],
                paper_se  = main_est$se[match(outcome, main_est$outcome)])]
stopifnot(drdid_year[window == "2019-2022 (main tables)",
                     !anyNA(paper_att) && !anyNA(paper_se) &&
                       all(abs(att - paper_att) <= main_att_tol)])

fwrite(drdid_dyn,  file.path(out_dir, "drdid_dynamic_2024.csv"))
fwrite(drdid_year, file.path(out_dir, "drdid_by_year_2024.csv"))

# --- Figures: same helper as 3_drdid_main.R, section 4 (copied unchanged) ---
plot_drdid_es <- function(es_data, title = "", ylab = "Estimate",
                          xlab = "Periods relative to treatment",
                          vline_pos = -0.5) {
  if (is.null(es_data) || nrow(es_data) == 0) return(NULL)

  ggplot(es_data, aes(x = event_time, y = estimate)) +
    geom_hline(yintercept = 0, linetype = "solid", color = "grey50") +
    geom_vline(xintercept = vline_pos, linetype = "dashed",
               color = "red", alpha = 0.7) +
    geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.15,
                fill = "#1f77b4") +
    geom_point(size = 1.5, color = "#1f77b4") +
    geom_line(linewidth = 0.4, color = "#1f77b4") +
    labs(title = title, x = xlab, y = ylab) +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 12))
}

for (i in seq_along(fire_outcomes)) {
  y <- fire_outcomes[i]
  p <- plot_drdid_es(
    drdid_dyn[outcome == y],
    title = paste0("DR-DID Event Study (PS-Trimmed): ", fire_labels[i]),
    ylab  = paste0("ATT on ", tolower(fire_labels[i])),
    xlab  = "Fire-season months relative to Jul 2019"
  )
  out_file <- file.path(fig_dir, paste0("did_drdid_eventstudy_2024_", y, ".pdf"))
  ggsave(out_file, p, width = 9, height = 5, device = cairo_pdf)
  message("  Exported: ", out_file)
}
stopifnot(all(file.exists(fig_files)))

# --- Table: ATT by fire-season year ---
cell <- function(att, se, p) sprintf("%.3f%s (%.3f)", att, add_stars(p), se)
tab_rows <- unique(drdid_year$window)
by_year_tex <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  "\\caption{Doubly Robust DID: Fire Detections by Fire-Season Year, 2019--2024 (PS-Trimmed)}",
  "\\label{tab:did_drdid_fire_by_year_2024}",
  "\\begin{tabular}{lcccc}",
  "\\toprule",
  paste0(" & ", paste(fire_labels, collapse = " & "), " \\\\"),
  "\\midrule"
)
for (wn in tab_rows) {
  if (wn == "2023-2024") by_year_tex <- c(by_year_tex, "\\midrule")
  r <- drdid_year[window == wn][match(fire_outcomes, outcome)]
  row_lab <- gsub("-", "--", wn, fixed = TRUE)
  if (wn == "2019-2022 (main tables)") {
    # the paper's estimate and standard error (main fire table)
    r <- copy(r)[, `:=`(att = paper_att, se = paper_se,
                        p_value = 2 * pnorm(-abs(paper_att / paper_se)))]
    row_lab <- "2019--2022 (paper)"
  }
  by_year_tex <- c(by_year_tex, paste0(
    row_lab, " & ",
    paste(mapply(cell, r$att, r$se, r$p_value), collapse = " & "), " \\\\"))
}
pm <- drdid_year[window == tab_rows[1]][match(fire_outcomes, outcome), treated_mean_pre]
by_year_tex <- c(by_year_tex,
  "\\midrule",
  paste0("Treated mean (pre) & ", paste(sprintf("%.3f", pm), collapse = " & "), " \\\\"),
  sprintf("Grids (treated / control) & \\multicolumn{4}{c}{%s / %s} \\\\",
          format(n_sample[["treated"]], big.mark = ","),
          format(n_sample[["control"]], big.mark = ",")),
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{tablenotes}[flushleft]",
  "\\footnotesize",
  paste("\\item \\textit{Notes:} Each cell is the average of the event-study",
        "estimates over the fire-season months (July--October) of the row,",
        "with its standard error in parentheses (clustered by municipality).",
        "Suomi NPP detections per 2 km grid cell and month. Sample, trimming",
        "and estimator as in the main fire table; the panel runs to 2024.",
        "The row 2019--2022 (paper) repeats the estimate and standard error of",
        "the main fire table; the standard errors of the other rows come from",
        "this run's bootstrap.",
        "$^{+}$ $p<0.1$, * $p<0.05$, ** $p<0.01$, *** $p<0.001$."),
  "\\end{tablenotes}",
  "\\end{table}")
writeLines(by_year_tex, file.path(out_dir, "did_drdid_fire_by_year_2024.tex"))

message("\nFigures written to: ", fig_dir)
message("Estimates and table written to: ", out_dir)
message("\n=== Script 12 complete ===")
