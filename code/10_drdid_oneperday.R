#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Replication package: Decree 3973 and fire in Bolivia
# Purpose: Fire estimates when all satellites are pooled and at most one detection is
#          kept per 375 m cell per day, pooled and by tenure.
#
# Inputs:
#   via code/1_shared_prep.R
#   data/fire_grid_monthly_2km_oneperday.rds
#   data/fire_grid_monthly_2km_allsat.rds
#
# Outputs:
#   output/estimates/drdid_fire_oneperday_atts.csv (read by 11_fire_method_comparison.R)
#   output/tables/did_drdid_fire_oneperday.tex, did_drdid_fire_byland_oneperday.tex (not in the paper)
#
# Run from the root of the replication package.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

source("code/1_shared_prep.R")
library(did)

set.seed(20260414)  # same seed as 3_drdid_main.R (pooled block); section 5 reseeds with the by-tenure seed

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 1. Append one-per-location-per-day counts to the panel (in memory only) -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== Appending one-per-location-per-day fire counts ===")

oneperday_path <- file.path(data_root,
                            "fire_grid_monthly_2km_oneperday.rds")
if (!file.exists(oneperday_path)) {
  stop("fire_grid_monthly_2km_oneperday.rds not found. Run 6_panel/0c_fire_grid_join_oneperday.R first.")
}
oneperday <- as.data.table(readRDS(oneperday_path))
message("One-per-day grid-month file: ", format(nrow(oneperday), big.mark = ","), " rows")

# Outcomes = the four main fire outcomes with the _oneperday suffix
fire_outcomes_oneperday <- paste0(fire_outcomes, "_oneperday")
fire_labels_oneperday   <- fire_labels
oneperday_cols <- setdiff(names(oneperday), c("ID", "fire_month"))
stopifnot(all(fire_outcomes_oneperday %in% oneperday_cols),
          "n_fires_oneperday" %in% oneperday_cols)

n_before <- nrow(dt)
dt <- merge(dt, oneperday, by.x = c("ID", "year_month"), by.y = c("ID", "fire_month"),
            all.x = TRUE)
stopifnot("One-per-day merge changed the row count" = nrow(dt) == n_before)
rm(oneperday)

# Grid-months without a detection are zeros, not missing
for (col in oneperday_cols) {
  set(dt, which(is.na(dt[[col]])), col, 0L)
}

# The collapse starts from all satellites, so the comparison count is the
# all-satellite one (fire_grid_monthly_2km_allsat.rds), not the panel's
# n_fires, which is Suomi NPP only. Joined in memory.
allsat_path <- file.path(data_root,
                         "fire_grid_monthly_2km_allsat.rds")
if (!file.exists(allsat_path)) {
  stop("fire_grid_monthly_2km_allsat.rds not found. Run 6_panel/0d_fire_grid_join_allsat.R first.")
}
allsat <- as.data.table(readRDS(allsat_path))[, .(ID, fire_month, n_fires_allsat)]
dt <- merge(dt, allsat, by.x = c("ID", "year_month"), by.y = c("ID", "fire_month"),
            all.x = TRUE)
stopifnot("All-satellite merge changed the row count" = nrow(dt) == n_before)
rm(allsat)
set(dt, which(is.na(dt$n_fires_allsat)), "n_fires_allsat", 0L)

# Sanity: the collapsed counts never exceed the pooled counts. (They are NOT
# equal to the pooled counts before December 2019: the rule also merges one
# satellite's day and night detections of a cell.)
# The number of grid-months with a pooled detection but no collapsed one is
# reported, not asserted.
stopifnot("n_fires_oneperday > n_fires_allsat somewhere" =
            all(dt$n_fires_oneperday <= dt$n_fires_allsat))
n_mismatch <- dt[(n_fires_allsat > 0) != (n_fires_oneperday > 0), .N]
message("Grid-months where one count is zero and the other is not: ", n_mismatch,
        " (a kept detection and a dropped one in the same 375 m cell can fall",
        " in different 2 km grid cells)")

oneperday_share <- dt[month %in% 7:10, .(
  n_fires_allsat = sum(n_fires_allsat), n_fires_oneperday = sum(n_fires_oneperday)
), by = year][, share_kept := round(n_fires_oneperday / n_fires_allsat, 3)][order(year)]
message("One-per-day share of all-satellite fire-season (Jul-Oct) detections by year:")
print(oneperday_share)

# Shared table note for both tables
notes_oneperday <- paste(
  "Alternative treatment of the change in satellite coverage: detections from all VIIRS satellites are pooled and collapsed to at most one detection per 375 m cell per calendar date (UTC).",
  "NOAA-20 VIIRS detections enter the FIRMS record on 4 December 2019, so counts pooled over satellites roughly double from the 2020 fire season onward in treated and control cells alike; the main tables use Suomi NPP only.",
  "The collapse reduces this increase but does not remove it, because a second satellite also detects fires the first one misses; it also merges day and night detections of the same cell by one satellite, which lowers counts in every year."
)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 2. Elevation filter (shared by the pooled and by-tenure samples) -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# Keep all treated, drop controls above 1800 m (scripts 3 and 4)
dt <- dt[treated == 1 | elevation <= 1800]
message("After elevation filter: ", uniqueN(dt$ID), " grids")

ps_threshold <- 0.01
xformla <- ~ elevation + slope + pct_forest2014 + log_pop
stopifnot(identical(all.vars(xformla),
                    c("elevation", "slope", "pct_forest2014", "log_pop")))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 3. Pooled sample: PS trimming and fire-season panel -----
#    Copied from 3_drdid_main.R sections 1-PS and 1a; keep in sync.
#    The balance table of 3_drdid_main.R is not reproduced here.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== Pooled sample: propensity score trimming ===")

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

drop_ctrl  <- grid_ps[treated == 0 & (is.na(ps) | ps < ps_threshold), ID]
drop_treat <- grid_ps[treated == 1 & (is.na(ps) | ps > (1 - ps_threshold)), ID]
drop_ids   <- c(drop_ctrl, drop_treat)
message(sprintf("PS trimming: dropped %d control and %d treated grids; %d remain (%d treated + %d control)",
                length(drop_ctrl), length(drop_treat),
                uniqueN(grid_ps$ID) - length(drop_ids),
                sum(grid_ps$treated == 1) - length(drop_treat),
                sum(grid_ps$treated == 0) - length(drop_ctrl)))
rm(grid_static, grid_ps, ps_model)

# Fire-season panel (Jul-Oct, 2015-2022) on the trimmed sample
dt_fire <- dt[!(ID %in% drop_ids) & month %in% 7:10 & year %in% 2015:2022]

# Consecutive fire_period indexing for did::att_gt (month_index has gaps)
fire_month_indices <- sort(unique(dt_fire$month_index))
dt_fire[, fire_period := match(month_index, fire_month_indices)]

# Jul 2019 = month_index 54; gname numeric (did stores never-treated as Inf)
treatment_fire_period <- match(54L, fire_month_indices)
stopifnot(!is.na(treatment_fire_period))
dt_fire[, treatment_period := fifelse(treated == 1, as.numeric(treatment_fire_period), 0)]
dt_fire[, log_pop := log1p(population)]

# Balance check (keep only grids observed in every fire-season month)
n_periods_fire <- uniqueN(dt_fire$fire_period)
obs_per_grid <- dt_fire[, .N, by = ID]
if (!all(obs_per_grid$N == n_periods_fire)) {
  complete_grids <- obs_per_grid[N == n_periods_fire, ID]
  dt_fire <- dt_fire[ID %in% complete_grids]
  message("Balanced by dropping incomplete grids")
}
message("Fire panel: ", uniqueN(dt_fire$ID), " grids (",
        uniqueN(dt_fire$ID[dt_fire$treated == 1]), " treated, ",
        uniqueN(dt_fire$ID[dt_fire$treated == 0]), " control) x ",
        n_periods_fire, " fire-season months = ",
        format(nrow(dt_fire), big.mark = ","), " obs")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 4. Pooled DR-DID on the one-per-day outcomes and table -----
#    Estimation and table layout copied from 3_drdid_main.R sections 2 and 5
#   ; keep in sync.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== Pooled DR-DID: one-per-location-per-day fire outcomes ===")

df_fire <- as.data.frame(dt_fire)
fire_agg_grp <- list()
fire_agg_dyn <- list()

for (y in fire_outcomes_oneperday) {
  message("  Estimating att_gt for: ", y)
  attgt_obj <- tryCatch(
    att_gt(
      yname         = y,
      tname         = "fire_period",
      idname        = "ID",
      gname         = "treatment_period",
      xformla       = xformla,
      control_group = "nevertreated",
      anticipation  = 0,
      est_method    = "dr",
      clustervars   = "ADM3_PCODE",
      data          = df_fire,
      print_details = FALSE
    ),
    error = function(e) { message("    ERROR: ", e$message); NULL }
  )
  if (is.null(attgt_obj)) next

  fire_agg_grp[[y]] <- tryCatch(aggte(attgt_obj, type = "group"),
                                error = function(e) { message("    Group agg error: ", e$message); NULL })
  fire_agg_dyn[[y]] <- tryCatch(aggte(attgt_obj, type = "dynamic"),
                                error = function(e) { message("    Dynamic agg error: ", e$message); NULL })
  if (!is.null(fire_agg_grp[[y]])) {
    message("    Overall ATT: ", round(fire_agg_grp[[y]]$overall.att, 4),
            " (SE: ", round(fire_agg_grp[[y]]$overall.se, 4), ")")
  }
}
rm(df_fire)

# Pre-treatment coefficient check (console only; no event-study figures)
message("\n--- Pre-treatment ATT(g,t) check (one per day) ---")
for (y in fire_outcomes_oneperday) {
  es <- extract_drdid_es(fire_agg_dyn[[y]])
  if (is.null(es)) next
  pre <- es[event_time < 0]
  message(sprintf("  %s: %d/%d pre-treatment coefficients significant at 5%%",
                  y, sum(abs(pre$estimate) > 1.96 * pre$se, na.rm = TRUE), nrow(pre)))
}

# --- Pooled table (layout of did_drdid_fire.tex) ---
fire_tex <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  "\\caption{Doubly Robust DID: Fire Outcomes, One Detection per 375 m Cell per Day (PS-Trimmed, Fire Season)}",
  "\\label{tab:did_drdid_fire_oneperday}",
  "\\begin{tabular}{lccc}",
  "\\toprule",
  " & DR-DID & Treated mean (pre) & $N$ \\\\",
  "\\midrule"
)

for (i in seq_along(fire_outcomes_oneperday)) {
  y <- fire_outcomes_oneperday[i]

  if (!is.null(fire_agg_grp[[y]])) {
    dr_att <- fire_agg_grp[[y]]$overall.att
    dr_se  <- fire_agg_grp[[y]]$overall.se
    dr_p   <- 2 * pnorm(-abs(dr_att / dr_se))
    dr_cell    <- paste0(sprintf("%.3f", dr_att), add_stars(dr_p))
    dr_se_cell <- paste0("(", sprintf("%.3f", dr_se), ")")
  } else {
    dr_cell <- "---"; dr_se_cell <- ""
  }

  treat_mean <- sprintf("%.3f",
    mean(dt_fire[treated == 1 & event_time < 0][[y]], na.rm = TRUE))
  n_obs <- nrow(dt_fire)

  fire_tex <- c(fire_tex,
    paste0(fire_labels_oneperday[i], " & ", dr_cell,
           " & ", treat_mean,
           " & ", format(n_obs, big.mark = ","), " \\\\"),
    paste0(" & ", dr_se_cell, " & & \\\\")
  )
  if (i < length(fire_outcomes_oneperday)) fire_tex <- c(fire_tex, "[0.5em]")
}

fire_tex <- c(fire_tex,
  "\\midrule",
  "Covariates in OR/PS & Yes & & \\\\",
  "Sample & PS-trimmed & & \\\\",
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{tablenotes}[flushleft]",
  "\\small",
  paste(
    "\\item \\textit{Notes:} DR-DID = Sant'Anna \\& Zhao (2020) doubly robust estimator, implemented via the \\texttt{did} package (Callaway \\& Sant'Anna, 2021); ATT aggregated across post-treatment periods. The trimming propensity score includes elevation, slope, 2014 forest share, log population, and pre-treatment mean precipitation and temperature. The DR-DID propensity-score and outcome-regression models include elevation, slope, 2014 forest share, and log population. Sample: control grids with elevation $>$ 1800m dropped, then symmetric PS trimming (Crump et al.\\ 2009): controls with PS $<$ 0.01 and treated with PS $>$ 0.99 dropped. Fire season months (Jul--Oct) only, 2015--2022. SE clustered at municipality level (bootstrap). $^{+}p<0.1$, $^{*}p<0.05$, $^{**}p<0.01$, $^{***}p<0.001$.",
    notes_oneperday
  ),
  "\\end{tablenotes}",
  "\\end{table}"
)

writeLines(fire_tex, file.path(tab_dir, "did_drdid_fire_oneperday.tex"))
message("Exported: ", file.path(tab_dir, "did_drdid_fire_oneperday.tex"))

# Pooled estimates for the method comparison (written in section 7). `outcome`
# is the main-panel name (suffix removed) so the methods can be joined.
pooled_atts_oneperday <- rbindlist(lapply(seq_along(fire_outcomes_oneperday), function(i) {
  y <- fire_outcomes_oneperday[i]
  a <- fire_agg_grp[[y]]
  data.table(
    scope            = "pooled",
    tenure           = NA_character_,
    outcome          = fire_outcomes[i],
    label            = fire_labels_oneperday[i],
    att              = if (is.null(a)) NA_real_ else a$overall.att,
    se               = if (is.null(a)) NA_real_ else a$overall.se,
    n_treated        = uniqueN(dt_fire$ID[dt_fire$treated == 1]),
    n_control        = uniqueN(dt_fire$ID[dt_fire$treated == 0]),
    treated_mean_pre = mean(dt_fire[treated == 1 & event_time < 0][[y]], na.rm = TRUE)
  )
}))
rm(dt_fire, fire_agg_grp, fire_agg_dyn)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 5. By-tenure DR-DID on the one-per-day outcomes -----
#    Copied from 4_drdid_byland.R sections 0-4, fire outcomes
#    only; keep in sync. Starts again from the elevation-filtered, untrimmed
#    panel (dt), as 4_drdid_byland.R does.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== By-tenure DR-DID: one-per-location-per-day fire outcomes ===")

# Reseed so the by-tenure bootstrap draws match 4_drdid_byland.R, which starts
# from this seed and consumes no RNG before its first att_gt(); without this
# the by-tenure SEs would embed different multiplier-bootstrap draws than
# did_drdid_fire_byland.tex
set.seed(20260506)  # same seed as 4_drdid_byland.R

tenure_cats <- c("private_large", "private_small", "campesino", "tierra_fiscal",
                 "indigenous", "protected")
tenure_labels <- c("Lg. private", "Sm. private", "Communal", "Untitled public",
                   "Indigenous", "Protected")
names(tenure_labels) <- tenure_cats
MIN_GRIDS <- 50

# Pre-treatment climate means (for PS trimming within tenure subsets)
dt <- merge(dt, grid_covs, by = "ID", all.x = TRUE)
rm(grid_covs)

# Dominant tenure (plurality, >= 40% share; 1_shared_prep.R)
dt <- merge(dt, compute_dominant_tenure(dt), by = "ID")
message("Panel after tenure assignment: ", uniqueN(dt$ID), " grids")

all_fire_atts  <- list()
fire_n_treated <- setNames(rep(NA_integer_, length(tenure_cats)), tenure_cats)
fire_n_control <- setNames(rep(NA_integer_, length(tenure_cats)), tenure_cats)
fire_treat_means <- matrix(NA_real_, nrow = length(fire_outcomes_oneperday),
                           ncol = length(tenure_cats),
                           dimnames = list(fire_outcomes_oneperday, tenure_cats))

for (tenure in tenure_cats) {
  message("\n", strrep("=", 70))
  message("=== Tenure: ", tenure_labels[tenure], " (", tenure, ") ===")
  message(strrep("=", 70))

  dt_sub <- dt[dominant_tenure == tenure]
  n_treated <- uniqueN(dt_sub$ID[dt_sub$treated == 1])
  n_control <- uniqueN(dt_sub$ID[dt_sub$treated == 0])
  message("Grids: ", n_treated, " treated, ", n_control, " control")

  # Within-subsample PS trimming [0.01, 0.99]
  grid_sub <- dt_sub[, .(
    treated = treated[1], elevation = elevation[1], slope = slope[1],
    pct_forest2014 = pct_forest2014[1], log_pop = log1p(population[1]),
    mean_precip_pre = mean_precip_pre[1], mean_temp_pre = mean_temp_pre[1]
  ), by = ID]
  ps_sub <- glm(treated ~ elevation + slope + pct_forest2014 + log_pop +
                  mean_precip_pre + mean_temp_pre,
                data = grid_sub, family = binomial(link = "logit"))
  grid_sub[, ps := predict(ps_sub, newdata = grid_sub, type = "response")]
  drop_sub <- grid_sub[
    (treated == 0 & (is.na(ps) | ps < ps_threshold)) |
    (treated == 1 & (is.na(ps) | ps > (1 - ps_threshold))), ID]
  if (length(drop_sub) > 0) {
    dt_sub <- dt_sub[!(ID %in% drop_sub)]
    n_treated <- uniqueN(dt_sub$ID[dt_sub$treated == 1])
    n_control <- uniqueN(dt_sub$ID[dt_sub$treated == 0])
    message("  Within-subsample PS trimming: dropped ", length(drop_sub),
            " grids -> ", n_treated, " treated, ", n_control, " control")
  }
  rm(grid_sub, ps_sub, drop_sub)

  if (n_treated < MIN_GRIDS || n_control < MIN_GRIDS) {
    message("  WARNING: Skipping -- insufficient grids (need >= ", MIN_GRIDS,
            " treated AND control)")
    all_fire_atts[[tenure]] <- data.table(
      tenure = tenure, outcome = fire_outcomes_oneperday, att = NA_real_, se = NA_real_
    )
    next
  }

  # Fire-season panel (Jul-Oct, 2015-2022)
  dt_fire_sub <- dt_sub[month %in% 7:10 & year %in% 2015:2022]
  fire_month_indices <- sort(unique(dt_fire_sub$month_index))
  dt_fire_sub[, fire_period := match(month_index, fire_month_indices)]
  treatment_fire_period <- match(54L, fire_month_indices)
  dt_fire_sub[, treatment_period := fifelse(treated == 1,
                                            as.numeric(treatment_fire_period), 0)]
  dt_fire_sub[, log_pop := log1p(population)]

  n_periods_fire <- uniqueN(dt_fire_sub$fire_period)
  obs_per_grid <- dt_fire_sub[, .N, by = ID]
  if (!all(obs_per_grid$N == n_periods_fire)) {
    complete_grids <- obs_per_grid[N == n_periods_fire, ID]
    dt_fire_sub <- dt_fire_sub[ID %in% complete_grids]
    message("  Balanced fire panel: ", uniqueN(dt_fire_sub$ID), " grids x ",
            n_periods_fire, " periods")
  } else {
    message("  Fire panel: ", uniqueN(dt_fire_sub$ID), " grids x ",
            n_periods_fire, " periods (balanced)")
  }
  df_fire <- as.data.frame(dt_fire_sub)

  # Analysis-sample counts and treated pre-decree means on the trimmed,
  # balanced sample (fire-season months, years <= 2018)
  fire_n_treated[tenure] <- uniqueN(dt_fire_sub$ID[dt_fire_sub$treated == 1])
  fire_n_control[tenure] <- uniqueN(dt_fire_sub$ID[dt_fire_sub$treated == 0])
  fire_treat_means[, tenure] <- sapply(fire_outcomes_oneperday, function(y)
    mean(dt_fire_sub[treated == 1 & year <= 2018][[y]], na.rm = TRUE))

  tenure_fire_atts <- data.table(tenure = tenure, outcome = fire_outcomes_oneperday,
                                 att = NA_real_, se = NA_real_)
  for (y in fire_outcomes_oneperday) {
    message("    ", y, "...")
    attgt_obj <- tryCatch(
      att_gt(
        yname         = y,
        tname         = "fire_period",
        idname        = "ID",
        gname         = "treatment_period",
        xformla       = xformla,
        control_group = "nevertreated",
        anticipation  = 0,
        est_method    = "dr",
        clustervars   = "cluster_20km",
        data          = df_fire,
        print_details = FALSE
      ),
      error = function(e) { message("      ERROR: ", e$message); NULL }
    )
    if (is.null(attgt_obj)) next
    agg_grp <- tryCatch(aggte(attgt_obj, type = "group"), error = function(e) NULL)
    if (!is.null(agg_grp)) {
      tenure_fire_atts[outcome == y, `:=`(att = agg_grp$overall.att,
                                          se = agg_grp$overall.se)]
      message("      ATT: ", round(agg_grp$overall.att, 4),
              " (SE: ", round(agg_grp$overall.se, 4), ")")
    }
  }
  all_fire_atts[[tenure]] <- tenure_fire_atts
  rm(dt_sub, dt_fire_sub, df_fire)
}

fire_atts <- rbindlist(all_fire_atts)
stopifnot(nrow(fire_atts) == length(tenure_cats) * length(fire_outcomes_oneperday))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 6. By-tenure table -----
#    build_byland_tex() copied from 4_drdid_byland.R section 5;
#    keep in sync.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

build_byland_tex <- function(atts_dt, outcome_vec, label_vec, caption, label_tag,
                             filename, panel_type, treated_means = NULL,
                             n_treated_vec = NULL, n_control_vec = NULL,
                             digits = 3, notes_extra = "", compact = FALSE) {
  n_tenures <- length(tenure_cats)
  fmt <- paste0("%.", digits, "f")

  col_header <- paste(paste0("& ", tenure_labels[tenure_cats]), collapse = " ")
  tex <- c(
    "\\begin{table*}[t!]",
    "\\centering",
    if (compact) "\\footnotesize\\setlength{\\tabcolsep}{4pt}" else "\\small",
    paste0("\\caption{", caption, "}"),
    paste0("\\label{tab:", label_tag, "}"),
    paste0("\\begin{tabular}{l", paste(rep("c", n_tenures), collapse = ""), "}"),
    "\\toprule",
    paste0(" ", col_header, " \\\\"),
    "\\midrule"
  )

  for (i in seq_along(outcome_vec)) {
    y <- outcome_vec[i]
    cells <- character(n_tenures)
    se_cells <- character(n_tenures)
    cm_cells <- character(n_tenures)

    for (j in seq_along(tenure_cats)) {
      t <- tenure_cats[j]
      row <- atts_dt[tenure == t & outcome == y]
      if (nrow(row) == 0 || is.na(row$att)) {
        cells[j] <- "---"
        se_cells[j] <- ""
      } else {
        p_val <- 2 * pnorm(-abs(row$att / row$se))
        cells[j] <- paste0(sprintf(fmt, row$att), add_stars(p_val))
        se_cells[j] <- paste0("(", sprintf(fmt, row$se), ")")
      }
      if (!is.null(treated_means) && y %in% rownames(treated_means) &&
          t %in% colnames(treated_means)) {
        cm_cells[j] <- sprintf(fmt, treated_means[y, t])
      } else {
        cm_cells[j] <- ""
      }
    }

    tex <- c(tex,
      paste0(label_vec[i], " & ", paste(cells, collapse = " & "), " \\\\"),
      paste0(" & ", paste(se_cells, collapse = " & "), " \\\\"),
      paste0("Treated mean (pre) & ", paste(cm_cells, collapse = " & "), " \\\\")
    )
    if (i < length(outcome_vec)) tex <- c(tex, "[0.5em]")
  }

  notes_text <- paste0(
    "\\item \\textit{Notes:} DR-DID ATT (Sant'Anna \\& Zhao 2020; \\texttt{did} package, Callaway \\& Sant'Anna 2021) ",
    "estimated separately for each tenure category. Dominant tenure = ",
    "plurality (highest share $\\geq$ 40\\%). ",
    "The trimming propensity score includes elevation, slope, 2014 forest share, ",
    "log population, and pre-treatment mean precipitation and temperature. ",
    "DR-DID nuisance models include elevation, slope, 2014 forest share, and log population. ",
    "Symmetric PS trimming (Crump et al.\\ 2009): within each tenure subset, ",
    "controls with PS $<$ 0.01 and treated with PS $>$ 0.99 dropped; ",
    "elevation $\\leq$ 1800m for controls. ",
    panel_type, ". ",
    "SE clustered at 20km super-grid level (bootstrap). ",
    "$^{+}p<0.1$, $^{*}p<0.05$, $^{**}p<0.01$, $^{***}p<0.001$. ",
    notes_extra
  )

  if (!is.null(n_treated_vec) && !is.null(n_control_vec)) {
    tr_cells <- sapply(tenure_cats, function(t) {
      if (is.na(n_treated_vec[t])) "---"
      else format(n_treated_vec[t], big.mark = ",")
    })
    ct_cells <- sapply(tenure_cats, function(t) {
      if (is.na(n_control_vec[t])) "---"
      else format(n_control_vec[t], big.mark = ",")
    })
    tex <- c(tex,
      "\\midrule",
      paste0("Treated & ", paste(tr_cells, collapse = " & "), " \\\\"),
      paste0("Control & ", paste(ct_cells, collapse = " & "), " \\\\")
    )
  }

  tex <- c(tex,
    "\\bottomrule",
    "\\end{tabular}",
    "\\begin{tablenotes}[flushleft]",
    "\\small",
    notes_text,
    "\\end{tablenotes}",
    "\\end{table*}"
  )

  stopifnot(
    identical(sum(tex == "\\begin{table*}[t!]"), 1L),
    identical(sum(tex == "\\end{table*}"), 1L)
  )
  writeLines(tex, file.path(tab_dir, filename))
  message("Exported: ", file.path(tab_dir, filename))
}

build_byland_tex(
  fire_atts, fire_outcomes_oneperday, fire_labels_oneperday,
  caption = "DR-DID by Land Tenure: Fire Outcomes, One Detection per 375 m Cell per Day",
  label_tag = "did_drdid_fire_byland_oneperday",
  filename = "did_drdid_fire_byland_oneperday.tex",
  panel_type = "Fire season (Jul--Oct), 2015--2022",
  treated_means = fire_treat_means,
  n_treated_vec = fire_n_treated,
  n_control_vec = fire_n_control,
  notes_extra = notes_oneperday
)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 7. Export estimates for the method comparison -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# One row per outcome (pooled) and per tenure x outcome, with the numbers
# behind the two tables above. A separate file: the main CSVs of scripts 3
# and 4 are not touched.
byland_atts_oneperday <- data.table(
  scope            = "byland",
  tenure           = fire_atts$tenure,
  outcome          = fire_outcomes[match(fire_atts$outcome, fire_outcomes_oneperday)],
  label            = fire_labels_oneperday[match(fire_atts$outcome, fire_outcomes_oneperday)],
  att              = fire_atts$att,
  se               = fire_atts$se,
  n_treated        = fire_n_treated[fire_atts$tenure],
  n_control        = fire_n_control[fire_atts$tenure],
  treated_mean_pre = fire_treat_means[cbind(fire_atts$outcome, fire_atts$tenure)]
)
atts_oneperday <- rbind(pooled_atts_oneperday, byland_atts_oneperday)
stopifnot(nrow(atts_oneperday) ==
            length(fire_outcomes_oneperday) * (1 + length(tenure_cats)),
          !anyNA(atts_oneperday$outcome))
fwrite(atts_oneperday, file.path(estimates_dir, "drdid_fire_oneperday_atts.csv"))
message("Exported: ", file.path(estimates_dir, "drdid_fire_oneperday_atts.csv"),
        " (", nrow(atts_oneperday), " rows)")

message("\n=== Script 10 (one per location per day) complete ===")
