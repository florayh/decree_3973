#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Replication package: Decree 3973 and fire in Bolivia
# Purpose: Tables comparing the three ways of counting VIIRS detections. Reads the
#          estimates written by scripts 3, 4, 9 and 10; no estimation here.
#
# Inputs:
#   output/estimates/drdid_{pooled,byland,fire_allsat,fire_oneperday}_atts.csv
#   data/fire_grid_monthly_2km{,_allsat,_oneperday}.rds
#   data/grid_treated_2km.rds
#
# Outputs:
#   output/tables/did_fire_counts_by_method.tex (SI Table S24)
#   output/tables/did_drdid_fire_method_comparison.tex (S25)
#   output/tables/did_drdid_fire_byland_method_comparison.tex (S26)
#
# Run from the root of the replication package.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

library(data.table)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 1. Paths and settings -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# Same paths as 1_shared_prep.R (not sourced: it loads the full panel)
data_root     <- "data"
estimates_dir <- file.path("output", "estimates")
panel_dir     <- data_root
tab_dir       <- file.path("output", "tables")

# Main specification first
methods       <- c("suomi", "all", "oneperday")
method_labels <- c(suomi = "Suomi NPP only", all = "All satellites",
                   oneperday = "One per cell per day")

# Outcome and tenure order = row and column order of the existing tables
# (fire_outcomes / fire_labels in 1_shared_prep.R; tenure_cats /
# tenure_labels in 4_drdid_byland.R); keep in sync
fire_outcomes <- c("n_fires", "n_fires_grassland", "n_fires_other_natural",
                   "n_fires_agricultural")
fire_labels   <- c("Total fires", "Natural grass fires",
                   "Forest/other veg. fires", "Ag. land fires")
tenure_cats   <- c("private_large", "private_small", "campesino", "tierra_fiscal",
                   "indigenous", "protected")
tenure_labels <- c("Lg. private", "Sm. private", "Communal", "Untitled public",
                   "Indigenous", "Protected")

# Same significance marks as add_stars() in 1_shared_prep.R
add_stars <- function(p_val) {
  if (is.na(p_val)) return("")
  if (p_val < 0.001) return("***")
  if (p_val < 0.01)  return("**")
  if (p_val < 0.05)  return("*")
  if (p_val < 0.1)   return("$^{+}$")
  return("")
}

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 2. Read the estimates into one long table -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

read_csv <- function(name) {
  path <- file.path(estimates_dir, name)
  if (!file.exists(path)) stop(name, " not found in output/estimates/.")
  fread(path)
}
keep <- c("scope", "tenure", "outcome", "att", "se", "n_treated", "n_control",
          "treated_mean_pre")

main_pooled <- read_csv("drdid_pooled_atts.csv")[panel == "fire_season"]
main_pooled[, `:=`(scope = "pooled", tenure = NA_character_)]
main_byland <- read_csv("drdid_byland_atts.csv")[panel == "fire_season"]
main_byland[, scope := "byland"]

est <- rbind(
  cbind(method = "suomi",     rbind(main_pooled[, ..keep], main_byland[, ..keep])),
  cbind(method = "all",       read_csv("drdid_fire_allsat_atts.csv")[, ..keep]),
  cbind(method = "oneperday", read_csv("drdid_fire_oneperday_atts.csv")[, ..keep])
)
est <- est[outcome %in% fire_outcomes]

# Every method must hold the same cells: 4 pooled rows and 4 x 6 by-tenure rows
stopifnot(est[, .N, by = method][, all(N == length(fire_outcomes) * (1 + length(tenure_cats)))],
          !anyDuplicated(est[, .(method, scope, tenure, outcome)]),
          all(est[scope == "byland", tenure] %in% tenure_cats))

# The three methods are estimated on the same grid cells (the trimming uses no
# fire variable), so the sample sizes must agree
n_check <- est[, .(n_sizes = uniqueN(paste(n_treated, n_control))),
               by = .(scope, tenure, outcome)]
stopifnot("sample sizes differ across methods" = all(n_check$n_sizes == 1))

est[, p_val := 2 * pnorm(-abs(att / se))]
est[, pct_of_pre := 100 * att / treated_mean_pre]

message("Pooled estimates by method:")
print(est[scope == "pooled", .(method, outcome, att = round(att, 4), se = round(se, 4),
                               pre = round(treated_mean_pre, 4), pct = round(pct_of_pre, 1))])

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 3. Fire-season detections by year, method and treatment status -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

xwalk <- as.data.table(readRDS(file.path(panel_dir, "grid_treated_2km.rds")))[, .(ID, treated)]
stopifnot(!anyDuplicated(xwalk$ID), all(xwalk$treated %in% 0:1))

count_files <- c(suomi = "fire_grid_monthly_2km.rds",
                 all = "fire_grid_monthly_2km_allsat.rds",
                 oneperday = "fire_grid_monthly_2km_oneperday.rds")
count_cols  <- c(suomi = "n_fires", all = "n_fires_allsat",
                 oneperday = "n_fires_oneperday")

counts <- rbindlist(lapply(methods, function(m) {
  d <- as.data.table(readRDS(file.path(panel_dir, count_files[[m]])))
  d <- merge(d[, .(ID, fire_month, n = get(count_cols[[m]]))], xwalk, by = "ID")
  d[, `:=`(year = as.integer(format(fire_month, "%Y")),
           mon  = as.integer(format(fire_month, "%m")))]
  d[mon %in% 7:10 & year %in% 2015:2022, .(n = sum(n)), by = .(year, treated)][, method := m]
}))
counts_w <- dcast(counts, year ~ treated + method, value.var = "n", fill = 0)
setcolorder(counts_w, c("year", paste0("1_", methods), paste0("0_", methods)))
message("Fire-season detections by year (1 = treated, 0 = control):")
print(counts_w)

fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
counts_tex <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\footnotesize\\setlength{\\tabcolsep}{4pt}",
  "\\caption{Fire-Season VIIRS Detections by Year under Three Counting Methods}",
  "\\label{tab:did_fire_counts_by_method}",
  "\\begin{tabular}{lcccccc}",
  "\\toprule",
  " & \\multicolumn{3}{c}{Treated departments} & \\multicolumn{3}{c}{Control departments} \\\\",
  "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
  paste0("Year & ", paste(rep(method_labels[methods], 2), collapse = " & "), " \\\\"),
  "\\midrule",
  vapply(seq_len(nrow(counts_w)), function(i) {
    paste0(counts_w$year[i], " & ",
           paste(fmt_n(unlist(counts_w[i, -1])), collapse = " & "), " \\\\")
  }, character(1)),
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{tablenotes}[flushleft]",
  "\\small",
  paste(
    "\\item \\textit{Notes:} VIIRS 375 m active fire detections on vegetated land in July--October, summed over all 2 km grid cells of the treated (Santa Cruz, Beni) and control departments.",
    "Suomi NPP only: detections from the one satellite observed in every year (the main specification).",
    "All satellites: Suomi NPP, plus NOAA-20 from 4 December 2019.",
    "One per cell per day: detections from all satellites collapsed to at most one per 375 m cell per calendar date (UTC)."
  ),
  "\\end{tablenotes}",
  "\\end{table}"
)
writeLines(counts_tex, file.path(tab_dir, "did_fire_counts_by_method.tex"))
message("Exported: ", file.path(tab_dir, "did_fire_counts_by_method.tex"))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 4. Pooled comparison table -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# Method definitions shared by both tables; the last sentences differ because
# methods are columns in the pooled table and rows in the by-tenure table
notes_method_defs <- paste(
  "Suomi NPP only: the main specification, with counts from Suomi NPP detections.",
  "All satellites: Suomi NPP pooled with NOAA-20 from 4 December 2019.",
  "One per cell per day: detections from all satellites collapsed to at most one per 375 m cell per calendar date (UTC)."
)
notes_methods <- paste(
  notes_method_defs,
  "The three columns use the same grid cells; only the fire counts differ.",
  "ATT / pre-mean is the ATT as a percent of the treated pre-decree mean of the same count."
)
notes_methods_byland <- paste(
  notes_method_defs,
  "Within each tenure category the three methods use the same grid cells; only the fire counts differ.",
  "The treated pre-decree mean is that of the same count."
)

cell <- function(m, sc, y, tn = NA_character_) {
  if (is.na(tn)) est[method == m & scope == sc & outcome == y]
  else est[method == m & scope == sc & outcome == y & tenure == tn]
}

pooled_tex <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  "\\caption{Doubly Robust DID on Fire Outcomes under Three Counting Methods (PS-Trimmed, Fire Season)}",
  "\\label{tab:did_drdid_fire_method_comparison}",
  "\\begin{tabular}{lccc}",
  "\\toprule",
  paste0(" & ", paste(method_labels[methods], collapse = " & "), " \\\\"),
  "\\midrule"
)
for (i in seq_along(fire_outcomes)) {
  y <- fire_outcomes[i]
  rows <- lapply(methods, function(m) cell(m, "pooled", y))
  stopifnot(all(vapply(rows, nrow, integer(1)) == 1L))
  att_cells <- vapply(rows, function(r)
    if (is.na(r$att)) "---" else paste0(sprintf("%.3f", r$att), add_stars(r$p_val)), character(1))
  se_cells  <- vapply(rows, function(r)
    if (is.na(r$se)) "" else paste0("(", sprintf("%.3f", r$se), ")"), character(1))
  pre_cells <- vapply(rows, function(r) sprintf("%.3f", r$treated_mean_pre), character(1))
  pct_cells <- vapply(rows, function(r)
    if (is.na(r$pct_of_pre)) "---" else sprintf("%.0f\\%%", r$pct_of_pre), character(1))
  pooled_tex <- c(pooled_tex,
    paste0("\\textit{", fire_labels[i], "} & & & \\\\"),
    paste0("\\quad DR-DID ATT & ", paste(att_cells, collapse = " & "), " \\\\"),
    paste0(" & ", paste(se_cells, collapse = " & "), " \\\\"),
    paste0("\\quad Treated mean (pre) & ", paste(pre_cells, collapse = " & "), " \\\\"),
    paste0("\\quad ATT / pre-mean & ", paste(pct_cells, collapse = " & "), " \\\\")
  )
  if (i < length(fire_outcomes)) pooled_tex <- c(pooled_tex, "[0.5em]")
}
n_row <- cell("suomi", "pooled", fire_outcomes[1])
pooled_tex <- c(pooled_tex,
  "\\midrule",
  paste0("Treated grid cells & ", paste(rep(fmt_n(n_row$n_treated), 3), collapse = " & "), " \\\\"),
  paste0("Control grid cells & ", paste(rep(fmt_n(n_row$n_control), 3), collapse = " & "), " \\\\"),
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{tablenotes}[flushleft]",
  "\\small",
  paste(
    "\\item \\textit{Notes:} DR-DID = Sant'Anna \\& Zhao (2020) doubly robust estimator, implemented via the \\texttt{did} package (Callaway \\& Sant'Anna, 2021); ATT aggregated across post-treatment periods. Outcomes are monthly detections per 2 km grid cell. Sample and specification as in the main DR-DID fire table: control grids above 1800m dropped, symmetric PS trimming at 0.01, fire season months (Jul--Oct), 2015--2022, SE clustered at municipality level (bootstrap). $^{+}p<0.1$, $^{*}p<0.05$, $^{**}p<0.01$, $^{***}p<0.001$.",
    notes_methods
  ),
  "\\end{tablenotes}",
  "\\end{table}"
)
writeLines(pooled_tex, file.path(tab_dir, "did_drdid_fire_method_comparison.tex"))
message("Exported: ", file.path(tab_dir, "did_drdid_fire_method_comparison.tex"))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 5. By-tenure comparison table -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

n_ten <- length(tenure_cats)
byland_tex <- c(
  "\\begin{table*}[t!]",
  "\\centering",
  "\\footnotesize\\setlength{\\tabcolsep}{4pt}",
  "\\caption{DR-DID by Land Tenure on Fire Outcomes under Three Counting Methods}",
  "\\label{tab:did_drdid_fire_byland_method_comparison}",
  paste0("\\begin{tabular}{l", paste(rep("c", n_ten), collapse = ""), "}"),
  "\\toprule",
  paste0(" & ", paste(tenure_labels, collapse = " & "), " \\\\"),
  "\\midrule"
)
for (i in seq_along(fire_outcomes)) {
  y <- fire_outcomes[i]
  byland_tex <- c(byland_tex,
    paste0("\\multicolumn{", n_ten + 1, "}{l}{\\textit{", fire_labels[i], "}} \\\\"))
  for (m in methods) {
    rows <- lapply(tenure_cats, function(tn) cell(m, "byland", y, tn))
    stopifnot(all(vapply(rows, nrow, integer(1)) == 1L))
    att_cells <- vapply(rows, function(r)
      if (is.na(r$att)) "---" else paste0(sprintf("%.3f", r$att), add_stars(r$p_val)), character(1))
    se_cells  <- vapply(rows, function(r)
      if (is.na(r$se)) "" else paste0("(", sprintf("%.3f", r$se), ")"), character(1))
    pct_cells <- vapply(rows, function(r)
      if (is.na(r$pct_of_pre)) "---" else sprintf("[%.0f\\%%]", r$pct_of_pre), character(1))
    byland_tex <- c(byland_tex,
      paste0("\\quad ", method_labels[[m]], " & ", paste(att_cells, collapse = " & "), " \\\\"),
      paste0(" & ", paste(se_cells, collapse = " & "), " \\\\"),
      paste0(" & ", paste(pct_cells, collapse = " & "), " \\\\")
    )
  }
  if (i < length(fire_outcomes)) byland_tex <- c(byland_tex, "[0.5em]")
}
n_rows <- lapply(tenure_cats, function(tn) cell("suomi", "byland", fire_outcomes[1], tn))
byland_tex <- c(byland_tex,
  "\\midrule",
  paste0("Treated & ", paste(vapply(n_rows, function(r) fmt_n(r$n_treated), character(1)),
                             collapse = " & "), " \\\\"),
  paste0("Control & ", paste(vapply(n_rows, function(r) fmt_n(r$n_control), character(1)),
                             collapse = " & "), " \\\\"),
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{tablenotes}[flushleft]",
  "\\small",
  paste(
    "\\item \\textit{Notes:} DR-DID ATT (Sant'Anna \\& Zhao 2020; \\texttt{did} package, Callaway \\& Sant'Anna 2021) estimated separately for each tenure category, with the standard error in parentheses and the ATT as a percent of the treated pre-decree mean in brackets. Sample and specification as in the main by-tenure fire table: dominant tenure by plurality ($\\geq$ 40\\%), symmetric PS trimming at 0.01 within each tenure subset, fire season (Jul--Oct), 2015--2022, SE clustered at 20km super-grid level (bootstrap). $^{+}p<0.1$, $^{*}p<0.05$, $^{**}p<0.01$, $^{***}p<0.001$.",
    notes_methods_byland
  ),
  "\\end{tablenotes}",
  "\\end{table*}"
)
writeLines(byland_tex, file.path(tab_dir, "did_drdid_fire_byland_method_comparison.tex"))
message("Exported: ", file.path(tab_dir, "did_drdid_fire_byland_method_comparison.tex"))

message("\n=== Script 11 (fire counting-method comparison) complete ===")
