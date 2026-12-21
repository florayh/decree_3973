#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Replication package: Decree 3973 and fire in Bolivia
# Purpose: Master script. Runs every analysis script in order and writes all
#          tables and figures.
#
# INSTRUCTIONS:
#   1. Set your working directory to the root of this repository:
#        setwd("/path/to/decree_3973")
#   2. Run this script, or run individual scripts in code/ from that directory
#      in the order below.
#   3. Outputs are written to output/figures/, output/tables/ and
#      output/estimates/.
#
# REQUIREMENTS:
#   R packages: data.table, fixest, MatchIt, did (>= 2.5.1), sf, ggplot2,
#               patchwork, tidyverse, kableExtra, scales
#
# Each script runs in a fresh R session, so that no object or random-number
# state carries over from one script to the next.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

cat("Working directory:", getwd(), "\n")
if (!file.exists("data/grid_month_panel_2km.rds")) {
  stop("Working directory must be the root of the repository: ",
       "data/grid_month_panel_2km.rds not found.")
}
if (packageVersion("did") < "2.5.1") {
  stop("did >= 2.5.1 is required (found ", packageVersion("did"),
       "): older versions give different clustered standard errors.")
}

for (d in c("output/figures", "output/tables", "output/estimates")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Scripts 3 and 4 write the estimates that scripts 8, 11, 12 and 13 read, and
# scripts 9 and 10 write those that script 11 reads, so the order matters.
# 1_shared_prep.R and names_helpers.R are sourced by the other scripts.
scripts <- c(
  "0_psm_prep.R",                 # PSM weights; SI Fig. S6
  "2_twfe.R",                     # SI Table S11
  "3_drdid_main.R",               # SI Tables S4, S5, S7, S9, S16; SI Figs. S4, S7, S9, S10
  "4_drdid_byland.R",             # SI Tables S6, S8, S10, S17; SI Figs. S5, S8, S11-S14
  "5_drdid_bydept.R",             # SI Tables S18-S23
  "6_drdid_decree_only.R",        # SI Tables S12-S15
  "7_maps.R",                     # Fig. 2
  "8_drdid_coefplots.R",          # Figs. 5, 6; SI Figs. S15, S16
  "9_drdid_allsat.R",             # estimates for SI Tables S25, S26
  "10_drdid_oneperday.R",         # estimates for SI Tables S25, S26
  "11_fire_method_comparison.R",  # SI Tables S24-S26
  "12_fire_eventstudy_2024.R",    # Fig. 4; SI Fig. S17
  "13_fire_twfe_climate_2024.R",  # SI Fig. S18
  "14_descriptive_tables.R",      # SI Tables S1-S3
  "15_descriptive_figures.R"      # Figs. 1, 3; SI Figs. S1, S2
)

rscript <- file.path(R.home("bin"), "Rscript")
for (s in scripts) {
  cat("\n=== Running ", s, " ===\n", sep = "")
  t0 <- Sys.time()
  status <- system2(rscript, shQuote(file.path("code", s)))
  if (status != 0) stop(s, " failed with exit status ", status)
  cat(s, " complete (", round(difftime(Sys.time(), t0, units = "mins"), 1),
      " min).\n", sep = "")
}

cat("\n", strrep("=", 70), "\n", sep = "")
cat("All scripts complete. Outputs in:\n")
cat("  output/figures/   --", length(list.files("output/figures", pattern = "\\.pdf$")), "figures\n")
cat("  output/tables/    --", length(list.files("output/tables", pattern = "\\.tex$")), "tables\n")
cat("  output/estimates/ --", length(list.files("output/estimates")), "files\n")
cat(strrep("=", 70), "\n")
cat("\nNOTE: SI Fig. S3 (fire origin by land tenure) is not included in this package.\n")
cat("  It requires the fire detection point data and a large-memory machine.\n")
