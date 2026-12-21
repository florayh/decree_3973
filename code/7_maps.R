#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# Replication package: Decree 3973 and fire in Bolivia
# Purpose: Maps of fire detections and forest burned per grid cell, 2015-2018 and
#          2019-2024.
#
# Inputs:
#   data/grid_month_panel_2km.rds
#   data/shapefiles/
#
# Outputs:
#   output/figures/did_fire_forest_burned_map_2019_2024.pdf (Fig. 2)
#
# Run from the root of the replication package.
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

library(data.table)
library(ggplot2)
library(sf)
library(patchwork)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 0. Paths, periods and panel -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# Same paths and panel file as 1_shared_prep.R. That script is not sourced
# because it drops the years after 2022; the map uses the panel to 2024.
data_root <- "data"
fig_dir   <- file.path("output", "figures")

pre_years  <- 2015:2018
post_years <- 2019:2024
pre_lab  <- paste0(min(pre_years), "\u2013", max(pre_years))
post_lab <- paste0(min(post_years), "\u2013", max(post_years))

message("=== Loading data ===")
dt <- readRDS(file.path(data_root, "grid_month_panel_2km.rds"))
setDT(dt)
dt <- dt[, .(ID, year, month, treated, elevation, n_fires, fburn_ha)]
stopifnot(all(c(pre_years, post_years) %in% dt$year))

log1p_trans <- scales::trans_new("log1p", transform = log1p, inverse = expm1,
                                 domain = c(0, Inf))

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 1. Filter to lowland Bolivia (elevation <= 1800m) -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

dt <- dt[treated == 1 | elevation <= 1800]
message("After elevation filter: ", uniqueN(dt$ID), " grids")

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 2. Compute fire density by grid -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== Computing fire density ===")

# Fire season subset (Jul-Oct)
dt_fs <- dt[month %in% 7:10]

# Fire-season total per grid and year, then the mean over the years of each
# period (every grid has all years, so a year without fires counts as zero)
season <- dt_fs[year %in% c(pre_years, post_years),
                .(total_fires = sum(n_fires, na.rm = TRUE)), by = .(ID, year)]
stopifnot(season[, .N, by = ID][, all(N == length(c(pre_years, post_years)))])
pre_mean <- season[year %in% pre_years,
                   .(fires_pre = mean(total_fires)), by = ID]
post <- season[year %in% post_years,
               .(fires_post = mean(total_fires)), by = ID]

# Merge
fire_grid <- merge(pre_mean, post, by = "ID", all = TRUE)
stopifnot(!anyNA(fire_grid$fires_pre), !anyNA(fire_grid$fires_post))

# Add treatment indicator
fire_grid <- merge(fire_grid,
                   unique(dt[, .(ID, treated)]),
                   by = "ID")

message("Grids: ", nrow(fire_grid))
message("Pre-period mean fires — treated mean: ",
        round(mean(fire_grid[treated == 1]$fires_pre), 2),
        ", control mean: ",
        round(mean(fire_grid[treated == 0]$fires_pre), 2))
message("Post-period mean fires — treated mean: ",
        round(mean(fire_grid[treated == 1]$fires_post), 2),
        ", control mean: ",
        round(mean(fire_grid[treated == 0]$fires_post), 2))

rm(dt_fs, season, pre_mean, post)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 3. Load shapefiles -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== Loading shapefiles ===")

grid_sf <- st_read(file.path(data_root,
                              "shapefiles/grids/grid_bolivia_2km.shp"),
                   quiet = TRUE)
dept_sf <- st_read(file.path(data_root,
                              "shapefiles/adm1",
                              "bol_admbnda_adm1_gov_2020514.shp"),
                   quiet = TRUE)

# Mark treated departments for thicker boundary
treated_dept_names <- c("Santa Cruz", "Beni")
dept_sf$is_treated <- dept_sf$ADM1_ES %in% treated_dept_names

# Common theme
map_theme <- theme_minimal(base_size = 11) +
  theme(axis.text       = element_blank(),
        axis.ticks      = element_blank(),
        axis.title      = element_blank(),
        panel.grid      = element_blank(),
        legend.position = "bottom",
        legend.key.width  = unit(1.5, "cm"),
        legend.key.height = unit(0.3, "cm"),
        plot.title      = element_text(face = "bold", size = 11))

# Shared department boundary layers
dept_layers <- list(
  geom_sf(data = dept_sf[!dept_sf$is_treated, ],
          fill = NA, color = "grey40", linewidth = 0.3),
  geom_sf(data = dept_sf[dept_sf$is_treated, ],
          fill = NA, color = "white", linewidth = 0.8)
)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 4. Fire density map -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== Building fire density map ===")

fire_map_sf <- merge(grid_sf, fire_grid, by = "ID", all.x = FALSE)

max_fire <- max(c(fire_grid$fires_pre, fire_grid$fires_post), na.rm = TRUE)

p_fire_pre <- ggplot() +
  geom_sf(data = fire_map_sf, aes(fill = fires_pre),
          color = NA, linewidth = 0) +
  dept_layers +
  scale_fill_viridis_c(option = "inferno",
                       limits = c(0, max_fire),
                       trans = log1p_trans,
                       name = "Fire count",
                       breaks = c(0, 1, 5, 20, 100, 500)) +
  labs(title = paste0("A. Mean fires per fire season (", pre_lab, ")")) +
  map_theme

p_fire_post <- ggplot() +
  geom_sf(data = fire_map_sf, aes(fill = fires_post),
          color = NA, linewidth = 0) +
  dept_layers +
  scale_fill_viridis_c(option = "inferno",
                       limits = c(0, max_fire),
                       trans = log1p_trans,
                       name = "Fire count",
                       breaks = c(0, 1, 5, 20, 100, 500)) +
  labs(title = paste0("B. Mean fires per fire season (", post_lab, ")")) +
  map_theme

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 5. Forest burned map -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

message("\n=== Building forest burned map ===")

# fburn_ha is annual (constant within year), so take one value per grid-year
fb_yr <- dt[, .(fburn_ha = fburn_ha[1]), by = .(ID, year)]

# Mean annual area over the years of each period
stopifnot(!anyNA(fb_yr[year %in% c(pre_years, post_years)]$fburn_ha))
fb_pre <- fb_yr[year %in% pre_years,
                .(fb_pre = mean(fburn_ha)), by = ID]
fb_post <- fb_yr[year %in% post_years,
                 .(fb_post = mean(fburn_ha)), by = ID]

fb_grid <- merge(fb_pre, fb_post, by = "ID", all = TRUE)
stopifnot(!anyNA(fb_grid$fb_pre), !anyNA(fb_grid$fb_post))

# Add treatment indicator
fb_grid <- merge(fb_grid,
                   unique(dt[, .(ID, treated)]),
                   by = "ID")

message("Grids: ", nrow(fb_grid))
message("Pre-period mean forest burned (ha) — treated mean: ",
        round(mean(fb_grid[treated == 1]$fb_pre), 2),
        ", control mean: ",
        round(mean(fb_grid[treated == 0]$fb_pre), 2))
message("Post-period mean forest burned (ha) — treated mean: ",
        round(mean(fb_grid[treated == 1]$fb_post), 2),
        ", control mean: ",
        round(mean(fb_grid[treated == 0]$fb_post), 2))

fb_map_sf <- merge(grid_sf, fb_grid, by = "ID", all.x = FALSE)

max_fb <- max(c(fb_grid$fb_pre, fb_grid$fb_post), na.rm = TRUE)

p_fb_pre <- ggplot() +
  geom_sf(data = fb_map_sf, aes(fill = fb_pre),
          color = NA, linewidth = 0) +
  dept_layers +
  scale_fill_viridis_c(option = "mako",
                       limits = c(0, max_fb),
                       trans = log1p_trans,
                       name = "ha",
                       breaks = c(0, 10, 50, 200)) +
  labs(title = paste0("C. Mean annual forest burned (", pre_lab, ")")) +
  map_theme

p_fb_post <- ggplot() +
  geom_sf(data = fb_map_sf, aes(fill = fb_post),
          color = NA, linewidth = 0) +
  dept_layers +
  scale_fill_viridis_c(option = "mako",
                       limits = c(0, max_fb),
                       trans = log1p_trans,
                       name = "ha",
                       breaks = c(0, 10, 50, 200)) +
  labs(title = paste0("D. Mean annual forest burned (", post_lab, ")")) +
  map_theme

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# 6. Combine and export -----
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# Top row: fire (shared inferno legend), bottom row: forest burned (shared mako legend)
p_fire_row <- (p_fire_pre + p_fire_post) +
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")

p_fb_row <- (p_fb_pre + p_fb_post) +
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")

p_combined <- p_fire_row / p_fb_row

out_file <- file.path(fig_dir, paste0("did_fire_forest_burned_map_",
                                      min(post_years), "_", max(post_years),
                                      ".pdf"))
ggsave(out_file, p_combined, width = 12, height = 12, device = cairo_pdf)
message("Exported: ", out_file)

message("\n=== Script 7 complete ===")
