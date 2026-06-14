# ============================================================
# Nighttime Lights — Orthographic Globe Series (NASA "Black Marble" style)
# Data: VNL_npp_2025_global_vcmslcfg_v2_c202604011200.average_masked.dat.tif
# Source: Earth Observation Group (EOG)
# Two exports per view: Reddit (1:1 square) + Instagram (4:5 portrait)
# ============================================================

library(terra)
library(sf)
library(rnaturalearth)
library(ggplot2)
library(ggnewscale)

# ----------------------------------------------------------
# Config
# ----------------------------------------------------------
RASTER  <- "VNL_npp_2025_global_vcmslcfg_v2_c202604011200.average_masked.dat.tif"
OUT_DIR <- "nightlights_globes"
dir.create(OUT_DIR, showWarnings = FALSE)

VIEWS <- list(
  asia_africa = c(lon = 60,   lat = 20),
  india       = c(lon = 80,   lat = 22),
  africa      = c(lon = 20,   lat = 5),
  americas    = c(lon = -90,  lat = 20),
  australia   = c(lon = 135,  lat = -25),
  east_asia   = c(lon = 115,  lat = 30)
)

# Tuning knobs
AGG_FACT    <- 8
GAMMA       <- 0.4
VMAX_PROB   <- 0.999
NOISE_FLOOR <- 0.02
BLOOM_FACT  <- 6
BLOOM_ALPHA <- 0.45

# Planet surface colours (the key change: ocean disc + land silhouette)
OCEAN_FILL <- "#070b16"   # dark ocean-blue — fills the whole disc
LAND_FILL  <- "#0d1426"   # slightly lighter unlit land on top of ocean
RIM_COLOR  <- "#0a1530"   # faint atmosphere rim (NA to disable)

# Export presets: name -> width x height inches @ dpi (300)
EXPORTS <- list(
  reddit    = c(w = 10, h = 10),   # 1:1 square (3000x3000)
  instagram = c(w = 8,  h = 10)    # 4:5 portrait (2400x3000)
)

# ----------------------------------------------------------
# Palettes
# ----------------------------------------------------------
nl_colors <- c(
  "#000000", "#0a0a1a", "#241a05", "#5c3a0a", "#a8660d",
  "#e09f1e", "#ffd24d", "#fff2c2", "#ffffff"
)
glow_colors <- c("#000000", "#3a1e00", "#7a4500", "#c98a1a", "#ffcc55")

# ----------------------------------------------------------
# Load + process raster ONCE (geographic)
# ----------------------------------------------------------
nl_geo <- rast(RASTER)
nl_geo <- aggregate(nl_geo, fact = AGG_FACT, fun = "mean", na.rm = TRUE)
nl_geo <- clamp(nl_geo, lower = 0, values = TRUE)

vmax <- as.numeric(global(nl_geo, fun = quantile, probs = VMAX_PROB, na.rm = TRUE))
nl_geo <- clamp(nl_geo / vmax, lower = 0, upper = 1, values = TRUE)
nl_geo <- nl_geo ^ GAMMA

bloom_geo <- aggregate(nl_geo, fact = BLOOM_FACT, fun = "mean", na.rm = TRUE)
bloom_geo <- disagg(bloom_geo, fact = BLOOM_FACT, method = "bilinear")
bloom_geo <- resample(bloom_geo, nl_geo, method = "bilinear")
bloom_geo <- clamp(bloom_geo, lower = 0, upper = 1, values = TRUE)

sf::sf_use_s2(FALSE)
world_geo <- ne_countries(scale = "medium", returnclass = "sf")

# ----------------------------------------------------------
# Function: build the ggplot globe for a given centre
# ----------------------------------------------------------
build_globe <- function(lon0, lat0) {
  crs_ortho <- sprintf(
    "+proj=ortho +lat_0=%s +lon_0=%s +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs",
    lat0, lon0
  )
  hemisphere <- st_buffer(st_sfc(st_point(c(0, 0)), crs = crs_ortho), dist = 6371000)
  
  to_disc_df <- function(r, value_name) {
    ro <- project(r, crs_ortho, method = "bilinear")
    d  <- as.data.frame(ro, xy = TRUE, na.rm = TRUE)
    names(d)[3] <- value_name
    d_sf <- st_as_sf(d, coords = c("x", "y"), crs = crs_ortho, remove = FALSE)
    inside <- st_intersects(d_sf, hemisphere, sparse = FALSE)[, 1]
    d[inside, ]
  }
  
  df <- to_disc_df(nl_geo, "light")
  df <- df[df$light > NOISE_FLOOR, ]
  df_bloom <- to_disc_df(bloom_geo, "glow")
  df_bloom <- df_bloom[df_bloom$glow > NOISE_FLOOR, ]
  
  world <- st_transform(world_geo, crs_ortho)
  world <- suppressWarnings(st_intersection(world, hemisphere))
  
  ggplot() +
    # 1. ocean disc — the whole planet sphere
    geom_sf(data = hemisphere, fill = OCEAN_FILL, color = NA) +
    # 2. unlit land silhouette on top of ocean
    geom_sf(data = world, fill = LAND_FILL, color = NA) +
    # 3. soft glow
    geom_raster(data = df_bloom, aes(x = x, y = y, fill = glow), alpha = BLOOM_ALPHA) +
    scale_fill_gradientn(colors = glow_colors, limits = c(0, 1), guide = "none") +
    ggnewscale::new_scale_fill() +
    # 4. sharp city lights
    geom_raster(data = df, aes(x = x, y = y, fill = light)) +
    scale_fill_gradientn(colors = nl_colors, limits = c(0, 1), guide = "none") +
    # 5. faint atmosphere rim completes the sphere
    {if (!is.na(RIM_COLOR))
      geom_sf(data = hemisphere, fill = NA, color = RIM_COLOR, linewidth = 0.4)} +
    coord_sf(crs = crs_ortho, expand = FALSE) +
    theme_void() +
    theme(
      plot.background  = element_rect(fill = "black", color = NA),
      panel.background = element_rect(fill = "black", color = NA),
      plot.margin      = margin(0, 0, 0, 0)
    )
}

# ----------------------------------------------------------
# Batch-render: every view x every export preset
# ----------------------------------------------------------
for (nm in names(VIEWS)) {
  v <- VIEWS[[nm]]
  message("→ Building ", nm)
  g <- build_globe(lon0 = v[["lon"]], lat0 = v[["lat"]])
  
  for (ex in names(EXPORTS)) {
    dims <- EXPORTS[[ex]]
    out_file <- file.path(OUT_DIR, sprintf("nightlights_%s_%s.png", nm, ex))
    ggsave(out_file, g, width = dims[["w"]], height = dims[["h"]],
           dpi = 300, bg = "black")
    message("  ✅ ", ex, " → ", out_file)
  }
}

message("🌍 Done. All globes in ", normalizePath(OUT_DIR))

