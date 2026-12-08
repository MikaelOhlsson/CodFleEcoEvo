# Supplementary figure with the map of trawling locations for the
# stomach content analyses

library(tidyverse)
library(sf)
library(here)

# ICES areas
shp <- st_read(dsn = here("data", "ICES_areas"), layer = "ICES_Areas_20160601_cut_dense_3857")
shp <- st_transform(shp, crs = 4326)
shp <- st_make_valid(shp)

bbox <- st_as_sfc(st_bbox(c(xmin = 10, xmax = 22.8, ymin = 50, ymax = 59), crs = st_crs(shp)))

shp_filtered <- shp %>%
  filter(!is.na(SubDivisio)) %>%
  st_filter(bbox)

# Trawling coordinates
st <- readRDS(here("data", "stomachs_CodFlecoevo_v2.rds")) %>%
  filter(year %in% c(2016:2020),
         month %in% c(1, 2, 3, 10, 11, 12)) %>%
  distinct(lat, lon)

ggplot() +
  geom_sf(data = shp_filtered, fill = "white", color = "grey40", linewidth = 0.2) +
  geom_point(data = st, aes(x = lon, y = lat), inherit.aes = FALSE) +
  annotate("text", label = "Sweden", x = 14.4, y = 57.5, color = "grey30", size = 6) +
  coord_sf(xlim = c(13.0, 22.0), ylim = c(54.1, 58.7), expand = FALSE, ) +
  theme_light() +
  theme(
    panel.background = element_rect(fill = "grey80"),
    panel.grid = element_blank(),
    legend.position = c(0.91, 0.3),
    legend.background = element_rect(fill = "white"),
    legend.key = element_rect(fill = "white")
  ) +
  labs(x = "Longitude", y = "Latitude")

ggsave(here("figures", "fig-SI-map.pdf"), width = 17, height = 17, units = "cm")
