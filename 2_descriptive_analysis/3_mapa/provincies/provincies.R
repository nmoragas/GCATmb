setwd("C:/Users/78096934C/Desktop/GCAT/Acticle_emular/Catalunya/altrebasedades")

# https://vangdata.carto.com/tables/shapefiles_provincias_espana/public

shapefile_path <- "shapefiles_provincias_espana.shp"
comarques_sf <- st_read(shapefile_path,options = "ENCODING=ASCII")





library(writexl)
metadata<-read.xlsx("C:/Users/78096934C/Desktop/GCAT/Acticle_emular/Catalunya/metadata_SCD_2024.xlsx")


library(dplyr)
# Ensure column names match
comarques_sf <- comarques_sf %>%
  rename(Province = texto_alt)  # Replace with the actual column name # Works in the opposite the rename


provinces <- comarques_sf %>%
  dplyr::left_join(metadata, by = c("Province"))


# Aggregate samples collected by county(comarca)
county_samples_aggregated <- metadata %>% 
  dplyr::group_by(Province) %>% 
  dplyr::summarise(n = n()) %>% 
  dplyr::ungroup() %>% 
  dplyr::mutate(prop = n/nrow(metadata)*100)

provinces <- provinces %>%
  dplyr::left_join(county_samples_aggregated, by = c("Province"))

library(ggplot2)

Geva_colors <- c("#9a8e83", "#e5c35b", "#8a0808")  # Custom colors
midpoint_value <- mean(provinces$prop, na.rm = TRUE)

p1 <- ggplot(provinces, aes(fill = prop)) +
  geom_sf() + 
  geom_sf_text(data = subset(provinces, !is.na(prop)), 
               aes(label = paste(round(prop, 2), " %", sep = "")), size = 3) +
  scale_fill_gradient2(
    low = Geva_colors[1],       # Color for low values
    mid = Geva_colors[2],       # Color for midpoint
    high = Geva_colors[3],      # Color for high values
    midpoint = midpoint_value,  # Midpoint value
    guide = FALSE               # Remove legend
  ) + 
  theme_void()

p1



# ZOOMEJAR

library(ggplot2)
library(sf)

# Define the coordinates for zooming in
lat_min <- 40.5
lat_max <- 43
lon_min <- -0.5
lon_max <- 3.3

Geva_colors <- c("#9a8e83", "#e5c35b", "#8a0808")  # Custom colors
midpoint_value <- mean(provinces$prop, na.rm = TRUE)

p1 <- ggplot(provinces, aes(fill = prop)) +
  geom_sf() + 
  geom_sf_text(data = subset(provinces, !is.na(prop)), 
               aes(label = paste(round(prop, 2), " %", sep = "")), size = 3) +
  scale_fill_gradient2(
    low = Geva_colors[1],       # Color for low values
    mid = Geva_colors[2],       # Color for midpoint
    high = Geva_colors[3],      # Color for high values
    midpoint = midpoint_value,  # Midpoint value
    guide = FALSE               # Remove legend
  ) + 
  coord_sf(xlim = c(lon_min, lon_max), ylim = c(lat_min, lat_max), expand = FALSE) +
  theme_void()
p1

ggsave(plot = p1, filename = "Catalonia_provinces_GCAT.jpeg", dpi=300)
