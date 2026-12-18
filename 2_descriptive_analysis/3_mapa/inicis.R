setwd("C:/Users/78096934C/Desktop/GCAT/Acticle_emular/Catalunya")

shapefile_path <- "shapefiles_catalunya_comarcas.shp"

comarques_sf <- st_read(shapefile_path)
# https://vangdata.carto.com/tables/shapefiles_catalunya_comarcas/public/map

library(writexl)
metadata<-read.xlsx("metadata_SCD_2024.xlsx")


library(dplyr)
# Ensure column names match
comarques_sf <- comarques_sf %>%
  rename(Nom.comarca = nom_comar)  # Replace with the actual column name # Works in the opposite the rename


Catalonia_county <- comarques_sf %>%
  dplyr::left_join(metadata, by = c("Nom.comarca"))


# Aggregate samples collected by county(comarca)
county_samples_aggregated <- metadata %>% 
  dplyr::group_by(Nom.comarca) %>% 
  dplyr::summarise(n = n()) %>% 
  dplyr::ungroup() %>% 
  dplyr::mutate(prop = n/nrow(metadata)*100)


Catalonia_county <- Catalonia_county %>%
  dplyr::left_join(county_samples_aggregated, by = c("Nom.comarca"))










library(ggplot2)
Geva_colors <- c("#8a2889", "#2484c6", "#e2e7ea") # EstBB colors
midpoint_value <- mean(Catalonia_county$prop, na.rm = TRUE)

p1 <- ggplot(Catalonia_county, aes(fill = prop)) +
  geom_sf() + 
  geom_sf_text(data = subset(Catalonia_county, !is.na(prop)), 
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

##### Rizar el rizo

# Load libraries
library(ggplot2)
library(sf)
library(ggrepel)  # For non-overlapping text labels

# Define colors
Geva_colors <- c("#9a8e83", "#e5c35b", "#8a0808")  # Custom colors
midpoint_value <- mean(Catalonia_county$prop, na.rm = TRUE)

# Create the plot
p1 <- ggplot(Catalonia_county, aes(fill = prop)) +
  geom_sf() +  # Plot the map with fill color
  # Add non-overlapping text labels
  geom_text_repel(data = subset(Catalonia_county, !is.na(prop)), 
                  aes(label = paste(round(prop, 2), " %", sep = "")), 
                  size = 3, # Set fixed text size
                  fontface = "plain", # Ensure text is not bold
                  box.padding = 0.5, # Adjust padding around text
                  point.padding = 0.5, # Adjust padding around points
                  segment.color = "grey50") + # Color of lines connecting text to points
  scale_fill_gradient2(
    low = Geva_colors[1],       # Color for low values
    mid = Geva_colors[2],       # Color for midpoint
    high = Geva_colors[3],      # Color for high values
    midpoint = midpoint_value,  # Midpoint value
    guide = FALSE               # Remove legend
  ) + 
  theme_void()  # Remove axis text and lines


p1




#### FUNCIONA############################################

library(ggplot2)
# Define colors
Geva_colors <- c("#9a8e83", "#e5c35b", "#8a0808")  # Custom colors
midpoint_value <- mean(Catalonia_county$prop, na.rm = TRUE)

p1 <- ggplot(Catalonia_county, aes(fill = prop)) +
  geom_sf() + 
  geom_sf_text(data = subset(Catalonia_county, !is.na(prop)), 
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






###################################################
library(ggplot2)
# Define colors
Geva_colors <- c("#9a8e83", "#e5c35b", "#8a0808")  # Custom colors
midpoint_value <- mean(Catalonia_county$prop, na.rm = TRUE)

p1 <- ggplot(Catalonia_county, aes(fill = prop)) +
  geom_sf() +  # Plot the map with fill color
  geom_sf_text(data = subset(Catalonia_county, !is.na(prop)), 
               aes(label = paste(round(prop, 2), " %", sep = "")), 
               size = 2,  # Set text size
               color = "black",fontface="plain") +  # Set text color to black
  scale_fill_gradient2(
    low = Geva_colors[1],       # Color for low values
    mid = Geva_colors[2],       # Color for midpoint
    high = Geva_colors[3],      # Color for high values
    midpoint = midpoint_value,  # Midpoint value
    guide = FALSE               # Remove legend
  ) + 
  theme_void()  # Remove axis text and lines
p1


ggsave(plot = p1, filename = "Catalonia_GCAT.jpeg", dpi=300)   



# TRIADA DEFINITIVA

# Create the plot with adjusted text label positions
p1 <- ggplot(Catalonia_county, aes(fill = prop)) +
  geom_sf() +  # Plot the map with fill color
  geom_sf_text(data = subset(Catalonia_county, !is.na(prop)), 
               aes(label = paste(round(prop, 2), " %", sep = "")), 
               size = 2,  # Set text size
               color = "black",  # Set text color to black
               fontface = "plain",  # Set text font to plain
               nudge_x = 0,  # Adjust horizontal position
               nudge_y = 0) +  # Adjust vertical position (optional)
  scale_fill_gradient2(
    low = Geva_colors[1],       # Color for low values
    mid = Geva_colors[2],       # Color for midpoint
    high = Geva_colors[3],      # Color for high values
    midpoint = midpoint_value,  # Midpoint value
    guide = FALSE               # Remove legend
  ) + 
  theme_void()  # Remove axis text and lines

p1

ggsave(plot = p1, filename = "Catalonia_GCAT.jpeg", dpi=300)   

