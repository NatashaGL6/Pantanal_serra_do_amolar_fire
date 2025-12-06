##########################################################################################
# STEP 2: COVARIATES EXTRACTION

rm(list=ls()); gc()

setwd("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis")

##############################################################################################
#Occupation Covariates: 1. Percentage of burned area (100, 500, 1000, 2000); 2. Percentage of forest (forest formation - 100, 500, 1000, 2000); 3. Percentage of natural open habitat (savanna + grassland - 100, 500, 1000, 2000); 4. Percentage of farming (pasture + mosaic - 100, 500, 1000, 2000); 5. Percentage of wetland (100, 500, 1000, 2000); 6. Elevation; 7. Semi-domestic animals and human presence; 8. Distance to water bodies.
##############################################################################################

#Covariate 1: Percentage of burned area in a buffer (100, 500, 1000, 2000-meters) - using raster images from MapBiomas Fogo v. 2 (2019 - 2022) - compute 12 months of cumulative fires before each first sampling. 

#Also, you need the percentage cover of fire (cumulative over 12 months) for all sites in all months when the cameras were there, even if they didn't detect anything. Needs an extra step to create a (n sites X n total months sampled) data frame of the cumulative fire cover (over the preceding 12 months) at each site, in each month. 


rm(list=ls()); gc()

library(pacman)
p_load(sf, terra, dplyr, exactextractr, mapview, lubridate)

setwd("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis")

#Create buffers
sites <- st_read('sampling_points_FINAL.shp') #Read shapefile
crs(sites) #Find out the coordinate reference system
sites_UTM21S <- st_transform(sites, 'EPSG:32721') #Reproject to regional CRS for more accurate buffers 
mapview(sites) + mapview(sites_UTM21S) #Check sites match position of original CRS
buff500 <- st_buffer(sites_UTM21S, 2000) #Set Buffer size
mapview(buff500) + mapview(sites) #Check buffer w/ sites

#Load rasters
#fire_rasters <- rast(dir(pattern = '.tif$'))
fire_rasters <- rast(dir(pattern = '^fire.*\\.tif$'))
crs(fire_rasters)
buff500 <- st_transform(buff500, crs(fire_rasters)) #Reproject buffers back to match rasters
names(fire_rasters) #Check raster names

#Extract percentage fire cover at every site in every month
perc_fire <- exact_extract(fire_rasters, buff500, fun = 'mean', append_cols = "Station")

perc_fire <- perc_fire %>%
  rename_with(~ str_remove(., "mean.burned_coverage_") %>% str_replace_all("_", "-"))

#################################################

library(tidyverse)

y1 <- read.csv("Sampling_y1_ok.csv",sep=";")
y2 <- read.csv("Sampling_y2_ok.csv",sep=";")
y3 <- read.csv("Sampling_y3_ok.csv",sep=";")

all_sampling_dates <-  bind_rows(y1,y2,y3)


all_sampling_dates_in_years <- all_sampling_dates %>%
  mutate(Start = dmy(Start),
         Finish = dmy(Finish)) %>% #group_by(Station) %>% 
  mutate(years_starting = Start - months(11)) %>% 
  mutate(years_ending = Start) %>% 
  select(Station, Start, Finish,years_starting,years_ending)

###############################################################

species_data <- read.csv("amolar_final_data22.csv") %>% mutate(Date = as.Date(Date))
str(species_data)

species_data <-  species_data %>%
  left_join(all_sampling_dates_in_years, by = "Station") %>%
  filter(Date >= Start & Date <= Finish) %>% 
  group_by(Station, Start, Finish) %>% 
  ungroup() %>%
  select(-Start, -Finish)

melted_perc_fire <- perc_fire %>%
  pivot_longer(cols = -Station, names_to = "Year_Month", values_to = "Burned_mean") %>%
  mutate(Year_Month = ym(Year_Month))

somar_valores <- function(Station, years_starting, years_ending, melted_perc_fire) {
  df_filtrado <- melted_perc_fire %>%
    filter(Station == !!Station & Year_Month >= years_starting & Year_Month <= years_ending)
  
  return(sum(df_filtrado$Burned_mean, na.rm = TRUE)) # Certifique-se de somar a coluna correta
}

species_data <- species_data %>%
  rowwise() %>%
  mutate(accumulated_perc_burnt = somar_valores(Station, years_starting, years_ending, melted_perc_fire)) %>%
  ungroup()

#############################################
#TESTE PARA VER SE DEU CERTO
melted_perc_fire %>% 
  filter(Station == "CTCJSA21") %>% 
  filter(str_detect(Year_Month, "2020")) %>% 
  select(Burned_mean) %>% sum()


#####################################################

write.csv(species_data, "amolar_final_data23.csv", row.names = FALSE)

#####################################################


#############################################################################################
#Covariate 2: Percentage of forest habitat (Class 3) in a buffer (100, 500, 1000, 2000-meters) - using raster images from Collection of land use and cover of MapBiomas v 7.1 (2019-2021) and v 8.0 (2022) - according to each species record - using as referent year the date from the first month of sampling. Object with percentage of forest habitat in 500-m buffer: class_3_percentages 

rm(list=ls()); gc()

setwd("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis")

library(exactextractr)
library(dplyr)
library(terra)
library(sf)
library(tidyverse)

# Load and combine sampling data
y1 <- read.csv("Sampling_y1_ok.csv", sep=";")
y2 <- read.csv("Sampling_y2_ok.csv", sep=";")
y3 <- read.csv("Sampling_y3_ok.csv", sep=";")
all_sampling_dates <- bind_rows(y1, y2, y3)

# Make sure dates are in Date format
all_sampling_dates$Start <- as.Date(all_sampling_dates$Start, "%d/%m/%Y")
all_sampling_dates$Finish <- as.Date(all_sampling_dates$Finish, "%d/%m/%Y")

# Load the coordinate data and main CSV
vector_points <- st_read("coordenadas_final_utm.shp")
crs(vector_points)
DADOS_NOVOS <- read.csv("amolar_final_data24.csv")
DADOS_NOVOS$Date <- as.Date(DADOS_NOVOS$Date) # Convert Date column to Date data type
DADOS_NOVOS$Forest_Percentage_1000.2 <- NA # Add a new column to store the percentage of forest area

library(dplyr)

# Create YEAR column in NEW_DATA based on sampling interval
DADOS_NOVOS <- DADOS_NOVOS %>%
  rowwise() %>%
  mutate(YEAR = {
    # Find the corresponding sampling interval in the all_sampling_dates table
    matching_period <- all_sampling_dates %>%
      filter(Station == Station & Start <= Date & Finish >= Date)
    
    # If you find a matching period, take the Start year
    if (nrow(matching_period) > 0) {
      format(matching_period$Start[1], "%Y")
    } else {
      NA
    }
  }) %>%
  ungroup()

# Define the paths of the annual rasters
raster_paths <- c(
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2019_utm.tif",
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2020_utm.tif",
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2021_utm.tif",
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2022_utm.tif"
)

# Function to calculate the percentage of forest area within each buffer (100, 500, 1000 and 2000)
calculate_forest_percentage <- function(station_id, vector_data, raster_data, buffer_distance = 1000) {
  
  # Filter the vector to get the coordinates of the sampling point
  station_data <- vector_data[vector_data$Station == station_id,]
  
  # Extract the geometry of the sample point
  point_geometry <- st_geometry(station_data)
  
  # Create a buffer around the sampling point
  buffer <- st_buffer(point_geometry, buffer_distance)
  
  # Extract values from raster into buffer
  extracted_values <- data.frame(exact_extract(raster_data, buffer))
  
  # Calculate the percentage of the area of the class of interest within the buffer
  N_areas_de_floresta <- nrow(extracted_values[extracted_values$value == 3,])
  N_areas_total <- nrow(extracted_values)
  
  forest_percentage <- (N_areas_de_floresta / N_areas_total)
  
  return(forest_percentage)
}

# Loop to calculate forest percentage for each record
for (i in 1:nrow(DADOS_NOVOS)) {
  station_id <- DADOS_NOVOS$Station[i]
  year <- as.character(DADOS_NOVOS$YEAR[i])
  
  if (!is.na(year)) {
    # Load the raster corresponding to the starting year of the sampling period
    raster_path <- switch(year,
                          "2019" = raster_paths[1],
                          "2020" = raster_paths[2],
                          "2021" = raster_paths[3],
                          "2022" = raster_paths[4])
    
    raster_data <- rast(raster_path)
    
    forest_percentage <- calculate_forest_percentage(station_id, vector_points, raster_data)
    DADOS_NOVOS$Forest_Percentage_1000.2[i] <- forest_percentage
  }
}

# Save final file
write.csv(DADOS_NOVOS, "amolar_final_data25.csv", row.names = FALSE)

##############################################################################

# Covariate 3. Percentage of natural open habitat (Class: 4 + 12) (savanna + grassland - 100, 500, 1000, 2000) 

rm(list=ls()); gc()

setwd("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis")

library(exactextractr)
library(dplyr)
library(terra)
library(sf)
library(tidyverse)

# Load and combine sample data
y1 <- read.csv("Sampling_y1_ok.csv", sep=";")
y2 <- read.csv("Sampling_y2_ok.csv", sep=";")
y3 <- read.csv("Sampling_y3_ok.csv", sep=";")
all_sampling_dates <- bind_rows(y1, y2, y3)

# Make sure dates are in Date format
all_sampling_dates$Start <- as.Date(all_sampling_dates$Start, "%d/%m/%Y")
all_sampling_dates$Finish <- as.Date(all_sampling_dates$Finish, "%d/%m/%Y")

# Load the coordinate data and main CSV
vector_points <- st_read("coordenadas_final_utm.shp")
crs(vector_points)
DADOS_NOVOS <- read.csv("amolar_final_data24.csv")
DADOS_NOVOS$Date <- as.Date(DADOS_NOVOS$Date) # Convert Date column to Date data type
DADOS_NOVOS$Open_Percentage_2000.2 <- NA # Add a new column to store the percentage of open area

library(dplyr)

# Create YEAR column in DADOS_NOVOS based on sampling interval
DADOS_NOVOS <- DADOS_NOVOS %>%
  rowwise() %>%
  mutate(YEAR = {
    # Find the corresponding sampling interval in the all_sampling_dates table
    matching_period <- all_sampling_dates %>%
      filter(Station == Station & Start <= Date & Finish >= Date)
    
    # If you find a matching period, take the Start year
    if (nrow(matching_period) > 0) {
      format(matching_period$Start[1], "%Y")
    } else {
      NA
    }
  }) %>%
  ungroup()

# Define the paths of the annual rasters
raster_paths <- c(
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2019_utm.tif",
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2020_utm.tif",
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2021_utm.tif",
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2022_utm.tif"
)

# Function to calculate the percentage of open area within the buffer
calculate_open_percentage <- function(station_id, vector_data, raster_data, buffer_distance = 2000) {
  
  # Filter the vector to get the coordinates of the sampling point
  station_data <- vector_data[vector_data$Station == station_id,]
  
  # Extract the geometry of the sample point
  point_geometry <- st_geometry(station_data)
  
  # Create a buffer around the sampling point
  buffer <- st_buffer(point_geometry, buffer_distance)
  
  # Extract values from raster into buffer
  extracted_values <- data.frame(exact_extract(raster_data, buffer))
  
  # Calculate the percentage of the area of ​​the class of interest within the buffer
  N_areas_class_4 <- nrow(extracted_values[extracted_values$value == 4,])
  N_areas_class_12 <- nrow(extracted_values[extracted_values$value == 12,])
  N_areas_total <- nrow(extracted_values)
  
  open_percentage <- ((N_areas_class_4 + N_areas_class_12) / N_areas_total) # * 100
  
  return(open_percentage)
}

# Loop to calculate the percentage of open area for each record
for (i in 1:nrow(DADOS_NOVOS)) {
  station_id <- DADOS_NOVOS$Station[i]
  year <- as.character(DADOS_NOVOS$YEAR[i])
  
  if (!is.na(year)) {
    # Load the raster corresponding to the starting year of the sampling period
    raster_path <- switch(year,
                          "2019" = raster_paths[1],
                          "2020" = raster_paths[2],
                          "2021" = raster_paths[3],
                          "2022" = raster_paths[4])
    
    raster_data <- rast(raster_path)
    
    open_percentage <- calculate_open_percentage(station_id, vector_points, raster_data)
    DADOS_NOVOS$Open_Percentage_2000.2[i] <- open_percentage
  }
}

# Save final data
write.csv(DADOS_NOVOS, "amolar_final_data25.csv", row.names = FALSE)

##############################################################################

# # Covariate 4. Percentage of farming (Class: 15 + 21) (pasture + mosaic - 100, 500, 1000, 2000)
# #NÃO VAI SER USADO PQ É TUDO ZERO - ESTÁ A CERCA DE 15KM DE DISTÂNCIA DA ÁREA DE AMOSTRAGEM - PROVAVELMENTE A PRESENÇA DE GADO SE DÁ PELO USO DE ÁREAS ABERTAS NATURAIS COMO PASTAGEM
# 
# rm(list=ls()); gc()
# 
# setwd("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis")
# 
# library(exactextractr)
# library(dplyr)
# library(terra)
# library(sf)
# 
# vector_points <- st_read("coordenadas_final_utm.shp")
# crs(vector_points)
# 
# DADOS_NOVOS <- read.csv("amolar_final_data12.csv")
# DADOS_NOVOS$Date <- as.Date(DADOS_NOVOS$Date) # Convert Date column to date type
# 
# # Define the function to calculate the percentage of area of the classes of interest within the buffer
# calculate_farming_percentage <- function(station_id, year, vector_data, raster_data) {
#   
#   # Filter the vector to obtain the coordinates of the sampling point
#   station_data <- vector_data[vector_data$Station == station_id,]
#   
#   # Extract sample point geometry
#   point_geometry <- st_geometry(station_data)
#   
#   # Create a buffer around the sampling point
#   buffer_distance <- 2000  # Set buffer distance (in meters)
#   buffer <- st_buffer(point_geometry, buffer_distance)
#   
#   # Extract Raster values from Buffer
#   extracted_values <- data.frame(exact_extract(raster_data, buffer))
#   
#   # Calculate the number of areas for the classes of interest
#   N_areas_class_15 <- nrow(extracted_values[extracted_values$value == 15,])
#   N_areas_class_21 <- nrow(extracted_values[extracted_values$value == 21,])
#   N_areas_total <- nrow(extracted_values)
#   
#   # Calculate the percentage of area of the classes of interest within the buffer
#   farming_percentage <- ((N_areas_class_15 + N_areas_class_21) / N_areas_total) # * 100
#   
#   return(farming_percentage)
# }
# 
# ###########################################################################
# 
# raster_paths <- c("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2019_utm.tif",
#                   "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2020_utm.tif",
#                   "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2021_utm.tif",
#                   "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2022_utm.tif")
# 
# ###########################################################################
# 
# for (i in 1:nrow(DADOS_NOVOS)) {
#   station_id <- DADOS_NOVOS$Station[i]
#   year <- format(DADOS_NOVOS$Date[i], "%Y")
#   
#   # Carregar o raster correspondente ao ano
#   raster_path <- switch(year,
#                         "2019" = raster_paths[1],
#                         "2020" = raster_paths[2],
#                         "2021" = raster_paths[3],
#                         "2022" = raster_paths[4])
#   raster_data <- rast(raster_path)
#   
#   farming_percentage <- calculate_farming_percentage(station_id, year, vector_points, raster_data)
#   DADOS_NOVOS$Farming_Percentage[i] <- farming_percentage
# }
# 
# # Save
# write.csv(DADOS_NOVOS, "amolar_final_data13.csv", row.names = FALSE)


#############################################################################

#Covariate 5. Percentage of wetland (Class: 11) (buffer: 100, 500, 1000, 2000)

rm(list=ls()); gc()

setwd("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis")

library(exactextractr)
library(dplyr)
library(terra)
library(sf)
library(tidyverse)

# Load and combine sample data
y1 <- read.csv("Sampling_y1_ok.csv", sep=";")
y2 <- read.csv("Sampling_y2_ok.csv", sep=";")
y3 <- read.csv("Sampling_y3_ok.csv", sep=";")
all_sampling_dates <- bind_rows(y1, y2, y3)

# Make sure dates are in Date format
all_sampling_dates$Start <- as.Date(all_sampling_dates$Start, "%d/%m/%Y")
all_sampling_dates$Finish <- as.Date(all_sampling_dates$Finish, "%d/%m/%Y")

# Load the coordinate data and main CSV
vector_points <- st_read("coordenadas_final_utm.shp")
crs(vector_points)
DADOS_NOVOS <- read.csv("amolar_final_data24.csv")
DADOS_NOVOS$Date <- as.Date(DADOS_NOVOS$Date) # Convert Date column to Date data type
DADOS_NOVOS$Wetland_Percentage_2000.2 <- NA # Add a new column to store the percentage of wetland

library(dplyr)

# Create YEAR column in DADOS_NOVOS based on sampling interval
DADOS_NOVOS <- DADOS_NOVOS %>%
  rowwise() %>%
  mutate(YEAR = {
    # Find the corresponding sampling interval in the all_sampling_dates table
    matching_period <- all_sampling_dates %>%
      filter(Station == Station & Start <= Date & Finish >= Date)
    
    # If you find a matching period, take the Start year.
    if (nrow(matching_period) > 0) {
      format(matching_period$Start[1], "%Y")
    } else {
      NA
    }
  }) %>%
  ungroup()

# Define the paths of the annual rasters
raster_paths <- c(
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2019_utm.tif",
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2020_utm.tif",
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2021_utm.tif",
  "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/lulc_2022_utm.tif"
)

# Function to calculate the percentage of forest area within the buffer
calculate_wetland_percentage <- function(station_id, vector_data, raster_data, buffer_distance = 2000) {
  
  # Filter the vector to get the coordinates of the sampling point
  station_data <- vector_data[vector_data$Station == station_id,]
  
  # Extract the geometry of the sample point
  point_geometry <- st_geometry(station_data)
  
  # Create a buffer around the sampling point
  buffer <- st_buffer(point_geometry, buffer_distance)
  
  # Extract values from raster into buffer
  extracted_values <- data.frame(exact_extract(raster_data, buffer))
  
  # Calculate the percentage of the area of ​​the class of interest within the buffer
  N_areas_de_wetland <- nrow(extracted_values[extracted_values$value == 11,])
  N_areas_total <- nrow(extracted_values)
  
  wetland_percentage <- (N_areas_de_wetland / N_areas_total)
  
  return(wetland_percentage)
}

# Loop to calculate wetland percentage for each record
for (i in 1:nrow(DADOS_NOVOS)) {
  station_id <- DADOS_NOVOS$Station[i]
  year <- as.character(DADOS_NOVOS$YEAR[i])
  
  if (!is.na(year)) {
    # Load the raster corresponding to the starting year of the sampling period
    raster_path <- switch(year,
                          "2019" = raster_paths[1],
                          "2020" = raster_paths[2],
                          "2021" = raster_paths[3],
                          "2022" = raster_paths[4])
    
    raster_data <- rast(raster_path)
    
    wetland_percentage <- calculate_wetland_percentage(station_id, vector_points, raster_data)
    DADOS_NOVOS$Wetland_Percentage_2000.2[i] <- wetland_percentage
  }
}

# Save final file
write.csv(DADOS_NOVOS, "amolar_final_data25.csv", row.names = FALSE)


#####################################################################################
#Covariate 6: Elevation - using raster images from USGS - SRTM - associate to each sampling site 

rm(list=ls()); gc()

setwd("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis")

#Input

elevation <- rast("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/elevation_usgs.tif")

vector_points <- st_read("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/sampling_points_FINAL.shp")

species_data <- read.csv("data_y1_y2_y3_AF_FP.csv")

library(raster)

# Convert the points to the raster coordinate system
vector_points_proj <- st_transform(vector_points, crs(elevation))

# Extraction of elevation values
elevation_values <- extract(elevation, vector_points_proj)
print(elevation_values)

# Add the Station column to elevation data
elevation_values$Station <- vector_points$Station

# Rearrange columns
elevation_values <- elevation_values[, c("Station", "elevation_usgs")]
print(elevation_values)

# Create a dataframe with elevation data
elevation_df <- data.frame(
  elevation_usgs_utm = elevation_values,
  Station = vector_points$Station
)

# Remove the duplicate column
elevation_df <- elevation_df[, -1]
print(elevation_df)

# Save as CSV
write.csv(elevation_df, "elevation_data.csv", row.names = FALSE)

library(dplyr)

# Add an "elevation" column filled with NA
species_data$elevation <- NA

# Upload elevation_data.csv file
elevation_df <- read.csv("elevation_data.csv")

# Use the match function to find correspondences between stations
matching_indices <- match(species_data$Station, elevation_df$Station)

# Add corresponding elevation values
species_data$elevation <- elevation_df$elevation[matching_indices]

# Save CSV
write.csv(species_data, "data_y1_y2_y3_AF_FP_EL.csv", row.names = FALSE)

#####################################################################################
#Covariate 7: Distance to water bodies - using shapefile from USGS - SRTM Water Body Data - associate to each sampling site

#Falta apenas fazer com que não mude a ordem das minhas colunas e linhas! 
#E sumiu o preenchimento de habitat e notes!

#FAZENDO COM Global_Surface_Water

library(sf)

# Input

sampling_points <-  st_read("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/coordenadas_final_utm.shp")

species_data <- read.csv("data_y1_y2_y3_AF_FP_EL.csv")

#water_bodies <- st_read("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/agua_global_surface_utm.shp")

water_bodies <- st_read("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis/global_surface_water_utm.shp") #30 - 100, cut, clear

# Verificar o CRS dos pontos de amostragem
crs_sampling_points <- st_crs(sampling_points)

# Verificar o CRS da camada de água
crs_water_bodies <- st_crs(water_bodies)

# Verificar se os CRS são iguais
projections_match_points_water <- identical(crs_sampling_points, crs_water_bodies)

# Imprimir o resultado
print(projections_match_points_water)

# Calcular as distâncias dos pontos aos polígonos de água
distances <- st_distance(sampling_points, water_bodies)

# Selecionar as menores distâncias para cada ponto
min_distances <- apply(distances, 1, min)

# Criar um data frame com as estações e as menores distâncias
distance_df <- data.frame(Station = sampling_points$Station, Distance_to_water = min_distances)

########################
#teste para não alterar ordem das colunas e nem organizar por ordem alfabética
library(dplyr)
str(distance_df) # testar se o formato tá em dataframe
species_data <-  inner_join(species_data, distance_df)

#species_data %>% filter(str_detect(Station, "nome")) #pra ver uma linha
#########################################
#Esta estratégia funciona mas faz com que as colunas mudem de ordem e as linhas tbm por conta do merge, indesejado
# Adicionar as menores distâncias ao data frame das espécies com base na coluna "Station"
#species_data <- merge(species_data, distance_df, by = "Station", all.x = TRUE)
####################################################

#Ver e corrigir o formato das variáveis pra numeric
# Convert column to numeric format
species_data$elevation <- as.numeric(species_data$elevation)

# Check format
format <- class(species_data$elevation) #NUMERIC
print(format)

#MUDAR O NOME DE ELEVATION

# Renomear a coluna "elevation" para "Elevation"
names(species_data)[names(species_data) == "elevation"] <- "Elevation"

# Verificar o resultado
print(names(species_data))

##############################################

# Salvar a planilha atualizada de volta como um arquivo CSV
write.csv(species_data, "data_y1_y2_y3_AF_FP_EL_DW.csv", row.names = FALSE)

#####################################################################################
#Covariate 8: Semi-domestic animals and human presence - obtained from dataset - associate records with each sampling site - Column "Common_name" contains "Domestic" - presence and absence of semi-domestic animals verified within the sampling period of each Station

library(sf)
library(dplyr)
library(readr)
library(lubridate)

# Input occurrence data
species_data <- read.csv("data_y1_y2_y3_AF_FP_EL_DW.csv")

# Load and select relevant columns from sampling periods
sampling_period_y1 <- read.csv("Sampling_y1_ok.csv", sep = ";") %>% select(Station, Start, Finish)
sampling_period_y2 <- read.csv("Sampling_y2_ok.csv", sep = ";") %>% select(Station, Start, Finish)
sampling_period_y3 <- read.csv("Sampling_y3_ok.csv", sep = ";") %>% select(Station, Start, Finish)

# Merge sampling periods into a single data frame
all_sampling_period <- bind_rows(sampling_period_y1, sampling_period_y2, sampling_period_y3) %>% filter(!is.na(Station))

# Make sure dates are in Date format
all_sampling_period$Start <- as.Date(all_sampling_period$Start, "%d/%m/%Y")
all_sampling_period$Finish <- as.Date(all_sampling_period$Finish, "%d/%m/%Y")

# Check the data frame structure of sampling periods
str(all_sampling_period)

# Make sure the dates in the species_data data frame are in Date format
species_data$Date <- ymd(species_data$Date)

# Add a new column to the species_data data frame to indicate whether domestic species occur
species_data$Domestic_presence <- FALSE

# Iterate over each row of species_data to check for the presence of domestic species
for (i in 1:nrow(species_data)) {
  station <- species_data$Station[i]
  date <- species_data$Date[i]
  
  # Find the corresponding sampling period
  period <- all_sampling_period %>%
    filter(Station == station & date >= Start & date <= Finish)
  
  # Check whether there is an occurrence of domestic species in the season and in the corresponding period
  if (nrow(period) > 0) {
    domestic_occurrences <- species_data %>%
      filter(Station == station & Date >= period$Start & Date <= period$Finish & `Common_Name` == "Domestic")
    
    if (nrow(domestic_occurrences) > 0) {
      species_data$Domestic_presence[i] <- TRUE
    }
  }
}

# View the first rows of the species_data data frame after adding the new column
print(head(species_data))

# Save as CSV
write_csv(species_data, "data_y1_y2_y3_AF_FP_EL_DW_DP.csv")


###############################################################################################
#Detection Covariates: 9. Medium precipitation; 10. Medium temperature; 11. Number of cameras.
###############################################################################################

#Covariate 9: Medium Temperature - according to each sampling point 

rm(list=ls()); gc()

setwd("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis")

# Species occurrence input
species_data <- read.csv("amolar_final_data18.csv")

library(dplyr)
library(tidyr)
library(readr)
library(lubridate)
library(data.table)

# List every temperature file
temperature_files <- list.files(path = "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis", pattern = "POWER_Point_Daily_.*\\.csv$", full.names = TRUE)

print(temperature_files)

# Function to read the csv ignoring the metadata
read_temperature_data <- function(file_path) {
  # Read every line from the file
  lines <- readLines(file_path)
  
  # Find the line that contains '-END HEADER-'
  end_header_line <- grep("-END HEADER-", lines)
  if (length(end_header_line) == 0) {
    stop("Line '-END HEADER-' not found in the file: ", file_path)
  }
  
  # After the '-END HEADER-' line we have the data
  data_start_line <- end_header_line + 1
  
  # Read CSV starting in the correct line with the column names specified manually
  temp_data <- fread(file_path, skip = data_start_line, col.names = c("YEAR", "MO", "DY", "T2M", "PRECTOTCORR"))
  
  return(temp_data)
}

# Function to extract the Station from the file name
extract_station_name <- function(file_name) {
  # Extract the station name, which is the last part after '_'
  station_name <- sub(".*_(.*?)\\.csv$", "\\1", basename(file_name))
  return(station_name)
}

# Create a dataframe with the temperature files and stations
temperature_files_df <- data.frame(
  file_path = temperature_files,
  station = sapply(temperature_files, extract_station_name),
  stringsAsFactors = FALSE
)

print(temperature_files_df)

# Load and select relevant columns from sampling periods
sampling_period_y1 <- read.csv("Sampling_y1_ok.csv", sep = ";") %>% select(Station, Start, Finish)
sampling_period_y2 <- read.csv("Sampling_y2_ok.csv", sep = ";") %>% select(Station, Start, Finish)
sampling_period_y3 <- read.csv("Sampling_y3_ok.csv", sep = ";") %>% select(Station, Start, Finish)

# Merge sampling periods into a single data frame
all_sampling_period <- bind_rows(sampling_period_y1, sampling_period_y2, sampling_period_y3) %>% filter(!is.na(Station))

# Make sure dates are in Date format
all_sampling_period$Start <- as.Date(all_sampling_period$Start, "%d/%m/%Y")
all_sampling_period$Finish <- as.Date(all_sampling_period$Finish, "%d/%m/%Y")

# Create blocks of 7 days
all_sampling_dates <- all_sampling_period %>%
  mutate(Start = ymd(Start),
         Finish = ymd(Finish)) %>%
  group_by(Station) %>%
  mutate(weeks_starting = purrr::map2(Start, Finish, ~seq(from = .x, to = .y, by = "week"))) %>%
  select(Station, weeks_starting) %>%
  unnest(weeks_starting) %>%
  mutate(weeks_ending = weeks_starting + days(6))

# Loop to add average temperature on the species occurrence CSV 
species_data$T2M_Avg <- NA  # Add the new column for temperature

for (i in 1:nrow(species_data)) {
  station <- species_data$Station[i]
  date <- ymd(species_data$Date[i])
  
  # Find the corresponding block of 7 days for the date
  block_info <- all_sampling_dates %>% filter(Station == station & date >= weeks_starting & date <= weeks_ending)
  if (nrow(block_info) == 0) {
    next  # If there is no matching block, skip to the next iteration
  }
  
  # Find the temperature corresponding file
  file_info <- temperature_files_df %>% filter(station == station)
  if (nrow(file_info) == 0) {
    next  # If there is no matching file, skip to the next iteration
  }
  
  # Read the temperature data 
  temp_data <- read_temperature_data(file_info$file_path[1])
  
  # Add the data column
  temp_data$Date <- ymd(paste(temp_data$YEAR, temp_data$MO, temp_data$DY, sep = "-"))
  
  # Find the temperature values for the block of 7 days
  start_date <- block_info$weeks_starting[1]
  end_date <- block_info$weeks_ending[1]
  
  block_data <- temp_data %>% filter(Date >= start_date & Date <= end_date)
  
  if (nrow(block_data) > 0) {
    species_data$T2M_Avg[i] <- mean(block_data$T2M, na.rm = TRUE)
  }
}

# Check results
head(species_data)

names(species_data)[names(species_data) == "T2M_Avg"] <- "Weekly_temperature"

# Save as CSV
write_csv(species_data, "amolar_final_data_19.csv")


############################################################################

#Covariate 10: Medium Precipitation - according to each sampling point - 7 days blocks (emulating the detection historic)

rm(list=ls()); gc()

setwd("C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis")

# Species occurrence input
species_data <- read.csv("amolar_final_data17.csv")

library(dplyr)
library(tidyr)
library(readr)
library(lubridate)
library(data.table)

# List every precipitation file
# Filter the csv by the pattern 
precipitation_files <- list.files(path = "C:/Users/Home/Desktop/Doutorado/Tese/Análises R/extracao_covariaveis", pattern = "POWER_Point_Daily_.*\\.csv$", full.names = TRUE)

print(precipitation_files)

# Function to read the csv ignoring the metadata
read_precipitation_data <- function(file_path) {
  # Read every line from the file
  lines <- readLines(file_path)
  
  # Find the line that contains '-END HEADER-'
  end_header_line <- grep("-END HEADER-", lines)
  if (length(end_header_line) == 0) {
    stop("Line '-END HEADER-' not found in the file: ", file_path)
  }
  
  # After the '-END HEADER-' line we have the data
  data_start_line <- end_header_line + 1
  
  # Read CSV starting in the correct line with the column names specified manually
  precip_data <- fread(file_path, skip = data_start_line, col.names = c("YEAR", "MO", "DY", "T2M", "PRECTOTCORR"))
  
  return(precip_data)
}

# Function to extract the Station from the file name
extract_station_name <- function(file_name) {
  # Extract the station name, which is the last part after '_'
  station_name <- sub(".*_(.*?)\\.csv$", "\\1", basename(file_name))
  return(station_name)
}

# Create a dataframe with the precipitation files and stations
precipitation_files_df <- data.frame(
  file_path = precipitation_files,
  station = sapply(precipitation_files, extract_station_name),
  stringsAsFactors = FALSE
)

print(precipitation_files_df)

# Load and select relevant columns from sampling periods
sampling_period_y1 <- read.csv("Sampling_y1_ok.csv", sep = ";") %>% select(Station, Start, Finish)
sampling_period_y2 <- read.csv("Sampling_y2_ok.csv", sep = ";") %>% select(Station, Start, Finish)
sampling_period_y3 <- read.csv("Sampling_y3_ok.csv", sep = ";") %>% select(Station, Start, Finish)

# Merge sampling periods into a single data frame
all_sampling_period <- bind_rows(sampling_period_y1, sampling_period_y2, sampling_period_y3) %>% filter(!is.na(Station))

# Make sure dates are in Date format
all_sampling_period$Start <- as.Date(all_sampling_period$Start, "%d/%m/%Y")
all_sampling_period$Finish <- as.Date(all_sampling_period$Finish, "%d/%m/%Y")

# Create blocks of 7 days
all_sampling_dates <- all_sampling_period %>%
  mutate(Start = ymd(Start),
         Finish = ymd(Finish)) %>%
  group_by(Station) %>%
  mutate(weeks_starting = purrr::map2(Start, Finish, ~seq(from = .x, to = .y, by = "week"))) %>%
  select(Station, weeks_starting) %>%
  unnest(weeks_starting) %>%
  mutate(weeks_ending = weeks_starting + days(6))

# Loop to add daily precipitation on the species occurrence CSV 
species_data$PRECTOTCORR <- NA  # Add the new column

for (i in 1:nrow(species_data)) {
  station <- species_data$Station[i]
  date <- ymd(species_data$Date[i])
  
  # Find the corresponding block of 7 days for the date
  block_info <- all_sampling_dates %>% filter(Station == station & date >= weeks_starting & date <= weeks_ending)
  if (nrow(block_info) == 0) {
    next  # If there is no matching block, skip to the next iteration
  }
  
  # Find the precipitation corresponding file
  file_info <- precipitation_files_df %>% filter(station == station)
  if (nrow(file_info) == 0) {
    next  # If there is no matching file, skip to the next iteration
  }
  
  # Read the precipitation data 
  precip_data <- read_precipitation_data(file_info$file_path[1])
  
  # Add the data column
  precip_data$Date <- ymd(paste(precip_data$YEAR, precip_data$MO, precip_data$DY, sep = "-"))
  
  # Find the precipitation values for the block of 7 days
  start_date <- block_info$weeks_starting[1]
  end_date <- block_info$weeks_ending[1]
  
  precipitation_values <- precip_data %>% filter(Date >= start_date & Date <= end_date) %>% select(PRECTOTCORR)
  
  if (nrow(precipitation_values) > 0) {
    species_data$PRECTOTCORR[i] <- mean(precipitation_values$PRECTOTCORR, na.rm = TRUE)
  }
}

# Check results
head(species_data)

# Save as CSV
write_csv(species_data, "amolar_final_data18.csv")


#############################################################
#OU, opção 2: estratégia do Agnello:

all_sampling_dates_in_weeks <- all_sampling_dates %>%
  mutate(Start = dmy(Start),
         Finish = dmy(Finish)) %>% group_by(Station) %>% 
  mutate(weeks_starting = purrr::map2(Start,Finish, ~seq(from=.x,to=.y,by="week"))) %>% 
  select(Station, weeks_starting) %>% 
  unnest(weeks_starting) %>% 
  mutate(weeks_ending = weeks_starting + days(6))

####################################################################

df_media_precip <- all_sampling_dates_in_weeks %>%
  left_join(precip_data, by = "Station") %>%
  filter(Date >= weeks_starting & Date <= weeks_ending) %>%
  group_by(Station, weeks_starting, weeks_ending) %>%
  summarise(media_precip = mean(PRECTOTCORR, na.rm = TRUE)) %>%
  ungroup()

####################################################################

species_data <- read.csv("amolar_final_data17.csv") %>% mutate(Date = as.Date(Date))
str(species_data)

species_data <- species_data %>%
  left_join(df_media_precip, by = "Station") %>%
  filter(Date >= weeks_starting & Date <= weeks_ending) %>%
  mutate(media_precip = media_precip) %>% select(-weeks_starting,-weeks_ending)


############################################################################
#Covariate 11: Number of cameras - according to each sampling point 

library(dplyr)
library(lubridate)

# Species data input
species_data <- read.csv('amolar_final_data1.csv')

# Load and select relevant columns from sampling periods
sampling_period_y1 <- read.csv("Sampling_y1_ok.csv", sep = ";") %>% select(Station, Start, Finish, Number_of_cameras)
sampling_period_y2 <- read.csv("Sampling_y2_ok.csv", sep = ";") %>% select(Station, Start, Finish, Number_of_cameras)
sampling_period_y3 <- read.csv("Sampling_y3_ok.csv", sep = ";") %>% select(Station, Start, Finish, Number_of_cameras)

# Merge sampling periods into a single data frame
all_sampling_period <- bind_rows(sampling_period_y1, sampling_period_y2, sampling_period_y3) %>% filter(!is.na(Station))

# Make sure dates are in Date format
all_sampling_period$Start <- as.Date(all_sampling_period$Start, "%d/%m/%Y")
all_sampling_period$Finish <- as.Date(all_sampling_period$Finish, "%d/%m/%Y")

# Check the data frame structure of sampling periods
str(all_sampling_period)

# Make sure the dates in the species_data data frame are in Date format
species_data$Date <- ymd(species_data$Date)

# Function to get the number of cameras for a given station and date
get_number <- function(station, date) {
  number_row <- all_sampling_period %>%
    filter(Station == station, Start <= date, Finish >= date)
  if (nrow(number_row) == 0) {
    return(NA)
  } else {
    return(number_row$Number_of_cameras[1])
  }
}

# Add Number of cameras column to species_data
species_data$Number_of_cameras <- mapply(get_number, species_data$Station, species_data$Date)

# Save the updated species_data to a new CSV file
write.csv(species_data, "amolar_final_data2.csv", row.names = FALSE)



###################################################
#PEDIR MÍN, MÁX E MÉD das colunas

# Suponha que seu data frame se chama df e a coluna de interesse é "Farming_Percentage"

# Calcular a média
mean_value <- mean(DADOS_NOVOS$Farming_Percentage, na.rm = TRUE)

# Calcular o valor mínimo
min_value <- min(DADOS_NOVOS$Farming_Percentage, na.rm = TRUE)

# Calcular o valor máximo
max_value <- max(DADOS_NOVOS$Farming_Percentage, na.rm = TRUE)

# Exibir os resultados
cat("Média:", mean_value, "\n")
cat("Mínima:", min_value, "\n")
cat("Máxima:", max_value, "\n")

##################################################

#############################################################################
#Teste de correlação de Pearson (se quiser fazer outras, aplicar: method = "spearman" por exemplo)

library(dplyr)
library(ggcorrplot)

# Input
final_data <- read.csv("amolar_final_data.csv")
final_data <- read.csv('./amolar_final_data_analysis2.csv')

colnames(final_data)

# Selecionar colunas de interesse
selected_columns <- final_data %>%
  select(Accumulated_perc_burnt_100, Accumulated_perc_burnt_500, Accumulated_perc_burnt_1000, Accumulated_perc_burnt_2000, Forest_Percentage_100.2, Forest_Percentage_500.2, Forest_Percentage_1000.2, Forest_Percentage_2000.2, Wetland_Percentage_100.2, Wetland_Percentage_500.2, Wetland_Percentage_1000.2, Wetland_Percentage_2000.2, Open_Percentage_100.2, Open_Percentage_500.2, Open_Percentage_1000.2, Open_Percentage_2000.2, Number_of_cameras, Elevation, Distance_to_water, Weekly_precipitation, Weekly_temperature)

#Mudar nome das labels
new_labels <- c("Burnt 100 m", "Burnt 500 m", "Burnt 1000 m", "Burnt 2000 m", 
                "Forest 100 m", "Forest 500 m", "Forest 1000 m", "Forest 2000 m", 
                "Wetland 100 m", "Wetland 500 m", "Wetland 1000 m", "Wetland 2000 m", 
                "Open 100 m", "Open 500 m", "Open 1000 m", "Open 2000 m", 
                "Number of Cameras", "Elevation", "Distance to Water", 
                "Weekly Precipitation", "Weekly Temperature") 

   
# Calcular a matriz de correlação
correlation_matrix <- cor(selected_columns, use = "complete.obs")

# Exibir a matriz de correlação
print(correlation_matrix)

# Visualizar a matriz de correlação com ggcorrplot
#ggcorrplot(correlation_matrix, lab = TRUE)

library(ggplot2)
library(reshape2)

# Converter a matriz de correlação para formato longo
melted_corr <- melt(correlation_matrix)

# Filtrar para mostrar apenas a metade inferior da matriz
melted_corr <- melted_corr[as.numeric(melted_corr$Var1) >= as.numeric(melted_corr$Var2), ]

correlation_plot = ggplot(data = melted_corr, aes(x = Var1, y = Var2, fill = value)) + 
  geom_tile(color = "white") + 
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = c(-1, 1), space = "Lab", 
                       name = "Correlation") + 
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1),
        panel.background = element_rect(fill = "white", color = NA),  # Definir fundo branco
        plot.background = element_rect(fill = "white", color = NA)) +  # Definir fundo branco do gráfico
  coord_fixed() +
  # Adicionar valores de correlação dentro dos quadrados
  geom_text(aes(label = round(value, 2)), color = "black", size = 3) +
  # Aplicar novos rótulos aos eixos
  scale_x_discrete(labels = new_labels) +
  scale_y_discrete(labels = new_labels)


# Ajustar o tamanho da plotagem no RStudio
options(repr.plot.width=12, repr.plot.height=10)

# Salvar o gráfico como TIFF com dimensões personalizadas
ggsave("matriz_correlacao2.tiff", plot = correlation_plot, 
       width = 14, height = 12, dpi = 300, units = "in", device = "tiff")


# Definir um limite de correlação
threshold <- 0.7

# Criar uma matriz filtrada com apenas os valores que atendem ao critério
filtered_correlation_matrix <- ifelse(abs(correlation_matrix) >= threshold, correlation_matrix, NA)

# Exibir a matriz filtrada
print(filtered_correlation_matrix)

# Transformar a matriz filtrada em um data frame para exportação
filtered_correlation_df <- as.data.frame(filtered_correlation_matrix)

# Substituir os NAs por uma string vazia (opcional)
filtered_correlation_df[is.na(filtered_correlation_df)] <- ""

# Salvar o data frame como um arquivo CSV
write.csv(filtered_correlation_df, "filtered_correlation_matrix.csv", row.names = TRUE)
