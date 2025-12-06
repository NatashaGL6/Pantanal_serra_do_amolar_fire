rm(list=ls()); gc()

library(pacman)
p_load(tidyverse, MCMCvis, sf, mapview, taxize, spOccupancy, invgamma)
options(viewer = NULL)

#setwd("C:/Users/Home/Desktop/Arquivos Ciar/waic")
setwd("C:/Users/Home/OneDrive/Desktop/Arquivos Ciar/waic")

set.seed(123) #define a base to generate pseudorandom numbers

################################################ STEP 1: WRANGLING

#----- Look at sites and pairwise distances between them -----

smpl_sites <- st_read('sampling_points_FINAL.shp')
mapview(smpl_sites)
st_crs(smpl_sites)

pairwise_dists <- st_distance(smpl_sites) %>% 
  apply(., c(1,2), as.numeric) 
rownames(pairwise_dists) <- 
  colnames(pairwise_dists) <- smpl_sites$Station
pairwise_dists[pairwise_dists == 0] <- NA

range(pairwise_dists, na.rm = T)
mean(pairwise_dists[upper.tri(pairwise_dists)], na.rm = T)
sd(pairwise_dists[upper.tri(pairwise_dists)], na.rm = T)
hist(pairwise_dists[upper.tri(pairwise_dists)])

coords <- smpl_sites %>% st_drop_geometry() %>% 
  arrange(Station) %>% select(-Station)


#----- Process Sampling Periods Data -----

det_weeks <- read.csv('all_sampling_dates.csv') %>% arrange(Station)
det_weeks$weeks_starting <- as.Date(det_weeks$weeks_starting, '%Y-%m-%d')
det_weeks$weeks_ending <- as.Date(det_weeks$weeks_ending, '%Y-%m-%d')

det_weeks$Station <- factor(det_weeks$Station)
nStations <- length(unique(det_weeks$Station))

unique_weeks <- det_weeks %>% 
  select(weeks_starting, weeks_ending) %>% 
  unique() %>% 
  arrange(weeks_starting) %>% 
  mutate(Gap = weeks_starting - lead(weeks_starting))
unique_weeks$Gap[nrow(unique_weeks)] <- -8

unique_weeks$Period <- NA
unique_weeks$Period[which(unique_weeks$Gap < -7)] <- 
  1:length(which(unique_weeks$Gap < -7))
unique_weeks <- unique_weeks %>% 
  fill('Period', .direction = 'up') %>% 
  select(-Gap)

det_weeks <- left_join(det_weeks, unique_weeks)
det_weeks <- det_weeks %>% 
  group_by(Station, Period) %>% 
  mutate(Period_Week = 1:n()) %>% 
  ungroup() %>% arrange(Station, weeks_starting)


#----- Create Detection Covariates Arrays -----

det_days <- det_weeks %>% 
  mutate(Date = map2(weeks_starting, weeks_ending, 
                     ~seq(from = .x, to = .y, by = 'day'))) %>% 
  unnest(cols = Date) %>% 
  select(Station, Date, Period, Period_Week)

records <- read.csv('./amolar_final_data_analysis2.csv') %>% arrange(Station)

records$Station <- factor(records$Station)

det_cvs_long <- records %>% 
  select(Station, Date, 
         Weekly_precipitation, Weekly_temperature, Number_of_cameras) %>% 
  unique()
det_cvs_long$Date <- as.Date(det_cvs_long$Date, '%Y-%m-%d')

det_cvs_long <- left_join(det_cvs_long, det_days) %>% 
  group_by(Station, Period, Period_Week) %>% 
  mutate(Days_Camera_Deployed = n()) %>% 
  ungroup() %>% select(-Date) %>% unique() %>% 
  arrange(Station, Period, Period_Week)

maxPeriods <- 3

maxWeeks <- max(det_cvs_long$Period_Week) 

#Detection Covariate Values (array)
temperature <- 
  precipitation <- 
  ncameras <- 
  days_deployed <- array(NA, dim = c(nStations, maxPeriods, maxWeeks))

for(i in 1:nrow(det_cvs_long)){
  
  station_ind <- as.numeric(det_cvs_long$Station[i])
  period <- det_cvs_long$Period[i]
  week <- det_cvs_long$Period_Week[i]
  
  temperature[station_ind, period, week] <- det_cvs_long$Weekly_precipitation[i]
  precipitation[station_ind, period, week] <- det_cvs_long$Weekly_temperature[i]
  ncameras[station_ind, period, week] <- det_cvs_long$Number_of_cameras[i] - 1
  days_deployed[station_ind, period, week] <- det_cvs_long$Days_Camera_Deployed[i]
  
}

#Array denoting whether or not each week at each site was actually sampled
weeks_sampled <- temperature
weeks_sampled[!is.na(weeks_sampled)] <- 1


#----- Create Occupancy Covariates Arrays -----

occ_cv_long <- records %>% 
  select(Station, Date, 
         Accumulated_perc_burnt_100, Accumulated_perc_burnt_500, 
         Accumulated_perc_burnt_1000, Accumulated_perc_burnt_2000,
         Forest_Percentage_100.2, Forest_Percentage_500.2, 
         Forest_Percentage_1000.2, Forest_Percentage_2000.2,
         Wetland_Percentage_100.2, Wetland_Percentage_500.2, 
         Wetland_Percentage_1000.2, Wetland_Percentage_2000.2,
         Open_Percentage_100.2, Open_Percentage_500.2, 
         Open_Percentage_1000.2, Open_Percentage_2000.2,
         Distance_to_water, Domestic_presence, Elevation) %>% 
  unique() %>% mutate(Date = as.Date(Date, '%Y-%m-%d')) %>% 
  left_join(det_days) %>% select(-c(Date, Period_Week)) %>% 
  unique()
occ_cv_long$Domestic_presence <- as.numeric(occ_cv_long$Domestic_presence)

fire_100m <- fire_500m <- fire_1km <- fire_2km <- 
  forest_100m <- forest_500m <- forest_1km <- forest_2km <- 
  open_100m <- open_500m <- open_1km <- open_2km <- 
  wetland_100m <- wetland_500m <- wetland_1km <- wetland_2km <-
  dist_to_water <- domestic_pres <- elevation <- matrix(NA, nrow = nStations, ncol = maxPeriods)

for(i in 1:nrow(occ_cv_long)){
  
  station_ind <- as.numeric(occ_cv_long$Station[i])
  period <- occ_cv_long$Period[i]
  
  #Accumulated % burnt
  fire_100m[station_ind, period] <- occ_cv_long$Accumulated_perc_burnt_100[i]
  fire_500m[station_ind, period] <- occ_cv_long$Accumulated_perc_burnt_500[i]
  fire_1km[station_ind, period] <- occ_cv_long$Accumulated_perc_burnt_1000[i]
  fire_2km[station_ind, period] <- occ_cv_long$Accumulated_perc_burnt_2000[i]
  
  #Forest %
  forest_100m[station_ind, period] <- occ_cv_long$Forest_Percentage_100.2[i]
  forest_500m[station_ind, period] <- occ_cv_long$Forest_Percentage_500.2[i]
  forest_1km[station_ind, period] <- occ_cv_long$Forest_Percentage_1000.2[i]
  forest_2km[station_ind, period] <- occ_cv_long$Forest_Percentage_2000.2[i]  
  
  #Open %
  open_100m[station_ind, period] <- occ_cv_long$Open_Percentage_100.2[i]
  open_500m[station_ind, period] <- occ_cv_long$Open_Percentage_500.2[i]
  open_1km[station_ind, period] <- occ_cv_long$Open_Percentage_1000.2[i]
  open_2km[station_ind, period] <- occ_cv_long$Open_Percentage_2000.2[i]
  
  #Wetland %
  wetland_100m[station_ind, period] <- occ_cv_long$Wetland_Percentage_100.2[i]
  wetland_500m[station_ind, period] <- occ_cv_long$Wetland_Percentage_500.2[i]
  wetland_1km[station_ind, period] <- occ_cv_long$Wetland_Percentage_1000.2[i]
  wetland_2km[station_ind, period] <- occ_cv_long$Wetland_Percentage_2000.2[i]
  
  #Distance to water
  dist_to_water[station_ind, period] <-  occ_cv_long$Distance_to_water[i]
  
  #Domestic Presence
  domestic_pres[station_ind, period] <- occ_cv_long$Domestic_presence[i]
  
  #Elevation
  elevation[station_ind, period] <-  occ_cv_long$Elevation[i]
  
}

#Set missing data to mean values (required to run models w/ spOccupancy but these records will not contribute to likelihood)
fire_100m[is.na(fire_100m)] <- mean(fire_100m, na.rm = T)
fire_500m[is.na(fire_500m)] <- mean(fire_500m, na.rm = T)
fire_1km[is.na(fire_1km)] <- mean(fire_1km, na.rm = T)
fire_2km[is.na(fire_2km)] <- mean(fire_2km, na.rm = T)
forest_100m[is.na(forest_100m)] <- mean(forest_100m, na.rm = T)
forest_500m[is.na(forest_500m)] <- mean(forest_500m, na.rm = T)
forest_1km[is.na(forest_1km)] <- mean(forest_1km, na.rm = T)
forest_2km[is.na(forest_2km)] <- mean(forest_2km, na.rm = T)
open_100m[is.na(open_100m)] <- mean(open_100m, na.rm = T)
open_500m[is.na(open_500m)] <- mean(open_500m, na.rm = T)
open_1km[is.na(open_1km)] <- mean(open_1km, na.rm = T)
open_2km[is.na(open_2km)] <- mean(open_2km, na.rm = T)
wetland_100m[is.na(wetland_100m)] <- mean(wetland_100m, na.rm = T)
wetland_500m[is.na(wetland_500m)] <- mean(wetland_500m, na.rm = T)
wetland_1km[is.na(wetland_1km)] <- mean(wetland_1km, na.rm = T)
wetland_2km[is.na(wetland_2km)] <- mean(wetland_2km, na.rm = T)
dist_to_water[is.na(dist_to_water)] <- mean(dist_to_water, na.rm = T)
domestic_pres[is.na(domestic_pres)] <- mean(domestic_pres, na.rm = T)
elevation[is.na(elevation)] <- mean(elevation, na.rm = T)


#----- Species Detection Records -----

#########################################################
#CORRECTIONS

library(dplyr)

records <- read.csv('./amolar_final_data_analysis2.csv') %>%
  arrange(Station) %>%
  mutate(Binomial = gsub("^\\s*|\\s*$", "", Binomial),  # Remove blank spaces 
         Binomial = gsub("Pipile cumanensis", "Aburria cumanensis", Binomial), 
         Binomial = gsub("Tapirus Terrestris", "Tapirus terrestris", Binomial))  # Replaces name and corrects capitalization

####################################################################################

det_records <- records %>% select(Station, Date, Binomial)
det_records <- det_records[!det_records$Binomial %in% c('Homo sapiens sapiens', 'control', 'Bos taurus indicus', 'Canis lupus familiaris', 'Equus caballus', 'Sus scrofa domesticus', 'Caiman yacare', 'Caracara plancus', 'Cathartes burrovianus', 'Cavia aperea', 'Chauna torquata', 'Claravis pretiosa', 'Coragyps atratus', 'Cuniculus paca', 'Mesembrinibis cayennensis', 'Proechimys longicaudatus'),] #EXCLUDE SPECIES THAT WILL NOT BE ANALYSED

#Correct Binomials
unique(det_records$Binomial) #Look at species names

species <- unique(det_records$Binomial) #Find all species
taxon_info <- classification(species, db = 'gbif', rows = 2) #Find taxonomic classes
classes <- sapply(taxon_info, function(x) x[[1]][which(x[[2]] == 'class')]) #Extract classes to vector
sp_class <- data.frame(Binomial = species, 
                       Class = sapply(classes, `[[`, 1)) 
det_records <- merge(det_records, sp_class) #Add classes to dataset

#Number of species in each taxa
nSppAves <- nrow(sp_class[sp_class$Class == 'Aves',])
nSppMammals <- nrow(sp_class[sp_class$Class == 'Mammalia',])
nSppReptiles <- nrow(sp_class[sp_class$Class %in% c('Squamata', 'Crocodylia'),])

#Create taxa-level detection arrays
det_records$Date <- as.Date(det_records$Date, '%Y-%m-%d')
det_records <- left_join(det_records, det_days)

#Birds
det_records_aves <- det_records[det_records$Class == 'Aves',]
det_records_aves <- det_records_aves %>% 
  arrange(Binomial) %>% mutate(Binomial = factor(Binomial))
aves_spps <- unique(det_records_aves$Binomial)

yAves <- array(0, c(nSppAves, nStations, maxPeriods, maxWeeks))
for(i in 1:nrow(det_records_aves)){
  
  station_ind <- as.numeric(det_records_aves$Station[i]) 
  sp_ind <- as.numeric(det_records_aves$Binomial[i])
  period <- det_records_aves$Period[i]
  week <- det_records_aves$Period_Week[i]
  
  yAves[sp_ind, station_ind, period, week] <- 1
  
}

for(i in 1:nSppAves){ yAves[i,,,] <- yAves[i,,,] * weeks_sampled } #If week wasn't actually sampled, set detection record to NA

#Mammals
det_records_mamms <- det_records[det_records$Class == 'Mammalia',]
det_records_mamms <- det_records_mamms %>% 
  arrange(Binomial) %>% mutate(Binomial = factor(Binomial))
mamms_spps <- unique(det_records_mamms$Binomial)

yMamms <- array(0, c(nSppMammals, nStations, maxPeriods, maxWeeks))
for(i in 1:nrow(det_records_mamms)){
  
  station_ind <- as.numeric(det_records_mamms$Station[i]) 
  sp_ind <- as.numeric(det_records_mamms$Binomial[i])
  period <- det_records_mamms$Period[i]
  week <- det_records_mamms$Period_Week[i]
  
  yMamms[sp_ind, station_ind, period, week] <- 1
  
}

for(i in 1:nSppMammals){ yMamms[i,,,] <- yMamms[i,,,] * weeks_sampled }

#Reptiles
det_records_reps <- det_records[det_records$Class %in% c('Squamata', 'Crocodylia'),]
det_records_reps <- det_records_reps %>% 
  arrange(Binomial) %>% mutate(Binomial = factor(Binomial))
reptile_spps <- unique(det_records_reps$Binomial)

yReps <- array(0, c(nSppReptiles, nStations, maxPeriods, maxWeeks))
for(i in 1:nrow(det_records_reps)){
  
  station_ind <- as.numeric(det_records_reps$Station[i]) 
  sp_ind <- as.numeric(det_records_reps$Binomial[i])
  period <- det_records_reps$Period[i]
  week <- det_records_reps$Period_Week[i]
  
  yReps[sp_ind, station_ind, period, week] <- 1
  
}

for(i in 1:nSppReptiles){ yReps[i,,,] <- yReps[i,,,] * weeks_sampled }


#----- Model -----

priors.list <- list(beta.comm.normal = list(mean = 0, var = 2.72), #plot(seq(-10, 10, 0.01), dnorm(seq(-10, 10, 0.01), 0, 2.72), type = 'l')
                    alpha.comm.normal = list(mean = 0, var = 2.72), #plot(seq(-10, 10, 0.01), dnorm(seq(-10, 10, 0.01), 0, 2.72), type = 'l')
                    tau.sq.beta = list(shape = 0.1, scale = 0.1), #plot(seq(0, 10, 0.01), dinvgamma(seq(0, 10, 0.01), 0.1, 0.1), type = 'l')
                    tau.sq.alpha = list(shape = 0.1, scale = 0.1)) #plot(seq(0, 10, 0.01), dinvgamma(seq(0, 10, 0.01), 0.1, 0.1), type = 'l')
inits.list <- list(alpha.comm = 0, beta.comm = 0, beta = 0,
                   alpha = 0, tau.sq.beta = 1, tau.sq.alpha = 1)
n.batches <- 15 #5
batch.length <- 10000 #7500 #5000 #2500
n.burn <- 10000 #7500 #5000 #2500
n.thin <- 10
n.chains <- 4
n.samples <- n.batches * batch.length

det.covs <- list(Temperature = temperature, Precipitation = precipitation,
                 No._Cameras = ncameras, Days_Cameras_Deployed = days_deployed)

################################################
########## STEP 2: Detection models ranking (reptiles: maintain all covariates; birds and mammals exclude precipitation)

###################################BIRDS######################################

set.seed(123)
aves2km_mod_det1 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(Temperature) + scale(Precipitation) + No._Cameras + scale(Days_Cameras_Deployed),
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = det.covs,
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det1)
waicOcc(aves2km_mod_det1)

set.seed(123)
aves2km_mod_det2 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(temperature),
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(temperature)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det2)
waicOcc(aves2km_mod_det2)

set.seed(123)
aves2km_mod_det3 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(precipitation),
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(precipitation)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det3)
waicOcc(aves2km_mod_det3)

set.seed(123)
aves2km_mod_det4 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ ncameras,
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(ncameras),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det4)
waicOcc(aves2km_mod_det4)

set.seed(123)
aves2km_mod_det5 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed),
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det5)
waicOcc(aves2km_mod_det5)

set.seed(123)
aves2km_mod_det6 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(temperature),
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(temperature)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det6)
waicOcc(aves2km_mod_det6)

set.seed(123)
aves2km_mod_det7 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(precipitation),
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(precipitation)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det7)
waicOcc(aves2km_mod_det7)

set.seed(123)
aves2km_mod_det8 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(ncameras),
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det8)
waicOcc(aves2km_mod_det8)

set.seed(123)
aves2km_mod_det9 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(temperature) + scale(precipitation),
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(temperature) + scale(precipitation)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det9)
waicOcc(aves2km_mod_det9)

set.seed(123)
aves2km_mod_det10 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(temperature) + scale(ncameras),
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(temperature) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det10)
waicOcc(aves2km_mod_det10)

set.seed(123)
aves2km_mod_det11 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) +  scale(precipitation) + scale(ncameras),
            data = 
              list(y = yAves, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(precipitation) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod_det11)
waicOcc(aves2km_mod_det11)

#Calculate DELTA WAIC

library(dplyr)

waic_results <- list()

# Calculate WAIC for each model
waic_results[['aves2km_mod_det1']] <- waicOcc(aves2km_mod_det1)  
waic_results[['aves2km_mod_det2']] <- waicOcc(aves2km_mod_det2)  
waic_results[['aves2km_mod_det3']] <- waicOcc(aves2km_mod_det3)
waic_results[['aves2km_mod_det4']] <- waicOcc(aves2km_mod_det4)  
waic_results[['aves2km_mod_det5']] <- waicOcc(aves2km_mod_det5)  
waic_results[['aves2km_mod_det6']] <- waicOcc(aves2km_mod_det6)  
waic_results[['aves2km_mod_det7']] <- waicOcc(aves2km_mod_det7)  
waic_results[['aves2km_mod_det8']] <- waicOcc(aves2km_mod_det8)  
waic_results[['aves2km_mod_det9']] <- waicOcc(aves2km_mod_det9)  
waic_results[['aves2km_mod_det10']] <- waicOcc(aves2km_mod_det10)  
waic_results[['aves2km_mod_det11']] <- waicOcc(aves2km_mod_det11)  

# Dataframe for results
results_df <- data.frame(Model = names(waic_results),
                         pD = NA,         # Initiate pD as NA
                         WAIC = NA,       # Initiate WAIC as NA
                         stringsAsFactors = FALSE)

# Results on dataframe
for (i in seq_along(waic_results)) {
  results_df$pD[i] <- waic_results[[i]]["pD"]  # Access pD using []
  results_df$WAIC[i] <- waic_results[[i]]["WAIC"]  # Access WAIC using []
}

# Verify WAIC
print(results_df$WAIC)

# Calculate ΔWAIC
if (any(!is.na(results_df$WAIC))) {
  results_df$Delta_WAIC <- results_df$WAIC - min(results_df$WAIC, na.rm = TRUE)
} else {
  warning("Todos os valores de WAIC são NA. Não é possível calcular ΔWAIC.")
}

# Results
print(results_df)

# Ordenar os resultados pelo ΔWAIC do menor para o maior
results_df <- results_df %>%
  arrange(Delta_WAIC)

# Visualizar resultados ordenados
print(results_df)



###############################################MAMMALS########################

set.seed(123)
mammals1km_mod_det1 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(Temperature) + scale(Precipitation) + No._Cameras + scale(Days_Cameras_Deployed),
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = det.covs,
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det1)
waicOcc(mammals1km_mod_det1)

set.seed(123)
mammals1km_mod_det2 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(temperature),
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(temperature)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det2)
waicOcc(mammals1km_mod_det2)

set.seed(123)
mammals1km_mod_det3 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(precipitation),
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(precipitation)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det3)
waicOcc(mammals1km_mod_det3)

set.seed(123)
mammals1km_mod_det4 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ ncameras,
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(ncameras),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det4)
waicOcc(mammals1km_mod_det4)

set.seed(123)
mammals1km_mod_det5 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed),
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det5)
waicOcc(mammals1km_mod_det5)

set.seed(123)
mammals1km_mod_det6 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(temperature),
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(temperature)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det6)
waicOcc(mammals1km_mod_det6)

set.seed(123)
mammals1km_mod_det7 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(precipitation),
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(precipitation)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det7)
waicOcc(mammals1km_mod_det7)

set.seed(123)
mammals1km_mod_det8 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(ncameras),
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det8)
waicOcc(mammals1km_mod_det8)

set.seed(123)
mammals1km_mod_det9 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(temperature) + scale(precipitation),
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(temperature) + scale(precipitation)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det9)
waicOcc(mammals1km_mod_det9)

set.seed(123)
mammals1km_mod_det10 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(temperature) + scale(ncameras),
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(temperature) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det10)
waicOcc(mammals1km_mod_det10)

set.seed(123)
mammals1km_mod_det11 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) +  scale(precipitation) + scale(ncameras),
            data = 
              list(y = yMamms, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(precipitation) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod_det11)
waicOcc(mammals1km_mod_det11)

#CALCULAR O DELTA WAIC

library(dplyr)

waic_results <- list()

# Calcular WAIC para cada modelo
waic_results[['mammals1km_mod_det1']] <- waicOcc(mammals1km_mod_det1)  
waic_results[['mammals1km_mod_det2']] <- waicOcc(mammals1km_mod_det2)  
waic_results[['mammals1km_mod_det3']] <- waicOcc(mammals1km_mod_det3)
waic_results[['mammals1km_mod_det4']] <- waicOcc(mammals1km_mod_det4)  
waic_results[['mammals1km_mod_det5']] <- waicOcc(mammals1km_mod_det5)  
waic_results[['mammals1km_mod_det6']] <- waicOcc(mammals1km_mod_det6)  
waic_results[['mammals1km_mod_det7']] <- waicOcc(mammals1km_mod_det7)  
waic_results[['mammals1km_mod_det8']] <- waicOcc(mammals1km_mod_det8)  
waic_results[['mammals1km_mod_det9']] <- waicOcc(mammals1km_mod_det9)  
waic_results[['mammals1km_mod_det10']] <- waicOcc(mammals1km_mod_det10)  
waic_results[['mammals1km_mod_det11']] <- waicOcc(mammals1km_mod_det11)  

# Criar um data frame para armazenar os resultados
results_df <- data.frame(Model = names(waic_results),
                         pD = NA,         # Inicializa pD como NA
                         WAIC = NA,       # Inicializa WAIC como NA
                         stringsAsFactors = FALSE)

# Preencher o dataframe com os resultados
for (i in seq_along(waic_results)) {
  results_df$pD[i] <- waic_results[[i]]["pD"]  # Acessar pD usando []
  results_df$WAIC[i] <- waic_results[[i]]["WAIC"]  # Acessar WAIC usando []
}

# Verificar os valores de WAIC
print(results_df$WAIC)

# Calcular ΔWAIC
if (any(!is.na(results_df$WAIC))) {
  results_df$Delta_WAIC <- results_df$WAIC - min(results_df$WAIC, na.rm = TRUE)
} else {
  warning("Todos os valores de WAIC são NA. Não é possível calcular ΔWAIC.")
}

# Visualizar resultados
print(results_df)

# Ordenar os resultados pelo ΔWAIC do menor para o maior
results_df <- results_df %>%
  arrange(Delta_WAIC)

# Visualizar resultados ordenados
print(results_df)



###############################################REPTILES########################


set.seed(123)
reptiles100m_mod_det1 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(Temperature) + scale(Precipitation) + No._Cameras + scale(Days_Cameras_Deployed),
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = det.covs,
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det1)
waicOcc(reptiles100m_mod_det1)

set.seed(123)
reptiles100m_mod_det2 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(temperature),
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(temperature)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det2)
waicOcc(reptiles100m_mod_det2)

set.seed(123)
reptiles100m_mod_det3 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(precipitation),
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(precipitation)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det3)
waicOcc(reptiles100m_mod_det3)

set.seed(123)
reptiles100m_mod_det4 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ ncameras,
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(ncameras),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det4)
waicOcc(reptiles100m_mod_det4)

set.seed(123)
reptiles100m_mod_det5 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed),
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det5)
waicOcc(reptiles100m_mod_det5)

set.seed(123)
reptiles100m_mod_det6 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(temperature),
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(temperature)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det6)
waicOcc(reptiles100m_mod_det6)

set.seed(123)
reptiles100m_mod_det7 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(precipitation),
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(precipitation)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det7)
waicOcc(reptiles100m_mod_det7)

set.seed(123)
reptiles100m_mod_det8 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(ncameras),
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det8)
waicOcc(reptiles100m_mod_det8)

set.seed(123)
reptiles100m_mod_det9 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(temperature) + scale(precipitation),
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(temperature) + scale(precipitation)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det9)
waicOcc(reptiles100m_mod_det9)

set.seed(123)
reptiles100m_mod_det10 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) + scale(temperature) + scale(ncameras),
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(temperature) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det10)
waicOcc(reptiles100m_mod_det10)

set.seed(123)
reptiles100m_mod_det11 <- 
  stMsPGOcc(occ.formula =
              ~ 1,
            det.formula = 
              ~ scale(days_deployed) +  scale(precipitation) + scale(ncameras),
            data = 
              list(y = yReps, 
                   occ.covs = list(dummy = 1),
                   det.covs = list(scale(days_deployed) + scale(precipitation) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod_det11)
waicOcc(reptiles100m_mod_det11)

#CALCULAR O DELTA WAIC

library(dplyr)

waic_results <- list()

# Calcular WAIC para cada modelo
waic_results[['reptiles100m_mod_det1']] <- waicOcc(reptiles100m_mod_det1)  
waic_results[['reptiles100m_mod_det2']] <- waicOcc(reptiles100m_mod_det2)  
waic_results[['reptiles100m_mod_det3']] <- waicOcc(reptiles100m_mod_det3)
waic_results[['reptiles100m_mod_det4']] <- waicOcc(reptiles100m_mod_det4)  
waic_results[['reptiles100m_mod_det5']] <- waicOcc(reptiles100m_mod_det5)  
waic_results[['reptiles100m_mod_det6']] <- waicOcc(reptiles100m_mod_det6)  
waic_results[['reptiles100m_mod_det7']] <- waicOcc(reptiles100m_mod_det7)  
waic_results[['reptiles100m_mod_det8']] <- waicOcc(reptiles100m_mod_det8)  
waic_results[['reptiles100m_mod_det9']] <- waicOcc(reptiles100m_mod_det9)  
waic_results[['reptiles100m_mod_det10']] <- waicOcc(reptiles100m_mod_det10)  
waic_results[['reptiles100m_mod_det11']] <- waicOcc(reptiles100m_mod_det11)  

# Criar um data frame para armazenar os resultados
results_df <- data.frame(Model = names(waic_results),
                         pD = NA,         # Inicializa pD como NA
                         WAIC = NA,       # Inicializa WAIC como NA
                         stringsAsFactors = FALSE)

# Preencher o dataframe com os resultados
for (i in seq_along(waic_results)) {
  results_df$pD[i] <- waic_results[[i]]["pD"]  # Acessar pD usando []
  results_df$WAIC[i] <- waic_results[[i]]["WAIC"]  # Acessar WAIC usando []
}

# Verificar os valores de WAIC
print(results_df$WAIC)

# Calcular ΔWAIC
if (any(!is.na(results_df$WAIC))) {
  results_df$Delta_WAIC <- results_df$WAIC - min(results_df$WAIC, na.rm = TRUE)
} else {
  warning("Todos os valores de WAIC são NA. Não é possível calcular ΔWAIC.")
}

# Visualizar resultados
print(results_df)

# Ordenar os resultados pelo ΔWAIC do menor para o maior
results_df <- results_df %>%
  arrange(Delta_WAIC)

# Visualizar resultados ordenados
print(results_df)


################################################
########## STEP 3: GLOBAL MODELS AND BUFFER SIZE SELECTION

# FIVE VARIABLES: FIRE, FOREST, ELEVATION, DOMESTIC PRESENCE AND DISTANCE TO WATER

#Birds

set.seed(123)
aves100m_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) + 
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(temperature) + scale(ncameras) + scale(days_deployed),
            data = 
              list(y = yAves, 
                   occ.covs = list(Fire = fire_100m, Forest = forest_100m, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = list(scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves100m_mod)
waicOcc(aves100m_mod)

set.seed(123)
aves500m_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) + 
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(temperature) + scale(ncameras) + scale(days_deployed),
            data = 
              list(y = yAves, 
                   occ.covs = list(Fire = fire_500m, Forest = forest_500m, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = list(scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves500m_mod)
waicOcc(aves500m_mod)

set.seed(123)
aves1km_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) + 
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(temperature) + scale(ncameras) + scale(days_deployed),
            data = 
              list(y = yAves, 
                   occ.covs = list(Fire = fire_1km, Forest = forest_1km, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = list(scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves1km_mod)
waicOcc(aves1km_mod)

set.seed(123)
aves2km_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) + 
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(temperature) + scale(ncameras) + scale(days_deployed),
            data = 
              list(y = yAves, 
                   occ.covs = list(Fire = fire_2km, Forest = forest_2km, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = list(scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(aves2km_mod)
waicOcc(aves2km_mod)

waicOcc(aves100m_mod) 
waicOcc(aves500m_mod) 
waicOcc(aves1km_mod) 
waicOcc(aves2km_mod) #Best Seed
summary(aves100m_mod) 
summary(aves1km_mod) 

#Mammals
set.seed(123)
mammals100m_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) +  
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(temperature) + scale(ncameras) + scale(days_deployed),
            data = 
              list(y = yMamms, 
                   occ.covs = list(Fire = fire_100m, Forest = forest_100m, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = list(scale(days_deployed) + scale(temperature) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals100m_mod)
waicOcc(mammals100m_mod)

set.seed(123)
mammals500m_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) + 
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(temperature) + scale(ncameras) + scale(days_deployed),
            data = 
              list(y = yMamms, 
                   occ.covs = list(Fire = fire_500m, Forest = forest_500m, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = list(scale(days_deployed) + scale(temperature) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals500m_mod)
waicOcc(mammals500m_mod)

  set.seed(123)
mammals1km_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) + 
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(temperature) + scale(ncameras) + scale(days_deployed),
            data = 
              list(y = yMamms, 
                   occ.covs = list(Fire = fire_1km, Forest = forest_1km, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = list(scale(days_deployed) + scale(temperature) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals1km_mod)
waicOcc(mammals1km_mod)

set.seed(123)
mammals2km_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) +  
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(temperature) + scale(ncameras) + scale(days_deployed),
            data = 
              list(y = yMamms, 
                   occ.covs = list(Fire = fire_2km, Forest = forest_2km, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = list(scale(days_deployed) + scale(temperature) + scale(ncameras)),
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(mammals2km_mod)
waicOcc(mammals2km_mod)

waicOcc(mammals100m_mod)
waicOcc(mammals500m_mod)
waicOcc(mammals1km_mod) #Best Ciar and Seed
waicOcc(mammals2km_mod)
summary(mammals1km_mod)

#Reptiles
set.seed(123)
reptiles100m_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) +  
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(Temperature) + scale(Precipitation) + No._Cameras + scale(Days_Cameras_Deployed),
            data = 
              list(y = yReps, 
                   occ.covs = list(Fire = fire_100m, Forest = forest_100m, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = det.covs,
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles100m_mod)
waicOcc(reptiles100m_mod)

set.seed(123)
reptiles500m_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) +
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(Temperature) + scale(Precipitation) + No._Cameras + scale(Days_Cameras_Deployed),
            data = 
              list(y = yReps, 
                   occ.covs = list(Fire = fire_500m, Forest = forest_500m, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = det.covs,
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles500m_mod)
waicOcc(reptiles500m_mod)

set.seed(123)
reptiles1km_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) + 
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(Temperature) + scale(Precipitation) + No._Cameras + scale(Days_Cameras_Deployed),
            data = 
              list(y = yReps, 
                   occ.covs = list(Fire = fire_1km, Forest = forest_1km, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = det.covs,
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles1km_mod)
waicOcc(reptiles1km_mod)

set.seed(123)
reptiles2km_mod <- 
  stMsPGOcc(occ.formula =
              ~ scale(Fire) + scale(Forest) + 
              scale(Elevation) + Domestic_Presence + scale(Distance_To_Water),
            det.formula = 
              ~ scale(Temperature) + scale(Precipitation) + No._Cameras + scale(Days_Cameras_Deployed),
            data = 
              list(y = yReps, 
                   occ.covs = list(Fire = fire_2km, Forest = forest_2km, 
                                   Elevation = elevation,
                                   Domestic_Presence = domestic_pres, 
                                   Distance_To_Water = dist_to_water),
                   det.covs = det.covs,
                   coords = coords),
            ar1 = T,
            cov.model = 'exponential',
            NNGP = T,
            n.neighbors = 3,
            search.type = 'cb',
            n.factors = 5,
            inits = inits.list,
            priors = priors.list,
            n.batch = n.batches,
            batch.length = batch.length,
            n.burn = n.burn,
            n.thin = n.thin,
            n.chains = n.chains,
            accept.rate = 0.43,
            n.report = 1,
            n.omp.threads = 10)
summary(reptiles2km_mod)
waicOcc(reptiles2km_mod)

waicOcc(reptiles100m_mod) #Best Seed
waicOcc(reptiles500m_mod) #Best Ciar
waicOcc(reptiles1km_mod)
waicOcc(reptiles2km_mod)
summary(reptiles100m_mod)

save(aves100m_mod, aves500m_mod, aves1km_mod, aves2km_mod,
     mammals100m_mod, mammals500m_mod, mammals1km_mod, mammals2km_mod,
     reptiles100m_mod, reptiles500m_mod, reptiles1km_mod, reptiles2km_mod,
     file = './Pantanal_Fire_MSOM_Results.RData')

####################################################################################

######################################################################
# #VISUALIZAÇÃO DOS RESULTADOS dos modelos globais iniciais
# 
# #load Ciar results
# load("Pantanal_Fire_MSOM_Results.RData")
# 
# #Results
# summary(aves100m_mod, level = 'both')
# summary(mammals1km_mod, level = 'both')
# summary(reptiles500m_mod, level = 'both')
# 
# # Best models Ciar
# results <- aves100m_mod #Aves
# results <- mammals1km_mod #Mamíferos
# results <- reptiles500m_mod #Répteis
# 
# # Best models Seed
# results <- aves2km_mod #Aves
# results <- mammals1km_mod #Mamíferos
# results <- reptiles100m_mod #Répteis

##############################################################
##############################################################################
#########################################################################################

## Gráficos ##

# Community means

# OCCUPATION (BETA.COMM)

### REPTILES ###

# Carregar as bibliotecas necessárias
library(ggplot2)
library(dplyr)

# Acessar as amostras da comunidade beta
beta_comm_samples <- reptiles100m_mod$beta.comm.samples

# Verificar a estrutura do objeto
str(beta_comm_samples)

# Calcular a média, desvio padrão e intervalos de confiança
beta_means <- apply(beta_comm_samples, 2, mean)  # Média para cada parâmetro
beta_sds <- apply(beta_comm_samples, 2, sd)      # Desvio padrão para cada parâmetro
beta_quantiles <- apply(beta_comm_samples, 2, quantile, probs = c(0.025, 0.125, 0.875, 0.975))  # Quantis

# Exibir os resultados
beta_summary <- data.frame(
  Mean = beta_means,
  SD = beta_sds,
  `2.5%` = beta_quantiles[1, ],
  `12,5%` = beta_quantiles[2, ],
  `87,5` = beta_quantiles[3, ],
  `97.5%` = beta_quantiles[4, ]
)

print(beta_summary)

# Converter para data frame e adicionar os nomes das variáveis
beta_summary$Parameter <- rownames(beta_summary)

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
beta_summary$Parameter <- factor(beta_summary$Parameter, levels = rev(beta_summary$Parameter))

novos_nomes <- c(
  `(Intercept)` = "Intercept",
  `scale(Fire)` = "Fire",
  `scale(Forest)` = "Forest",
  `scale(Open)` = "Open areas",
  `scale(Wetland)` = "Wetlands",
  `scale(Elevation)` = "Elevation",
  `Domestic_Presence` = "Domestic presence",
  `scale(Distance_To_Water)` = "Distance to water"
)

# Remover o parâmetro Intercept do resumo
beta_summary <- beta_summary[beta_summary$Parameter != "(Intercept)", ]

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
beta_summary$Parameter <- factor(beta_summary$Parameter, 
                                 levels = rev(beta_summary$Parameter))

#COM OS INTERVALOS DE CREDIBILIDADE (2,5 - 97,5 E 12,5 - 87,5%)

# Criar uma coluna de classificação com base no intervalo de confiança
beta_summary$Color <- ifelse(beta_summary$X2.5. > 0, "blue",   # Intervalo todo à direita de zero
                             ifelse(beta_summary$X97.5. < 0, "red",   # Intervalo todo à esquerda de zero
                                    "gray"))                          # Intervalo inclui zero

# Gráfico sem legenda

tiff("o_reptiles.tiff", width = 6, height = 4, units = "in", res = 300)  

o_reptiles = ggplot(beta_summary, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro para 97.5% com cores
  geom_segment(aes(x = `X12.5.`, xend = `X87.5`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro para 50% com cores
  scale_color_manual(values = c("red" = "red", "blue" = "blue", "gray" = "gray"), guide = "none") +  # Exclui a legenda de cores
  geom_point(size = 3, color = "black") +  # Adiciona pontos das médias
  labs(x = "Parameter estimates", y = NULL, title = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12),  # Ajusta o tamanho do título do eixo x
        legend.position = "none") # Remove a legenda completamente

dev.off()

###########################################################################################

### MAMMALS ###

# Acessar as amostras da comunidade beta
beta_comm_samples <- mammals1km_mod$beta.comm.samples

# Verificar a estrutura do objeto
str(beta_comm_samples)

# Calcular a média, desvio padrão e intervalos de confiança
beta_means <- apply(beta_comm_samples, 2, mean)  # Média para cada parâmetro
beta_sds <- apply(beta_comm_samples, 2, sd)      # Desvio padrão para cada parâmetro
beta_quantiles <- apply(beta_comm_samples, 2, quantile, probs = c(0.025, 0.125, 0.875, 0.975))  # Quantis

# Exibir os resultados
beta_summary <- data.frame(
  Mean = beta_means,
  SD = beta_sds,
  `2.5%` = beta_quantiles[1, ],
  `12,5%` = beta_quantiles[2, ],
  `87,5` = beta_quantiles[3, ],
  `97.5%` = beta_quantiles[4, ]
)

print(beta_summary)

# Converter para data frame e adicionar os nomes das variáveis
beta_summary$Parameter <- rownames(beta_summary)

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
beta_summary$Parameter <- factor(beta_summary$Parameter, levels = rev(beta_summary$Parameter))

novos_nomes <- c(
  `(Intercept)` = "Intercept",
  `scale(Fire)` = "Fire",
  `scale(Forest)` = "Forest",
  `scale(Open)` = "Open areas",
  `scale(Wetland)` = "Wetlands",
  `scale(Elevation)` = "Elevation",
  `Domestic_Presence` = "Domestic presence",
  `scale(Distance_To_Water)` = "Distance to water"
)

# Remover o parâmetro Intercept do resumo
beta_summary <- beta_summary[beta_summary$Parameter != "(Intercept)", ]

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
beta_summary$Parameter <- factor(beta_summary$Parameter, 
                                 levels = rev(beta_summary$Parameter))

# Classificação de cores com base nos intervalos de credibilidade
beta_summary$Color <- ifelse(beta_summary$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(beta_summary$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(beta_summary$X12.5. < 0 & beta_summary$X87.5 > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mammals.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mammals = ggplot(beta_summary, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


############################################################################

######### AVES ############

# Acessar as amostras da comunidade beta
beta_comm_samples <- aves2km_mod$beta.comm.samples

# Verificar a estrutura do objeto
str(beta_comm_samples)

# Calcular a média, desvio padrão e intervalos de confiança
beta_means <- apply(beta_comm_samples, 2, mean)  # Média para cada parâmetro
beta_sds <- apply(beta_comm_samples, 2, sd)      # Desvio padrão para cada parâmetro
beta_quantiles <- apply(beta_comm_samples, 2, quantile, probs = c(0.025, 0.125, 0.875, 0.975))  # Quantis

# Exibir os resultados
beta_summary <- data.frame(
  Mean = beta_means,
  SD = beta_sds,
  `2.5%` = beta_quantiles[1, ],
  `12,5%` = beta_quantiles[2, ],
  `87,5` = beta_quantiles[3, ],
  `97.5%` = beta_quantiles[4, ]
)

print(beta_summary)

# Converter para data frame e adicionar os nomes das variáveis
beta_summary$Parameter <- rownames(beta_summary)

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
beta_summary$Parameter <- factor(beta_summary$Parameter, levels = rev(beta_summary$Parameter))

novos_nomes <- c(
  `(Intercept)` = "Intercept",
  `scale(Fire)` = "Fire",
  `scale(Forest)` = "Forest",
  `scale(Open)` = "Open areas",
  `scale(Wetland)` = "Wetlands",
  `scale(Elevation)` = "Elevation",
  `Domestic_Presence` = "Domestic presence",
  `scale(Distance_To_Water)` = "Distance to water"
)


# Remover o parâmetro Intercept do resumo
beta_summary <- beta_summary[beta_summary$Parameter != "(Intercept)", ]

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
beta_summary$Parameter <- factor(beta_summary$Parameter, 
                                 levels = rev(beta_summary$Parameter))

# Classificação de cores com base nos intervalos de credibilidade
beta_summary$Color <- ifelse(beta_summary$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(beta_summary$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(beta_summary$X12.5. < 0 & beta_summary$X87.5 > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui

# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_aves.tiff", width = 6, height = 4, units = "in", res = 300)  

o_aves = ggplot(beta_summary, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()

###########################################################################################

# COMMUNITY MEANS

# DETECTION (ALPHA.COMM)

# REPTILES

# Acessar as amostras da comunidade alpha (detecção)
alpha_comm_samples <- reptiles100m_mod$alpha.comm.samples

# Verificar a estrutura do objeto
str(alpha_comm_samples)

# Calcular a média, desvio padrão e intervalos de confiança
alpha_means <- apply(alpha_comm_samples, 2, mean)  # Média para cada parâmetro
alpha_sds <- apply(alpha_comm_samples, 2, sd)      # Desvio padrão para cada parâmetro
alpha_quantiles <- apply(alpha_comm_samples, 2, quantile, probs = c(0.025, 0.125, 0.875, 0.975))  # Quantis

# Exibir os resultados
alpha_summary <- data.frame(
  Mean = alpha_means,
  SD = alpha_sds,
  `2.5%` = alpha_quantiles[1, ],
  `12,5%` = alpha_quantiles[2, ],
  `87,5` = alpha_quantiles[3, ],
  `97.5%` = alpha_quantiles[4, ]
)

# Converter para data frame e adicionar os nomes das variáveis
alpha_summary$Parameter <- rownames(alpha_summary)

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
alpha_summary$Parameter <- factor(alpha_summary$Parameter, levels = rev(alpha_summary$Parameter))

novos_nomes_alpha <- c(
  `(Intercept)` = "Intercept",
  `scale(Temperature)` = "Temperature",
  `scale(Precipitation)` = "Precipitation",
  `No._Cameras` = "Number of cameras",
  `scale(Days_Cameras_Deployed)` = "Days Cameras \nDeployed"
)


# Remover o parâmetro Intercept do resumo
alpha_summary <- alpha_summary[alpha_summary$Parameter != "(Intercept)", ]

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
alpha_summary$Parameter <- factor(alpha_summary$Parameter, levels = rev(alpha_summary$Parameter))

# Classificação de cores com base nos intervalos de credibilidade
alpha_summary$Color <- ifelse(alpha_summary$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                              ifelse(alpha_summary$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                     ifelse(alpha_summary$X12.5. < 0 & alpha_summary$X87.5 > 0, "gray",  # 75% BCI inclui zero
                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui

# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("d_reptiles.tiff", width = 6, height = 4, units = "in", res = 300)  

d_reptiles = ggplot(alpha_summary, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes_alpha) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


#########################################################################

#MAMMALS

# Acessar as amostras da comunidade alpha (detecção)
alpha_comm_samples <- mammals1km_mod$alpha.comm.samples

# Verificar a estrutura do objeto
str(alpha_comm_samples)

# Calcular a média, desvio padrão e intervalos de confiança
alpha_means <- apply(alpha_comm_samples, 2, mean)  # Média para cada parâmetro
alpha_sds <- apply(alpha_comm_samples, 2, sd)      # Desvio padrão para cada parâmetro
alpha_quantiles <- apply(alpha_comm_samples, 2, quantile, probs = c(0.025, 0.125, 0.875, 0.975))  # Quantis

# Exibir os resultados
alpha_summary <- data.frame(
  Mean = alpha_means,
  SD = alpha_sds,
  `2.5%` = alpha_quantiles[1, ],
  `12,5%` = alpha_quantiles[2, ],
  `87,5` = alpha_quantiles[3, ],
  `97.5%` = alpha_quantiles[4, ]
)


# Converter para data frame e adicionar os nomes das variáveis
alpha_summary$Parameter <- rownames(alpha_summary)

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
alpha_summary$Parameter <- factor(alpha_summary$Parameter, levels = rev(alpha_summary$Parameter))

novos_nomes_alpha <- c(
  `(Intercept)` = "Intercept",
  `scale(temperature)` = "Temperature",
  #`scale(Precipitation)` = "Precipitation",
  `scale(ncameras)` = "Number of cameras",
  `scale(days_deployed)` = "Days Cameras \nDeployed"
)


# Remover o parâmetro Intercept do resumo
alpha_summary <- alpha_summary[alpha_summary$Parameter != "(Intercept)", ]

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
alpha_summary$Parameter <- factor(alpha_summary$Parameter, levels = rev(alpha_summary$Parameter))

# Classificação de cores com base nos intervalos de credibilidade
alpha_summary$Color <- ifelse(alpha_summary$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                              ifelse(alpha_summary$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                     ifelse(alpha_summary$X12.5. < 0 & alpha_summary$X87.5 > 0, "gray",  # 75% BCI inclui zero
                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui

# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("d_mammals.tiff", width = 6, height = 4, units = "in", res = 300)  

d_mammals = ggplot(alpha_summary, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes_alpha) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()

########################################################################

## AVES

# Acessar as amostras da comunidade alpha (detecção)
alpha_comm_samples <- aves2km_mod$alpha.comm.samples

# Verificar a estrutura do objeto
str(alpha_comm_samples)

# Calcular a média, desvio padrão e intervalos de confiança
alpha_means <- apply(alpha_comm_samples, 2, mean)  # Média para cada parâmetro
alpha_sds <- apply(alpha_comm_samples, 2, sd)      # Desvio padrão para cada parâmetro
alpha_quantiles <- apply(alpha_comm_samples, 2, quantile, probs = c(0.025, 0.125, 0.875, 0.975))  # Quantis

# Exibir os resultados
alpha_summary <- data.frame(
  Mean = alpha_means,
  SD = alpha_sds,
  `2.5%` = alpha_quantiles[1, ],
  `12,5%` = alpha_quantiles[2, ],
  `87,5` = alpha_quantiles[3, ],
  `97.5%` = alpha_quantiles[4, ]
)

# Converter para data frame e adicionar os nomes das variáveis
alpha_summary$Parameter <- rownames(alpha_summary)

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
alpha_summary$Parameter <- factor(alpha_summary$Parameter, levels = rev(alpha_summary$Parameter))

novos_nomes_alpha <- c(
  `(Intercept)` = "Intercept",
  `scale(temperature)` = "Temperature",
  `scale(ncameras)` = "Number of cameras",
  `scale(days_deployed)` = "Days Cameras \nDeployed"
)


# Remover o parâmetro Intercept do resumo
alpha_summary <- alpha_summary[alpha_summary$Parameter != "(Intercept)", ]

# Certificar que a coluna 'Parameter' é um fator com a ordem correta
alpha_summary$Parameter <- factor(alpha_summary$Parameter, levels = rev(alpha_summary$Parameter))

# Classificação de cores com base nos intervalos de credibilidade
alpha_summary$Color <- ifelse(alpha_summary$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                              ifelse(alpha_summary$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                     ifelse(alpha_summary$X12.5. < 0 & alpha_summary$X87.5 > 0, "gray",  # 75% BCI inclui zero
                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui

# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("d_aves.tiff", width = 6, height = 4, units = "in", res = 300)  

d_aves = ggplot(alpha_summary, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes_alpha) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()   # Para usar as cores como estão na coluna 'Color'

dev.off()

#########################################################################

#PAINEL 

library(patchwork)

# Criando o painel
painel_graficos_o <- (o_aves + o_mammals + o_reptiles) #/ (d_aves + d_mammals + d_reptiles)

# Adicionar um título geral (opcional)
painel_graficos_o + plot_annotation(title = NULL) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

# Salvar o painel de gráficos 
ggsave("painel_graficos_o.tiff", plot = painel_graficos_o, width = 20, height = 8, device = "tiff")

ggsave("painel_graficos_o.svg", plot = painel_graficos_o, width = 20, height = 8, device = "svg")

#######################################################################

#### SPECIES-LEVEL

########### OCCUPANCY

## REPTILES

# Extraindo os dados de beta para todas as espécies
beta_species_samples <- reptiles100m_mod$beta.samples

# Certifique-se de ter o pacote coda carregado
library(coda)

# Calcular as estatísticas (Mean, SD, quantis, Rhat, ESS) para cada espécie
mean_vals <- apply(beta_species_samples, 2, mean)
sd_vals <- apply(beta_species_samples, 2, sd)
quantis <- apply(beta_species_samples, 2, quantile, probs = c(0.025, 0.125, 0.875, 0.975))

# Criar um dataframe com os resultados
species_results <- data.frame(
  Parameter = colnames(beta_species_samples),
  Mean = mean_vals,
  SD = sd_vals,
  `2.5%` = quantis[1, ],
  `12.5%` = quantis[2, ],
  `87.5%` = quantis[3, ],
  `97.5%` = quantis[4, ]
)

# Remover o parâmetro Intercept de todas as espécies
species_results <- species_results[!grepl("\\(Intercept\\)", species_results$Parameter), ]

# Visualizar os resultados
print(species_results)

################################################## SP1

novos_nomes <- c(
  `scale(Fire)-sp1` = "Fire",
  `scale(Forest)-sp1` = "Forest",
  `scale(Open)-sp1` = "Open areas",
  `scale(Wetland)-sp1` = "Wetlands",
  `scale(Elevation)-sp1` = "Elevation",
  `Domestic_Presence-sp1` = "Domestic presence",
  `scale(Distance_To_Water)-sp1` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp1 <- species_results[grepl("-sp1", species_results$Parameter), ]

print(species_sp1)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp1$Color <- ifelse(species_sp1$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp1$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp1$X12.5. < 0 & species_sp1$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_rep_sp1.tiff", width = 6, height = 4, units = "in", res = 300)  

o_rep_sp1 = ggplot(species_sp1, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP2

novos_nomes <- c(
  `scale(Fire)-sp2` = "Fire",
  `scale(Forest)-sp2` = "Forest",
  `scale(Open)-sp2` = "Open areas",
  `scale(Wetland)-sp2` = "Wetlands",
  `scale(Elevation)-sp2` = "Elevation",
  `Domestic_Presence-sp2` = "Domestic presence",
  `scale(Distance_To_Water)-sp2` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp2 <- species_results[grepl("-sp2", species_results$Parameter), ]

print(species_sp2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp2$Color <- ifelse(species_sp2$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp2$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp2$X12.5. < 0 & species_sp2$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_rep_sp2.tiff", width = 6, height = 4, units = "in", res = 300)  

o_rep_sp2 = ggplot(species_sp2, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()

################################################## SP3

novos_nomes <- c(
  `scale(Fire)-sp3` = "Fire",
  `scale(Forest)-sp3` = "Forest",
  `scale(Open)-sp3` = "Open areas",
  `scale(Wetland)-sp3` = "Wetlands",
  `scale(Elevation)-sp3` = "Elevation",
  `Domestic_Presence-sp3` = "Domestic presence",
  `scale(Distance_To_Water)-sp3` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp3 <- species_results[grepl("-sp3", species_results$Parameter), ]

print(species_sp3)

# Classificação de cores com base nos intervalos de credibilidade
species_sp3$Color <- ifelse(species_sp3$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp3$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp3$X12.5. < 0 & species_sp3$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_rep_sp3.tiff", width = 6, height = 4, units = "in", res = 300)  

o_rep_sp3 = ggplot(species_sp3, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()

################################################## SP4

# novos_nomes <- c(
#   `scale(Fire)-sp4` = "Fire",
#   `scale(Forest)-sp4` = "Forest",
#   `scale(Open)-sp4` = "Open areas",
#   `scale(Wetland)-sp4` = "Wetlands",
#   `scale(Elevation)-sp4` = "Elevation",
#   `Domestic_Presence-sp4` = "Domestic presence",
#   `scale(Distance_To_Water)-sp4` = "Distance to water"
# )
# 
# # Filtrar os dados para a espécie sp1
# species_sp4 <- species_results[grepl("-sp4", species_results$Parameter), ]
# 
# print(species_sp4)
# 
# # Classificação de cores com base nos intervalos de credibilidade
# species_sp4$Color <- ifelse(species_sp4$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
#                             ifelse(species_sp4$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
#                                    ifelse(species_sp4$X12.5. < 0 & species_sp4$X87.5. > 0, "gray",  # 75% BCI inclui zero
#                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui
# 
# 
# # Criar o gráfico de pontos com barras de erro no estilo desejado
# 
# tiff("o_rep_sp4.tiff", width = 6, height = 4, units = "in", res = 300)  
# 
# o_rep_sp4 = ggplot(species_sp4, aes(y = Parameter, x = Mean)) +
#   geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
#   geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
#   geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
#   labs(x = "Parameter estimates", y = NULL) +
#   scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
#   theme_classic() +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
#   theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
#         axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
#         axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
#   scale_color_identity()  # Para usar as cores como estão na coluna 'Color'
# 
# dev.off()


##### PAINEL DAS SP SIGNIFICATIVAS

#PAINEL

library(patchwork)

# Criando o painel
painel_graficos <- (o_rep_sp2 + o_rep_sp3) 

# Adicionar um título geral (opcional)
painel_graficos + plot_annotation(title = NULL) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

# Salvar o painel de gráficos 
ggsave("painel_graficos_REP.tiff", plot = painel_graficos, width = 20, height = 8, device = "tiff")

ggsave("painel_graficos_REP.svg", plot = painel_graficos, width = 20, height = 8, device = "svg")


#########################################################################################
###########################################################################################

## AVES

# Extraindo os dados de beta para todas as espécies
beta_species_samples <- aves2km_mod$beta.samples

# Certifique-se de ter o pacote coda carregado
library(coda)

# Calcular as estatísticas (Mean, SD, quantis, Rhat, ESS) para cada espécie
mean_vals <- apply(beta_species_samples, 2, mean)
sd_vals <- apply(beta_species_samples, 2, sd)
quantis <- apply(beta_species_samples, 2, quantile, probs = c(0.025, 0.125, 0.875, 0.975))

# Criar um dataframe com os resultados
species_results <- data.frame(
  Parameter = colnames(beta_species_samples),
  Mean = mean_vals,
  SD = sd_vals,
  `2.5%` = quantis[1, ],
  `12.5%` = quantis[2, ],
  `87.5%` = quantis[3, ],
  `97.5%` = quantis[4, ]
)

# Remover o parâmetro Intercept de todas as espécies
species_results <- species_results[!grepl("\\(Intercept\\)", species_results$Parameter), ]

# Visualizar os resultados
print(species_results)

################################################## SP1

novos_nomes <- c(
  `scale(Fire)-sp1` = "Fire",
  `scale(Forest)-sp1` = "Forest",
  `scale(Open)-sp1` = "Open areas",
  `scale(Wetland)-sp1` = "Wetlands",
  `scale(Elevation)-sp1` = "Elevation",
  `Domestic_Presence-sp1` = "Domestic presence",
  `scale(Distance_To_Water)-sp1` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp1 <- species_results[grepl("-sp1\\b", species_results$Parameter), ]

print(species_sp1)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp1$Color <- ifelse(species_sp1$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp1$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp1$X12.5. < 0 & species_sp1$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_av_sp1.tiff", width = 6, height = 4, units = "in", res = 300)  

o_av_sp1 = ggplot(species_sp1, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP2

novos_nomes <- c(
  `scale(Fire)-sp2` = "Fire",
  `scale(Forest)-sp2` = "Forest",
  `scale(Open)-sp2` = "Open areas",
  `scale(Wetland)-sp2` = "Wetlands",
  `scale(Elevation)-sp2` = "Elevation",
  `Domestic_Presence-sp2` = "Domestic presence",
  `scale(Distance_To_Water)-sp2` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp2 <- species_results[grepl("-sp2\\b", species_results$Parameter), ]

print(species_sp2)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp2$Color <- ifelse(species_sp2$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp2$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp2$X12.5. < 0 & species_sp2$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_av_sp2.tiff", width = 6, height = 4, units = "in", res = 300)  

o_av_sp2 = ggplot(species_sp2, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP3

novos_nomes <- c(
  `scale(Fire)-sp3` = "Fire",
  `scale(Forest)-sp3` = "Forest",
  `scale(Open)-sp3` = "Open areas",
  `scale(Wetland)-sp3` = "Wetlands",
  `scale(Elevation)-sp3` = "Elevation",
  `Domestic_Presence-sp3` = "Domestic presence",
  `scale(Distance_To_Water)-sp3` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp3 <- species_results[grepl("-sp3\\b", species_results$Parameter), ]

print(species_sp3)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp3$Color <- ifelse(species_sp3$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp3$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp3$X12.5. < 0 & species_sp3$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_av_sp3.tiff", width = 6, height = 4, units = "in", res = 300)  

o_av_sp3 = ggplot(species_sp3, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP4

novos_nomes <- c(
  `scale(Fire)-sp4` = "Fire",
  `scale(Forest)-sp4` = "Forest",
  `scale(Open)-sp4` = "Open areas",
  `scale(Wetland)-sp4` = "Wetlands",
  `scale(Elevation)-sp4` = "Elevation",
  `Domestic_Presence-sp4` = "Domestic presence",
  `scale(Distance_To_Water)-sp4` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp4 <- species_results[grepl("-sp4\\b", species_results$Parameter), ]

print(species_sp4)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp4$Color <- ifelse(species_sp4$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp4$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp4$X12.5. < 0 & species_sp4$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_av_sp4.tiff", width = 6, height = 4, units = "in", res = 300)  

o_av_sp4 = ggplot(species_sp4, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()

################################################## SP5

novos_nomes <- c(
  `scale(Fire)-sp5` = "Fire",
  `scale(Forest)-sp5` = "Forest",
  `scale(Open)-sp5` = "Open areas",
  `scale(Wetland)-sp5` = "Wetlands",
  `scale(Elevation)-sp5` = "Elevation",
  `Domestic_Presence-sp5` = "Domestic presence",
  `scale(Distance_To_Water)-sp5` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp5 <- species_results[grepl("-sp5\\b", species_results$Parameter), ]

print(species_sp5)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp5$Color <- ifelse(species_sp5$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp5$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp5$X12.5. < 0 & species_sp5$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_av_sp5.tiff", width = 6, height = 4, units = "in", res = 300)  

o_av_sp5 = ggplot(species_sp5, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP6

novos_nomes <- c(
  `scale(Fire)-sp6` = "Fire",
  `scale(Forest)-sp6` = "Forest",
  `scale(Open)-sp6` = "Open areas",
  `scale(Wetland)-sp6` = "Wetlands",
  `scale(Elevation)-sp6` = "Elevation",
  `Domestic_Presence-sp6` = "Domestic presence",
  `scale(Distance_To_Water)-sp6` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp6 <- species_results[grepl("-sp6\\b", species_results$Parameter), ]

print(species_sp6)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp6$Color <- ifelse(species_sp6$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp6$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp6$X12.5. < 0 & species_sp6$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_av_sp6.tiff", width = 6, height = 4, units = "in", res = 300)  

o_av_sp6 = ggplot(species_sp6, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP7

novos_nomes <- c(
  `scale(Fire)-sp7` = "Fire",
  `scale(Forest)-sp7` = "Forest",
  `scale(Open)-sp7` = "Open areas",
  `scale(Wetland)-sp7` = "Wetlands",
  `scale(Elevation)-sp7` = "Elevation",
  `Domestic_Presence-sp7` = "Domestic presence",
  `scale(Distance_To_Water)-sp7` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp7 <- species_results[grepl("-sp7\\b", species_results$Parameter), ]

print(species_sp7)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp7$Color <- ifelse(species_sp7$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp7$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp7$X12.5. < 0 & species_sp7$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_av_sp7.tiff", width = 6, height = 4, units = "in", res = 300)  

o_av_sp7 = ggplot(species_sp7, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()

################################################## SP8

novos_nomes <- c(
  `scale(Fire)-sp8` = "Fire",
  `scale(Forest)-sp8` = "Forest",
  `scale(Open)-sp8` = "Open areas",
  `scale(Wetland)-sp8` = "Wetlands",
  `scale(Elevation)-sp8` = "Elevation",
  `Domestic_Presence-sp8` = "Domestic presence",
  `scale(Distance_To_Water)-sp8` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp8 <- species_results[grepl("-sp8\\b", species_results$Parameter), ]

print(species_sp8)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp8$Color <- ifelse(species_sp8$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp8$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp8$X12.5. < 0 & species_sp8$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_av_sp8.tiff", width = 6, height = 4, units = "in", res = 300)  

o_av_sp8 = ggplot(species_sp8, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()

################################################## SP9

novos_nomes <- c(
  `scale(Fire)-sp9` = "Fire",
  `scale(Forest)-sp9` = "Forest",
  `scale(Open)-sp9` = "Open areas",
  `scale(Wetland)-sp9` = "Wetlands",
  `scale(Elevation)-sp9` = "Elevation",
  `Domestic_Presence-sp9` = "Domestic presence",
  `scale(Distance_To_Water)-sp9` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp9 <- species_results[grepl("-sp9\\b", species_results$Parameter), ]

print(species_sp9)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp9$Color <- ifelse(species_sp9$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp9$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp9$X12.5. < 0 & species_sp9$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_av_sp9.tiff", width = 6, height = 4, units = "in", res = 300)  

o_av_sp9 = ggplot(species_sp9, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP10

novos_nomes <- c(
  `scale(Fire)-sp10` = "Fire",
  `scale(Forest)-sp10` = "Forest",
  `scale(Open)-sp10` = "Open areas",
  `scale(Wetland)-sp10` = "Wetlands",
  `scale(Elevation)-sp10` = "Elevation",
  `Domestic_Presence-sp10` = "Domestic presence",
  `scale(Distance_To_Water)-sp10` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp10 <- species_results[grepl("-sp10\\b", species_results$Parameter), ]

print(species_sp10)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp10$Color <- ifelse(species_sp10$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp10$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp10$X12.5. < 0 & species_sp10$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_av_sp10.tiff", width = 6, height = 4, units = "in", res = 300)  

o_av_sp10 = ggplot(species_sp10, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()

################################################## SP11

# novos_nomes <- c(
#   `scale(Fire)-sp11` = "Fire",
#   `scale(Forest)-sp11` = "Forest",
#   `scale(Open)-sp11` = "Open areas",
#   `scale(Wetland)-sp11` = "Wetlands",
#   `scale(Elevation)-sp11` = "Elevation",
#   `Domestic_Presence-sp11` = "Domestic presence",
#   `scale(Distance_To_Water)-sp11` = "Distance to water"
# )
# 
# # Filtrar os dados para a espécie sp1
# species_sp11 <- species_results[grepl("-sp11\\b", species_results$Parameter), ]
# 
# print(species_sp11)
# 
# library(ggplot2)
# 
# # Classificação de cores com base nos intervalos de credibilidade
# species_sp11$Color <- ifelse(species_sp11$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
#                              ifelse(species_sp11$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
#                                     ifelse(species_sp11$X12.5. < 0 & species_sp11$X87.5. > 0, "gray",  # 75% BCI inclui zero
#                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui
# 
# 
# # Criar o gráfico de pontos com barras de erro no estilo desejado
# 
# tiff("o_av_sp11.tiff", width = 6, height = 4, units = "in", res = 300)  
# 
# o_av_sp11 = ggplot(species_sp11, aes(y = Parameter, x = Mean)) +
#   geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
#   geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
#   geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
#   labs(x = "Parameter estimates", y = NULL) +
#   scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
#   theme_classic() +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
#   theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
#         axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
#         axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
#   scale_color_identity()  # Para usar as cores como estão na coluna 'Color'
# 
# dev.off()
# 
# 
# ################################################## SP12
# 
# novos_nomes <- c(
#   `scale(Fire)-sp12` = "Fire",
#   `scale(Forest)-sp12` = "Forest",
#   `scale(Open)-sp12` = "Open areas",
#   `scale(Wetland)-sp12` = "Wetlands",
#   `scale(Elevation)-sp12` = "Elevation",
#   `Domestic_Presence-sp12` = "Domestic presence",
#   `scale(Distance_To_Water)-sp12` = "Distance to water"
# )
# 
# # Filtrar os dados para a espécie sp1
# species_sp12 <- species_results[grepl("-sp12\\b", species_results$Parameter), ]
# 
# print(species_sp12)
# 
# library(ggplot2)
# 
# # Classificação de cores com base nos intervalos de credibilidade
# species_sp12$Color <- ifelse(species_sp12$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
#                              ifelse(species_sp12$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
#                                     ifelse(species_sp12$X12.5. < 0 & species_sp12$X87.5. > 0, "gray",  # 75% BCI inclui zero
#                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui
# 
# 
# # Criar o gráfico de pontos com barras de erro no estilo desejado
# 
# tiff("o_av_sp12.tiff", width = 6, height = 4, units = "in", res = 300)  
# 
# o_av_sp12 = ggplot(species_sp12, aes(y = Parameter, x = Mean)) +
#   geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
#   geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
#   geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
#   labs(x = "Parameter estimates", y = NULL) +
#   scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
#   theme_classic() +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
#   theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
#         axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
#         axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
#   scale_color_identity()  # Para usar as cores como estão na coluna 'Color'
# 
# dev.off()
# 
# 
# ################################################## SP13
# 
# novos_nomes <- c(
#   `scale(Fire)-sp13` = "Fire",
#   `scale(Forest)-sp13` = "Forest",
#   `scale(Open)-sp13` = "Open areas",
#   `scale(Wetland)-sp13` = "Wetlands",
#   `scale(Elevation)-sp13` = "Elevation",
#   `Domestic_Presence-sp13` = "Domestic presence",
#   `scale(Distance_To_Water)-sp13` = "Distance to water"
# )
# 
# # Filtrar os dados para a espécie sp1
# species_sp13 <- species_results[grepl("-sp13\\b", species_results$Parameter), ]
# 
# print(species_sp13)
# 
# library(ggplot2)
# 
# # Classificação de cores com base nos intervalos de credibilidade
# species_sp13$Color <- ifelse(species_sp13$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
#                              ifelse(species_sp13$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
#                                     ifelse(species_sp13$X12.5. < 0 & species_sp13$X87.5. > 0, "gray",  # 75% BCI inclui zero
#                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui
# 
# 
# # Criar o gráfico de pontos com barras de erro no estilo desejado
# 
# tiff("o_av_sp13.tiff", width = 6, height = 4, units = "in", res = 300)  
# 
# o_av_sp13 = ggplot(species_sp13, aes(y = Parameter, x = Mean)) +
#   geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
#   geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
#   geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
#   labs(x = "Parameter estimates", y = NULL) +
#   scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
#   theme_classic() +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
#   theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
#         axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
#         axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
#   scale_color_identity()  # Para usar as cores como estão na coluna 'Color'
# 
# dev.off()
# 
# 
# ################################################## SP14
# 
# novos_nomes <- c(
#   `scale(Fire)-sp14` = "Fire",
#   `scale(Forest)-sp14` = "Forest",
#   `scale(Open)-sp14` = "Open areas",
#   `scale(Wetland)-sp14` = "Wetlands",
#   `scale(Elevation)-sp14` = "Elevation",
#   `Domestic_Presence-sp14` = "Domestic presence",
#   `scale(Distance_To_Water)-sp14` = "Distance to water"
# )
# 
# # Filtrar os dados para a espécie sp1
# species_sp14 <- species_results[grepl("-sp14\\b", species_results$Parameter), ]
# 
# print(species_sp14)
# 
# library(ggplot2)
# 
# # Classificação de cores com base nos intervalos de credibilidade
# species_sp14$Color <- ifelse(species_sp14$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
#                              ifelse(species_sp14$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
#                                     ifelse(species_sp14$X12.5. < 0 & species_sp14$X87.5. > 0, "gray",  # 75% BCI inclui zero
#                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui
# 
# 
# # Criar o gráfico de pontos com barras de erro no estilo desejado
# 
# tiff("o_av_sp14.tiff", width = 6, height = 4, units = "in", res = 300)  
# 
# o_av_sp14 = ggplot(species_sp14, aes(y = Parameter, x = Mean)) +
#   geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
#   geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
#   geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
#   labs(x = "Parameter estimates", y = NULL) +
#   scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
#   theme_classic() +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
#   theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
#         axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
#         axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
#   scale_color_identity()  # Para usar as cores como estão na coluna 'Color'
# 
# dev.off()
# 
# 
# ################################################## SP15
# 
# novos_nomes <- c(
#   `scale(Fire)-sp15` = "Fire",
#   `scale(Forest)-sp15` = "Forest",
#   `scale(Open)-sp15` = "Open areas",
#   `scale(Wetland)-sp15` = "Wetlands",
#   `scale(Elevation)-sp15` = "Elevation",
#   `Domestic_Presence-sp15` = "Domestic presence",
#   `scale(Distance_To_Water)-sp15` = "Distance to water"
# )
# 
# # Filtrar os dados para a espécie sp1
# species_sp15 <- species_results[grepl("-sp15\\b", species_results$Parameter), ]
# 
# print(species_sp15)
# 
# library(ggplot2)
# 
# # Classificação de cores com base nos intervalos de credibilidade
# species_sp15$Color <- ifelse(species_sp15$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
#                              ifelse(species_sp15$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
#                                     ifelse(species_sp15$X12.5. < 0 & species_sp15$X87.5. > 0, "gray",  # 75% BCI inclui zero
#                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui
# 
# 
# # Criar o gráfico de pontos com barras de erro no estilo desejado
# 
# tiff("o_av_sp15.tiff", width = 6, height = 4, units = "in", res = 300)  
# 
# o_av_sp15 = ggplot(species_sp15, aes(y = Parameter, x = Mean)) +
#   geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
#   geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
#   geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
#   labs(x = "Parameter estimates", y = NULL) +
#   scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
#   theme_classic() +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
#   theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
#         axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
#         axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
#   scale_color_identity()  # Para usar as cores como estão na coluna 'Color'
# 
# dev.off()
# 
# 
# ################################################## SP16
# 
# novos_nomes <- c(
#   `scale(Fire)-sp16` = "Fire",
#   `scale(Forest)-sp16` = "Forest",
#   `scale(Open)-sp16` = "Open areas",
#   `scale(Wetland)-sp16` = "Wetlands",
#   `scale(Elevation)-sp16` = "Elevation",
#   `Domestic_Presence-sp16` = "Domestic presence",
#   `scale(Distance_To_Water)-sp16` = "Distance to water"
# )
# 
# # Filtrar os dados para a espécie sp1
# species_sp16 <- species_results[grepl("-sp16\\b", species_results$Parameter), ]
# 
# print(species_sp16)
# 
# library(ggplot2)
# 
# # Classificação de cores com base nos intervalos de credibilidade
# species_sp16$Color <- ifelse(species_sp16$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
#                              ifelse(species_sp16$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
#                                     ifelse(species_sp16$X12.5. < 0 & species_sp16$X87.5. > 0, "gray",  # 75% BCI inclui zero
#                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui
# 
# 
# # Criar o gráfico de pontos com barras de erro no estilo desejado
# 
# tiff("o_av_sp16.tiff", width = 6, height = 4, units = "in", res = 300)  
# 
# o_av_sp16 = ggplot(species_sp16, aes(y = Parameter, x = Mean)) +
#   geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
#   geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
#   geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
#   labs(x = "Parameter estimates", y = NULL) +
#   scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
#   theme_classic() +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
#   theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
#         axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
#         axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
#   scale_color_identity()  # Para usar as cores como estão na coluna 'Color'
# 
# dev.off()

####################################################
#Plot significative birds 

library(patchwork)

painel_graficos_AV <- (o_av_sp5 + o_av_sp10) 

# Adicionar um título geral (opcional)
painel_graficos_AV + plot_annotation(title = NULL) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

# Salvar o painel de gráficos 
ggsave("painel_graficos_AV.tiff", plot = painel_graficos_AV, width = 20, height = 8, device = "tiff")

ggsave("ppainel_graficos_AV.svg", plot = painel_graficos_AV, width = 20, height = 8, device = "svg")

##### PAINEL DAS SP SIGNIFICATIVAS AVES + REPTEIS

#PAINEL

library(patchwork)

# Criando o painel
painel_av_rep_sig <- (o_av_sp5 + o_av_sp10) / (o_rep_sp2 + o_rep_sp3)

# Adicionar um título geral (opcional)
painel_av_rep_sig + plot_annotation(title = NULL) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

# Salvar o painel de gráficos 
ggsave("painel_av_rep_sig.tiff", plot = painel_av_rep_sig, width = 10, height = 8, device = "tiff")

ggsave("painel_av_rep_sig.svg", plot = painel_av_rep_sig, width = 10, height = 8, device = "svg")


########################## Painel repteis + aves não significativos

#PAINEL

library(patchwork)

# Criando o painel
painel_rep_ave_ns <- (o_av_sp1 + o_av_sp2 + o_av_sp3) / (o_av_sp4 + o_av_sp6 + o_av_sp7) / (o_av_sp8 + o_av_sp9 + o_rep_sp1)

# Adicionar um título geral (opcional)
painel_rep_ave_ns + plot_annotation(title = NULL) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

# Salvar o painel de gráficos 
ggsave("painel_rep_ave_ns.tiff", plot = painel_rep_ave_ns, width = 14, height = 8, device = "tiff")

ggsave("painel_rep_ave_ns.svg", plot = painel_rep_ave_ns, width = 14, height = 8, device = "svg")


#########################################################################################
###########################################################################################

## MAMMALS

# Extraindo os dados de beta para todas as espécies
beta_species_samples <- mammals1km_mod$beta.samples

# Certifique-se de ter o pacote coda carregado
library(coda)

# Calcular as estatísticas (Mean, SD, quantis, Rhat, ESS) para cada espécie
mean_vals <- apply(beta_species_samples, 2, mean)
sd_vals <- apply(beta_species_samples, 2, sd)
quantis <- apply(beta_species_samples, 2, quantile, probs = c(0.025, 0.125, 0.875, 0.975))

# Criar um dataframe com os resultados
species_results <- data.frame(
  Parameter = colnames(beta_species_samples),
  Mean = mean_vals,
  SD = sd_vals,
  `2.5%` = quantis[1, ],
  `12.5%` = quantis[2, ],
  `87.5%` = quantis[3, ],
  `97.5%` = quantis[4, ]
)

# Remover o parâmetro Intercept de todas as espécies
species_results <- species_results[!grepl("\\(Intercept\\)", species_results$Parameter), ]

# Visualizar os resultados
print(species_results)

################################################## SP1

novos_nomes <- c(
  `scale(Fire)-sp1` = "Fire",
  `scale(Forest)-sp1` = "Forest",
  `scale(Open)-sp1` = "Open areas",
  `scale(Wetland)-sp1` = "Wetlands",
  `scale(Elevation)-sp1` = "Elevation",
  `Domestic_Presence-sp1` = "Domestic presence",
  `scale(Distance_To_Water)-sp1` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp1 <- species_results[grepl("-sp1\\b", species_results$Parameter), ]

print(species_sp1)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp1$Color <- ifelse(species_sp1$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp1$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp1$X12.5. < 0 & species_sp1$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp1.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp1 = ggplot(species_sp1, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP2

novos_nomes <- c(
  `scale(Fire)-sp2` = "Fire",
  `scale(Forest)-sp2` = "Forest",
  `scale(Open)-sp2` = "Open areas",
  `scale(Wetland)-sp2` = "Wetlands",
  `scale(Elevation)-sp2` = "Elevation",
  `Domestic_Presence-sp2` = "Domestic presence",
  `scale(Distance_To_Water)-sp2` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp2 <- species_results[grepl("-sp2\\b", species_results$Parameter), ]

print(species_sp2)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp2$Color <- ifelse(species_sp2$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp2$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp2$X12.5. < 0 & species_sp2$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp2.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp2 = ggplot(species_sp2, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP3

novos_nomes <- c(
  `scale(Fire)-sp3` = "Fire",
  `scale(Forest)-sp3` = "Forest",
  `scale(Open)-sp3` = "Open areas",
  `scale(Wetland)-sp3` = "Wetlands",
  `scale(Elevation)-sp3` = "Elevation",
  `Domestic_Presence-sp3` = "Domestic presence",
  `scale(Distance_To_Water)-sp3` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp3 <- species_results[grepl("-sp3\\b", species_results$Parameter), ]

print(species_sp3)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp3$Color <- ifelse(species_sp3$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp3$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp3$X12.5. < 0 & species_sp3$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp3.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp3 = ggplot(species_sp3, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP4

novos_nomes <- c(
  `scale(Fire)-sp4` = "Fire",
  `scale(Forest)-sp4` = "Forest",
  `scale(Open)-sp4` = "Open areas",
  `scale(Wetland)-sp4` = "Wetlands",
  `scale(Elevation)-sp4` = "Elevation",
  `Domestic_Presence-sp4` = "Domestic presence",
  `scale(Distance_To_Water)-sp4` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp4 <- species_results[grepl("-sp4\\b", species_results$Parameter), ]

print(species_sp4)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp4$Color <- ifelse(species_sp4$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp4$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp4$X12.5. < 0 & species_sp4$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp4.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp4 = ggplot(species_sp4, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP5

novos_nomes <- c(
  `scale(Fire)-sp5` = "Fire",
  `scale(Forest)-sp5` = "Forest",
  `scale(Open)-sp5` = "Open areas",
  `scale(Wetland)-sp5` = "Wetlands",
  `scale(Elevation)-sp5` = "Elevation",
  `Domestic_Presence-sp5` = "Domestic presence",
  `scale(Distance_To_Water)-sp5` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp5 <- species_results[grepl("-sp5\\b", species_results$Parameter), ]

print(species_sp5)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp5$Color <- ifelse(species_sp5$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp5$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp5$X12.5. < 0 & species_sp5$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp5.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp5 = ggplot(species_sp5, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP6

novos_nomes <- c(
  `scale(Fire)-sp6` = "Fire",
  `scale(Forest)-sp6` = "Forest",
  `scale(Open)-sp6` = "Open areas",
  `scale(Wetland)-sp6` = "Wetlands",
  `scale(Elevation)-sp6` = "Elevation",
  `Domestic_Presence-sp6` = "Domestic presence",
  `scale(Distance_To_Water)-sp6` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp6 <- species_results[grepl("-sp6\\b", species_results$Parameter), ]

print(species_sp6)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp6$Color <- ifelse(species_sp6$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp6$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp6$X12.5. < 0 & species_sp6$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp6.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp6 = ggplot(species_sp6, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP7

novos_nomes <- c(
  `scale(Fire)-sp7` = "Fire",
  `scale(Forest)-sp7` = "Forest",
  `scale(Open)-sp7` = "Open areas",
  `scale(Wetland)-sp7` = "Wetlands",
  `scale(Elevation)-sp7` = "Elevation",
  `Domestic_Presence-sp7` = "Domestic presence",
  `scale(Distance_To_Water)-sp7` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp7 <- species_results[grepl("-sp7\\b", species_results$Parameter), ]

print(species_sp7)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp7$Color <- ifelse(species_sp7$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp7$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp7$X12.5. < 0 & species_sp7$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp7.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp7 = ggplot(species_sp7, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP8

novos_nomes <- c(
  `scale(Fire)-sp8` = "Fire",
  `scale(Forest)-sp8` = "Forest",
  `scale(Open)-sp8` = "Open areas",
  `scale(Wetland)-sp8` = "Wetlands",
  `scale(Elevation)-sp8` = "Elevation",
  `Domestic_Presence-sp8` = "Domestic presence",
  `scale(Distance_To_Water)-sp8` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp8 <- species_results[grepl("-sp8\\b", species_results$Parameter), ]

print(species_sp8)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp8$Color <- ifelse(species_sp8$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp8$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp8$X12.5. < 0 & species_sp8$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp8.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp8 = ggplot(species_sp8, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP9

novos_nomes <- c(
  `scale(Fire)-sp9` = "Fire",
  `scale(Forest)-sp9` = "Forest",
  `scale(Open)-sp9` = "Open areas",
  `scale(Wetland)-sp9` = "Wetlands",
  `scale(Elevation)-sp9` = "Elevation",
  `Domestic_Presence-sp9` = "Domestic presence",
  `scale(Distance_To_Water)-sp9` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp9 <- species_results[grepl("-sp9\\b", species_results$Parameter), ]

print(species_sp9)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp9$Color <- ifelse(species_sp9$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                            ifelse(species_sp9$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                   ifelse(species_sp9$X12.5. < 0 & species_sp9$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                          "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp9.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp9 = ggplot(species_sp9, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP10

novos_nomes <- c(
  `scale(Fire)-sp10` = "Fire",
  `scale(Forest)-sp10` = "Forest",
  `scale(Open)-sp10` = "Open areas",
  `scale(Wetland)-sp10` = "Wetlands",
  `scale(Elevation)-sp10` = "Elevation",
  `Domestic_Presence-sp10` = "Domestic presence",
  `scale(Distance_To_Water)-sp10` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp10 <- species_results[grepl("-sp10\\b", species_results$Parameter), ]

print(species_sp10)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp10$Color <- ifelse(species_sp10$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp10$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp10$X12.5. < 0 & species_sp10$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp10.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp10 = ggplot(species_sp10, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP11

novos_nomes <- c(
  `scale(Fire)-sp11` = "Fire",
  `scale(Forest)-sp11` = "Forest",
  `scale(Open)-sp11` = "Open areas",
  `scale(Wetland)-sp11` = "Wetlands",
  `scale(Elevation)-sp11` = "Elevation",
  `Domestic_Presence-sp11` = "Domestic presence",
  `scale(Distance_To_Water)-sp11` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp11 <- species_results[grepl("-sp11\\b", species_results$Parameter), ]

print(species_sp11)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp11$Color <- ifelse(species_sp11$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp11$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp11$X12.5. < 0 & species_sp11$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp11.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp11 = ggplot(species_sp11, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP12

novos_nomes <- c(
  `scale(Fire)-sp12` = "Fire",
  `scale(Forest)-sp12` = "Forest",
  `scale(Open)-sp12` = "Open areas",
  `scale(Wetland)-sp12` = "Wetlands",
  `scale(Elevation)-sp12` = "Elevation",
  `Domestic_Presence-sp12` = "Domestic presence",
  `scale(Distance_To_Water)-sp12` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp12 <- species_results[grepl("-sp12\\b", species_results$Parameter), ]

print(species_sp12)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp12$Color <- ifelse(species_sp12$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp12$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp12$X12.5. < 0 & species_sp12$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp12.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp12 = ggplot(species_sp12, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()

################################################## SP13

novos_nomes <- c(
  `scale(Fire)-sp13` = "Fire",
  `scale(Forest)-sp13` = "Forest",
  `scale(Open)-sp13` = "Open areas",
  `scale(Wetland)-sp13` = "Wetlands",
  `scale(Elevation)-sp13` = "Elevation",
  `Domestic_Presence-sp13` = "Domestic presence",
  `scale(Distance_To_Water)-sp13` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp13 <- species_results[grepl("-sp13\\b", species_results$Parameter), ]

print(species_sp13)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp13$Color <- ifelse(species_sp13$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp13$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp13$X12.5. < 0 & species_sp13$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp13.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp13 = ggplot(species_sp13, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP14

novos_nomes <- c(
  `scale(Fire)-sp14` = "Fire",
  `scale(Forest)-sp14` = "Forest",
  `scale(Open)-sp14` = "Open areas",
  `scale(Wetland)-sp14` = "Wetlands",
  `scale(Elevation)-sp14` = "Elevation",
  `Domestic_Presence-sp14` = "Domestic presence",
  `scale(Distance_To_Water)-sp14` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp14 <- species_results[grepl("-sp14\\b", species_results$Parameter), ]

print(species_sp14)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp14$Color <- ifelse(species_sp14$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp14$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp14$X12.5. < 0 & species_sp14$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp14.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp14 = ggplot(species_sp14, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP15

novos_nomes <- c(
  `scale(Fire)-sp15` = "Fire",
  `scale(Forest)-sp15` = "Forest",
  `scale(Open)-sp15` = "Open areas",
  `scale(Wetland)-sp15` = "Wetlands",
  `scale(Elevation)-sp15` = "Elevation",
  `Domestic_Presence-sp15` = "Domestic presence",
  `scale(Distance_To_Water)-sp15` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp15 <- species_results[grepl("-sp15\\b", species_results$Parameter), ]

print(species_sp15)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp15$Color <- ifelse(species_sp15$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp15$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp15$X12.5. < 0 & species_sp15$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp15.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp15 = ggplot(species_sp15, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP16

novos_nomes <- c(
  `scale(Fire)-sp16` = "Fire",
  `scale(Forest)-sp16` = "Forest",
  `scale(Open)-sp16` = "Open areas",
  `scale(Wetland)-sp16` = "Wetlands",
  `scale(Elevation)-sp16` = "Elevation",
  `Domestic_Presence-sp16` = "Domestic presence",
  `scale(Distance_To_Water)-sp16` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp16 <- species_results[grepl("-sp16\\b", species_results$Parameter), ]

print(species_sp16)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp16$Color <- ifelse(species_sp16$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp16$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp16$X12.5. < 0 & species_sp16$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp16.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp16 = ggplot(species_sp16, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP17

novos_nomes <- c(
  `scale(Fire)-sp17` = "Fire",
  `scale(Forest)-sp17` = "Forest",
  `scale(Open)-sp17` = "Open areas",
  `scale(Wetland)-sp17` = "Wetlands",
  `scale(Elevation)-sp17` = "Elevation",
  `Domestic_Presence-sp17` = "Domestic presence",
  `scale(Distance_To_Water)-sp17` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp17 <- species_results[grepl("-sp17\\b", species_results$Parameter), ]

print(species_sp17)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp17$Color <- ifelse(species_sp17$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp17$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp17$X12.5. < 0 & species_sp17$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp17.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp17 = ggplot(species_sp17, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP18

novos_nomes <- c(
  `scale(Fire)-sp18` = "Fire",
  `scale(Forest)-sp18` = "Forest",
  `scale(Open)-sp18` = "Open areas",
  `scale(Wetland)-sp18` = "Wetlands",
  `scale(Elevation)-sp18` = "Elevation",
  `Domestic_Presence-sp18` = "Domestic presence",
  `scale(Distance_To_Water)-sp18` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp18 <- species_results[grepl("-sp18\\b", species_results$Parameter), ]

print(species_sp18)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp18$Color <- ifelse(species_sp18$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp18$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp18$X12.5. < 0 & species_sp18$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp18.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp18 = ggplot(species_sp18, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP19

novos_nomes <- c(
  `scale(Fire)-sp19` = "Fire",
  `scale(Forest)-sp19` = "Forest",
  `scale(Open)-sp19` = "Open areas",
  `scale(Wetland)-sp19` = "Wetlands",
  `scale(Elevation)-sp19` = "Elevation",
  `Domestic_Presence-sp19` = "Domestic presence",
  `scale(Distance_To_Water)-sp19` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp19 <- species_results[grepl("-sp19\\b", species_results$Parameter), ]

print(species_sp19)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp19$Color <- ifelse(species_sp19$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp19$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp19$X12.5. < 0 & species_sp19$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp19.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp19 = ggplot(species_sp19, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP20

novos_nomes <- c(
  `scale(Fire)-sp20` = "Fire",
  `scale(Forest)-sp20` = "Forest",
  `scale(Open)-sp20` = "Open areas",
  `scale(Wetland)-sp20` = "Wetlands",
  `scale(Elevation)-sp20` = "Elevation",
  `Domestic_Presence-sp20` = "Domestic presence",
  `scale(Distance_To_Water)-sp20` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp20 <- species_results[grepl("-sp20\\b", species_results$Parameter), ]

print(species_sp20)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp20$Color <- ifelse(species_sp20$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp20$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp20$X12.5. < 0 & species_sp20$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp20.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp20 = ggplot(species_sp20, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP21

novos_nomes <- c(
  `scale(Fire)-sp21` = "Fire",
  `scale(Forest)-sp21` = "Forest",
  `scale(Open)-sp21` = "Open areas",
  `scale(Wetland)-sp21` = "Wetlands",
  `scale(Elevation)-sp21` = "Elevation",
  `Domestic_Presence-sp21` = "Domestic presence",
  `scale(Distance_To_Water)-sp21` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp21 <- species_results[grepl("-sp21\\b", species_results$Parameter), ]

print(species_sp21)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp21$Color <- ifelse(species_sp21$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp21$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp21$X12.5. < 0 & species_sp21$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp21.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp21 = ggplot(species_sp21, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP22

novos_nomes <- c(
  `scale(Fire)-sp22` = "Fire",
  `scale(Forest)-sp22` = "Forest",
  `scale(Open)-sp22` = "Open areas",
  `scale(Wetland)-sp22` = "Wetlands",
  `scale(Elevation)-sp22` = "Elevation",
  `Domestic_Presence-sp22` = "Domestic presence",
  `scale(Distance_To_Water)-sp22` = "Distance to water"
)

# Filtrar os dados para a espécie sp1
species_sp22 <- species_results[grepl("-sp22\\b", species_results$Parameter), ]

print(species_sp22)

library(ggplot2)

# Classificação de cores com base nos intervalos de credibilidade
species_sp22$Color <- ifelse(species_sp22$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
                             ifelse(species_sp22$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
                                    ifelse(species_sp22$X12.5. < 0 & species_sp22$X87.5. > 0, "gray",  # 75% BCI inclui zero
                                           "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui


# Criar o gráfico de pontos com barras de erro no estilo desejado

tiff("o_mam_sp22.tiff", width = 6, height = 4, units = "in", res = 300)  

o_mam_sp22 = ggplot(species_sp22, aes(y = Parameter, x = Mean)) +
  geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
  geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
  geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
  labs(x = "Parameter estimates", y = NULL) +
  scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
  theme_classic() +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
  theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
        axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
        axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
  scale_color_identity()  # Para usar as cores como estão na coluna 'Color'

dev.off()


################################################## SP23

# novos_nomes <- c(
#   `scale(Fire)-sp23` = "Fire",
#   `scale(Forest)-sp23` = "Forest",
#   `scale(Open)-sp23` = "Open areas",
#   `scale(Wetland)-sp23` = "Wetlands",
#   `scale(Elevation)-sp23` = "Elevation",
#   `Domestic_Presence-sp23` = "Domestic presence",
#   `scale(Distance_To_Water)-sp23` = "Distance to water"
# )
# 
# # Filtrar os dados para a espécie sp1
# species_sp23 <- species_results[grepl("-sp23\\b", species_results$Parameter), ]
# 
# print(species_sp23)
# 
# library(ggplot2)
# 
# # Classificação de cores com base nos intervalos de credibilidade
# species_sp23$Color <- ifelse(species_sp23$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
#                              ifelse(species_sp23$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
#                                     ifelse(species_sp23$X12.5. < 0 & species_sp23$X87.5. > 0, "gray",  # 75% BCI inclui zero
#                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui
# 
# 
# # Criar o gráfico de pontos com barras de erro no estilo desejado
# 
# tiff("o_mam_sp23.tiff", width = 6, height = 4, units = "in", res = 300)  
# 
# o_mam_sp23 = ggplot(species_sp23, aes(y = Parameter, x = Mean)) +
#   geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
#   geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
#   geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
#   labs(x = "Parameter estimates", y = NULL) +
#   scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
#   theme_classic() +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
#   theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
#         axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
#         axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
#   scale_color_identity()  # Para usar as cores como estão na coluna 'Color'
# 
# dev.off()
# 
# 
# ################################################## SP24
# 
# novos_nomes <- c(
#   `scale(Fire)-sp24` = "Fire",
#   `scale(Forest)-sp24` = "Forest",
#   `scale(Open)-sp24` = "Open areas",
#   `scale(Wetland)-sp24` = "Wetlands",
#   `scale(Elevation)-sp24` = "Elevation",
#   `Domestic_Presence-sp24` = "Domestic presence",
#   `scale(Distance_To_Water)-sp24` = "Distance to water"
# )
# 
# # Filtrar os dados para a espécie sp1
# species_sp24 <- species_results[grepl("-sp24\\b", species_results$Parameter), ]
# 
# print(species_sp24)
# 
# library(ggplot2)
# 
# # Classificação de cores com base nos intervalos de credibilidade
# species_sp24$Color <- ifelse(species_sp24$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
#                              ifelse(species_sp24$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
#                                     ifelse(species_sp24$X12.5. < 0 & species_sp24$X87.5. > 0, "gray",  # 75% BCI inclui zero
#                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui
# 
# 
# # Criar o gráfico de pontos com barras de erro no estilo desejado
# 
# tiff("o_mam_sp24.tiff", width = 6, height = 4, units = "in", res = 300)  
# 
# o_mam_sp24 = ggplot(species_sp24, aes(y = Parameter, x = Mean)) +
#   geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
#   geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
#   geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
#   labs(x = "Parameter estimates", y = NULL) +
#   scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
#   theme_classic() +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
#   theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
#         axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
#         axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
#   scale_color_identity()  # Para usar as cores como estão na coluna 'Color'
# 
# dev.off()
# 
# 
# ################################################## SP25
# 
# novos_nomes <- c(
#   `scale(Fire)-sp25` = "Fire",
#   `scale(Forest)-sp25` = "Forest",
#   `scale(Open)-sp25` = "Open areas",
#   `scale(Wetland)-sp25` = "Wetlands",
#   `scale(Elevation)-sp25` = "Elevation",
#   `Domestic_Presence-sp25` = "Domestic presence",
#   `scale(Distance_To_Water)-sp25` = "Distance to water"
# )
# 
# # Filtrar os dados para a espécie sp1
# species_sp25 <- species_results[grepl("-sp25\\b", species_results$Parameter), ]
# 
# print(species_sp25)
# 
# library(ggplot2)
# 
# # Classificação de cores com base nos intervalos de credibilidade
# species_sp25$Color <- ifelse(species_sp25$X2.5. > 0, "blue",   # Intervalo de 95% todo à direita de zero
#                              ifelse(species_sp25$X97.5. < 0, "red",   # Intervalo de 95% todo à esquerda de zero
#                                     ifelse(species_sp25$X12.5. < 0 & species_sp25$X87.5. > 0, "gray",  # 75% BCI inclui zero
#                                            "orange")))                          # 75% BCI não inclui zero, mas 95% BCI inclui
# 
# 
# # Criar o gráfico de pontos com barras de erro no estilo desejado
# 
# tiff("o_mam_sp25.tiff", width = 6, height = 4, units = "in", res = 300)  
# 
# o_mam_sp25 = ggplot(species_sp25, aes(y = Parameter, x = Mean)) +
#   geom_errorbarh(aes(xmin = `X2.5.`, xmax = `X97.5.`, color = Color), height = 0, size = 0.5) +  # Barras de erro coloridas para 95%
#   geom_segment(aes(x = `X12.5.`, xend = `X87.5.`, y = Parameter, yend = Parameter, color = Color), size = 2) +  # Barras de erro grossas para 75%
#   geom_point(size = 3, color = "black") +  # Adiciona os pontos das médias
#   labs(x = "Parameter estimates", y = NULL) +
#   scale_y_discrete(labels = novos_nomes) +  # Aplica os novos nomes às variáveis
#   theme_classic() +
#   geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +  # Linha de referência em x = 0
#   theme(axis.text.y = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo y
#         axis.text.x = element_text(size = 12, color = "black"),  # Tamanho do texto no eixo x
#         axis.title.x = element_text(size = 12)) +  # Ajusta o tamanho do título do eixo x
#   scale_color_identity()  # Para usar as cores como estão na coluna 'Color'
# 
# dev.off()


######### Painel especies significativas mammals - forest

library(patchwork)

# Criando o painel
painel_mam_for <- (o_mam_sp8 + o_mam_sp9 + o_mam_sp14) / (o_mam_sp10 + o_mam_sp21)

# Adicionar um título geral (opcional)
painel_mam_for + plot_annotation(title = NULL) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

# Salvar o painel de gráficos 
ggsave("painel_mam_for.tiff", plot = painel_mam_for, width = 15, height = 8, device = "tiff")

ggsave("painel_mam_for.svg", plot = painel_mam_for, width = 15, height = 8, device = "svg")


######### Painel especies significativas mammals - elevation

library(patchwork)

# Criando o painel
painel_mam_el <- (o_mam_sp1 + o_mam_sp2 + o_mam_sp3) / (o_mam_sp4 + o_mam_sp5 + o_mam_sp6) / (o_mam_sp7 + o_mam_sp11 + o_mam_sp12) / (o_mam_sp13 + o_mam_sp15 + o_mam_sp16) / (o_mam_sp17 + o_mam_sp18 + o_mam_sp19) / (o_mam_sp20 + o_mam_sp22) 

# Adicionar um título geral (opcional)
painel_mam_el + plot_annotation(title = NULL) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

# Salvar o painel de gráficos 
ggsave("painel_mam_el.tiff", plot = painel_mam_el, width = 20, height = 20, device = "tiff")

ggsave("painel_mam_el.svg", plot = painel_mam_el, width = 10, height = 20, device = "svg")


######################################################################################################################################################################################

#SPECIES LEVEL DETECTION



################ tentativa imagem
# 
# # Carregar a imagem usando magick
# library(magick)
# img <- image_read("C:/Users/Home/Desktop/Arquivos Ciar/waic/tupinambis_phylopic.png")
# 
# # Converter para raster
# g <- rasterGrob(as.raster(img), interpolate = TRUE)
# 
# o_reptiles + annotation_custom(g, xmin = 5, xmax = 7, ymin = -1, ymax = 1)








######################################################################
#Valor de ocupação para répteis ATUALIZAR

# Valor do Intercepto
intercepto <- -0.2960

# Transformar de logit para proporção de ocupação
ocupacao <- exp(intercepto) / (1 + exp(intercepto))

# Resultado
ocupacao

#INCLUINDO INCERTEZA

# Supondo que você tenha uma matriz chamada beta.comm.samples e um dataframe com covariáveis

# Exemplo de covariáveis (substitua pelas suas covariáveis reais)
covariates <- data.frame(
  Intercept = 1,
  Fire = 0.5,     # Substitua pelos valores reais
  Forest = 1.0,
  Open = 0.0,
  Wetland = 0.2,
  Elevation = 0.3,
  Domestic_Presence = 0.1,
  Distance_To_Water = 0.4
)

# Calcule o logit da ocupação para cada amostra
logit_occ_samples <- beta.comm.samples %*% as.matrix(covariates)

# Transforme o logit de volta para a escala de ocupação
occupancy_samples <- exp(logit_occ_samples) / (1 + exp(logit_occ_samples))

# Calcule os intervalos de confiança
lower_bound <- quantile(occupancy_samples, 0.025)  # 2.5% percentil
upper_bound <- quantile(occupancy_samples, 0.975)  # 97.5% percentil

# Resultados
cat("Ocupação média:", mean(occupancy_samples), "\n")
cat("Intervalo de Confiança 95%: [", lower_bound, ", ", upper_bound, "]\n")











################################################################################
#Teste de correlação de Pearson (se quiser fazer outras, aplicar: method = "spearman" por exemplo)

library(dplyr)
library(ggcorrplot)

# Converte a coluna `Date` de `records` para o tipo `Date`
records$Date <- as.Date(records$Date, format = "%Y-%m-%d")

# Agora faz a junção para adicionar `Period` e `Period_Week` ao dataframe `records`
records <- left_join(records, det_days, by = c("Station", "Date"))

# Em seguida, faz a junção com `det_cvs_long` para adicionar `Days_Camera_Deployed`
records <- left_join(records, det_cvs_long, by = c("Station", "Period", "Period_Week"))

# Visualiza para verificar se a nova coluna foi adicionada corretamente
head(records)


# Selecionar colunas de interesse
selected_columns <- records %>%
  select(Accumulated_perc_burnt_100, Accumulated_perc_burnt_500, Accumulated_perc_burnt_1000, Accumulated_perc_burnt_2000, Forest_Percentage_100.2, Forest_Percentage_500.2, Forest_Percentage_1000.2, Forest_Percentage_2000.2, Number_of_cameras.y, Elevation, Distance_to_water, Weekly_precipitation.y, Weekly_temperature.y, Days_Camera_Deployed)

#Mudar nome das labels
new_labels <- c("Burnt 100 m", "Burnt 500 m", "Burnt 1000 m", "Burnt 2000 m", 
                "Forest 100 m", "Forest 500 m", "Forest 1000 m", "Forest 2000 m",
                "Number of Cameras", "Elevation", "Distance to Water", 
                "Weekly Precipitation", "Weekly Temperature", "Days Cameras Deployed") 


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
ggsave("matriz_correlacao4.tiff", plot = correlation_plot, 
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





################################### COEFICIENTES DE OCUPAÇÃO E DETECÇÃO


library(boot)
#Extrair amostras de ocupação e detecção em nível comunitário e por espécie
# Estes objetos são exemplos e podem ser adaptados conforme o que está no seu modelo
occ_community_samples <- aves2km_mod$beta.comm.samples[, "(Intercept)"]
det_community_samples <- aves2km_mod$alpha.comm.samples[, "(Intercept)"]

# Amostras de ocupação e detecção por espécie (usando os interceptos específicos de cada espécie)
occ_species_samples <- aves2km_mod$beta.samples[, grepl("Intercept", colnames(aves2km_mod$beta.samples))]
det_species_samples <- aves2km_mod$alpha.samples[, grepl("Intercept", colnames(aves2km_mod$alpha.samples))]

# 2. Transformar amostras para escala de probabilidade (usando a função logística)
occ_community_prob <- inv.logit(occ_community_samples)
occ_species_prob <- apply(occ_species_samples, 2, inv.logit)
det_community_prob <- inv.logit(det_community_samples)
det_species_prob <- apply(det_species_samples, 2, inv.logit)

# 3. Calcular a média e os intervalos de confiança (95%) para ocupação e detecção

# Ocupação no nível comunitário
occ_community_prob_mean <- mean(occ_community_prob)
occ_community_prob_ci <- quantile(occ_community_prob, probs = c(0.025, 0.975))

# Ocupação por espécie
occ_species_prob_stats <- apply(occ_species_prob, 2, function(x) {
  c(mean = mean(x), ci_lower = quantile(x, 0.025), ci_upper = quantile(x, 0.975))
})
occ_species_prob_stats <- as.data.frame(t(occ_species_prob_stats))

# Detecção no nível comunitário
det_community_prob_mean <- mean(det_community_prob)
det_community_prob_ci <- quantile(det_community_prob, probs = c(0.025, 0.975))

# Detecção por espécie
det_species_prob_stats <- apply(det_species_prob, 2, function(x) {
  c(mean = mean(x), ci_lower = quantile(x, 0.025), ci_upper = quantile(x, 0.975))
})
det_species_prob_stats <- as.data.frame(t(det_species_prob_stats))

# 4. Exibir os resultados
cat("Ocupação no Nível Comunitário:\n")
cat("Média:", occ_community_prob_mean, "\n")
cat("IC 95%:", occ_community_prob_ci, "\n\n")

cat("Ocupação por Espécie:\n")
print(occ_species_prob_stats)

cat("\nDetecção no Nível Comunitário:\n")
cat("Média:", det_community_prob_mean, "\n")
cat("IC 95%:", det_community_prob_ci, "\n\n")

cat("Detecção por Espécie:\n")
print(det_species_prob_stats)



#######################################################################
#OCUPAÇÃO SEGUNDO JEFFREY DOSER - COMUNIDADE 

#BIRDS OCCU = 0.4035007

community_intercept_mean <- -0.3909  
psi_community_avg <- plogis(community_intercept_mean)
psi_community_avg

#Reptiles OCCU =  0.4459866

community_intercept_mean <- -0.2169    
psi_community_avg <- plogis(community_intercept_mean)
psi_community_avg

#MAMMALS OCCU = 0.0004430433

community_intercept_mean <- -7.7214   
psi_community_avg <- plogis(community_intercept_mean)
psi_community_avg

#DETECÇÃO SEGUNDO JEFFREY DOSER - COMUNIDADE

#BIRDS DET = 0.1900016

community_intercept_mean <-  -1.4500    
psi_community_avg <- plogis(community_intercept_mean)
psi_community_avg

#Reptiles DET = 0.4371098

community_intercept_mean <-  -0.2529   
psi_community_avg <- plogis(community_intercept_mean)
psi_community_avg

#MAMMALS DET = 0.01987144

community_intercept_mean <-  -3.8984  
psi_community_avg <- plogis(community_intercept_mean)
psi_community_avg
