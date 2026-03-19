library(tidyverse)
library(vroom)
library(terra)
library(RNetCDF)
###################################################################
###################################################################
###################################################################
#SET WORKING DIRECTORY TO DIRECTORY CONTAINING PHYTOFLOAT DIRECTORY
###################################################################
###################################################################
###################################################################
setwd()
source("phytofloat/importScripts.R")
bathData <- rast("phytofloat/other_data/GEBCO_2020_lowRes.nc")
biomes <- rast("phytofloat/other_data/mode_biomes.tif")

merged_data <- prep_merged_file() %>% 
  rename(CRUISE=cruise,STATION = station,BOTTLE = bottle,DEPTH_BIN = depth_bin) %>% 
  filter(CRUISE != "SR2114") %>% 
  mutate(DEPTH = floor(DEPTH)) %>% 
  group_by(CRUISE,STATION,DEPTH,DATE,DEPTH_BIN,PF) %>% 
  summarize_all(mean,na.rm=T)
#Units for all classes needs to be same as POC measurements (µg/L)
#cyctomety -> cells/ml * X pg C -> pg/ml
#microscopy -> cells/L * X pg C -> pg/L
merged_data_C <- merged_data %>% 
  mutate(hbac_C = (bact_ml * 0.015)/1e3,
         proc_C = (proc_ml * 0.029)/1e3,  
         syn_C = (syn_ml * 0.080)/1e3,
         peuk_C = (peuk_ml * 0.73)/1e3,
         nano_C = (nano_ml * 15)/1e3) %>% 
  group_by(CRUISE,STATION,BOTTLE) %>% 
  #select(DATE,WEEK)
  #The case when values are needed because the various sub-groups can have
  #NA values; if summed without na.rm, this results in NA; if summed with na.rm,
  #rows where pro, syn, and pico are NA  (indicating no cytometry data) 
  #erroneously sum to 0
  mutate(pico_C =case_when(sum(proc_C,syn_C,peuk_C,na.rm=T)==0~NA,
                           TRUE~sum(proc_C,syn_C,peuk_C,na.rm=T)),
         micro_C = case_when(sum(C_diatoms,C_dinoflagellates,C_ciliates,C_silicoflagellates,na.rm=T)==0~NA,
                             TRUE~sum(C_diatoms,C_dinoflagellates,C_ciliates,C_silicoflagellates,na.rm=T)),
         micro_C2 = case_when(sum(C2_diatoms,C2_dinoflagellates,C2_ciliates,C2_silicoflagellates,na.rm=T)==0~NA,
                             TRUE~sum(C2_diatoms,C2_dinoflagellates,C2_ciliates,C2_silicoflagellates,na.rm=T)),
         other_C = C_others,
         diatom_C = C_diatoms,
         dino_C = C_dinoflagellates,
         ciliate_C = C_ciliates,
         silico_C = C_silicoflagellates,
         phaeocystis_C = C_phaeocystis,
         phyto_C = sum(pico_C,nano_C,micro_C),
         total_C = sum(hbac_C,pico_C,nano_C,micro_C),
         total_C2 = sum(hbac_C,pico_C,nano_C)) 

sum(!is.na(merged_data_C$total_C))
#This is dumb, but since the SOCLIM CTD data is in the same file as the bottle data, it has to be added
#to the output file separately. So the following loop does that.
soclim_ctd <- vroom("phytofloat/bioData/SOCLIM_BIO.csv") %>% 
  dplyr::select(depth,station,bottle,temp,psal,doxy)

for(i in 1:nrow(soclim_ctd)){
  print(i)
  currentStation = soclim_ctd$station[i]
  currentBottle = soclim_ctd$bottle[i]
  currentDepth = soclim_ctd$depth[i]
  currentTemp = soclim_ctd$temp[i]
  currentPsal = soclim_ctd$psal[i]
  currentOxy = soclim_ctd$doxy[i]
  outputRow <- which(merged_data_C$CRUISE=="SOCLIM" & 
                       merged_data_C$STATION == currentStation & 
                       merged_data_C$bottle == currentBottle)
  merged_data_C[outputRow,"DEPTH"] = currentDepth
  merged_data_C[outputRow,"PSAL"] = currentPsal
  merged_data_C[outputRow,"TEMP"] = currentTemp
  merged_data_C[outputRow,"DOXY"] = currentTemp
}

nab_data <- vroom("phytofloat/other_data/nab_2008.csv",na = "NaN") %>% 
  select(DATE = date, LAT = lat, LON = lon, TEMP = temp, PSAL = sal, DEPTH=depth,
         Total_Chlorophyll_a = chl_a_tot, 
         Chlorophyll_a = chl_a,
         '19-Butanoyloxyfucoxanthin' = fucox_but, 
         Fucoxanthin = fucox, Alloxanthin = allox,
         Zeaxanthin = zeax,
         Peridinin = peridinin,
         CHL_470 = chl_a_fluor, BBP_700 = bbp700,
         hbac_C = bac_het_cyt_C,
         micro_C = MICROP_Total_C) %>% 
  #gather(CLASS, MEAS, micro_C) %>% 
  mutate(CHL_BBP = CHL_470/BBP_700,
         DATE = ymd(DATE)) %>% 
  filter(!is.na(micro_C))

nab_data[,2:ncol(nab_data)] <- data.frame(apply(nab_data[,2:ncol(nab_data)],MARGIN = 2, FUN = as.numeric))
nab_data$CRUISE = "NAB"

missing_columns<-colnames(merged_data_C)[which(!colnames(merged_data_C)%in% colnames(nab_data))]
nab_data[missing_columns] = NA

merged_data_combined <- rbind(merged_data_C,nab_data) %>% 
  mutate(WEEK = week(DATE),
         WEEK = case_when(WEEK > 52 ~ 1,
                          TRUE ~ WEEK)) %>% 
  group_by(CRUISE,STATION) %>% 
  arrange(CRUISE,STATION,DEPTH) %>% 
  mutate(DCM_RATIO = Total_Chlorophyll_a/median(Total_Chlorophyll_a[DEPTH <= 20],na.rm=T),
         CLASS = case_when(any(DCM_RATIO>=1.3)~"DCM",
                           T ~ "BLOOM")) 

merged_data_combined <- merged_data_combined  %>%  
  mutate(biome = terra::extract(biomes,
                                cbind(LON,LAT),
                                method = "simple")[,1],
         biome = case_when(biome == 1 ~ "EQ",
                           biome == 2 ~ "OMZ",
                           biome == 3 ~ "PDCM",
                           biome == 4 ~ "SDCM",
                           biome == 5 ~ "LCB",
                           biome == 6 ~ "HCB")) %>% 
  #The following adjustments account for missing data on biome map, resulting in NAs for 
  #some sampling sites. It also reassigns Boussole and Pearle to MED, although this may
  #not be necessary.
  mutate(biome = case_when(CRUISE %in% c("DARK_EDGE","TONGA_2019","KEBBAB2023") ~ "HCB",
                           grepl(c("SOCLIM|OISO_33"),CRUISE) ~ "LCB",
                           grepl(c("BOUSS|PERLE"),CRUISE) ~ "MED",
                           #There is one shallow SDCM MEIO profile 
                           grepl("MEIO",CRUISE) & is.na(biome) ~ "SDCM",
                           T ~ biome)) 

merged_data_combined$bathymetry = NA
merged_data_combined$bathymetry = terra::extract(bathData,
                                          cbind(merged_data_combined$LON,merged_data_combined$LAT),
                                          method = "simple")[,1]

#####SAVE MERGED_DATA_COMBINED TO DESIRED LOCATION
# data.table::fwrite(merged_data_combined,
#                    "phytofloat/phytofloatData.csv")
