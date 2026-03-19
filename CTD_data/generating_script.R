library(tidyverse)
library(oce)

source("/Users/nicholasbock/Projects/argo/argoProcessor/supportFunctions/param_modules.R")
pig_data <- read.csv("/Users/nicholasbock/Projects/phytofloat/pigData_processed.csv") %>% 
  filter(cruise != "SR2114")
file_list <- list.files("/Users/nicholasbock/Projects/phytofloat/CTD_data/",pattern="FULL",
                        full.names = T)
soclim_list <- list.files("/Users/nicholasbock/Projects/phytofloat/CTD_data/SOCLIM_CTD/",pattern=".txt",
                          full.names = T)

refine_profile_list <- list()
for(i in 1:length(file_list)){
  print(i)
  refine_profile_list[[i]] <- read.csv(file_list[i]) %>% 
    mutate(date = ymd(paste(Year,Month,Day,sep="-"))) %>% 
    filter(INFO == "Descent") %>% 
    select(cruise = Cruise, station = Station, date,
           lat = Latitude, 
           lon = Longitude, 
           pres = Pressure,
           temp = Temperature,
           psal = Salinity, 
           doxy = Oxygen)
  
  print(colnames(refine_profile_list[[i]]))
}

soclim_profile_list <- list()
for(i in 1:length(soclim_list)){
  print(i)
  soclim_profile_list[[i]] <- read.csv(soclim_list[i],sep="\t") %>% 
    mutate(date = ymd_hms(Time),
           date = as.Date(date)) %>% 
    select(cruise = Cruise, station = Station, date,
           lat = contains("Latitude"), 
           lon = contains("Longitude"), 
           pres = contains("Pressure"),
           temp = matches("^Temperature"),
           psal = contains("salinity"), 
           doxy = matches("^Oxygen.raw")) %>% 
    #Some files have missing lat/lon values at various depths
    mutate(lat = lat[1],
           lon = lon[1],
           date = date[1])
  
  print(colnames(soclim_profile_list[[i]]))
}
bouss_profiles <- read.csv("/Users/nicholasbock/Projects/phytofloat/CTD_data/ctd_multiplexer_all_campains.csv") %>% 
  mutate(cruise = "BOUSSOLE",
         lon = NA, lat = NA,
         date = NA,
         doxy = NA,
         psal = oce::swSCTp(temperature = temp,conductivityUnit = "S/m",pressure = pres,
                       conductivity = conductivity)) %>% 
  filter(way == "desc") %>% 
  select(cruise,station=bouss,pres,temp,psal,doxy)

bouss_dates <- pig_data %>% 
  filter(cruise == "BOUSSOLE") %>% 
  select(station,date=DATE,lon=LON,lat=LAT)

bouss_profiles <- bouss_profiles %>% 
  merge(bouss_dates,by="station")

bouss_pigs <- pig_data %>% 
  filter(cruise=="BOUSSOLE")

perle_profiles <- read.csv("/Users/nicholasbock/Projects/phytofloat/CTD_data/perle_ctd.csv") %>% 
  mutate(date = ymd(paste(YEAR,MONTH,DAY,sep="-"))) %>% 
  select(cruise=CRUISE,station=CAST,date,lon=LONGITUDE,lat=LATITUDE,
         pres=PRESSURE,temp=TEMP,psal=SALINITY,doxy=CTDOXY)


soclim_profiles <- do.call(rbind,soclim_profile_list)
refine_profiles <- do.call(rbind,refine_profile_list)

output_file <- rbind(refine_profiles,soclim_profiles,bouss_profiles,perle_profiles) %>% 
  mutate(pres = round(pres,0)) %>% 
  group_by(cruise,station,date,lat,lon,pres) %>% 
  summarize_all(median,na.rm=T) %>% 
  arrange(cruise,station,pres) %>% 
  mutate(cruise = case_when(cruise == "PERLE0" ~ "PERLE_0",
                            cruise == "PERLE1" ~ "PERLE_1",
                            cruise == "PERLE2" ~ "PERLE_2",
                            cruise == "DARKEDGE" ~ "DARK_EDGE",
                            cruise == "MEIO" ~ "MEIO2022",
                            cruise == "OISO33" ~ "OISO_33",
                            cruise == "PIRATA_FR33" ~ "PIRATA2023",
                            cruise == "KEBBAB" ~ "KEBBAB2023",
                            cruise == "TONGA_TWO" ~ "TONGA_2019",
                            T ~ cruise))

unique(pig_data$cruise)
unique(output_file$cruise)

test <- output_file %>% 
  filter(cruise == "SOCLIM")
hist(test$

data.table::fwrite(output_file,
                   "/Users/nicholasbock/Projects/phytofloat/CTD_data/compiled_data.csv")

output_file_temp <- output_file %>% 
  #mutate(pres = DescTools::RoundTo(pres,50)) %>% 
  group_by(cruise,station,date) %>% 
  nest() %>% 
  #mutate(sig = gsw::gsw_sigma0(CT=temp,SA=psal)) %>% 
  mutate(mld_data = map(data, ~ sigma_mixed_depth(sal = .$psal, 
                                                  degs = .$temp,
                                                  dbar = .$pres,
                                                  siDepth = 200))) %>% 
  unnest_wider(mld_data) %>% 
  unnest_longer(data)
  

ggplot(output_file_temp) + 
  geom_boxplot(aes(cruise,SI_AVG))

summary(aov(output_file_temp$SI_AVG~output_file_temp$cruise))
summary(aov(output_file_temp$MLD_SIGMA_THRESH_REF_10~output_file_temp$cruise))

test <- pf_data %>% select(CRUISE,TEMP,DEPTH) %>% 
  arrange(CRUISE,DEPTH) %>% 
  group_by(CRUISE
  slice_head(n=1)

summary(aov(test$TEMP~test$CRUISE))

pf_data <- pf_data %>% 
  #mutate(SIG = gsw_sigma0(CT = TEMP,SA = PSAL)) %>% 
  nest() %>%  # Nest data so each group is stored as a tibble
  mutate(mld_data = map(data, ~ sigma_mixed_depth(sal = .$psal, 
                                                  degs = .$temp,
                                                  dbar = .$pres,
                                                  siDepth = 200))) %>% 
  #unnest_longer(data) %>% 
  unnest_wider(mld_dat

summary(aov(pf_data$PSAL~pf_data$CRUISE))

ggplot(pf_data) + 
  geom_boxplot(aes(CRUISE,SIG))

ggplot(output_file_temp %>% filter(pres <= 200)) +
  geom_line(aes(pres,sig,group=date)) + 
  facet_wrap(~cruise,scales="free_y") +
  scale_x_reverse() + 
  coord_flip()

filter(cruise == "OISO33",
         station == "O7") %>%
  nest() %>%  # Nest data so each group is stored as a tibble
  mutate(mld_data = map(data, ~ sigma_mixed_depth(sal = .$psal, 
                                                  degs = .$temp,
                                                  dbar = .$pres,
                                                  siDepth = 200))) %>% 
  #unnest_longer(data) %>% 
  unnest_wider(mld_data) %>% 
  select(-data)

pig_ids <- unique(paste(pig_data$cruise,pig_data$station,sep="_"))
ctd_ids <- unique(paste(output_file$cruise,output_file$station,sep="_"))

pig_ids[which(!pig_ids %in% ctd_ids)]
