library(vroom)
library(readxl)
library(tidyverse)
source("/Users/nicholasbock/Projects/phytofloat/importScripts.R")
pig_data <- vroom("/Users/nicholasbock/Projects/phytofloat/pigData_processed.csv")

#BOUSSOLE POC
bouss_poc <- read_excel("/Users/nicholasbock/Projects/phytofloat/poc/BOUSSOLE_POC.xlsx",skip=1)

colnames(bouss_poc)[1] = "cruise"
colnames(bouss_poc)[2] = "station"
colnames(bouss_poc)[4] = "bottle"
colnames(bouss_poc)[13] = "POC"

bouss_poc$station <- str_extract(str_split(bouss_poc$station,"-",simplify = T)[,1],"\\d+")
#The preceeding step turns RADE into NA, so the following line replaces it
bouss_poc$station[is.na(bouss_poc$station)]="RADE"
bouss_poc <- bouss_poc %>% select(cruise,station,bottle,POC) 

#SOCLIM POC
soclim_bio <- read.csv("/Users/nicholasbock/Projects/phytofloat/bioData/SOCLIM_BIO.csv") %>% 
  mutate(bio = T)

soclim_poc <- vroom("/Users/nicholasbock/Projects/phytofloat/poc/SOCLIM_POC.csv") %>% 
  select(id = Station_bis,
         POC = "POC (mmol m-3)")

soclim_id = unique(soclim_poc$id)
soclim_split_id = str_split(soclim_id,"_",simplify = T)
#If the third value is empty, the second value is part of the station name
#If the third value is not empty, it corresponds to the bottle
soclim_station = soclim_split_id[,1]
soclim_station[soclim_split_id[,3]!=""] = paste(soclim_split_id[,1][soclim_split_id[,3]!=""],soclim_split_id[,2][soclim_split_id[,3]!=""],sep="_")

soclim_bottle = soclim_split_id[,2]
soclim_bottle[soclim_split_id[,3]!=""] = soclim_split_id[,3][soclim_split_id[,3]!=""]

soclim_stations <- data.frame(id = soclim_id,
                              cruise = "SOCLIM",
                              station=soclim_station,
                              bottle=as.numeric(soclim_bottle))

soclim_test <- soclim_stations %>%
  mutate(micro=T,) %>% 
  merge(soclim_bio, by = c("cruise","station","bottle"),
        all.x = T, all.y=T) %>% 
  select(cruise,station,bottle,bio,micro)

soclim_poc <- soclim_poc %>% 
  merge(soclim_stations,by=c("id")) %>% 
  select(-id) %>% 
  #Convert to ug/L
  mutate(POC = POC * 12.01)

kebbab_poc <- read.csv("/Users/nicholasbock/Projects/phytofloat/poc/KEBAB_POC.csv") %>%
  mutate(cruise = "KEBBAB2023") %>%
  dplyr::select(cruise,station = Station, bottle = Niskin, POC = 'Concentration.COP.µg.L') %>%
  filter(!is.na(station)) %>%
  group_by(cruise,station) %>%
  arrange(station,bottle) %>%
  mutate(bottle = bottle_matcher(input_cruise = cruise,
                                 input_station = station,
                                 input_bottles = bottle,
                                 pig_data = pig_data))

#MEIO POC
meio_poc <- read_excel("/Users/nicholasbock/Projects/phytofloat/poc/MEIO_POC.xlsx",sheet = 'data') %>% 
  mutate(cruise = "MEIO2022") %>% 
  select(cruise,station = Station, bottle = Niskin, POC = 'Concentration COP µg/L') %>% 
  filter(!is.na(station)) %>% 
  group_by(cruise,station) %>% 
  arrange(station,bottle) %>% 
  mutate(bottle = bottle_matcher(input_cruise = cruise,
                                 input_station = station,
                                 input_bottles = bottle,
                                 threshold = 2,
                                 pig_data = pig_data))

#OSIO POC
oiso_poc <- read.csv("/Users/nicholasbock/Projects/phytofloat/poc/OISO_POC.csv") %>% 
  mutate(cruise = "OISO_33") %>% 
  select(cruise,station = Station, bottle = Niskin, POC = 'Concentration.COP.µg.L') %>% 
  filter(!is.na(station)) %>% 
  group_by(cruise,station) %>% 
  arrange(station,bottle) %>% 
  mutate(bottle = bottle_matcher(input_cruise = cruise,
                                 input_station = station,
                                 input_bottles = bottle,
                                 #threshold = 2,
                                 pig_data = pig_data))

#PIRATA POC
pirata_poc <- read.csv("/Users/nicholasbock/Projects/phytofloat/poc/PIRATA_POC.csv") %>% 
  mutate(cruise = "PIRATA2023") %>% 
  select(cruise,station = Station, bottle = Niskin, POC = 'Concentration.COP.µg.L') %>% 
  filter(!is.na(station)) %>% 
  group_by(cruise,station) %>% 
  arrange(station,bottle) %>% 
  mutate(bottle = bottle_matcher(input_cruise = cruise,
                                 input_station = station,
                                 input_bottles = bottle,
                                 #threshold = 2,
                                 pig_data = pig_data))

#PERLE POC meio_poc <- read_excel("/Users/nicholasbock/Projects/phytofloat/poc/MEIO_POC.xlsx",sheet = 'data') %>% 
perle_poc <- read_excel("/Users/nicholasbock/Projects/phytofloat/poc/PERLE_POC.xlsx",sheet = 'data') %>% 
  filter(is.na(Flag_POC)) %>% 
  select(cruise = Campagne,station = CTD, bottle = Btl, POC = "POC µg.L-1") %>% 
  group_by(cruise,station) %>% 
  arrange(station,bottle) %>% 
  mutate(bottle = bottle_matcher(input_cruise = cruise,
                                 input_station = station,
                                 input_bottles = bottle,
                                 pig_data = pig_data))

perle_poc$cruise = paste0("PERLE_",
                         str_extract(perle_poc$cruise,"\\d+"))

test <- pig_data %>% 
  merge(perle_poc,by=c("cruise","station","bottle"),all.x=T,all.y=T) %>% 
  select(cruise,station,bottle,POC) %>% 
  filter(grepl("PERLE",cruise))

#CE22009 POC
ce_poc <- read_excel("/Users/nicholasbock/Projects/phytofloat/poc/CE22009_POC.xlsx") %>% 
  select(cruise = Cruise, station = Station, bottle = Bottle,
         POC='Total Organic Carbon (µg/L)')%>% 
  group_by(cruise,station) %>% 
  arrange(station,bottle) %>% 
  mutate(bottle = bottle_matcher(input_cruise = cruise,
                                 input_station = station,
                                 input_bottles = bottle,
                                 pig_data = pig_data))

# test <- pig_data %>% 
#   filter(grepl("TONGA",cruise)) %>% 
#   select(cruise,station,bottle) %>% 
#   distinct()

#TONGA POC
tonga_poc <- read_excel("/Users/nicholasbock/Projects/phytofloat/poc/TONGA_POC.xlsx",sheet = 'final-data',
                        na = "NA") %>% 
  #select(station,niskin) %>% 
  mutate(cruise = "TONGA_2019") %>% 
  select(cruise,station = station, ctd, bottle = niskin, POC = 'POC µg.L-1') %>% 
  mutate(POC = as.numeric(POC)) 

tonga_poc$station[tonga_poc$ctd == 11] = "5_11"
tonga_poc$station[tonga_poc$ctd == "TWO12-V153"] = "5_TW12"

tonga_stations <- tonga_poc %>% 
  #filter(grepl("TONGA",cruise)) %>% 
  select(cruise,station,bottle) %>% 
  distinct() %>% 
  filter(!is.na(station)) %>% 
  group_by(cruise,station) %>% 
  arrange(station,bottle) %>% 
  mutate(bottle_match = bottle_matcher(input_cruise = cruise,
                                 input_station = station,
                                 input_bottles = bottle,
                                 pig_data = pig_data))
  
tonga_poc <- tonga_poc %>% 
  merge(tonga_stations, by = c("cruise","station","bottle")) %>% 
  select(cruise,station,bottle = bottle_match, POC)
  

comp_data <- rbind(bouss_poc,soclim_poc, meio_poc,oiso_poc,perle_poc,pirata_poc,ce_poc,tonga_poc,kebbab_poc)  

data.table::fwrite(comp_data,
                   "/Users/nicholasbock/Projects/phytofloat/poc/ALL_POC.csv")
  
  