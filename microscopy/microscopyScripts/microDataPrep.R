library(vroom)
library(tidyverse)
library(DescTools)
library(readxl)
library(vegan)
###################################################################
###################################################################
###################################################################
#SET WORKING DIRECTORY TO DIRECTORY CONTAINING PHYTOFLOAT DIRECTORY
###################################################################
###################################################################
###################################################################
#setwd() #working directory is set by run_pipeline.R
fileList <- list.files("phytofloat_nick/microscopy/data",pattern=".xlsx")
fileList <- fileList[!grepl("[$]",fileList)]
source("phytofloat_nick/importScripts.R")
bottle_data <- vroom("phytofloat_nick/pigData_processed.csv",show_col_types = F) %>% 
  filter(PF == "PF")

ce_stations <- read_excel("phytofloat_nick/microscopy/data/CE22009_STATIONS.xlsx",skip=2,sheet=1) %>% 
  select(id = micro_ID, station = Station, bottle = Niskin, depth = Depth) %>% 
  mutate(station = as.character(station)) %>% 
  #merge(ce_depths,by=c("station","depth"),all.x=TRUE,all.y=TRUE) %>% 
  filter(!is.na(id)) %>% 
  distinct()

ce_counts <- readxl::read_excel("phytofloat_nick/microscopy/data/CE22009_MICRO.xlsx",sheet=2,skip=1) %>% 
  gather(id, cells_L, "CE22-LUG01-3":"CE22-LUG013-1") %>%
  mutate(cruise = "CE22009",
         cells_L = as.numeric(cells_L)) %>% 
  filter(!is.na(cells_L)) %>% 
  merge(ce_stations,by="id")

colnames(ce_counts)[2] = "common_name"
colnames(ce_counts)[3] = "taxon"
colnames(ce_counts)[4] = "shape"
colnames(ce_counts)[5] = "formula"
colnames(ce_counts)[6] = "biovolume"

ce_counts <- ce_counts %>% 
  mutate(common_name = case_when(common_name==1 ~ "diatoms",
                                 common_name==2 ~ "dinoflagellates",
                                 common_name==3 ~ "coccolithophores",
                                 common_name==4 ~ "flagellates",
                                 common_name==5 ~ "tintinnids",
                                 common_name==6 ~ "oligotrichs")) %>% 
  filter(!is.na(common_name))

ce_meas <- readxl::read_excel("phytofloat_nick/microscopy/data/CE22009_MICRO.xlsx",sheet=3) %>% 
  dplyr::select(id = "Sample Description", date="Sample Date",taxon = "Species Name",
                width = "Measurement c", height = "Measurement b", 
                diam_1 = "Measurement a") %>% 
  mutate(length_1 = NA, length_2 = NA,diam_2 = NA) #%>% 
  #filter(grepl("Phaeo",taxon))

ce_output <- ce_meas %>% 
  merge(ce_counts, by = c("id","taxon"),all.y=T,all.x=T) %>% 
  mutate(biovolume = as.numeric(biovolume)) 

#####DARKEDGE#####
#DARKEDGE has really complete data as well!
de_counts <- readxl::read_excel("phytofloat_nick/microscopy/data/DARKEDGE_MICRO.xlsx",sheet=2,skip=1)
colnames(de_counts)[1] = "common_name"
colnames(de_counts)[2] = "taxon"
colnames(de_counts)[3] = "shape"
colnames(de_counts)[4] = "formula"
colnames(de_counts)[5] = "biovolume"

de_counts <- de_counts %>% 
  gather(id, cells_L,"DE110-002-N18":"DEARG-040-N22") %>% 
  filter(!is.na(common_name)) %>% 
  select(-shape,-formula,-biovolume) 

de_counts$common_name[de_counts$common_name==1] = "Diatoms"
de_counts$common_name[de_counts$common_name==2] = "Dinoflagellates"
de_counts$common_name[de_counts$common_name==3] = "Coccolithophores"
de_counts$common_name[de_counts$common_name==4] = "Flagellates"
de_counts$common_name[de_counts$common_name==5] = "Tintinnids"
de_counts$common_name[de_counts$common_name==6] = "Oligotrichs"

de_meas <- readxl::read_excel("phytofloat_nick/microscopy/data/DARKEDGE_MICRO.xlsx",sheet=3) %>% 
  dplyr::select(id = "Sample Description",taxon = "Species Name",
                shape = "Species shape",formula="Formula",
                width = "Measurement C", height = "Measurement B", 
                diam_1 = "Measurement A",biovolume ="Cell biovolume (µm3)") %>% 
  mutate(length_1 = NA, length_2 = NA,diam_2 = NA) %>% 
  group_by(id,taxon,shape,formula) %>% 
  summarize_all(median,na.rm=T) %>% 
  mutate(cruise = "DARK_EDGE")

de_meas$id[grep("DEARG",de_meas$id)] = str_replace(de_meas$id[grep("DEARG",de_meas$id)],pattern = "DEARG","BB3")
de_counts$id[grep("DEARG",de_counts$id)] = str_replace(de_counts$id[grep("DEARG",de_counts$id)],pattern = "DEARG","BB3")

de_stations <- data.frame(id = unique(de_meas$id)) %>% 
  mutate(station = str_split(id,"-",simplify = T)[,1],
         bottle = as.numeric(str_extract(str_split(id,"-",simplify=T)[,3],"\\d+")))

de_stations$station[de_stations$station!="BB3"] = str_extract(de_stations$station[de_stations$station!="BB3"],"\\d+")
de_stations$station[de_stations$station==420] = "420-27"

de_stations <- de_stations %>% 
  arrange(station,bottle) %>% 
  group_by(station) %>% 
  mutate(bottle = bottle_matcher(input_cruise = "DARK_EDGE",
                                       input_station = station,
                                       input_bottles = bottle,
                                 pig_data=bottle_data))
  
de_output <- de_meas %>% 
  merge(de_counts,by=c("id","taxon")) %>%
  merge(de_stations,by="id")

de_test <- de_output %>% 
  mutate(micro = TRUE) %>% 
  select(cruise,station,bottle,micro) %>% 
  group_by(cruise,station,bottle,micro) %>% 
  summarize_all(median) %>% 
  merge(bottle_data %>% mutate(pig = T),by=c("cruise","station","bottle"),
        all.x=T,all.y=T) %>% 
  filter(cruise == "DARK_EDGE") %>% 
  select(cruise,station,bottle,pig,micro)

data.table::fwrite(de_output,
                   "phytofloat_nick/microscopy/uniformData/DARKEDGE_MICRO_PROC.csv")

#####KEBBAB#####
kebbab_counts <- readxl::read_excel("phytofloat_nick/microscopy/data/KEBBAB_MICRO.xlsx",
                                  sheet=2,skip=1)%>% 
  gather(id, cells_L,"KEBAB-E3-N3":"KEBAB-323-N2") %>% 
  mutate(cells_L = as.numeric(cells_L))

colnames(kebbab_counts)[1] = "common_name"
colnames(kebbab_counts)[2] = "taxon"
colnames(kebbab_counts)[3] = "shape"
colnames(kebbab_counts)[4] = "formula"
colnames(kebbab_counts)[5] = "biovolume"

kebbab_counts$common_name[kebbab_counts$common_name==1] = "Diatoms"
kebbab_counts$common_name[kebbab_counts$common_name==2] = "Dinoflagellates"
kebbab_counts$common_name[kebbab_counts$common_name==3] = "Coccolithophores"
kebbab_counts$common_name[kebbab_counts$common_name==4] = "Flagellates"
kebbab_counts$common_name[kebbab_counts$common_name==5] = "Tintinnids"
kebbab_counts$common_name[kebbab_counts$common_name==6] = "Oligotrichs"
kebbab_counts$common_name[kebbab_counts$common_name==7] = "Choanoflagellates"

kebbab_stations <- readxl::read_excel("phytofloat_nick/microscopy/data/KEBBAB_MICRO.xlsx",
                                    sheet=2)
kebbab_stations <- data.frame(t(kebbab_stations[1:2,2:ncol(kebbab_stations)]))
kebbab_stations <- kebbab_stations[5:nrow(kebbab_stations),]
colnames(kebbab_stations) = c("station","DEPTH")
kebbab_stations$id = kebbab_stations$station
kebbab_stations$station = str_split(kebbab_stations$station,pattern = "-",simplify = T)[,2]
kebbab_stations$DEPTH = as.numeric(str_extract(kebbab_stations$DEPTH,"\\d+"))
kebbab_stations <- bottle_data %>% 
  filter(cruise == "KEBBAB2023") %>%
  select(station,DEPTH,bottle) %>% 
  merge(kebbab_stations,by = c("station","DEPTH"),all.x=T,all.y=T) %>% 
  filter(!is.na(id),
         !is.na(bottle)) %>% 
  select(-DEPTH)

kebbab_meas <- readxl::read_excel("phytofloat_nick/microscopy/data/KEBBAB_MICRO.xlsx",sheet=3) %>% 
  dplyr::select(id = "Sample Description",taxon = "Species Name",
                shape = "Species shape",
                width = "Measurement C", height = "Measurement B", 
                diam_1 = "Measurement A") %>% 
  mutate(length_1 = NA, length_2 = NA,diam_2 = NA) %>% 
  group_by(id,taxon,shape) %>% 
  summarize_all(median,na.rm=T) %>% 
  mutate(cruise = "KEBBAB2023",
         meas = TRUE)

kebbab_output <- kebbab_meas %>% 
  select(-shape) %>% 
  # merge(kebbab_counts %>% filter(cells_L > 0) %>% mutate(count = TRUE),all.x = T, all.y=T) %>% 
  # select(id,taxon,count,meas,cells_L)
  merge(kebbab_counts %>% filter(!is.na(common_name)),by=c("id","taxon")) %>%
  merge(kebbab_stations,by="id") %>% 
  mutate(biovolume = as.numeric(biovolume))

kebbab_test <- kebbab_output %>% 
  mutate(micro = TRUE) %>% 
  select(cruise,station,bottle,micro) %>% 
  group_by(cruise,station,bottle,micro) %>% 
  summarize_all(median) %>% 
  merge(bottle_data %>% mutate(pig = T),by=c("cruise","station","bottle"),
        all.x=T,all.y=T) %>% 
  filter(cruise == "KEBBAB2023") %>% 
  select(cruise,station,bottle,pig,micro)

data.table::fwrite(kebbab_output,
                   "phytofloat_nick/microscopy/uniformData/KEBBAB_MICRO_PROC.csv")

#####OISO#####
oiso_counts <- readxl::read_excel("phytofloat_nick/microscopy/data/OISO_MICRO.xlsx",
                                  sheet=2,skip=1)
colnames(oiso_counts)[1] = "common_name"
colnames(oiso_counts)[2] = "taxon"
colnames(oiso_counts)[3] = "shape"
colnames(oiso_counts)[4] = "formula"
colnames(oiso_counts)[5] = "biovolume"

oiso_counts <- oiso_counts %>% 
  gather(id, cells_L,"OISO33-03-N21":"OISO33-04-N09") %>% 
  mutate(cells_L = as.numeric(cells_L)) %>% 
  filter(!is.na(common_name)) %>% 
  select(-shape,-formula,-biovolume) 

oiso_counts$common_name[oiso_counts$common_name==1] = "Diatoms"
oiso_counts$common_name[oiso_counts$common_name==2] = "Dinoflagellates"
oiso_counts$common_name[oiso_counts$common_name==3] = "Coccolithophores"
oiso_counts$common_name[oiso_counts$common_name==4] = "Flagellates"
oiso_counts$common_name[oiso_counts$common_name==5] = "Tintinnids"
oiso_counts$common_name[oiso_counts$common_name==6] = "Oligotrichs"
oiso_counts$common_name[oiso_counts$common_name==7] = "Choanoflagellates"

oiso_meas <- readxl::read_excel("phytofloat_nick/microscopy/data/OISO_MICRO.xlsx",sheet=3) %>% 
  dplyr::select(id = "Sample Description",taxon = "Species Name",
                shape = "Species shape",formula="Formula",
                width = "Measurement C", height = "Measurement B", 
                diam_1 = "Measurement A",biovolume ="Cell biovolume (µm3)") %>% 
  mutate(length_1 = NA, length_2 = NA,diam_2 = NA) %>% 
  group_by(id,taxon,shape,formula) %>% 
  summarize_all(median,na.rm=T) %>% 
  mutate(cruise = "OISO_33")

oiso_meas$id[grep("-E-",oiso_meas$id)] = str_replace(oiso_meas$id[grep("-E-",oiso_meas$id)],pattern = "-E-","-E0-")
oiso_counts$id[grep("-E-",oiso_counts$id)] = str_replace(oiso_counts$id[grep("-E-",oiso_counts$id)],pattern = "-E-","-E0-")

oiso_stations <- data.frame(id = unique(oiso_meas$id)) %>% 
  mutate(station = str_split(id,"-",simplify = T)[,2],
         bottle = as.numeric(str_extract(str_split(id,"-",simplify=T)[,3],"\\d+")))

oiso_stations$station[!is.na(as.numeric(oiso_stations$station))] = as.numeric(oiso_stations$station[!is.na(as.numeric(oiso_stations$station))])

oiso_stations <- oiso_stations %>% 
  arrange(station,bottle) %>% 
  group_by(station) %>% 
  mutate(bottle = bottle_matcher(input_cruise = "OISO_33",
                                 input_station = station,
                                 input_bottles = bottle,
                                 threshold=2,
                                 bottle_data))

oiso_output <- oiso_meas %>% 
  merge(oiso_counts,by=c("id","taxon")) %>%
  merge(oiso_stations,by="id") 
osio_test <- oiso_output %>% 
  mutate(micro = TRUE) %>% 
  select(cruise,station,bottle,micro) %>% 
  group_by(cruise,station,bottle,micro) %>% 
  summarize_all(median) %>% 
  merge(bottle_data %>% mutate(pig = T),by=c("cruise","station","bottle"),
        all.x=T,all.y=T) %>% 
  filter(cruise == "OISO_33") %>% 
  select(cruise,station,bottle,pig,micro)

data.table::fwrite(oiso_output,
                   "phytofloat_nick/microscopy/uniformData/OISO_MICRO_PROC.csv")

#####MEIO#####
#MEIO has really complete data as well!
meio_counts <- readxl::read_excel("phytofloat_nick/microscopy/data/MEIO_MICRO.xlsx",sheet=2,skip=1)
colnames(meio_counts)[1] = "common_name"
colnames(meio_counts)[2] = "taxon"
colnames(meio_counts)[3] = "shape"
colnames(meio_counts)[4] = "formula"
colnames(meio_counts)[5] = "biovolume"

meio_counts <- meio_counts %>% 
  gather(id, cells_L,"EDM02-N13":"EDM39-N11") %>% 
  filter(!is.na(common_name)) %>% 
  select(-shape,-formula,-biovolume) 

meio_counts$common_name[meio_counts$common_name==1] = "Diatoms"
meio_counts$common_name[meio_counts$common_name==2] = "Dinoflagellates"
meio_counts$common_name[meio_counts$common_name==3] = "Coccolithophores"
meio_counts$common_name[meio_counts$common_name==4] = "Flagellates"
meio_counts$common_name[meio_counts$common_name==5] = "Tintinnids"
meio_counts$common_name[meio_counts$common_name==6] = "Oligotrichs"
meio_counts$common_name[meio_counts$common_name==7] = "Cyanobacteria"

meio_stations <- data.frame(id = unique(meio_counts$id)) %>% 
  group_by(id) %>% 
  mutate(cruise = "MEIO2022",
         station = as.numeric(str_extract(str_split(id,"-",simplify=T)[1],"\\d+")),
         bottle = as.numeric(str_extract(str_split(id,"-",simplify=T)[2],"\\d+"))) %>% 
  arrange(station,bottle) %>% 
  group_by(station) %>% 
  mutate(bottle = bottle_matcher(input_cruise = cruise,
                                 input_station = station,
                                 input_bottle = bottle,
                                 bottle_data,threshold = 1))

meio_meas <- readxl::read_excel("phytofloat_nick/microscopy/data/MEIO_MICRO.xlsx",sheet=3) %>% 
  dplyr::select(id = "Sample Description",taxon = "Species Name",
                shape = "Species shape",formula="Formula",
                width = "Measurement C", height = "Measurement B", 
                diam_1 = "Measurement A",biovolume ="Cell biovolume (µm3)") %>% 
  mutate(length_1 = NA, length_2 = NA,diam_2 = NA) %>% 
  group_by(id,taxon,shape,formula) %>% 
  summarize_all(median,na.rm=T) %>% 
  filter(!is.na(id))

meio_output <- meio_meas %>% 
  merge(meio_counts,by=c("id","taxon")) %>%
  merge(meio_stations,by="id") %>% 
  mutate(station = as.character(station))

meio_test <- meio_output %>% 
  mutate(micro = TRUE) %>% 
  select(cruise,station,bottle,micro) %>% 
  group_by(cruise,station,bottle,micro) %>% 
  summarize_all(median) %>% 
  merge(bottle_data %>% mutate(pig = T),by=c("cruise","station","bottle"),
        all.x=T,all.y=T) %>% 
  filter(cruise == "MEIO2022")%>% 
  select(cruise,station,bottle,pig,micro)

data.table::fwrite(meio_output,
                   "phytofloat_nick/microscopy/uniformData/MEIO_MICRO_PROC.csv")


#####TONGA#####
#TONGA has really complete data; multiple dimensions for each observation
tonga_counts <- readxl::read_excel("phytofloat_nick/microscopy/data/TONGA_MICRO.xlsx",
                                   sheet=3,skip=3,na = "NA")%>% 
  gather(id, cells_L, "St.01-C02-17":"St.11-C36-N08") %>% 
  mutate(cells_L = as.numeric(cells_L)) 

tonga_counts$id[tonga_counts$id == "St.5-J3-C12-N05_2"] = "St.5-J3-C12-N5"
tonga_counts$id[tonga_counts$id == "St.02-C05-N08 -1"] = "St.02-C05-N08"
tonga_counts$id[tonga_counts$id == "St.07-C21-10"] = "St.07-C21-N10"

tonga_counts$taxon<-gsub("\\s*\\(cells/l\\)\\s*","",tonga_counts$taxon)
tonga_counts$taxon<-gsub("\\s*\\(cell/l\\)\\s*","",tonga_counts$taxon)
tonga_counts$taxon<-gsub("\\s*\\(chains/l\\)\\s*","",tonga_counts$taxon)
tonga_counts$taxon<-gsub("\\s*\\(Filaments/l\\)\\s*","",tonga_counts$taxon)
tonga_counts$taxon<-gsub("\\s*\\( /l\\)\\s*","",tonga_counts$taxon)

tonga_split <- str_split(unique(tonga_counts$id),"-",simplify = T)  
tongaSt = as.numeric(str_extract(string = tonga_split[,1],"\\d+"))
tongaSt[grep("J3",tonga_split[,2])] = "5_TW12"
tongaSt[grep("J4",tonga_split[,2])] = "5_11"

tongaBt = as.numeric(str_extract(string = tonga_split[,3],"\\d+"))
#tongaBt[grep("J3",tonga_split[,2])]=as.numeric(str_extract(string = tonga_split[,4][grep("J3",tonga_split[,2])],"\\d+"))
tongaBt[grep("N",tonga_split[,4])] = as.numeric(str_extract(string = tonga_split[,4][grep("N",tonga_split[,4])],"\\d+"))

tonga_stations <- data.frame(id = unique(tonga_counts$id), station=tongaSt,bottle=tongaBt)  %>% 
  mutate(cruise = "TONGA_2019") %>% 
  group_by(station) %>% 
  arrange(bottle) %>% 
  mutate(bottle = bottle_matcher(input_cruise = cruise,
                                       input_station = station,
                                       input_bottle = bottle,
                                 pig_data=bottle_data))

tonga_meas <- readxl::read_excel("phytofloat_nick/microscopy/data/TONGA_MICRO.xlsx",sheet=4,skip=1) 
tonga_meas$id[tonga_meas$id == "St.07-C21-10"] = "St.07-C21-N10"
colnames(tonga_counts)[1] = "taxon"
colnames(tonga_meas)[17:22] = c("length_1","length_2","width","height","diam_1","diam_2")

tonga_output <- tonga_counts %>% 
  merge(tonga_meas,by = c("id","taxon")) %>% 
  merge(tonga_stations,by = "id")

tonga_output <- tonga_output %>% 
  dplyr::select(id,cruise,station,bottle,common_name, taxon,shape,cells_L,formula,
         length_1,length_2,width,height,diam_1,diam_2,biovolume="Calculated _volume_µm3") %>% 
  filter(biovolume != 0)

tonga_test <- tonga_output %>% 
  mutate(micro = TRUE) %>% 
  select(cruise,station,bottle,micro) %>% 
  group_by(cruise,station,bottle,micro) %>% 
  summarize_all(median) %>% 
  merge(bottle_data %>% mutate(pig = T),by=c("cruise","station","bottle"),
        all.x=T,all.y=T) %>% 
  filter(cruise == "TONGA_2019")%>% 
  select(cruise,station,bottle,pig,micro)

# ggplot(tonga_output,
#        aes(x = log10(biovolume), y = common_name,fill=common_name)) + 
#   geom_density_ridges(rel_min_height = 0.005)
data.table::fwrite(tonga_output,
                   "phytofloat_nick/microscopy/uniformData/TONGA_MICRO_PROC.csv")
#####PIRATA#####
#PIRATA has really complete data; multiple dimensions for each observation
pirata_counts <- readxl::read_excel("phytofloat_nick/microscopy/data/PIRATA_MICRO.xlsx",sheet=2,skip=2)%>% 
  gather(id, cells_L, "PI-ST30-N24":"PI-ST12-N16") %>% 
  mutate(cells_L = as.numeric(cells_L)) %>% 
  filter(!is.na(cells_L))

colnames(pirata_counts)[1] = "common_name"
colnames(pirata_counts)[2] = "taxon"
colnames(pirata_counts)[3] = "shape"
colnames(pirata_counts)[4] = "formula"
colnames(pirata_counts)[5] = "biovolume"

pirata_counts <- pirata_counts %>% 
  mutate(common_name = case_when(common_name==1 ~ "diatoms",
                                 common_name==2 ~ "dinoflagellates",
                                 common_name==3 ~ "coccolithophores",
                                 common_name==4 ~ "flagellates",
                                 common_name==5 ~ "tintinnids",
                                 common_name==6 ~ "oligotrichs",
                                 common_name==7 ~ "cyanobacteria"),
         biovolume = as.numeric(biovolume))


pirata_stations = data.frame(id = unique(pirata_counts$id)) %>% 
  mutate(cruise = "PIRATA2023",
         station = str_split(id,"-",simplify = T)[,2],
         station = as.numeric(str_extract(station,"\\d+")),
         bottle = str_split(id,"-",simplify = T)[,3],
         bottle = as.numeric(str_extract(bottle,"\\d+"))) %>% 
  group_by(station) %>% 
  arrange(bottle) %>% 
  filter(station != 56) %>% 
  mutate(bottle = bottle_matcher(input_cruise = cruise,
                                 input_station = station,
                                 input_bottle = as.numeric(bottle),
                                 threshold = 3,
                                 bottle_data),
         station = as.character(station))

pirata_meas <- readxl::read_excel("phytofloat_nick/microscopy/data/PIRATA_MICRO.xlsx",sheet=3) %>% 
  dplyr::select(id = "Sample Description",taxon = "Species Name",
                width = "Measurement C", height = "Measurement B", 
                diam_1 = "Measurement A") %>% 
  mutate(length_1 = NA, length_2 = NA,diam_2 = NA) %>% 
  group_by(id,taxon) %>% 
  summarize_all(median,na.rm=T) %>% 
  filter(!is.na(id))

pirata_output <- pirata_counts %>% 
  merge(pirata_meas,by = c("id","taxon")) %>% 
  merge(pirata_stations,by = "id")

pirata_test <- pirata_output %>% 
  mutate(micro = TRUE) %>% 
  select(cruise,station,bottle,micro) %>% 
  group_by(cruise,station,bottle,micro) %>% 
  summarize_all(median) %>% 
  merge(bottle_data %>% mutate(pig = T),by=c("cruise","station","bottle"),
        all.x=T,all.y=T) %>% 
  filter(cruise == "PIRATA2023")%>% 
  select(cruise,station,bottle,pig,micro)

# ggplot(tonga_output,
#        aes(x = log10(biovolume), y = common_name,fill=common_name)) + 
#   geom_density_ridges(rel_min_height = 0.005)
data.table::fwrite(pirata_output,
                   "phytofloat_nick/microscopy/uniformData/PIRATA_MICRO_PROC.csv")

#####PERLE#####
#PERLE has really complete data as well!
perles_counts <- readxl::read_excel("phytofloat_nick/microscopy/data/PERLES_MICRO.xlsx",sheet=2,skip=6)[,c(1:138)]
perles_names <- readxl::read_excel("phytofloat_nick/microscopy/data/PERLES_MICRO.xlsx",sheet=2)[5,c(1:138)]
perles_common <- unlist(perles_names,use.names = F)
perles_common <- zoo::na.locf(perles_common,fill="extend",na.rm=F)
perles_taxa <- colnames(perles_counts)
perles_common_taxa <- data.frame(common_name = perles_common,
                                 taxon = perles_taxa)

perles_counts <- perles_counts %>% 
  gather(taxon, cells_L,"Black particles ( /l)":"Microalgal colony ( /l)") %>% 
  dplyr::select(id,taxon,cells_L) %>% 
  merge(perles_common_taxa,by="taxon",all.x = T, all.y = T) %>% 
  filter(!is.na(id))

perles_counts$taxon<-gsub("\\s*\\( /l\\)\\s*","",perles_counts$taxon)
perles_counts$taxon<-gsub("\\s*\\(cells/l\\)\\s*","",perles_counts$taxon)
perles_counts$taxon<-gsub("\\s*\\(puffs/l\\)\\s*","",perles_counts$taxon)
perles_counts$taxon<-gsub("\\s*\\(chains/l\\)\\s*","",perles_counts$taxon)
perles_counts$taxon<-gsub("\\s*\\(Filaments/l\\)\\s*","",perles_counts$taxon)
perles_counts$taxon<-gsub("\\s*\\(filament/l\\)\\s*","",perles_counts$taxon)
perles_counts$taxon<-gsub("\\s*\\(# of cell)\\s*","",perles_counts$taxon)


perles_stations <- data.frame(id = unique(perles_counts$id)) %>% 
  mutate(cruise = paste0("PERLE_",gsub("[^0-9]","",str_split(id,"_",simplify=T)[,1]))) %>% 
  group_by(cruise,id) %>% 
  mutate(station = as.numeric(gsub("[^0-9]","",str_split(id,"_",simplify=T)[,2])),
         bottle = as.numeric(gsub("[^0-9]","",str_split(id,"_",simplify=T)[,3]))) %>% 
  arrange(cruise,station,bottle) %>% 
  group_by(cruise,station) %>% 
  mutate(bottle = bottle_matcher(input_cruise = cruise,
                                 input_station = station,
                                 input_bottle = bottle,
                                 pig_data=bottle_data,
                                 threshold = 3))

perles_meas <- readxl::read_excel("phytofloat_nick/microscopy/data/PERLES_MICRO.xlsx",sheet=3,skip=4) %>% 
  dplyr::select(id,taxon,shape,formula,
         length_1 = "Length(l1)µm",length_2 = "Length(l2)µm", width = "Width(w)µm", height = "Height(h)µm", 
         diam_1 = "Diameter(d1)µm", diam_2 = "Diameter(d2)µm",biovolume ="Calculated _volume_µm3") %>% 
  group_by(id,taxon,shape,formula) %>% 
  summarize_all(median,na.rm=T)


perles_output <- perles_meas %>% 
  merge(perles_counts,by=c("id","taxon")) %>% 
  merge(perles_stations,by="id") %>% 
  mutate(station = as.character(station)) %>% 
  filter(!id %in% c("P2_000_18","P2_003_07","P2_003_13",
                    "P2_024_02"))

perles_output <- perles_output %>%
  mutate(common_name = NA) %>% 
  dplyr::select(cruise,station,bottle,common_name, taxon,shape,cells_L,formula,
         length_1,length_2,width,height,diam_1,diam_2,biovolume) 
                    

perles_test <- perles_output %>% 
  mutate(micro = TRUE) %>% 
  select(cruise,station,bottle,micro) %>% 
  group_by(cruise,station,bottle,micro) %>% 
  summarize_all(median) %>% 
  merge(bottle_data %>% mutate(pig = T),by=c("cruise","station","bottle"),
        all.x=T,all.y=T) %>% 
  filter(grepl("PERLE",cruise)) %>% 
  select(cruise,station,bottle,pig,micro)

data.table::fwrite(perles_output,
                   "phytofloat_nick/microscopy/uniformData/PERLES_MICRO_PROC.csv")

#####BOUSSOLE#####
#BOUSSOLE has no bioovolume data and "only" two dimensions for each observation; it also does not include bottle numbers,
#which necessitates matching pigment data by depth first
bouss_counts <- readxl::read_excel("phytofloat_nick/microscopy/data/BOUSSOLE_MICRO_COUNTS.xlsx",sheet = 1)
bouss_formulas <- readxl::read_excel("phytofloat_nick/microscopy/data/bouss_formulas.xlsx",sheet = "Formula") %>% 
  rename(shape = 'Geometric shape',formula = Formula)

bouss_hidden_dim <- read_excel("phytofloat_nick/fpFiles/Data_to_share/Boussole/microscopy_bouss/Taxon_Geometric_shape.xlsx",sheet = 1)  %>% 
  rename(shape = 'Geometric shape', hidden_dim = 'Hidden dimension (HD) estimation')


sample_number <- unlist(bouss_counts[6,],use.names = F)
sample_number <- sample_number[!is.na(sample_number)]
sample_number <- rep(sample_number[!is.na(sample_number)],each=3)

depths <- unlist(bouss_counts[8,],use.names = F)
depths <- as.numeric(depths[!is.na(depths)])
depths <- rep(depths[!is.na(depths)],each=3)

bouss_bottles <-bottle_data%>% 
  filter(cruise == "BOUSSOLE") %>% 
  select(station,DEPTH,bottle) 

#####################

outputData <- data.frame()
for(i in unique(sample_number)){
  print(i)
  current_station = str_split(i,"-",simplify = T)[1]
  pf_bottle = str_split(i,"-",simplify = T)[2]
  current_depth = unique(depths[sample_number==i])
  
  #Rade stations are labeled differently across datasets, and so have to be considered indipendently
  if(grepl("Rade",current_station)){
    current_station = "RADE"
    current_bottle = bouss_bottles %>% filter(grepl("RADE",station)) %>%  mutate(depth = abs(DEPTH - current_depth))
    current_bottle = as.numeric(current_bottle$bottle[which.min((current_bottle$depth))])
  } else{
    current_station = as.numeric(str_extract(current_station,"\\d+"))
    current_bottle = bouss_bottles %>% filter(station==current_station) %>% mutate(depth = abs(DEPTH - current_depth))
    current_bottle = as.numeric(current_bottle$bottle[which.min((current_bottle$depth))])
    if(!current_station %in% bouss_bottles$station){
      current_bottle = NA
    }
  }

  indices = which(sample_number == i) + 5
  liveCells = bouss_counts[10:150,c(1:5,indices[1:3])] %>% mutate(rep = "LIVE")
  colnames(liveCells) = c("common_name","class","order","taxon","note","count","area","cells_L","rep")
  #deadCells = bouss_counts[10:150,c(1:5,indices[4:6])] %>% mutate(rep = "DEAD")
  #colnames(deadCells) = c("common_name","class","order","taxon","note","count","area","cells_L","rep")
  
  tempData <- liveCells %>% 
    mutate(cruise = "BOUSSOLE",
           id = i,
           station = current_station,
           bottle = current_bottle,
           pf_bottle = pf_bottle,
           depth = current_depth,
           cells_L=as.numeric(cells_L))
  
  outputData <- rbind(outputData,tempData) 
}

outputData$taxon<-gsub("\\s*\\(# of cells\\)\\s*","",outputData$taxon)
outputData$taxon<-gsub("\\s*\\(# of colonies\\)\\s*","",outputData$taxon)
outputData$taxon<-gsub("\\s*\\(# of filaments\\)\\s*","",outputData$taxon)
outputData$taxon<-gsub("\\s*\\(#\\)\\s*","",outputData$taxon)

bouss_meas <- readxl::read_excel("phytofloat_nick/microscopy/data/BOUSSOLE_MICRO_MEASURE.xlsx",sheet = 1) %>% 
  select(id,common_name,taxon,phylum,class,order,shape,height = hl1, diam_1 = d) %>% 
  group_by(id,common_name,phylum,class,order,taxon,shape) %>% 
  mutate(height = as.numeric(height),
         diam_1 = as.numeric(diam_1))

bouss_meas$id[grep("Rade",bouss_meas$id)]<-str_remove(bouss_meas$id[grep("Rade",bouss_meas$id)],pattern = "PF")

bouss_output <- bouss_meas %>% 
  merge(outputData %>% select(-common_name),by=c("id","taxon"))%>%
  select(cruise,station,bottle,pf_bottle,common_name, taxon,shape,cells_L,height,diam_1) %>% 
  group_by(cruise,station,bottle,shape) %>% 
  mutate(length_1 = NA, length_2 = NA,
         width = NA, diam_2 = NA,formula=NA) 

bouss_output <- boussoleBiovolumes(bouss_output)

bouss_test <- bouss_output %>% 
  ungroup() %>% 
  mutate(micro = TRUE) %>% 
  select(cruise,station,bottle,pf_bottle,micro) %>% 
  distinct() %>% 
  merge(bottle_data %>% mutate(pig = T),by=c("cruise","station","bottle"),
        all.x=T,all.y=T) %>% 
  filter(cruise == "BOUSSOLE") %>% 
  select(cruise,station,bottle,pf_bottle,pig,micro,depth=DEPTH) %>% 
  arrange(station,pf_bottle)

data.table::fwrite(bouss_output,
                   "phytofloat_nick/microscopy/uniformData/BOUSSOLE_MICRO_PROC.csv")

#####SOCLIM#####
#SOCLIM only has biovolumes
soclim_bio <- read.csv("phytofloat_nick/bioData/SOCLIM_BIO.csv") %>% 
  mutate(bio = T)

#The first row contains sample dilutions. Cells-L should be adjusted accordingly.
soclim_fov <- read.csv("phytofloat_nick/microscopy/data/SOCLIM_MICRO.csv")[1,] %>% 
  gather(id,fov,O22_21:TB1) %>% 
  select(id,fov)

soclim_counts <- read.csv("phytofloat_nick/microscopy/data/SOCLIM_MICRO.csv")[-1,] %>% 
  rename(taxon = Species, biovolume = "Biovolume..µm3.") %>% 
  #select(-Class) %>% 
  gather(id,cells_L,O22_21:TB1) %>% 
  group_by(id) %>% 
  mutate(cruise = "SOCLIM",
         biovolume = as.numeric(biovolume),
         common_name = NA,
         shape = NA,formula=NA,
         height = NA,width = NA,
         length_1=NA,length_2=NA,
         diam_1 = NA,diam_2=NA) %>% 
  merge(soclim_fov,by="id") %>% 
  mutate(cells_L = (cells_L/fov)*100) %>% 
  select(-fov)

#This is tricky; sometimes the bottle is following the first hyphen, sometimes
#it's following the third hyphen (while the value after the second hyphen is
#still used as part of the station name in other files
#The station is always the first value
soclim_id = unique(soclim_counts$id)
soclim_split_id = str_split(soclim_id,"_",simplify = T)
#If the third value is empty, the second value is part of the station name
#If the third value is not empty, it corresponds to the bottle
soclim_station = soclim_split_id[,1]
soclim_station[soclim_split_id[,3]!=""] = paste(soclim_split_id[,1][soclim_split_id[,3]!=""],soclim_split_id[,2][soclim_split_id[,3]!=""],sep="_")

#Convert SOCLIM station to numeric values
# soclim_station_factor = as.factor(soclim_station)
# soclim_station_levels = levels(soclim_station_factor)
# soclim_station_num<-unclass(soclim_station_factor)

soclim_bottle = soclim_split_id[,2]
soclim_bottle[soclim_split_id[,3]!=""] = soclim_split_id[,3][soclim_split_id[,3]!=""]

soclim_stations <- data.frame(id = soclim_id,
                              cruise = "SOCLIM",
                              station=soclim_station,
                              bottle=as.numeric(soclim_bottle))

soclim_output <- soclim_counts %>% 
  ungroup() %>% 
  #The SOCLIM data is not in the pigment file, so no neeed to do the bottle matching part
  merge(soclim_stations,by=c("cruise","id")) %>% 
  select(-id) %>% 
  #Remove stations not included in Rembauville 2017
  filter(!station %in% c("O22","O24","TB1"))
         
########PREPEARE GENUS CLASSIFICATIONS
most_freq_common<-function(x){
  #Generates list of common names for a given genus
  common_temp <- tolower(comp_data$common_name[grep(x,comp_data$genus)])
  # if(all(is.na(common_temp))){
  #   return(NA)
  # }
  u <- unique(common_temp)
  u <- u[!is.na(u)]
  tab <- tabulate(match(common_temp, u))
  return(u[tab==max(tab)])
}



comp_data <- rbind(bouss_output,oiso_output,perles_output,tonga_output,meio_output,de_output,pirata_output,soclim_output,ce_output,kebbab_output) %>% 
  group_by(taxon) %>% 
  mutate(genus = str_split(taxon," ",simplify = T)[1]) %>% 
  ungroup() %>% 
  select(-id,-date,-depth,-pf_bottle,-Class)

taxo_data <- comp_data %>% 
  group_by(taxon,genus) %>% 
  #The summarize step should result in a data frame containing taxon, genus, common name for each taxon
  summarize(common_name = most_freq_common(unique(genus))) %>% 
  ungroup() 


taxo_data$common_name[grep("oligotrichs",taxo_data$common_name)] = "ciliates"
taxo_data$common_name[grep("Strombidinium",taxo_data$genus)] = "ciliates"
taxo_data$common_name[grep("Codonella",taxo_data$genus)] = "ciliates"
taxo_data$common_name[grep("Cymatocylis",taxo_data$genus)] = "ciliates"
taxo_data$common_name[grep("Dictyocycsta",taxo_data$genus)] = "ciliates"
taxo_data$common_name[grep("Strombidinium",taxo_data$genus)] = "ciliates"

taxo_data$common_name[grep("Coccolithophorids",taxo_data$common_name)] = "coccolithophores"

taxo_data$common_name[grep("Triceratium",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Licmophora",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Amphora",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Eunotogramma",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Fragilaria",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Manguinea",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Membraneis",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Navicula",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Banquisia",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Odontella",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Ddissodinium",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Diatom",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("diatom",taxo_data$common_name)] = "diatoms"
taxo_data$common_name[grep("Pseudosolenia",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("Actinocyclus",taxo_data$genus)] = "diatoms"
taxo_data$common_name[grep("centric",taxo_data$taxon)] = "diatoms"

taxo_data$common_name[grep("Dinoflagellate",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Gonyaulacales",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Ceratocorys",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Diplopsalis",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Gonyaulax",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Ostreopsis",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Oxyphysis",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Pelagodinium",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Peridiniopsis",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Peridinium",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Preperidinium",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Actiniscus",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Centrodinium",taxo_data$genus)] = "dinoflagellates"
taxo_data$common_name[grep("Ceratoperidinium",taxo_data$genus)] = "dinoflagellates"

taxo_data$common_name[grep("otherFlagellates",taxo_data$common_name)] = "flagellates"
taxo_data$common_name[grep("Phaeo",taxo_data$taxon)] = "phaeocystis"


####TOTAL FILE####
biovolumes <- comp_data %>% 
  filter(cells_L > 0) %>% 
  select(-common_name,-genus) %>% 
  rename(biovolume_cell = biovolume) %>% 
  #filter(taxon == "Chaetoceros spp.")
  group_by(cruise,taxon) %>% 
  summarize(biovolume_cell = mean(biovolume_cell,na.rm=T))

counts <- comp_data %>% 
  filter(cells_L > 0) %>% 
  group_by(cruise,station, bottle, taxon) %>% 
  summarize(cells_L = median(cells_L,na.rm=T)) 
  
diversity <- comp_data %>% 
  mutate(ID = paste(cruise,station,bottle,sep="-")) %>% 
  filter(cells_L > 0) %>% 
  group_by(ID,cruise,station, bottle) %>% 
  summarize(diversity = diversity(cells_L,index="shannon"),
            counts = length(unique(taxon))) %>% 
  ungroup() %>% 
  select(-ID)


total_biovolume <- counts %>% 
  merge(biovolumes, by = c("cruise","taxon"))%>% 
  merge(taxo_data, by = "taxon") %>% 
  #Calculate biovolume as product of biovolume per cell and cells per L
  mutate(biovolume = case_when(common_name == "silicoflagellates" ~ 3288*cells_L,
                               common_name == "phaeocystis" ~ 15 * cells_L,
                               TRUE ~ biovolume_cell*cells_L)) 

total_carbon <- total_biovolume %>% 
  # group_by(cruise,common_name,station,bottle) %>% 
  # #mutate(N = n())
  # #filter(taxon == "Chaetoceros spp.")
  # summarize(biovolume = sum(biovolume,na.rm=T)) %>% 
  mutate(C = case_when(common_name == "ciliates" ~ (0.216 * (biovolume**0.939))/1e6,
                       common_name == "diatoms" ~ (0.117 * (biovolume**0.881))/1e6,
                       common_name == "dinoflagellates" ~ (0.760 * (biovolume**0.819))/1e6,
                       #common_name == "phaeocystis" ~ biovolume/1e6,
                       common_name == "silicoflagellates" ~ (0.261 * (biovolume**0.860))/1e6,
                       TRUE ~ 0.760 * (biovolume**0.819)/1e6),
         C2 = case_when(biovolume_cell < 3000 ~ (0.216 * (biovolume**0.939))/1e6,
                        biovolume_cell >= 3000 ~ (0.261 * (biovolume**0.860))/1e6,
                        common_name == "ciliates" ~ (0.679 * (biovolume**0.841))/1e6,
                        common_name == "diatoms" ~ (0.288 * (biovolume**0.881))/1e6,
                        # common_name == "diatoms" & biovolume_cell >= 3000 ~ (0.288 * (biovolume**0.811))/1e6,
                        # common_name == "diatoms" & biovolume_cell < 3000 ~ (0.12 * (biovolume**0.881))/1e6,
                        common_name == "dinoflagellates" ~ (0.443 * (biovolume**0.864))/1e6),
         common_name = case_when(common_name %in% c("ciliates","diatoms",
                                                   "dinoflagellates","silicoflagellates","phaeocystis") ~ common_name,
                                 #grepl("Phaeoc",taxon) ~ "Phaeocystis",
                                TRUE ~ "others")) %>% 
  group_by(cruise,common_name,station,bottle) %>% 
  # #mutate(N = n())
  # #filter(taxon == "Chaetoceros spp.")
  summarize(C = sum(C,na.rm=T),
            C2 = sum(C2,na.rm=T)) %>% 
  filter(!is.na(C)) %>% 
  #Group and integrate to ensure single value taxa classified as "others"
  pivot_wider(names_from = common_name, values_from = c(C,C2)) %>% 
  merge(diversity,by=c("cruise","station","bottle"))

data.table::fwrite(total_carbon,
       "phytofloat_nick/microscopy/uniformData/micro_comp.csv")