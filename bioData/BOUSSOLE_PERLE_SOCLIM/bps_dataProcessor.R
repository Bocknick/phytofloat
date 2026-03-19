orig_perle <- read.csv("/Users/nicholasbock/Projects/phytofloat/bioData/perles_origData.csv") %>% 
  mutate(CHL_470 = (CHL_MED - CHL_DRK) * CHL_SLP,
         BBP_700 = (BBP_MED - BBP_DRK) * BBP_SLP,
         DATE = ymd(paste(YEAR,MONTH,DAY,sep="-"))) %>% 
  select(CRUISE,PRES=PRESSURE,DATE,CHL_470,BBP_700)

outputFile<-read.csv("/Users/nicholasbock/Projects/phytofloat/bioData/BOUSSOLE_PERLE_SOCLIM/soclim_boussole_perle.csv") %>% 
  rename(DATE = date,PRES = pressure,CRUISE=cruise) %>% 
  mutate(DATE = as.Date(DATE),
         PRES = round(PRES,0)) %>% 
  rename(CHL_470 = chl, BBP_700 = bbp, CSTAR = cp,
         CHL_CP = chl_cp, BBP_CP = bbp_cp, CHL_BBP=chl_bbp)

stationData<-read.csv("/Users/nicholasbock/Projects/phytofloat/bioData/BOUSSOLE_PERLE_SOCLIM/training_perle_boussole.csv") %>% 
  select(CRUISE = cruise, LOC_ID, BOTTLE, DATE = date,DEPTH_BIN = depth_id,PRES = pressure) %>% 
  mutate(DATE = as.Date(DATE),
         PRES = round(PRES,0))

outputFile <- outputFile %>% 
  merge(stationData, by = c("DATE","PRES","CRUISE"),all.x=T) %>% 
  filter(CRUISE != "soclim")

data.table::fwrite(outputFile,
                   "/Users/nicholasbock/Projects/phytofloat/bioData/BOUSSOLE_PERLE_SOCLIM.csv")

