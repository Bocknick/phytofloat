###################################################################
#PHASE 4: SIZE-FRACTIONATED CARBON + HYDROGRAPHY/OPTICS DELIVERABLE
###################################################################
#Extracts the analysis-ready subset from the rebuilt master table:
#pico-, nano- and microphytoplankton carbon (µg C/L) merged with temperature, salinity,
#depth, CHL_470, BBP_700 and CP, complete cases only.
#
#Input : phytofloat_nick/phytofloatData_rebuilt.csv  (written by dataOrganizer.R)
#Output: phytofloat_nick/sizeclass_carbon_ctd.csv
#        phytofloat_nick/sizeclass_carbon_ctd_SUMMARY.csv   (per-cruise counts)
#Dictionary: phytofloat_nick/sizeclass_carbon_ctd_DICTIONARY.md
#
#NOTE ON PHASE 3: CTD_data/profileOpticsExtract.R validated the profile->bottle optics
#interpolation (Ascent R2 = 0.998/0.983/0.983 for CHL_470/BBP_700/CP) but found the
#recoverable pool to be ONE row, and 2 of its 3 candidate fills would have overwritten
#QC-rejected (negative) raw measurements. Per its step-9 recommendation the profile optics
#are NOT coalesced in here - every optical value below is the bottle value from
#getBioData(). There are therefore no *_SRC provenance columns.
#
#Run with the working directory set to the PARENT of this repo, as with every other script:
#  setwd("C:/Users/petit/Documents"); source("phytofloat_nick/buildSizeClassDataset.R")
###################################################################

library(tidyverse)
library(vroom)

Sys.setenv(VROOM_USE_ALTREP_CHR = "false")

EXPECTED_ROWS <- 210   #baseline measured from the committed CSV, see PLAN Phase 2/3

#The nine columns the deliverable is defined on. Complete cases across these.
NEED <- c("pico_C","nano_C","micro_C","TEMP","PSAL","DEPTH","CHL_470","BBP_700","CP")

master <- vroom("phytofloat_nick/phytofloatData_rebuilt.csv", show_col_types = F, progress = F)
print(paste0("read phytofloatData_rebuilt.csv: ",nrow(master)," rows x ",ncol(master)," cols"))

###################################################################
#COLUMN SELECTION
#Keys and position first, then the size classes, then the co-located measurements,
#then free context (biome / DEPTH_BIN / CLASS) and POC for sanity-checking.
###################################################################
dataset <- master %>%
  ungroup() %>%
  dplyr::select(CRUISE, STATION, BOTTLE, DEPTH, DATE, LAT, LON,
                pico_C, nano_C, micro_C, phyto_C,
                TEMP, PSAL, CHL_470, BBP_700, CP,
                biome, DEPTH_BIN, CLASS, POC)

###################################################################
#FILTER - complete cases only (decision 4 of the plan)
#NAB drops out here on its own: it has no cytometry at all, so pico_C/nano_C are always NA.
###################################################################
nabBefore <- sum(dataset$CRUISE == "NAB")
dataset <- dataset %>% filter(if_all(all_of(NEED), ~ !is.na(.)))
print(paste0("complete cases on the 9 required columns: ",nrow(dataset)," rows"))
print(paste0("NAB rows in the master table: ",nabBefore,
             "; surviving the filter: ",sum(dataset$CRUISE == "NAB"),
             " (no cytometry, so it can never form a complete row)"))

#phyto_C is pico_C + nano_C + micro_C with no na.rm, so it is non-NA by construction here.
#Asserted rather than assumed - if it ever fires, the carbon block upstream has changed.
stopifnot(!any(is.na(dataset$phyto_C)))

###################################################################
#GRAIN - declare it explicitly, and assert it
#Phase 2c found duplicate CRUISE/STATION/BOTTLE keys in the master table. They survive
#into the deliverable: TONGA_2019 station "5" was never split into "5_11"/"5_TW12", so one
#bottle number maps to two casts at two depths. Both rows carry IDENTICAL cytometry - the
#merge fanned one measurement onto two bottles, and one of the two is attributed to the
#wrong cast. Halving the double-counted sums (Phase 2c) fixed the magnitude; it did not
#decide which row the measurement belongs to.
#
#So CRUISE/STATION/BOTTLE is NOT the grain. CRUISE/STATION/DEPTH is, and it is unique.
#The affected rows are flagged with BOTTLE_AMBIGUOUS rather than dropped, so a downstream
#user can filter them out without having to rediscover the problem.
###################################################################
mkKey <- function(d, cols){
  do.call(paste, c(lapply(cols, function(cc) format(d[[cc]], trim = TRUE)), sep = "|"))
}

GRAIN     <- c("CRUISE","STATION","DEPTH")
ALT_GRAIN <- c("CRUISE","STATION","BOTTLE")

dupAlt <- sum(duplicated(mkKey(dataset, ALT_GRAIN)))
dupKey <- sum(duplicated(mkKey(dataset, GRAIN)))
print(paste0("duplicate ",paste(ALT_GRAIN,collapse="/")," keys: ",dupAlt))
print(paste0("duplicate ",paste(GRAIN,collapse="/")," keys: ",dupKey))

if(dupAlt > 0){
  print(paste0("GRAIN NOTE: CRUISE/STATION/BOTTLE is not unique (",dupAlt,
               " duplicated keys). Declared grain is CRUISE/STATION/DEPTH."))
  offenders <- dataset %>% group_by(CRUISE,STATION,BOTTLE) %>% filter(n() > 1) %>%
    ungroup() %>% arrange(CRUISE,STATION,BOTTLE,DEPTH)
  print(as.data.frame(offenders %>%
    dplyr::select(CRUISE,STATION,BOTTLE,DEPTH,DATE,pico_C,nano_C,micro_C)))
}
#The declared grain must be unique - this is a hard stop, not a warning.
stopifnot(dupKey == 0)

dataset <- dataset %>%
  group_by(CRUISE,STATION,BOTTLE) %>%
  mutate(BOTTLE_AMBIGUOUS = n() > 1) %>%
  ungroup() %>%
  arrange(CRUISE,STATION,DEPTH)

print(paste0("rows flagged BOTTLE_AMBIGUOUS: ",sum(dataset$BOTTLE_AMBIGUOUS)))

###################################################################
#VERIFICATION - zero NAs in the required columns, and the row count reconciles
###################################################################
naCounts <- sapply(NEED, function(nm) sum(is.na(dataset[[nm]])))
print("NA counts in the required columns (all must be 0):")
print(naCounts)
stopifnot(all(naCounts == 0))

print(paste0("row count: ",nrow(dataset),"  (expected ",EXPECTED_ROWS,")"))
if(nrow(dataset) != EXPECTED_ROWS){
  print(paste0("ROW COUNT DEVIATION: ",nrow(dataset) - EXPECTED_ROWS,
               " rows vs the plan baseline - explain before use"))
}

perCruise <- dataset %>%
  group_by(CRUISE) %>%
  summarize(n_bottles = n(),
            n_stations = length(unique(STATION)),
            n_with_POC = sum(!is.na(POC)),
            n_ambiguous_bottle = sum(BOTTLE_AMBIGUOUS),
            depth_min = min(DEPTH), depth_max = max(DEPTH),
            date_min = min(DATE), date_max = max(DATE),
            .groups = "drop")
print("per-cruise row counts:")
print(as.data.frame(perCruise))

#Range table - a cheap unit check. Carbon must be plausible against co-located POC.
print("column ranges:")
for(nm in c("pico_C","nano_C","micro_C","phyto_C","TEMP","PSAL","DEPTH",
            "CHL_470","BBP_700","CP")){
  v <- dataset[[nm]]
  print(sprintf("%-9s min %12.5g  median %12.5g  max %12.5g", nm,
                min(v), median(v), max(v)))
}

###################################################################
#STATED CAVEAT, NOT A REPAIR (flagged by Phase 2 for the dictionary)
#Phytoplankton carbon cannot physically exceed total POC, but it does on a substantial
#fraction of bottles. This is a property of the committed method - the fixed
#15 pg C/cell nanoeukaryote factor is too coarse for at least some cruises - and it
#reproduces exactly, so it is reported here rather than corrected.
###################################################################
withPOC <- dataset %>% filter(!is.na(POC), POC > 0)
print(paste0("bottles with co-located POC: ",nrow(withPOC)," of ",nrow(dataset)))
if(nrow(withPOC) > 0){
  print(sprintf("median phyto_C/POC = %.3f;  phyto_C > POC on %.1f%% of them;  nano_C > POC on %.1f%%",
                median(withPOC$phyto_C/withPOC$POC),
                100*mean(withPOC$phyto_C > withPOC$POC),
                100*mean(withPOC$nano_C  > withPOC$POC)))
}

###################################################################
#WRITE
###################################################################
data.table::fwrite(dataset, "phytofloat_nick/sizeclass_carbon_ctd.csv")
data.table::fwrite(perCruise, "phytofloat_nick/sizeclass_carbon_ctd_SUMMARY.csv")
print("wrote phytofloat_nick/sizeclass_carbon_ctd.csv")
print("wrote phytofloat_nick/sizeclass_carbon_ctd_SUMMARY.csv")
print("see sizeclass_carbon_ctd_DICTIONARY.md for units and provenance")
