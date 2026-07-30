#Phase 3 -- interpolate profile-resolution optics onto bottle depths.
#Expects the working directory to be the PARENT of this repo (see run_pipeline.R).
#
#Three things had to be resolved from the data before this could work; all three
#contradict what the plan assumed, so they are recorded here.
#
#1. The *_FULL_VER2.txt station column is a CAST id, not a station. CE22 has "001"/"011",
#   DARKEDGE has "2105002", TONGA has "002". These do NOT match the canonical stations in
#   FINAL_DATA_REFINE.csv ("3","110","5") -- the plan's hypothesis that the FULL files are
#   "the same REFINE family and should already match" is wrong; they have exactly the same
#   mismatch already documented for CTD_data/compiled_data.csv.
#   The crosswalk is *_HPLC_VER2.txt + *_VER2.txt, which are ROW-ALIGNED pairs: the HPLC
#   row carries canonical Cruise/Station/Bottle, the VER2 row carries the cast id in its
#   Station column. Verified row-for-row on all 7 cruises by checking that HPLC Depth_m
#   equals VER2 Presssion_Bottle (686/686 rows match to 1e-6).
#
#2. No chi conversion is needed. data_BETA700* and the bbp700* columns that getBioData
#   consumes are the SAME quantity in the same units -- verified by an exact equality, not
#   a regression: FINAL_DATA_REFINE.csv$bbp700v2 == CE22_VER2.txt$BETA700v2ascente
#   bit-for-bit. The 2*pi*ki factor applied to PERLE (importScripts.R:335,365) must NOT be
#   applied here.
#
#3. The bottle optics in FINAL_DATA_REFINE.csv are the ASCENT values, exactly (same check
#   as above -- they match the "...ascente" block, not the descent block). Both casts are
#   interpolated and validated; Descent is REJECTED and only Ascent is written out. The
#   plan's step 2 said to filter INFO == "Descent" for continuity with
#   generating_script.R:19, but that script was extracting T/S/O2, not matching bottle
#   optics. Measured on 596-620 co-located bottles, Descent gives CHL_470 R2 0.62 with
#   slope 0.57, while Ascent gives R2 0.998 with slope 1.00. Using Descent would inject a
#   ~40% low bias in CHL_470.
#
#Caveat on that validation: it is partly circular. The bottle values in FINAL_DATA_REFINE
#were themselves extracted from these profiles at bottle pressure, so R2 = 0.998 proves this
#script reproduces the author's extraction procedure -- it is not independent evidence of
#accuracy. It does establish that where a sensor exists, the profile-to-bottle mapping is
#exact, which is what the fallback relies on.
#
#Bottle depth vs profile pressure: the plan flagged a metres-vs-dbar mismatch. It does not
#arise here. HPLC Depth_m IS the bottle pressure (it is identical to VER2's
#Presssion_Bottle), so interpolation happens in dbar on both sides and no gsw conversion is
#needed.

library(tidyverse)
library(vroom)
library(data.table)

TOL_DZ <- 2   #reject an interpolated value if the nearest profile sample is >2 dbar away

file_prefix <- c("CE22","DARK","KEBB","MEIO","OISO","PIRA","TONG")

#-----------------------------------------------------------------------------------------
# 1. Crosswalk: canonical cruise/station/bottle -> cast id
#-----------------------------------------------------------------------------------------
xw_list <- list()
for(i in 1:length(file_prefix)){
  print(paste("crosswalk:",file_prefix[i]))
  hplcFile <- read.csv(paste0("phytofloat_nick/CTD_data/",file_prefix[i],"_HPLC_VER2.txt"))
  ver2File <- read.csv(paste0("phytofloat_nick/CTD_data/",file_prefix[i],"_VER2.txt"),
                       check.names = FALSE)

  #Row alignment is the whole basis of the crosswalk, so assert it rather than trust it
  stopifnot(nrow(hplcFile) == nrow(ver2File))
  stopifnot(all(abs(as.numeric(hplcFile$Depth_m) - as.numeric(ver2File[[2]])) < 1e-6))

  #Also carry the RAW ascent bottle optics, coalesced the same way but BEFORE the <=0 filter
  #that getBioData() applies frame-wide at importScripts.R:387. This is what distinguishes
  #"the sensor was not on this cast" (raw is NA) from "the author measured it and QC threw it
  #out for being negative" (raw <= 0). Only the first kind is legitimately fillable.
  cf <- function(...){
    cols <- list(...)
    out <- as.numeric(ver2File[[cols[[1]]]])
    for(nm in cols[-1]){
      alt <- as.numeric(ver2File[[nm]])
      out[is.na(out)] <- alt[is.na(out)]
    }
    return(out)
  }
  xw_list[[i]] <- data.frame(cruise      = as.character(hplcFile$Cruise),
                             station     = as.character(hplcFile$Station),
                             bottle      = as.character(hplcFile$Bottle),
                             sample_code = as.character(hplcFile$Sample_code),
                             bottle_pres = as.numeric(hplcFile$Depth_m),
                             station_id  = as.character(ver2File[[1]]),
                             raw_CHL_470 = cf("chl470v2ascente","chl470v1ascente","chl470remascente"),
                             raw_BBP_700 = cf("BETA700v2ascente","BETA700v1ascente","BETA700remascente"),
                             raw_CP      = cf("cstarascente","croverascente"),
                             stringsAsFactors = FALSE)
}
crosswalk <- do.call(rbind,xw_list)

#Same per-cruise key fixups getBioData() applies at importScripts.R:309-321
#TONGA station 5 has multiple casts
crosswalk$station[crosswalk$cruise == "TONGA_2019" & grepl("J4",crosswalk$sample_code)] = "5_11"
crosswalk$station[crosswalk$cruise == "TONGA_2019" & grepl("TW12",crosswalk$sample_code)] = "5_TW12"
#OISO stations have an "O" prefix to remove
crosswalk$station[crosswalk$cruise == "OISO_33"] = str_remove(string = crosswalk$station[crosswalk$cruise == "OISO_33"],
                                                              pattern = "O")
#DARK_EDGE 500 has a "DE" prefix to remove
crosswalk$station[crosswalk$cruise == "DARK_EDGE"] = str_remove(string = crosswalk$station[crosswalk$cruise == "DARK_EDGE"],
                                                                 pattern = "DE")
#DARK_EDGE bottles are from the last two values in the bottle column
crosswalk$bottle[crosswalk$cruise == "DARK_EDGE"] = substr(crosswalk$bottle[crosswalk$cruise == "DARK_EDGE"],
                                                            start = 4, stop = 10)
#Rename Exploration Monaco
crosswalk$cruise[grep("Exp",crosswalk$cruise)] = "MEIO2022"

crosswalk$bottle <- suppressWarnings(as.numeric(crosswalk$bottle))
crosswalk <- crosswalk %>% filter(!is.na(bottle), !is.na(bottle_pres))

print(paste("crosswalk rows:",nrow(crosswalk),
            "| casts:",length(unique(crosswalk$station_id))))

#-----------------------------------------------------------------------------------------
# 2. Profile optics
#-----------------------------------------------------------------------------------------
prof_cols <- c("INFO","Cruise","Station","Station_id","Pressure",
               "data_chl470v1","data_chl470rem","data_chl470v2",
               "data_BETA700v1","data_BETA700v2","data_BETA700rem",
               "data_cstar","data_crover")

prof_list <- list()
for(i in 1:length(file_prefix)){
  print(paste("profiles:",file_prefix[i]))
  prof_list[[i]] <- vroom(paste0("phytofloat_nick/CTD_data/",file_prefix[i],"_FULL_VER2.txt"),
                          col_select = all_of(prof_cols),
                          show_col_types = FALSE, progress = FALSE)
}
profiles <- do.call(rbind,prof_list)

#Same coalescing precedence getBioData() uses at importScripts.R:271-298:
#CHL_470 <- v2 -> v1 -> rem, BBP_700 <- v2 -> v1 -> rem, CP <- cstar -> crover
profiles$CHL_470 = profiles$data_chl470v2
profiles$CHL_470[is.na(profiles$CHL_470)] = profiles$data_chl470v1[is.na(profiles$CHL_470)]
profiles$CHL_470[is.na(profiles$CHL_470)] = profiles$data_chl470rem[is.na(profiles$CHL_470)]

profiles$BBP_700 = profiles$data_BETA700v2
profiles$BBP_700[is.na(profiles$BBP_700)] = profiles$data_BETA700v1[is.na(profiles$BBP_700)]
profiles$BBP_700[is.na(profiles$BBP_700)] = profiles$data_BETA700rem[is.na(profiles$BBP_700)]

profiles$CP = profiles$data_cstar
profiles$CP[is.na(profiles$CP)] = profiles$data_crover[is.na(profiles$CP)]

#getBioData() drops non-positive values frame-wide (importScripts.R:387); do the same to the
#three optical variables so profile and bottle values are filtered identically
profiles$CHL_470[profiles$CHL_470 <= 0] = NA
profiles$BBP_700[profiles$BBP_700 <= 0] = NA
profiles$CP[profiles$CP <= 0] = NA

#Bin and dedup, matching generating_script.R:79-81
prof_binned <- profiles %>%
  filter(INFO %in% c("Ascent","Descent")) %>%
  mutate(pres = round(Pressure,0)) %>%
  group_by(station_id = Station_id, cast = INFO, pres) %>%
  summarize(CHL_470 = median(CHL_470,na.rm=T),
            BBP_700 = median(BBP_700,na.rm=T),
            CP      = median(CP,na.rm=T),
            .groups = "drop") %>%
  arrange(station_id,cast,pres)

print(paste("binned profile rows:",nrow(prof_binned)))

#-----------------------------------------------------------------------------------------
# 3. Interpolate to bottle pressure -- linear, no extrapolation (rule = 1)
#-----------------------------------------------------------------------------------------
interp_at <- function(pres,val,xout){
  ok <- !is.na(pres) & !is.na(val)
  out <- list(v = rep(NA_real_,length(xout)), dz = rep(NA_real_,length(xout)))
  if(sum(ok) >= 2){
    out$v  <- approx(pres[ok],val[ok],xout = xout,rule = 1)$y
    out$dz <- sapply(xout,function(z) min(abs(pres[ok] - z)))
  }
  return(out)
}

res_list <- list()
k <- 0
for(cd in c("Descent","Ascent")){
  castData <- prof_binned %>% filter(cast == cd)
  for(sid in unique(castData$station_id)){
    bottles <- crosswalk[crosswalk$station_id == sid,]
    if(nrow(bottles) == 0) next
    pp <- castData[castData$station_id == sid,]

    chl <- interp_at(pp$pres,pp$CHL_470,bottles$bottle_pres)
    bbp <- interp_at(pp$pres,pp$BBP_700,bottles$bottle_pres)
    cpv <- interp_at(pp$pres,pp$CP,     bottles$bottle_pres)

    k <- k + 1
    res_list[[k]] <- data.frame(cruise = bottles$cruise,
                                station = bottles$station,
                                bottle = bottles$bottle,
                                depth = bottles$bottle_pres,
                                station_id = sid,
                                cast = cd,
                                raw_CHL_470 = bottles$raw_CHL_470,
                                raw_BBP_700 = bottles$raw_BBP_700,
                                raw_CP = bottles$raw_CP,
                                CHL_470_CTD = chl$v, CHL_470_dz = chl$dz,
                                BBP_700_CTD = bbp$v, BBP_700_dz = bbp$dz,
                                CP_CTD      = cpv$v, CP_dz      = cpv$dz,
                                stringsAsFactors = FALSE)
  }
}
interpData <- do.call(rbind,res_list)

#Apply the distance tolerance
interpData$CHL_470_CTD[is.na(interpData$CHL_470_dz) | interpData$CHL_470_dz > TOL_DZ] = NA
interpData$BBP_700_CTD[is.na(interpData$BBP_700_dz) | interpData$BBP_700_dz > TOL_DZ] = NA
interpData$CP_CTD[is.na(interpData$CP_dz) | interpData$CP_dz > TOL_DZ] = NA

print(paste("interpolated rows:",nrow(interpData)))

#-----------------------------------------------------------------------------------------
# 4. Validate against the bottle values before anything downstream uses this
#-----------------------------------------------------------------------------------------
ref <- fread("phytofloat_nick/phytofloatData_rebuilt.csv") %>%
  dplyr::select(cruise = CRUISE, station = STATION, bottle = BOTTLE, DEPTH,
                CHL_470, BBP_700, CP, pico_C, nano_C, micro_C, TEMP, PSAL) %>%
  mutate(station = as.character(station), bottle = as.numeric(bottle)) %>%
  group_by(cruise,station,bottle) %>%
  summarize(across(everything(),~ifelse(all(is.na(.x)),NA_real_,mean(.x,na.rm=T))),
            .groups = "drop")

val <- interpData %>% merge(ref,by = c("cruise","station","bottle"),all.x = TRUE)

fit_stats <- function(obs,pred){
  ok <- !is.na(obs) & !is.na(pred)
  n <- sum(ok)
  if(n < 3) return(data.frame(n = n,R2 = NA,bias = NA,RMSE = NA,slope = NA))
  o <- obs[ok]; p <- pred[ok]
  data.frame(n = n,
             R2    = round(cor(o,p)^2,4),
             bias  = signif(mean(p - o),4),
             RMSE  = signif(sqrt(mean((p - o)^2)),4),
             slope = round(unname(coef(lm(p ~ o))[2]),4))
}

cat("\n================ Phase 3 validation: interpolated vs bottle ================\n")
valTab <- list(); j <- 0
for(cd in c("Descent","Ascent")){
  v <- val %>% filter(cast == cd)
  cat("\n--- cast:",cd,"---\n")
  tab <- rbind(data.frame(var = "CHL_470",fit_stats(v$CHL_470,v$CHL_470_CTD)),
               data.frame(var = "BBP_700",fit_stats(v$BBP_700,v$BBP_700_CTD)),
               data.frame(var = "CP",     fit_stats(v$CP,     v$CP_CTD)))
  print(tab,row.names = FALSE)
  j <- j + 1
  valTab[[j]] <- data.frame(cast = cd,tab)
}
fwrite(do.call(rbind,valTab),"phytofloat_nick/CTD_data/profile_optics_validation.csv")

#Descent is rejected on the numbers above -- see header note 3
PRIMARY_CAST <- "Ascent"

#-----------------------------------------------------------------------------------------
# 5. How many gap rows can this actually fill?
#-----------------------------------------------------------------------------------------
#A "gap row" has all three size classes plus hydrography but is missing >=1 optical variable
gapRows <- ref %>%
  filter(!is.na(pico_C),!is.na(nano_C),!is.na(micro_C),
         !is.na(TEMP),!is.na(PSAL),!is.na(DEPTH)) %>%
  mutate(missing_optics = is.na(CHL_470) + is.na(BBP_700) + is.na(CP)) %>%
  filter(missing_optics > 0)

cat("\n================ Gap-row recovery ================\n")
cat("gap rows (all 3 carbon + T/S/depth, >=1 optic missing):",nrow(gapRows),"\n")

cat("\nper-cruise gap rows and their missing variables:\n")
print(gapRows %>%
        group_by(cruise) %>%
        summarize(rows = n(),
                  no_CHL_470 = sum(is.na(CHL_470)),
                  no_BBP_700 = sum(is.na(BBP_700)),
                  no_CP = sum(is.na(CP))) %>% as.data.frame(),row.names = FALSE)

for(cd in c("Descent","Ascent")){
  g <- gapRows %>%
    merge(interpData %>% filter(cast == cd) %>%
            dplyr::select(cruise,station,bottle,CHL_470_CTD,BBP_700_CTD,CP_CTD),
          by = c("cruise","station","bottle"),all.x = TRUE) %>%
    mutate(still_missing = is.na(coalesce(CHL_470,CHL_470_CTD)) +
                           is.na(coalesce(BBP_700,BBP_700_CTD)) +
                           is.na(coalesce(CP,CP_CTD)))
  cat("\n--- cast:",cd,"--- gap rows a naive fill would complete:",sum(g$still_missing == 0),"\n")
  if(sum(g$still_missing == 0) > 0) print(g %>% filter(still_missing == 0) %>% count(cruise),
                                          row.names = FALSE)
}

#--- Would those fills be legitimate? ---------------------------------------------------
#This is the decisive check, and it overturns the naive count above. A bottle optical value
#is NA in phytofloatData for two very different reasons, and only one of them is a gap this
#script may fill:
#   raw is NA   -> the sensor was not on the cast. The profile has the same hole. Unfillable.
#   raw <= 0    -> the author DID measure it; getBioData() nulled it at importScripts.R:387
#                  for being non-positive. Filling it replaces a rejected measurement with a
#                  value borrowed from neighbouring depths. That is contamination, not recovery.
qcCheck <- gapRows %>%
  merge(interpData %>% filter(cast == PRIMARY_CAST) %>%
          dplyr::select(cruise,station,bottle,station_id,depth,
                        raw_CHL_470,raw_BBP_700,raw_CP,
                        CHL_470_CTD,BBP_700_CTD,CP_CTD),
        by = c("cruise","station","bottle"),all.x = TRUE) %>%
  mutate(naive_complete = is.na(coalesce(CHL_470,CHL_470_CTD)) +
                          is.na(coalesce(BBP_700,BBP_700_CTD)) +
                          is.na(coalesce(CP,CP_CTD)) == 0,
         #a fill is only honest where the bottle value is absent because the raw value is absent
         ok_CHL = is.na(CHL_470) & is.na(raw_CHL_470),
         ok_BBP = is.na(BBP_700) & is.na(raw_BBP_700),
         ok_CP  = is.na(CP)      & is.na(raw_CP),
         qc_CHL = is.na(CHL_470) & !is.na(raw_CHL_470) & raw_CHL_470 <= 0,
         qc_BBP = is.na(BBP_700) & !is.na(raw_BBP_700) & raw_BBP_700 <= 0,
         qc_CP  = is.na(CP)      & !is.na(raw_CP)      & raw_CP      <= 0)

cat("\n--- QC provenance of the naive fills (cast:",PRIMARY_CAST,") ---\n")
nf <- qcCheck %>% filter(naive_complete)
if(nrow(nf) > 0){
  print(nf %>% transmute(cruise,station,bottle,pres = round(depth,2),
                         CHL_470_raw = raw_CHL_470,
                         BBP_700_raw = raw_BBP_700,
                         CP_raw = raw_CP,
                         qc_rejected = qc_CHL + qc_BBP + qc_CP,
                         sensor_absent = ok_CHL + ok_BBP + ok_CP) %>%
          as.data.frame(),row.names = FALSE)
}
cat("\nfills that would OVERWRITE a QC-rejected (non-positive) bottle value:",
    sum(qcCheck$qc_CHL) + sum(qcCheck$qc_BBP) + sum(qcCheck$qc_CP),"\n")
cat("fills over a genuinely absent sensor reading:",
    sum(qcCheck$ok_CHL & !is.na(qcCheck$CHL_470_CTD)) +
    sum(qcCheck$ok_BBP & !is.na(qcCheck$BBP_700_CTD)) +
    sum(qcCheck$ok_CP  & !is.na(qcCheck$CP_CTD)),"\n")
cat("gap rows completed by honest fills only:",
    sum(qcCheck$naive_complete & (qcCheck$qc_CHL + qcCheck$qc_BBP + qcCheck$qc_CP) == 0),"\n")

#Why the rest stay unfilled. Every remaining gap row is explained by the sensor being absent
#from the cast (or the cast not existing at all), not by the interpolation failing -- so no
#tolerance or method change can recover them. Report it explicitly rather than asserting it.
sensorCover <- prof_binned %>%
  filter(cast == PRIMARY_CAST) %>%
  group_by(station_id) %>%
  summarize(n_CHL_470 = sum(!is.na(CHL_470)),
            n_BBP_700 = sum(!is.na(BBP_700)),
            n_CP      = sum(!is.na(CP)),.groups = "drop")

unfilled <- gapRows %>%
  merge(interpData %>% filter(cast == PRIMARY_CAST) %>%
          dplyr::select(cruise,station,bottle,station_id,CHL_470_CTD,BBP_700_CTD,CP_CTD),
        by = c("cruise","station","bottle"),all.x = TRUE) %>%
  merge(sensorCover,by = "station_id",all.x = TRUE) %>%
  mutate(still_missing = is.na(coalesce(CHL_470,CHL_470_CTD)) +
                         is.na(coalesce(BBP_700,BBP_700_CTD)) +
                         is.na(coalesce(CP,CP_CTD))) %>%
  filter(still_missing > 0) %>%
  mutate(reason = case_when(
    is.na(station_id) ~ "no CTD cast for this station in the REFINE files",
    coalesce(n_CHL_470,0L) + coalesce(n_BBP_700,0L) + coalesce(n_CP,0L) == 0 ~ "cast carries no optics at all",
    TRUE ~ "sensor absent from this cast for the missing variable(s)"))

cat("\nunfilled gap rows on the",PRIMARY_CAST,"cast, by reason:\n")
print(unfilled %>% count(cruise,reason) %>% as.data.frame(),row.names = FALSE)
cat("\nprofile sample counts for the casts behind the unfilled rows",
    "(0 = sensor never present):\n")
print(unfilled %>%
        dplyr::select(cruise,station,bottle,station_id,n_CHL_470,n_BBP_700,n_CP) %>%
        distinct() %>% as.data.frame(),row.names = FALSE)

#-----------------------------------------------------------------------------------------
# 6. Output -- PRIMARY_CAST only, so a downstream user cannot pick the rejected basis
#-----------------------------------------------------------------------------------------
outputData <- interpData %>%
  filter(cast == PRIMARY_CAST) %>%
  dplyr::select(cruise,station,bottle,depth,station_id,cast,
                CHL_470_CTD,CHL_470_dz,BBP_700_CTD,BBP_700_dz,CP_CTD,CP_dz,
                #raw ascent bottle values, pre <=0 filter -- keep them so a downstream user can
                #tell a sensor gap (NA) from a QC rejection (<=0) without re-reading the VER2 files
                raw_CHL_470,raw_BBP_700,raw_CP) %>%
  arrange(cruise,station,bottle)

fwrite(outputData,"phytofloat_nick/CTD_data/profile_optics_at_bottles.csv")
print(paste("wrote profile_optics_at_bottles.csv --",nrow(outputData),"rows,",
            "cast =",PRIMARY_CAST))
print(paste("non-NA: CHL_470",sum(!is.na(outputData$CHL_470_CTD)),
            "| BBP_700",sum(!is.na(outputData$BBP_700_CTD)),
            "| CP",sum(!is.na(outputData$CP_CTD))))

#-----------------------------------------------------------------------------------------
# 7. Verdict
#-----------------------------------------------------------------------------------------
#Plan step 9 says: validate first, and if the interpolation cannot be trusted, do not use it.
#The interpolation IS trustworthy (Ascent, R2 0.983-0.998, slopes ~1.00). What fails is the
#premise that there are rows to recover.
#
#  - Plan's stated ceiling: 16 rows. Actual: 1.
#  - 3 gap rows look fillable; 2 of them would overwrite a bottle value the author measured
#    and rejected for being negative (KEBBAB2023 158/22 and 163/24, both at 0 dbar, where the
#    ECO and CSTAR read below zero). Filling those is contamination.
#  - The 1 remaining row (OISO_33 station 11 bottle 9) is not an interpolation win either.
#    Its ascent CSTAR is a valid +0.00455; FINAL_DATA_REFINE happened to record the DESCENT
#    value (-0.010) for that bottle, which getBioData() then nulled. Recovering it means
#    preferring the ascent bottle value over what the author's file recorded -- a different
#    change from "interpolate profile optics", and worth 1 row.
#  - The other 43 are structurally unrecoverable: 31 have no CTD cast in the REFINE files at
#    all (BOUSSOLE 6 + PERLE 25, which have no *_FULL_VER2.txt, plus TONGA_2019 station 2
#    whose 3 bottles have no cast), and 12 sit on casts where the sensor was never present
#    (MEIO_002/MEIO_004, OISO33_O2, TONGA_TWO_012 all have n_CP = 0).
#
#RECOMMENDATION: do NOT coalesce this file into the Phase 4 deliverable. It stays at 210 rows.
#This file is kept as the validation record and as a bottle-matched profile-optics product in
#its own right, not as a fallback.
cat("\n================ Verdict ================\n")
cat("Interpolation validated (Ascent, R2 0.983-0.998) but the recoverable pool is empty:\n")
cat("  3 naive fills, of which 2 would overwrite QC-rejected negative bottle values.\n")
cat("  Honest ceiling is 1 row (OISO_33 11/9), and that is an ascent-vs-descent\n")
cat("  preference, not an interpolation gain.\n")
cat("  => DO NOT coalesce as a Phase 4 fallback. Deliverable stays at 210 rows.\n")
