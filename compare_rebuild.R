###################################################################
#REGRESSION REPORT: committed phytofloatData.csv vs rebuilt phytofloatData_rebuilt.csv
###################################################################
#The committed CSV was produced on the original author's macOS machine and is the
#reproduction target. This script joins the two on CRUISE/STATION/BOTTLE/DEPTH and reports,
#per column: row counts, non-NA counts, how many rows differ beyond a float tolerance, and
#the maximum absolute difference.
#
#Every deviation is expected to fall into one of three intentional changes:
#  1. Phase 1 - the recovered contrib_sw scalar (PERLE BBP_700 only)
#  2. Phase 0d - the GEBCO guard (bathymetry is NA, the raster is not in the repo)
#  3. Phase 2c - the grain fix (carbon sums made row-wise instead of group-wide sum())
#Anything else is a genuine reproduction failure.
#
#Run with the working directory set to the PARENT of this repo, as with every other script:
#  setwd("C:/Users/petit/Documents"); source("phytofloat_nick/compare_rebuild.R")
###################################################################

library(tidyverse)
library(vroom)

Sys.setenv(VROOM_USE_ALTREP_CHR = "false")

TOL <- 1e-8                                   #relative tolerance for "same number"
TARGETS <- c("pico_C","nano_C","micro_C","phyto_C",
             "TEMP","PSAL","DEPTH","CHL_470","BBP_700","CP")

#CRUISE/STATION/BOTTLE/DEPTH is NOT unique - see the Phase 2c grain finding - so joining on
#it alone produces a cartesian product on the duplicated keys and manufactures spurious
#differences. The fallback key adds the remaining columns of the grain that prep_merged_file()
#actually collapses on (CRUISE/STATION/DEPTH/DATE/DEPTH_BIN/PF), which is unique by
#construction. The first candidate that is unique in BOTH frames is used.
#(The surviving discriminator on the DARK_EDGE BB3 pairs is DEPTH_BIN: the same bottle
#appears once labelled DCM/SDCM and once with DEPTH_BIN = NA.)
KEY_CANDIDATES <- list(
  c("CRUISE","STATION","BOTTLE","DEPTH"),
  c("CRUISE","STATION","BOTTLE","DEPTH","DATE"),
  c("CRUISE","STATION","BOTTLE","DEPTH","DATE","DEPTH_BIN"),
  c("CRUISE","STATION","BOTTLE","DEPTH","DATE","DEPTH_BIN","PF")
)

committed <- vroom("phytofloat_nick/phytofloatData.csv", show_col_types = F, progress = F)
rebuilt   <- vroom("phytofloat_nick/phytofloatData_rebuilt.csv", show_col_types = F, progress = F)

cat("=== shape ===\n")
cat(sprintf("committed : %d rows x %d cols\n", nrow(committed), ncol(committed)))
cat(sprintf("rebuilt   : %d rows x %d cols\n", nrow(rebuilt),   ncol(rebuilt)))

onlyCommitted <- setdiff(colnames(committed), colnames(rebuilt))
onlyRebuilt   <- setdiff(colnames(rebuilt),   colnames(committed))
if(length(onlyCommitted)) cat("columns only in committed:", paste(onlyCommitted, collapse=", "), "\n")
if(length(onlyRebuilt))   cat("columns only in rebuilt  :", paste(onlyRebuilt,   collapse=", "), "\n")
if(!length(onlyCommitted) && !length(onlyRebuilt)) cat("column sets identical - no column drift\n")

###################################################################
#ROW-LEVEL KEY RECONCILIATION
#NAB rows carry no STATION or BOTTLE, so they cannot be keyed; they are counted and set
#aside rather than joined.
###################################################################
#the key is built into a separate .k column so the compared columns keep their own types
mkKey <- function(d, cols){
  do.call(paste, c(lapply(cols, function(cc) format(d[[cc]], trim = TRUE)), sep = "|"))
}

nabCom <- sum(committed$CRUISE == "NAB")
nabReb <- sum(rebuilt$CRUISE == "NAB")
cat(sprintf("\nNAB rows (unkeyable, excluded from the value join): committed %d, rebuilt %d\n",
            nabCom, nabReb))

comJ <- committed %>% filter(CRUISE != "NAB")
rebJ <- rebuilt   %>% filter(CRUISE != "NAB")

KEY <- NULL
for(cand in KEY_CANDIDATES){
  dc <- sum(duplicated(mkKey(comJ, cand)))
  dr <- sum(duplicated(mkKey(rebJ, cand)))
  cat(sprintf("key %-45s duplicates: committed %d, rebuilt %d\n",
              paste(cand, collapse="/"), dc, dr))
  if(is.null(KEY) && dc == 0 && dr == 0) KEY <- cand
}
if(is.null(KEY)) stop("no candidate key is unique in both frames - cannot compare row-wise")
cat("using join key:", paste(KEY, collapse="/"), "\n")

comJ$.k <- mkKey(comJ, KEY)
rebJ$.k <- mkKey(rebJ, KEY)

missingInRebuilt <- setdiff(comJ$.k, rebJ$.k)
extraInRebuilt   <- setdiff(rebJ$.k, comJ$.k)
cat(sprintf("keys in committed but not rebuilt: %d\n", length(missingInRebuilt)))
if(length(missingInRebuilt)) print(head(missingInRebuilt, 20))
cat(sprintf("keys in rebuilt but not committed: %d\n", length(extraInRebuilt)))
if(length(extraInRebuilt)) print(head(extraInRebuilt, 20))

###################################################################
#PER-COLUMN COMPARISON ON THE MATCHED KEYS
###################################################################
matched <- inner_join(comJ %>% dplyr::select(.k, all_of(intersect(colnames(committed), colnames(rebuilt)))),
                      rebJ %>% dplyr::select(.k, all_of(intersect(colnames(committed), colnames(rebuilt)))),
                      by = ".k", suffix = c(".com", ".reb"))
cat(sprintf("\nmatched rows for value comparison: %d\n", nrow(matched)))

compareColumn <- function(nm){
  a <- matched[[paste0(nm,".com")]]
  b <- matched[[paste0(nm,".reb")]]
  if(is.null(a) || is.null(b)) return(NULL)
  if(!is.numeric(a) || !is.numeric(b)){
    a <- as.character(a); b <- as.character(b)
    nDiff <- sum(!( (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b) ))
    return(data.frame(column = nm, type = "chr",
                      n_nonNA_com = sum(!is.na(a)), n_nonNA_reb = sum(!is.na(b)),
                      n_diff = nDiff, max_abs_diff = NA_real_))
  }
  bothNA  <- is.na(a) & is.na(b)
  oneNA   <- xor(is.na(a), is.na(b))
  bothVal <- !is.na(a) & !is.na(b)
  close   <- rep(FALSE, length(a))
  close[bothVal] <- abs(a[bothVal] - b[bothVal]) <= TOL * pmax(1, abs(b[bothVal]))
  nDiff <- sum(oneNA) + sum(bothVal & !close)
  maxAbs <- if(any(bothVal)) max(abs(a[bothVal] - b[bothVal])) else NA_real_
  data.frame(column = nm, type = "num",
             n_nonNA_com = sum(!is.na(a)), n_nonNA_reb = sum(!is.na(b)),
             n_diff = nDiff, max_abs_diff = maxAbs)
}

cat("\n=== TARGET COLUMNS ===\n")
targetReport <- bind_rows(lapply(TARGETS, compareColumn))
print(targetReport, row.names = FALSE, digits = 6)

cat("\n=== ALL SHARED COLUMNS (differences only) ===\n")
sharedCols <- setdiff(intersect(colnames(committed), colnames(rebuilt)), ".k")
allReport <- bind_rows(lapply(sharedCols, compareColumn))
diffReport <- allReport %>% filter(n_diff > 0) %>% arrange(desc(n_diff))
if(nrow(diffReport) == 0){
  cat("no column differs on any matched row\n")
} else {
  print(diffReport, row.names = FALSE, digits = 6)
}

###################################################################
#ATTRIBUTION - where a target column moved, which cruises did it move on?
###################################################################
cat("\n=== ATTRIBUTION BY CRUISE, for target columns that moved ===\n")
movedTargets <- targetReport %>% filter(n_diff > 0) %>% pull(column)
if(length(movedTargets) == 0){
  cat("no target column moved - reproduction is exact on all matched rows\n")
} else {
  for(nm in movedTargets){
    a <- matched[[paste0(nm,".com")]]
    b <- matched[[paste0(nm,".reb")]]
    bothVal <- !is.na(a) & !is.na(b)
    changed <- (xor(is.na(a), is.na(b))) |
      (bothVal & abs(a - b) > TOL * pmax(1, abs(b)))
    cat("\n--", nm, "--\n")
    print(as.data.frame(matched[changed, ] %>% count(CRUISE.com, name = "n_rows")),
          row.names = FALSE)
    #the largest few moves, for eyeballing
    show <- matched[changed, ] %>%
      mutate(.com = a[changed], .reb = b[changed], .ratio = .com/.reb) %>%
      dplyr::select(CRUISE.com, STATION.com, BOTTLE.com, DEPTH.com, .com, .reb, .ratio) %>%
      arrange(desc(abs(.com - .reb)))
    print(as.data.frame(head(show, 12)), row.names = FALSE, digits = 6)
  }
}

###################################################################
#UNIT INVARIANT - carbon must be in µg/L and comparable to POC
###################################################################
cat("\n=== UNIT INVARIANT (rebuilt) ===\n")
inv <- rebuilt %>% filter(!is.na(POC))
cat(sprintf("bottles with POC: %d\n", nrow(inv)))
for(nm in c("pico_C","nano_C","micro_C","phyto_C","total_C")){
  v <- inv[[nm]]
  ok <- !is.na(v) & !is.na(inv$POC) & inv$POC > 0
  if(sum(ok) == 0){ cat(sprintf("%-9s no overlap with POC\n", nm)); next }
  r <- v[ok]/inv$POC[ok]
  cat(sprintf("%-9s n=%3d  range %8.4f .. %9.4f ug/L   median %s/POC = %.3f  (frac >1: %.2f%%)\n",
              nm, sum(ok), min(v[ok]), max(v[ok]), nm, median(r), 100*mean(r > 1)))
}

###################################################################
#DELIVERABLE COUNT - the number Phase 4 has to reconcile to
###################################################################
need <- c("pico_C","nano_C","micro_C","TEMP","PSAL","DEPTH","CHL_470","BBP_700","CP")
ccCom <- committed %>% filter(if_all(all_of(need), ~ !is.na(.)))
ccReb <- rebuilt   %>% filter(if_all(all_of(need), ~ !is.na(.)))
cat(sprintf("\n=== COMPLETE CASES on %s ===\n", paste(need, collapse = ", ")))
cat(sprintf("committed: %d rows\nrebuilt  : %d rows\n", nrow(ccCom), nrow(ccReb)))
cat("\nper cruise (rebuilt):\n")
print(as.data.frame(ccReb %>% count(CRUISE, name = "n_bottles")), row.names = FALSE)
