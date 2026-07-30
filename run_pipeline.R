###################################################################
#PHYTOFLOAT PIPELINE DRIVER
###################################################################
#Every path in importScripts.R, dataOrganizer.R, microDataPrep.R and pocDataPrep.R
#is relative and prefixed "phytofloat_nick/", so the working directory must be the
#PARENT of this repo. This script owns that setwd(); the bare setwd() calls that used
#to sit at the top of dataOrganizer.R and microDataPrep.R are commented out.
#
#NOTE: a directory named "Phytofloat" already exists alongside this checkout and is a
#different project. Windows paths are case-insensitive, so the original "phytofloat/"
#prefix would have silently resolved into THAT directory. The prefix is therefore
#"phytofloat_nick/" throughout - do not shorten it back.
#
#Run with:
#  source("phytofloat_nick/run_pipeline.R")
#or:
#  Rscript phytofloat_nick/run_pipeline.R
###################################################################

REPO_PARENT <- "C:/Users/petit/Documents"
REPO <- "phytofloat_nick"

setwd(REPO_PARENT)

#WINDOWS: vroom reads character columns lazily (ALTREP), which keeps the source file
#memory-mapped until the object is garbage collected. Stages 2 and 3 read
#pigData_processed.csv, and stage 4 rewrites it - on Windows the still-open mapping
#makes that fwrite fail with "Failed to open existing file for writing". Reading
#eagerly costs a little memory and removes the problem entirely.
Sys.setenv(VROOM_USE_ALTREP_CHR = "false")

#Fail early rather than half way through a 4-stage run.
#importScripts.R declares no libraries of its own - it expects the caller to have
#attached them - so these are attached, not merely checked.
stopifnot(dir.exists(REPO))
for(pkg in c("tidyverse","vroom","readxl","data.table","terra","RNetCDF",
             "oce","vegan","DescTools","progress")){
  if(!suppressPackageStartupMessages(require(pkg, character.only = TRUE, quietly = TRUE))){
    stop(paste0("missing package: ",pkg," - install.packages(\"",pkg,"\")"))
  }
}

###################################################################
#STAGE 1 - pigments -> pigData_processed.csv
#The authoritative bottle inventory. Stages 2 and 3 both read it back off disk for
#bottle_matcher(), so it has to be written before they run.
###################################################################
print("STAGE 1/5: getPigData()")
source(file.path(REPO,"importScripts.R"))
pig_data <- getPigData()

###################################################################
#STAGE 2 - POC -> poc/ALL_POC.csv
###################################################################
print("STAGE 2/5: pocDataPrep.R")
source(file.path(REPO,"poc/pocDataPrep.R"))

###################################################################
#STAGE 3 - microscopy -> microscopy/uniformData/micro_comp.csv
###################################################################
print("STAGE 3/5: microDataPrep.R")
source(file.path(REPO,"microscopy/microscopyScripts/microDataPrep.R"))

###################################################################
#STAGE 4 - final assembly -> phytofloatData_rebuilt.csv
#Both prior stages source importScripts.R and overwrite globals, so the working
#environment is reset here to keep stage 4 reading from disk, not from memory.
###################################################################
print("STAGE 4/5: dataOrganizer.R")
rm(list = setdiff(ls(), c("REPO_PARENT","REPO")))
gc() #release any file mappings held by the discarded objects
source(file.path(REPO,"dataOrganizer.R"))

###################################################################
#STAGE 5 - the deliverable -> sizeclass_carbon_ctd.csv
#Reads phytofloatData_rebuilt.csv back off disk, so the environment is reset again.
###################################################################
print("STAGE 5/5: buildSizeClassDataset.R")
rm(list = setdiff(ls(), c("REPO_PARENT","REPO")))
gc()
source(file.path(REPO,"buildSizeClassDataset.R"))

print("pipeline complete - wrote phytofloat_nick/phytofloatData_rebuilt.csv")
print("                  and phytofloat_nick/sizeclass_carbon_ctd.csv")
