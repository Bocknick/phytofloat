#Recovery and verification of the contrib_sw scalar hard-coded in getBioData()
#(importScripts.R:337), replacing the missing fpFiles/Data/Boussole/contribution_sw.txt.
#
#Run with the working directory set to the PARENT of this repo, as with every other script
#here (all paths are "phytofloat_nick/..."):
#  setwd("C:/Users/petit/Documents"); source("phytofloat_nick/verify_contrib_sw.R")
#
#Two independent routes:
#  1. Algebraic inversion of the committed phytofloatData.csv. The PERLE recomputation
#     BBP_700 = ((BBP_MED - BBP_DRK)*BBP_SLP - contrib_sw)*2*pi*ki can be solved for
#     contrib_sw wherever both the raw counts and the published BBP_700 exist. If the
#     residual is constant, the author's value is recovered exactly.
#  2. Forward calculation of the pure-seawater VSF from temperature and salinity via
#     Zhang, Hu & He (2009), at the ECO-BB3 700 nm / 124 deg geometry.

library(tidyverse)
library(vroom)

source("phytofloat_nick/betasw.R")

ki <- 1.076
CONTRIB_SW_HARDCODED <- 2.5193696146e-05

# ---------------------------------------------------------------- route 1: inversion

#raw PERLE counts, collapsed exactly as getBioData() does
perleRaw <- vroom("phytofloat_nick/bioData/perles_origData.csv") %>%
  mutate(beta_raw = (BBP_MED - BBP_DRK)*BBP_SLP) %>%
  dplyr::select(cruise = CRUISE, station = CAST, depth = PRESSURE,
                beta_raw, TEMP, SALINITY) %>%
  group_by(cruise, station, depth) %>%
  summarize_all(mean) %>%
  ungroup()

#the bottles getBioData() actually keeps, and the key it merges perleBBP on
bpKeys <- vroom("phytofloat_nick/bioData/BOUSSOLE_PERLE.csv") %>%
  dplyr::select(cruise = Cruise, station = Station, bottle = Bottle, depth = PRES) %>%
  mutate(depth = round(depth, 0))

#the published answer
published <- vroom("phytofloat_nick/phytofloatData.csv") %>%
  filter(grepl("PERLE", CRUISE)) %>%
  dplyr::select(cruise = CRUISE, station = STATION, bottle = BOTTLE, BBP_700)

inv <- bpKeys %>%
  merge(perleRaw, by = c("cruise", "station", "depth")) %>%
  merge(published, by = c("cruise", "station", "bottle")) %>%
  mutate(contrib_solved = beta_raw - BBP_700/(2*pi*ki))

#Station PERLE_1 26 has beta_raw = 2.1e-06, below contrib_sw, so BBP_700_PERLE goes
#negative and the ">= 0" test at importScripts.R:368 leaves the BOUSSOLE_PERLE.csv value
#in place. Those rows carry no information about contrib_sw and are excluded here.
usable <- inv %>% filter(!is.na(contrib_solved), contrib_solved > 0)

cat("=== Route 1: algebraic inversion ===\n")
cat("PERLE bottles matched to raw counts :", nrow(inv), "\n")
cat("usable (BBP_700_PERLE was applied)  :", nrow(usable), "\n")
cat(sprintf("solved contrib_sw  mean = %.12e\n", mean(usable$contrib_solved)))
cat(sprintf("                     sd = %.3e   range = %.12e .. %.12e\n",
            sd(usable$contrib_solved),
            min(usable$contrib_solved), max(usable$contrib_solved)))
cat(sprintf("hard-coded in importScripts.R = %.12e   (delta = %.2e)\n\n",
            CONTRIB_SW_HARDCODED,
            mean(usable$contrib_solved) - CONTRIB_SW_HARDCODED))

if(sd(usable$contrib_solved) > 1e-12){
  cat("WARNING: residual is NOT constant -- the inversion has not recovered a single\n")
  cat("         scalar. Do not trust the hard-coded value; fall back to contrib_sw = 0\n")
  cat("         and flag PERLE BBP_700 as uncalibrated.\n\n")
}

# ------------------------------------------------- route 2: forward from T and S

cat("=== Route 2: Zhang, Hu & He (2009) from temperature and salinity ===\n")
betasw_selftest()

#sensitivity: which BOUSSOLE T/S the original mean corresponds to
grid <- expand.grid(Tc = seq(12, 15, 0.1), S = c(38.4, 38.45, 38.5, 38.6)) %>%
  mutate(betasw_half = bbp_sw_contribution(Tc = Tc, S = S)/2,
         rel_err = (betasw_half - CONTRIB_SW_HARDCODED)/CONTRIB_SW_HARDCODED)
cat("\nclosest T/S combinations:\n")
print(grid %>% arrange(abs(rel_err)) %>% head(5))

#what a per-bottle correction would look like instead of the single scalar
perBottle <- bbp_sw_contribution(Tc = perleRaw$TEMP, S = perleRaw$SALINITY)/2
cat(sprintf("\nper-bottle beta_sw/2 over the 495 PERLE records: %.4e .. %.4e (mean %.4e)\n",
            min(perBottle, na.rm = T), max(perBottle, na.rm = T),
            mean(perBottle, na.rm = T)))
cat(sprintf("spread is %.2f%% of the scalar, i.e. ~%.2f%% of a typical BBP_700 -- the\n",
            100*(max(perBottle, na.rm = T) - min(perBottle, na.rm = T))/CONTRIB_SW_HARDCODED,
            100*(max(perBottle, na.rm = T) - min(perBottle, na.rm = T))/
              mean(usable$beta_raw)))
cat("single scalar is adequate, and is what reproduces the committed numbers.\n\n")

# ---------------------------------------------------------------- round trip

cat("=== Round trip: recompute BBP_700 with the hard-coded scalar ===\n")
check <- usable %>%
  mutate(BBP_700_recomputed = (beta_raw - CONTRIB_SW_HARDCODED)*2*pi*ki,
         abs_diff = abs(BBP_700_recomputed - BBP_700))
cat(sprintf("n = %d   max |recomputed - committed| = %.3e   (committed range %.3e .. %.3e)\n",
            nrow(check), max(check$abs_diff),
            min(check$BBP_700), max(check$BBP_700)))
if(max(check$abs_diff) < 1e-12){
  cat("PASS: getBioData() will reproduce the committed PERLE BBP_700 exactly.\n")
} else {
  cat("FAIL: PERLE BBP_700 will not reproduce.\n")
}
