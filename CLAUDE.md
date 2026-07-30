# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

An R pipeline that produces **size-fractionated phytoplankton carbon concentrations**
(pico-, nano-, and microphytoplankton, in µg C/L) for ~13 oceanographic cruises, and
merges them with co-located optical and hydrographic measurements. The deliverable is
one bottle-resolved table, `phytofloatData.csv`.

The scientific core is converting two incompatible raw count methods into a common
carbon currency:

| Size class | Raw source | Path to carbon |
| --- | --- | --- |
| pico (`pico_C`) | flow cytometry | cells/mL × fixed pg C per cell → `proc_C + syn_C + peuk_C` |
| nano (`nano_C`) | flow cytometry | cells/mL × 15 pg C per cell |
| micro (`micro_C`) | microscopy | cells/L × cell biovolume → group-specific allometric equations |

Summed as `phyto_C`; `total_C` adds heterotrophic bacteria (`hbac_C`), and `total_C2` is
the same without the microscopy term. Everything is normalized to **µg/L** so it is
directly comparable to the measured POC — cytometry is divided by 1e3 (pg/mL → µg/L) and
microscopy by 1e6 (pg/L → µg/L). That unit invariant is the thing to preserve when
touching any conversion.

Alongside carbon, each bottle carries HPLC pigments, bio-optics (`CHL_435`, `CHL_470`,
`BBP_700`, `CP` beam attenuation), hydrography (`TEMP`, `PSAL`, `DOXY`), POC, and
derived context (`biome`, `bathymetry`, `DCM`/`BLOOM` profile class, Shannon `diversity`).

Two things differ from how the project is usually described, so check before relying on
them: **nano carbon is cytometry-only** (the `*_NANO.xlsx` microscopy spreadsheets are
not wired into the pipeline), and the **compiled CTD profiles are not merged** — see
Gotchas.

There is no package, build system, test suite, or dependency manifest. Scripts are
run interactively (RStudio / `Rscript`). Most of the repository is data — the code
is ~2200 lines across nine `.R` files, and `importScripts.R` (874 lines) holds
nearly all the shared logic.

## Running the pipeline

Two entry points expect the working directory to be the **parent** of this repo, and
the repo directory to be named `phytofloat` (all their paths are `phytofloat/...`):

```r
setwd("path/to/parent")          # dataOrganizer.R and microDataPrep.R both open with a bare setwd()
source("phytofloat/importScripts.R")
```

Note the checkout here is `phytofloat_nick`, so those paths do not resolve as-is;
either rename/symlink to `phytofloat` or adjust the prefix.

The other scripts (`poc/pocDataPrep.R`, `CTD_data/generating_script.R`,
`microscopy/microscopyScripts/taxonChecker.R`,
`bioData/BOUSSOLE_PERLE_SOCLIM/bps_dataProcessor.R`) still carry hardcoded absolute
macOS paths (`/Users/nicholasbock/Projects/phytofloat/...`) and must be rewritten
before running.

### Order matters — the stages feed each other through CSVs on disk

1. `getPigData()` (in `importScripts.R`) → writes `pigData_processed.csv`. Everything
   downstream reads this as the authoritative bottle inventory.
2. `poc/pocDataPrep.R` → `poc/ALL_POC.csv`; `microscopy/microscopyScripts/microDataPrep.R`
   → `microscopy/uniformData/micro_comp.csv`. Both source `importScripts.R` and read
   `pigData_processed.csv` for bottle matching, so step 1 must have run.
3. `dataOrganizer.R` → calls `prep_merged_file()`, applies carbon conversions, biome
   and bathymetry lookups, appends the NAB 2008 dataset, and writes `phytofloatData.csv`
   (the final `fwrite` is commented out at the end of the script).

`prep_merged_file()` also emits `dataSummary.csv` / `dataSummary.png`, a per-cruise
tile plot of how many bottles have each data type.

### Required inputs not in the repo

`other_data/GEBCO_2020_lowRes.nc` (bathymetry raster),
`fpFiles/Data/Boussole/contribution_sw.txt` (seawater backscatter contribution, used to
correct PERLE BBP), the SOCA light climatology on an external drive
(`get_soca_data()`), and `argoProcessor/supportFunctions/param_modules.R` from a
sibling `argo` project (`sigma_mixed_depth()`, used by `CTD_data/generating_script.R`).
Code touching these will fail on a fresh clone.

Packages used: `tidyverse`, `vroom`, `readxl`, `data.table`, `terra`, `RNetCDF`, `oce`,
`vegan`, `DescTools`, `progress`.

## Architecture

### The join key is `cruise` / `station` / `bottle`

Every source lands in a long/wide frame keyed on those three columns, and everything
merges on them. Two problems dominate the codebase:

**Cruise-name canonicalization.** Each source spells cruises differently. The canonical
names are `BOUSSOLE`, `CE22009`, `DARK_EDGE`, `KEBBAB2023`, `MEIO2022`, `OISO_33`,
`PERLE_0/1/2`, `PIRATA2023`, `SOCLIM`, `TONGA_2019`, plus `NAB` for the external
comparison dataset. The rename maps are **duplicated** in `getPigData()`, `getBioData()`,
`CTD_data/generating_script.R`, and the POC/microscopy prep scripts — adding a cruise
means editing all of them. Station strings need per-cruise fixups too (strip `B` from
BOUSSOLE, `O` from OISO, `DE` from DARK_EDGE; TONGA station 5 splits into `5_11` and
`5_TW12` by cast; SOCLIM packs station and bottle into an underscore-delimited id whose
field count varies).

**Bottle numbering.** Labs renumber Niskin bottles inconsistently.
`bottle_matcher()` (`importScripts.R:794`) snaps a source's bottle numbers onto the
pigment file's bottle numbers for the same cruise+station, greedily matching nearest
values within `threshold` (default 2, sometimes 3) and leaving exact matches alone.
It is called from the cytometry merge and from every downstream prep script — it is the
main reason those scripts depend on `pigData_processed.csv`.

### Two cytometry labs, one column

Cytometry was run in parallel at Roscoff (`ROS`) and Marseille (`MRS`). `getCytoData()`
stacks all `*_CYTO.csv` files under `fcsData/`, `columnFixer()` forces them onto a fixed
column set (dropping the units row, filling missing columns with NA), and the result is
pivoted wide into `proc_ml_ROS` / `proc_ml_MRS` etc.

`pick_cyto_lab()` (`importScripts.R:509`) then collapses each pair into a single column
**per cruise, per population**: whichever lab has fewer NAs wins; on a tie, the lab whose
counts correlate best with a diagnostic pigment wins — Prochlorococcus vs.
divinyl-chlorophyll a, Synechococcus vs. zeaxanthin, picoeukaryotes vs.
19'-but/19'-hex/alloxanthin, nano/crypto vs. fucoxanthin and total chlorophyll a.
Bacteria and viruses always come from ROS. Both the wide `_ROS`/`_MRS` columns and the
resolved ones survive into the final CSV.

`beadsJoiner()` normalizes scatter/fluorescence channels by bead standards from the
`*_BEADS.csv` files (MRS applies the ProSyn-protocol beads to Pro/Syn and the PiNa-protocol
beads to pico/nano). It is currently **commented out** of `getCytoData()`, so the
normalized `*_norm` columns are not produced.

### Microscopy → biovolume → carbon

`microDataPrep.R` is a long sequence of per-cruise blocks, one per spreadsheet in
`microscopy/data/`, each reshaping counts and cell measurements into the common
`taxon / cells_L / biovolume / station / bottle` shape and writing
`microscopy/uniformData/*_PROC.csv`. They are then row-bound, taxa are assigned to
common names via genus lookup plus a long list of manual overrides, and biovolume is
converted to carbon with group-specific allometric equations. Two carbon estimates are
carried side by side throughout: `C_*` (group-based coefficients) and `C2_*`
(size-threshold-based alternative), both surviving as `micro_C` / `micro_C2` in the
output. Shannon diversity and taxon counts are computed here too.

### Size-class assembly in `dataOrganizer.R`

This is where the size classes are actually formed. Cytometry cell counts become carbon
with fixed per-cell factors — bacteria 0.015, Prochlorococcus 0.029, Synechococcus 0.080,
picoeukaryotes 0.73, nanoeukaryotes 15 pg C/cell — each divided by 1e3 to reach µg/L.
`pico_C` is then the sum of the three picoplankton groups, `nano_C` is the nanoeukaryote
term alone, and `micro_C` is summed from the microscopy carbon columns already computed
upstream (`C_diatoms + C_dinoflagellates + C_ciliates + C_silicoflagellates`).

The `case_when(sum(...)==0 ~ NA)` pattern around those group sums is deliberate, and easy
to break: it distinguishes "this method wasn't run on this bottle" from a real zero.
A plain `sum(na.rm=TRUE)` would silently turn a bottle with no cytometry into 0 µg C/L,
which would then propagate into `pico_C`, `phyto_C`, and `total_C`.

### Where hydrography and optics come from

Not from `CTD_data/`. Bottle-level `TEMP` / `PSAL` / `DOXY` ride along in the HPLC pigment
master file and are read by `getPigData()`. The optical variables (`CHL_435`, `CHL_470`,
`BBP_700`, `CP`) come from `getBioData()`, which reads `bioData/` — chiefly
`FINAL_DATA_REFINE.csv`, plus cruise-specific sources for BOUSSOLE/PERLE/SOCLIM.
`getBioData()` contains a coalescing chain worth understanding: for each optical variable
it prefers the v2 sensor, falls back to v1, then to the reprocessed (`rem`) value, and
does the same for the matching standard deviations; `CP` prefers CSTAR over the C-Rover.
PERLE `BBP_700` is recomputed from raw counts with a dark/slope/seawater-contribution
correction.

Each profile is then classified `DCM` vs `BLOOM` from the ratio of total chlorophyll a to
the median value above 20 m (threshold 1.3), and assigned a `biome` from
`other_data/mode_biomes.tif` (EQ/OMZ/PDCM/SDCM/LCB/HCB), with manual overrides where the
raster has no coverage and a `MED` class for the Mediterranean cruises.

## Repository layout

- `importScripts.R` — all shared functions; sourced by everything.
- `dataOrganizer.R` — final assembly, produces `phytofloatData.csv`.
- `Phytoploat-pigments_all_11oct2024_NB.csv` — the HPLC pigment master file (raw input).
- `fcsData/` — flow cytometry, one directory per cruise, `*_CYTO.csv` and `*_BEADS.csv`,
  with the source `.xlsx` under `excelFiles/`.
- `microscopy/data/` raw spreadsheets → `microscopy/uniformData/` harmonized CSVs.
- `bioData/` — bio-optical data (chlorophyll fluorescence, BBP, beam attenuation).
- `CTD_data/` — full-resolution CTD profiles per cruise; `generating_script.R` harmonizes
  them into `compiled_data.csv`, which nothing currently consumes (see Gotchas).
- `poc/`, `other_data/` (biome raster, NAB 2008), `fpFiles/` (data as originally shared
  by contributing labs, plus ML training sets).

## Gotchas

- **The compiled CTD profiles are orphaned.** `CTD_data/generating_script.R` merges every
  cruise's profiles into `CTD_data/compiled_data.csv`, but no script reads that file, and
  `prep_merged_file()` never joins it. `prep_merged_file()` merges exactly five sources:
  pigments, cytometry, bio-optics, microscopy, POC. So the profile-resolution hydrography
  (and anything derived from it, such as mixed-layer depth via `sigma_mixed_depth()`) does
  not reach `phytofloatData.csv` — only the bottle-level `TEMP`/`PSAL`/`DOXY` carried in
  the pigment file. Wiring it in is unfinished work, not a completed step.
- **Nano microscopy is not wired in.** `microscopy/data/PERLES_NANO.xlsx` and
  `TONGA_NANO.xlsx` are never read — there is no nano block in `microDataPrep.R`. Likewise
  `microscopy/uniformData/nano_micro.csv`, `micro_micro.csv`, `ALL_MICRO*.csv`, and
  `ALL_MICRO_SUMMARY.csv` are outputs of earlier exploration that nothing consumes; only
  `micro_comp.csv` feeds `prep_merged_file()`. `nano_C` is therefore purely cytometric,
  so the nano/micro boundary is set by the cytometer's gating, not by a size cutoff
  agreed between the two methods.
- `fcsData/fscPrepper.R` and `fcsData/importScripts.R` are **superseded** copies of
  `columnFixer()` / `beadsJoiner()` / `getCytoData()`. The live versions are in the root
  `importScripts.R`; the `fcsData` ones differ subtly (older column sets, a `return(outputData)`
  on an undefined variable). Do not source them.
- `CTD_data/generating_script.R` is a scratch script and does **not** parse — it has
  several truncated expressions (e.g. `hist(test$` at line 99). Treat the top ~100 lines
  as the usable part.
- The SOCLIM CTD backfill loop in `dataOrganizer.R:60-75` indexes `merged_data_C$bottle`
  after the column was renamed to `BOTTLE`, and assigns `currentTemp` to `DOXY`.
- Data files are committed to git, including large CSVs, Excel lock files (`~$*.xlsx`),
  and `.DS_Store`. There is no `.gitignore`.
- Scripts are written in a mixed idiom (dplyr pipelines interleaved with base-R
  positional column assignment and `for` loops with `print()` progress). Match the
  surrounding style rather than refactoring.
