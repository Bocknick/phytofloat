# Plan: size-fractionated carbon + hydrography/optics dataset

**Status:** approved plan, not yet implemented. Written 2026-07-30 against commit `e4534a1`
(clean tree, branch `main`).

**Handoff note for the implementing agent:** this document is self-contained. Read
`CLAUDE.md` first for pipeline architecture, then this for the task. Every number below was
measured from the committed `phytofloatData.csv` on 2026-07-30 — trust them as a baseline,
but re-derive rather than assume if anything looks off. Findings marked **VERIFIED** were
confirmed by reading code or data; findings marked **TO CONFIRM** are hypotheses that need
resolving during implementation.

---

## Goal

A bottle-resolved table of pico-, nano- and microphytoplankton carbon (µg C/L) merged with
temperature, salinity, depth, `CHL_470`, `BBP_700` and `CP`.

## Context

That table effectively already exists as the committed `phytofloatData.csv`, but it was
produced on the original author's macOS machine and **cannot be regenerated on the target
Windows machine** — the pipeline has an empty `setwd()`, every path assumes a directory
named `phytofloat` (this checkout is `phytofloat_nick`), two required inputs are absent
from the repo, and the final `fwrite` is commented out.

So the deliverable is not just a CSV: it is a pipeline that **runs on this machine and
reproduces the committed numbers**, plus the extracted analysis-ready subset.

### Decisions already taken by the user — do not revisit

1. **Make it runnable, then rebuild** — not a simple subset of the committed CSV.
2. **Compare the rebuild against the committed CSV** — this is a required deliverable.
3. **Hydrography stays bottle-level.** `TEMP`/`PSAL`/`DEPTH` come from the HPLC pigment
   master via `getPigData()`, *not* from `CTD_data/`. Rationale: already ~97% complete
   (496/509) on carbon-bearing bottles. Do **not** build a CTD profile join for
   hydrography, and do **not** repair `CTD_data/generating_script.R`.
4. **Final table keeps complete cases only.**
5. **Profile-resolution optics *are* interpolated onto bottle depths** to widen coverage
   (Phase 3) — with the caveat below about its true size.

## Measured baseline — VERIFIED

From the committed `phytofloatData.csv` (1825 rows, 94 columns):

| Filter | Bottles |
| --- | --- |
| Any size class (`pico_C`, `nano_C` or `micro_C`) | 509 |
| All three size classes | 264 |
| + `TEMP` / `PSAL` / `DEPTH` | 257 |
| + `CHL_470` / `BBP_700` / `CP` | **210** ← today's deliverable size |

Per-column non-NA counts: `DEPTH` 1806, `TEMP` 1766, `PSAL` 1766, `CHL_470` 1050,
`BBP_700` 1109, `CP` 728, `pico_C` 378, `nano_C` 369, `micro_C` 399, `phyto_C` 260,
`POC` 367.

Cytometry exists for only ~369 bottles. Note the `*_CYTO.csv` files carry A/B **replicates**
(there is a `replicate` column), averaged at `importScripts.R:11-18` — so raw row counts are
~2× the bottle count and are *not* evidence of a merge failure.

The 210 complete cases span 12 cruises: BOUSSOLE 21, CE22009 21, DARK_EDGE 21,
KEBBAB2023 20, MEIO2022 13, OISO_33 28, PERLE_0 4, PERLE_1 2, PERLE_2 5, PIRATA2023 16,
SOCLIM 33, TONGA_2019 26. NAB contributes 0 (no cytometry at all, and zero `CP`).

### The 47 rows lost between 257 and 210 — VERIFIED

All lost to optics, and **not evenly recoverable**:

| Cruise | Rows lost | Has `CTD_data/*_FULL_VER2.txt`? |
| --- | --- | --- |
| PERLE_0/1/2 | 25 | no |
| BOUSSOLE | 6 | no |
| TONGA_2019 | 6 | yes |
| MEIO2022 | 5 | yes |
| OISO_33 | 3 | yes |
| KEBBAB2023 | 2 | yes |

Missing-variable breakdown across those 47: `CP` missing in 42, `CHL_470` in 38,
`BBP_700` in 31.

**Therefore Phase 3 has a hard ceiling of 16 rows** (210 → 226, +7.6%). Its main value is
the *validation* it produces — whether profile and bottle optics agree at all — not the row
count. Do not oversell it. The larger pool (25 PERLE rows) needs a different fix, scoped as
optional Phase 5.

---

## Phase 0 — Make the pipeline run

**0a. Path root — junction plan ABANDONED; prefix rewritten to `phytofloat_nick/` instead.**

The original plan was to create a directory junction at
`C:\Users\petit\Documents\phytofloat` so the committed `phytofloat/`-prefixed paths would
resolve with zero code churn. **That is not possible:** `C:\Users\petit\Documents\Phytofloat`
already exists and is a *different project* (alongside `Phytofloat_archived`).

Worse, this is an active hazard rather than a mere inconvenience — Windows paths are
case-insensitive, so the committed `phytofloat/...` paths **silently resolve into that other
project's directory**. The pipeline would read the wrong inputs, or write into the wrong
repo, without erroring.

So the prefix was rewritten instead: 82 occurrences of `phytofloat/` → `phytofloat_nick/`
across `importScripts.R` (18), `dataOrganizer.R` (6), `microDataPrep.R` (38),
`verify_contrib_sw.R` (6) and `pocDataPrep.R` (14, see 0f). Done as a byte-level replacement
so the UTF-8 `µ` characters and LF line endings are untouched. Working directory is still
`C:/Users/petit/Documents`. **Do not shorten the prefix back to `phytofloat/`.**

**0b. New driver script `run_pipeline.R`** at repo root: sets the working directory and
sources the stages in order, so stage scripts stay close to their committed form.

**0c. Comment out the bare `setwd()` calls** — `dataOrganizer.R:12` and
`microscopy/microscopyScripts/microDataPrep.R:13`. Both are literally `setwd()` with no
argument and error immediately. Let `run_pipeline.R` own the working directory.

**0d. Guard the missing GEBCO raster.** `dataOrganizer.R:14` calls
`rast("phytofloat/other_data/GEBCO_2020_lowRes.nc")`. **VERIFIED absent** — no `.nc` file
anywhere in the repo. `bathymetry` is not a target column, so wrap in `if (file.exists(...))`,
else `bathymetry <- NA_real_`. `other_data/mode_biomes.tif` **is** present (285,410 B), so
the `biome` lookup at `dataOrganizer.R:109-127` runs unchanged.

**0e. Install the two missing packages** — `vegan` and `DescTools`, needed only by
`microDataPrep.R`. R 4.5.2 at `C:\Program Files\R\R-4.5.2` already has tidyverse 2.0.0,
vroom 1.6.7, readxl 1.4.5, data.table 1.17.8, terra 1.8.86, RNetCDF 2.11.1, oce 1.8.3,
progress 1.2.3.

**0f. Port `poc/pocDataPrep.R`** — a single find/replace of the 12 occurrences of
`/Users/nicholasbock/Projects/phytofloat/` → `phytofloat/`. With the junction in place that
is the entire fix.

Other scripts carrying macOS absolute paths are **out of scope** and should be left alone:
`CTD_data/generating_script.R`, `microscopy/microscopyScripts/taxonChecker.R`,
`bioData/BOUSSOLE_PERLE_SOCLIM/bps_dataProcessor.R`.

**0g. Two things found only by running it — not anticipated in the plan.**

- `importScripts.R` declares **no `library()` calls of its own**; it expects the caller to
  have attached tidyverse etc. A `requireNamespace()` check is therefore not enough —
  `run_pipeline.R` must `require()` the packages so they are attached, or stage 1 dies on
  `could not find function "%>%"`.
- **vroom's lazy ALTREP reads keep files memory-mapped on Windows.** Stages 2 and 3 read
  `pigData_processed.csv`; stage 4 rewrites it, and the still-open mapping makes that
  `fwrite` fail with *"Failed to open existing file for writing"*. Fixed with
  `Sys.setenv(VROOM_USE_ALTREP_CHR = "false")` at the top of `run_pipeline.R`, plus a `gc()`
  before stage 4. This is a Windows-only failure the original macOS author never hit.

### Phase 0 status: DONE — pipeline runs end to end, exit code 0

Reproduction is already near-exact, which resolves most of Phase 2 in advance:

- `pigData_processed.csv` and `fcsData/totalFCS.csv` reproduce **byte-identically**.
- Non-NA counts match the committed CSV **exactly** for all ten target columns
  (`pico_C` 378, `nano_C` 369, `micro_C` 399, `phyto_C` 260, `TEMP`/`PSAL` 1766,
  `DEPTH` 1806, `CHL_470` 1050, `BBP_700` 1109, `CP` 728). 94 columns, no column drift.
- `micro_comp.csv` (292 lines) and `PIRATA_MICRO_PROC.csv` differ only in the 15th–16th
  significant digit — platform float noise, no row-count change.

Two real differences remain for Phase 2 to explain, **neither touching a target column**:

1. **`ALL_POC.csv` line 260: `PERLE_1,29,21` → `PERLE_1,29,24`** (same POC value). A
   `bottle_matcher()` tie-break resolving differently. Bottle 24 has no pigment-file
   counterpart, so it lands as an orphan row.
2. **Rebuilt CSV is 1826 rows vs 1825 committed.** The single extra row is exactly that
   orphan, `PERLE_1 | 29 | 24 | DEPTH = NA` — carbon and optics all NA, so it can never be
   a complete case and **cannot affect the 210-row deliverable**.

Still outstanding for Phase 2: the **2c grain assertion** (duplicate `CRUISE/STATION/BOTTLE`
keys inflating `sum()`-based carbon) and `compare_rebuild.R` itself — the check above is
non-NA counts only, not per-value comparison.

---

## Phase 1 — Recover the missing `contribution_sw.txt` constant

`importScripts.R:336` reads `fpFiles/Data/Boussole/contribution_sw.txt` and reduces it to a
single scalar (`mean(betasw) / 2`). **VERIFIED absent** — the whole `fpFiles/Data/`
directory is missing (only `fpFiles/Data_to_share/` exists). This is a **hard blocker on
`getBioData()`**, so resolve it before anything downstream runs.

Recover it algebraically rather than guessing. The PERLE BBP recomputation
(`importScripts.R:355-368`) is invertible:

```
BBP_700_PERLE = ((BBP_MED - BBP_DRK) * BBP_SLP - contrib_sw) * 2*pi*1.076
```

`BBP_MED`, `BBP_DRK`, `BBP_SLP` are all in `bioData/perles_origData.csv` (495 data rows,
columns VERIFIED present), and the resulting `BBP_700` is in the committed
`phytofloatData.csv` for PERLE bottles. Solve for `contrib_sw` across all matched PERLE
bottles: **if the residual is constant, the author's value has been recovered exactly.**
Hard-code it in `importScripts.R` with a comment recording provenance and recovery method.

Fallback if the residual is *not* constant: set `contrib_sw <- 0` and mark PERLE `BBP_700`
with a provenance flag so it is never silently treated as calibrated. Report which branch
was taken.

---

## Phase 2 — Rebuild, and regression-check against the committed CSV

**2a. Protect the reference.** The committed `phytofloatData.csv` is the comparison target
and must not be clobbered. Uncomment `dataOrganizer.R:134-136` but point it at
**`phytofloatData_rebuilt.csv`**.

The tree is clean at `e4534a1`, and the pipeline overwrites `pigData_processed.csv`,
`fcsData/totalFCS.csv`, `microscopy/uniformData/micro_comp.csv` and `poc/ALL_POC.csv` as
side effects. That is an asset: `git diff --stat` after the run is a free regression report
on every intermediate. **Confirm the tree is clean before starting** so the diff is
meaningful.

**2b. Run in dependency order** — each stage reads the previous stage's CSV from disk:

1. `getPigData()` → `pigData_processed.csv` (authoritative bottle inventory)
2. `poc/pocDataPrep.R` → `poc/ALL_POC.csv` (currently 404 data rows)
3. `microscopy/microscopyScripts/microDataPrep.R` → `microscopy/uniformData/micro_comp.csv`
   (currently 291 data rows)
4. `dataOrganizer.R` → `phytofloatData_rebuilt.csv`

Steps 2 and 3 both call `bottle_matcher()` (`importScripts.R:794`) and read
`pigData_processed.csv`, so step 1 must complete first.

**2c. Assert the carbon-summation grain — this is a real correctness risk. VERIFIED.**

`dataOrganizer.R:21-22` collapses to profile grain with
`group_by(CRUISE, STATION, DEPTH, DATE, DEPTH_BIN, PF) %>% summarize_all(mean, na.rm=T)`
— which does **not** include `BOTTLE`, so `BOTTLE` gets averaged. The committed output has
1825 rows but only **1468 unique `CRUISE/STATION/BOTTLE` keys, with 28 keys duplicated**
(mostly `DARK_EDGE|BB3|13..21` and `DARK_EDGE|110|2`/`120|2`/`310|2`, plus `MEIO2022|2|15`,
`SOCLIM|O12|24`, `TONGA_2019|5_11|13`/`5_11|16`, and `NAB||NA`).

The carbon block at `dataOrganizer.R:32-52` then runs
`group_by(CRUISE, STATION, BOTTLE) %>% mutate(pico_C = sum(...))` using **`sum()`, not
`rowSums()`**. Where a group holds more than one row, `sum()` aggregates *across rows* and
inflates `pico_C` / `micro_C` / `micro_C2` / `phyto_C` / `total_C`.

Add an explicit assertion before the mutate that every group has exactly one row, and
**report every violation** rather than letting it pass silently. Fix by carrying `BOTTLE` in
the line-21 grouping, or by switching the carbon sums to explicit row-wise arithmetic —
whichever leaves the ~1782 unaffected rows bit-identical.

Related, and deliberate — **do not "fix" this**: the `case_when(sum(...) == 0 ~ NA)` pattern
at lines 38-43 distinguishes "method not run on this bottle" from a real zero. And
`phyto_C`/`total_C`/`total_C2` at lines 50-52 use `sum()` *without* `na.rm`, so any NA
component propagates NA — which is why `phyto_C` is non-NA on only 260 rows. That is
intended behaviour.

**2d. Write the comparison** — `compare_rebuild.R`. Join committed vs rebuilt on
`CRUISE/STATION/BOTTLE/DEPTH` and report per column: row counts, non-NA counts, count of
rows differing beyond a float tolerance, and max absolute difference. Explicitly tabulate
`pico_C, nano_C, micro_C, phyto_C, TEMP, PSAL, DEPTH, CHL_470, BBP_700, CP`.

Every non-trivial difference must be explained before proceeding. Expected sources: the
Phase 1 `contrib_sw` value, the Phase 0d bathymetry guard, and the Phase 2c grain fix.

Also verify the **unit invariant** here (see `CLAUDE.md`): cytometry per-cell factors
(bacteria 0.015, Prochlorococcus 0.029, Synechococcus 0.080, picoeukaryotes 0.73,
nanoeukaryotes 15 pg C/cell) divided by `1e3`; microscopy allometry divided by `1e6`;
everything landing in µg/L comparable to POC.

**2e. Two dead-code items found — flag, do not repair inside a reproduction run.**

- **The SOCLIM CTD backfill loop at `dataOrganizer.R:60-75` is a complete no-op. VERIFIED.**
  Line 70 matches on `merged_data_C$bottle`, but the column was renamed to `BOTTLE` at line
  18, so `which()` always returns `integer(0)`. This also means the `DOXY = currentTemp` bug
  at line 74 (should be `currentOxy`) never fires. SOCLIM contributes 33 complete-case rows
  and its `TEMP` is 155/179 populated from the pigment file, so repairing this loop would
  *change* committed numbers. Flag it in the run report.
- `beadsJoiner()` (`importScripts.R:125`) is commented out of `getCytoData()` at lines
  230-232, so no `*_norm` columns are produced. Leave as is.
- `getBioData()` has a self-referential fallback at `importScripts.R:298`
  (`CP_SD[is.na(CP_SD)] = sd_cstar[...]`, should be `sd_crover`), and line 377
  (`bioData[bioData <= 0] = NA`) applies to the whole frame including `Latitude`/`Longitude`.
  Neither touches a target column's *values*; note them, do not fix them mid-reproduction.

### Phase 2 status: DONE — reproduction exact outside the three intended changes

`compare_rebuild.R` joins on `CRUISE/STATION/BOTTLE/DEPTH/DATE/DEPTH_BIN` and matches
1496 non-NAB rows. **`CRUISE/STATION/BOTTLE/DEPTH` is not a valid join key** — it leaves 7
duplicates, and joining on it produces a cartesian product that manufactures 14 phantom
differences. The surviving discriminator is `DEPTH_BIN`: the seven DARK_EDGE `BB3` bottles
each appear twice, once labelled `DCM`/`SDCM` and once with `DEPTH_BIN = NA`, and only the
`NA` twin carries `nano_C`. The script now selects the first unique candidate key
automatically and reports the duplicate counts for each.

Reproduction on the matched rows:

| Column | non-NA committed | non-NA rebuilt | rows differing | max abs diff |
| --- | --- | --- | --- | --- |
| `TEMP` / `PSAL` | 1437 | 1437 | 0 | 0 |
| `DEPTH` | 1477 | 1477 | 0 | 0 |
| `CHL_470` | 757 | 757 | 0 | 0 |
| `CP` | 728 | 728 | 0 | 0 |
| `nano_C` | 369 | 369 | 0 | 0 |
| `BBP_700` | 780 | 780 | 0 | 2.6e-16 |
| `pico_C` | 378 | 376 | 24 | 10.66 |
| `micro_C` | 288 | 286 | 12 | 2.50 |
| `phyto_C` | 260 | 263 | 9 | 57.16 |

`BBP_700` at 2.6e-16 confirms the Phase 1 `contrib_sw` recovery is **exact** — PERLE BBP
reproduces to float noise. Every remaining difference is one of the three intended changes:

1. **Phase 2c grain fix** — `pico_C`, `micro_C`, `micro_C2`, `phyto_C`, `total_C`,
   `total_C2`. The ratio committed/rebuilt is **exactly 2.000** on every 2-row group
   (e.g. `TONGA_2019|5|20`: 21.3248 → 10.6624), confirming the committed values were
   double-counted. Affects DARK_EDGE, MEIO2022 and TONGA_2019 only.
2. **Phase 0d GEBCO guard** — `bathymetry` is NA on all 1496 rows.
3. **Phase 0 POC tie-break** — `POC` differs on 1 row, max abs diff 0 (the
   `PERLE_1|29|21` → `PERLE_1|29|24` relabel), plus the 1 orphan row.

**2c implemented as row-wise arithmetic, not by regrouping.** `group_by(CRUISE,STATION,BOTTLE)`
is left in place and only the sums changed (`sum_rows_na()` helper), which is provably
identical to `sum()` for every single-row group — so the 1440 unaffected rows are
bit-identical. Regrouping line 28 to carry `BOTTLE` would *not* have fixed this: the
duplicates are one bottle at two depths, which no change to that `group_by` collapses.

The assertion reports **27 violating keys spanning 56 rows** at runtime (the NAB block is
added later and is out of its scope).

Three second-order effects of the fix, all correct:

- `pico_C`/`micro_C` lose 2 non-NA rows each — under `sum()` a bottle with no microscopy
  received its twin's value; row-wise it correctly becomes NA (`MEIO2022|2|15`,
  `TONGA_2019|5|14`).
- `phyto_C`/`total_C` *gain* 3 rows and `total_C2` gains 9 — group-wide `sum()` without
  `na.rm` propagated one row's NA across the whole group.
- **Complete cases stay at 210, per-cruise counts unchanged**, but **8 of those 210 rows now
  carry corrected (halved) carbon**: `DARK_EDGE BB3 18/13` and six `TONGA_2019` station-5 rows.

Intermediates (verification item 3): `pigData_processed.csv` and `fcsData/totalFCS.csv`
**byte-identical** to committed (absent from `git status`); `ALL_POC.csv` 404 data rows with
exactly the one known tie-break line; `micro_comp.csv` 291 data rows with 64 lines differing
in the 16th significant digit only.

Unit invariant (verification item 5) holds — all carbon in µg C/L, median `phyto_C`/`POC`
= 0.504 over 203 co-located bottles.

**Flagged for Phase 4, not repaired:** `total_C` exceeds co-located `POC` on **28.6%** of
bottles (`nano_C` alone exceeds it on 5.7%, reaching 253 µg C/L). Phytoplankton carbon cannot
physically exceed total POC, so the fixed 15 pg C/cell nanoeukaryote factor is too coarse for
at least some cruises. This is a property of the committed method, not of the rebuild — it
reproduces exactly — but it belongs in the Phase 4 data dictionary as a stated caveat.

**Still open, and now better characterised — a key collision the grain fix does not cure.**
`TONGA_2019` station `5` was never split into `5_11`/`5_TW12`, so a single bottle number maps
to two casts at two depths (bottle 20 at 24 m and 58 m). Both rows carry *identical*
cytometry, meaning the merge fanned one measurement onto two bottles — one of them is
attributed to the wrong cast. Halving fixed the double-counting; it did not decide which row
the measurement belongs to. Six of the 210 complete cases sit on such rows. Phase 4 must
declare its grain explicitly with this in view.

---

## Phase 3 — Interpolate profile optics onto bottle depths

New script `CTD_data/profileOpticsExtract.R`. **Ceiling is 16 rows** — treat the validation
output as the primary product.

1. **Read the 7 `CTD_data/*_FULL_VER2.txt`** (`CE22`, `DARK`, `KEBB`, `MEIO`, `OISO`,
   `PIRA`, `TONG`; 6-25 MB each, comma-separated with quoted headers). Use `vroom` with an
   explicit column subset — these carry ~35 columns and only ~14 are needed: `INFO, Cruise,
   Station, Station_id, Pressure, data_chl470v1, data_chl470rem, data_chl470v2,
   data_BETA700v1, data_BETA700v2, data_BETA700rem, data_cstar, data_crover`.
   These profile-resolution optics are currently **discarded** by
   `CTD_data/generating_script.R`, which keeps only `pres/temp/psal/doxy`.
2. **Downcast only** — `filter(INFO == "Descent")`, matching `generating_script.R:19`.
3. **Reuse the existing coalescing chains** exactly as `getBioData()` implements them at
   `importScripts.R:271-298`: `CHL_470` ← v2 → v1 → rem; `BBP_700` ← v2 → v1 → rem;
   `CP` ← cstar → crover. Do not re-invent this precedence. (Note `CHL_435` has no
   fallback chain — v2 only — but 435 nm is not a target column.)
4. **Resolve β vs b_bp — TO CONFIRM.** The profile files expose `data_BETA700*` (volume
   scattering) while `getBioData()` consumes `bbp700*` from `FINAL_DATA_REFINE.csv`, which
   must already apply the χ conversion. Determine **empirically** whether the `2*pi*1.076`
   factor used for PERLE (`importScripts.R:335, 365`) is needed here, by comparing against
   bottle `BBP_700` where both exist. Do not assume — resolve from the data and record the
   finding in the script as a comment.
5. **Bin and dedup** — `round(Pressure, 0)` then median per `cruise/station/pres`, matching
   `generating_script.R:79-81`.
6. **Canonicalize keys** using the per-cruise fixups already in `getBioData()`
   (`importScripts.R:310-321`): strip `O` from OISO_33, strip `DE` from DARK_EDGE, split
   TONGA station 5 into `5_11`/`5_TW12` via `Sample_code`, `Exp*` → `MEIO2022`. These 7
   files are the same REFINE family as `FINAL_DATA_REFINE.csv`, so their station convention
   **should** already match — a meaningfully better position than
   `CTD_data/compiled_data.csv`, whose keys do not reconcile (OISO `A3` vs `1`, DARK_EDGE
   `2105002` vs `110`). **TO CONFIRM** during implementation; `Station_id` may be the
   better join key than `Station`.
7. **Interpolate to bottle depth** — `approx(pres, value, xout = bottle_depth, rule = 1)`
   per cruise/station: linear, **no extrapolation**. Bottle `DEPTH` is metres and profile
   `Pressure` is dbar; over 0-604 m the difference is small but real — either accept it
   with a documented note or convert via `gsw::gsw_z_from_p`. Emit a `*_dz` column recording
   distance to the nearest profile sample and reject matches beyond a stated tolerance
   (start at 2 m).
8. **Output** `CTD_data/profile_optics_at_bottles.csv` with columns
   `cruise, station, bottle, depth, CHL_470_CTD, BBP_700_CTD, CP_CTD, *_dz`.
9. **Validate before use.** Where bottle and interpolated values both exist, report n, R²,
   bias and RMSE per variable. **If agreement is poor, say so and do not use it as a
   fallback** — 16 rows is not worth contaminating 210 good ones.
10. **Coalesce as fallback only**, bottle value always winning, with a provenance column per
    variable (`CP_SRC ∈ {bottle, profile}`) so any downstream user can filter it back out.

This reaches only the 7 REFINE cruises. BOUSSOLE, PERLE and SOCLIM have no
`*_FULL_VER2.txt` and are unaffected.

### Phase 3 status: DONE — method validates, but the recoverable pool is 1 row, not 16

`CTD_data/profileOpticsExtract.R` runs clean and writes
`CTD_data/profile_optics_at_bottles.csv` (682 bottles; CHL_470 631, BBP_700 641, CP 601
non-NA) and `CTD_data/profile_optics_validation.csv`.

**Three of the plan's assumptions were wrong and had to be resolved from the data.**

1. **Step 6's station hypothesis is false.** The `*_FULL_VER2.txt` `Station` column is a *cast
   id* (`CE22009_001`, `DARKEDGE_2105002`, `TONGA_TWO_002`), not a station — exactly the same
   mismatch already documented for `compiled_data.csv`. `Station_id` is just `Cruise_Station`,
   so it does not help either. The working crosswalk is **`*_HPLC_VER2.txt` + `*_VER2.txt`,
   which are row-aligned pairs**: the HPLC row carries canonical `Cruise`/`Station`/`Bottle`,
   the VER2 row carries the cast id. Verified by asserting HPLC `Depth_m` == VER2
   `Presssion_Bottle` — 686/686 rows to 1e-6. The HPLC files already use canonical cruise and
   station names, so only the existing `getBioData()` fixups are needed (TONGA `J4`→`5_11`,
   `TW12`→`5_TW12`; strip `O`/`DE`; `Exp*`→`MEIO2022`; DARK_EDGE bottle `substr(4,10)`).
2. **Step 4's β-vs-b_bp question: no χ conversion.** Settled by exact equality, not
   regression: `FINAL_DATA_REFINE.csv$bbp700v2` == `CE22_VER2.txt$BETA700v2ascente`
   bit-for-bit. The `2*pi*1.076` PERLE factor must **not** be applied here.
3. **Step 2's `INFO == "Descent"` filter is wrong for this purpose.** The bottle optics in
   `FINAL_DATA_REFINE.csv` are the **ascent** values. Both casts were interpolated and
   validated; Descent is rejected and only Ascent is written out:

| Cast | Variable | n | R² | bias | RMSE | slope |
| --- | --- | --- | --- | --- | --- | --- |
| Descent | `CHL_470` | 596 | 0.618 | -0.064 | 0.790 | 0.568 |
| Descent | `BBP_700` | 615 | 0.919 | 5.1e-05 | 3.7e-04 | 0.955 |
| Descent | `CP` | 561 | 0.833 | -0.0051 | 0.049 | 0.879 |
| **Ascent** | `CHL_470` | 601 | **0.9977** | -0.0012 | 0.062 | 1.001 |
| **Ascent** | `BBP_700` | 620 | **0.9830** | -2.2e-05 | 6.1e-04 | 0.976 |
| **Ascent** | `CP` | 582 | **0.9831** | 0.0037 | 0.028 | 1.017 |

Using Descent would inject a ~40% low bias in `CHL_470`. Note the Ascent agreement is partly
**circular** — the bottle values were themselves extracted from these profiles at bottle
pressure, so R² = 0.998 proves the extraction is reproduced, not that the values are
independently accurate. It does establish that where a sensor exists, the profile→bottle
mapping is exact.

Step 7's metres-vs-dbar concern does not arise: HPLC `Depth_m` *is* the bottle pressure
(identical to `Presssion_Bottle`), so both sides are in dbar and no `gsw` conversion is
needed. All `*_dz` values are ≤ 0.45 dbar, far inside the 2 m tolerance.

**The ceiling is 1 row, not 16 — and it is not an interpolation gain.** 46 gap rows exist in
the rebuilt CSV (the committed CSV has 47; the 1-row delta is the Phase 2c grain fix). A naive
coalesce completes 3 of them, but checking the *raw* ascent bottle values before
`getBioData()`'s `<=0` filter (`importScripts.R:387`) shows what those fills actually are:

| Row | Why bottle value is NA | Verdict |
| --- | --- | --- |
| `KEBBAB2023 158/22` @ 0 dbar | raw `BETA700v2` = **-0.000319**, raw `cstar` = **-0.152** | QC-rejected; filling it is contamination |
| `KEBBAB2023 163/24` @ 0 dbar | raw `chl470v2` = **-0.15** | QC-rejected; filling it is contamination |
| `OISO_33 11/9` @ 125.55 dbar | ascent `cstar` = **+0.00455** is valid, but `FINAL_DATA_REFINE` recorded the *descent* value **-0.010**, which was nulled | recoverable, but by preferring the ascent bottle value — not by interpolation |

So the honest recovery is **1 row**. The remaining 43 are structurally unrecoverable: **31 have
no CTD cast at all** (BOUSSOLE 6 + PERLE 25, no `*_FULL_VER2.txt`, plus TONGA_2019 station 2
whose 3 bottles have no cast in the REFINE files) and **12 sit on casts where the sensor was
never present** — `MEIO_002`, `MEIO_004`, `OISO33_O2` and `TONGA_TWO_012` all have zero
`cstar` *and* zero `crover` samples (`MEIO_004` has no `chl470` either). The missing optics
are missing because the instrument was not there, so no profile from the same cast can supply
them.

Also found: `FINAL_DATA_REFINE` is *mostly* but not purely ascent — across 689 bottle rows,
`cstar` matches the ascent value on 444 and the descent value on 146. `getBioData()` therefore
inherits a mixed-cast basis for `CP`. Not repaired; flagged for the Phase 4 data dictionary.

**RECOMMENDATION, per step 9: do not coalesce this into the deliverable.** The interpolation is
sound but buys nothing, and 2 of its 3 candidate fills would overwrite rejected measurements.
`profile_optics_at_bottles.csv` is kept as the validation record and as a bottle-matched
profile-optics product in its own right. **Phase 4 stays at 210 rows** — step 10's
`*_SRC` provenance columns are therefore unnecessary, and the Phase 4 expectation of
"up to 226" should be read as 210.

---

## Phase 4 — Emit the deliverable

New script `buildSizeClassDataset.R` → `sizeclass_carbon_ctd.csv`.

- **Columns**: `CRUISE, STATION, BOTTLE, DEPTH, DATE, LAT, LON` +
  `pico_C, nano_C, micro_C, phyto_C` + `TEMP, PSAL, CHL_470, BBP_700, CP` + Phase 3
  provenance flags. Carry `biome`, `DEPTH_BIN` and `CLASS` as free context.
- **Filter**: complete cases across `pico_C, nano_C, micro_C, TEMP, PSAL, DEPTH, CHL_470,
  BBP_700, CP`. NAB drops out automatically — no cytometry, so it can never form a complete
  row.
- **Declare the grain explicitly and assert uniqueness**, given the Phase 2c
  duplicate-key finding. If `CRUISE/STATION/BOTTLE` is not unique, key on
  `CRUISE/STATION/DEPTH` and document why.
- **Ship a data dictionary** alongside: units, provenance per column, the per-cell carbon
  factors, and the microscopy allometric coefficients
  (`microDataPrep.R:797-809` — `C_*` uses taxon-specific Menden-Deuer & Lessard-style
  coefficients; `C2_*` is *intended* as a size-threshold alternative but is **size-only in
  practice**, since the two `biovolume_cell` conditions at lines 803-804 are exhaustive and
  the taxon branches at 805-809 are dead code). Include per-cruise row counts.

**Expected: 210 rows baseline, up to 226 if Phase 3 validates.** Report the actual number
against that expectation and explain any shortfall.

### Phase 4 status: DONE — 210 rows, matching the baseline exactly

`buildSizeClassDataset.R` writes `sizeclass_carbon_ctd.csv` (**210 rows × 21 columns**),
`sizeclass_carbon_ctd_SUMMARY.csv` (per-cruise counts) and
`sizeclass_carbon_ctd_DICTIONARY.md`. Wired in as stage 5 of `run_pipeline.R`, so the
deliverable is now produced end to end from a clean tree.

**210 is the baseline, not a shortfall.** The revised expectation is 210, not 226: Phase 3
recommended against coalescing profile optics (its recoverable pool was 1 row, and 2 of its 3
candidate fills would have overwritten QC-rejected negative values). No profile-interpolated
value enters the file, so step 10's `*_SRC` provenance columns were not written — every
optical value is a bottle measurement, stated once in the dictionary instead.

Verified independently of the build script, reading the written CSV back:

- **Zero NAs** across all nine required columns.
- **The same 210 keys as the committed CSV** — 0 keys only in committed, 0 only in the
  deliverable. Per-cruise counts match the plan's table exactly.
- **8 rows carry corrected carbon** vs the committed CSV, exactly the set Phase 2c predicted:
  `DARK_EDGE BB3` at 30 m and 74 m (committed `phyto_C` was NA, now populated — the
  group-wide `sum()` without `na.rm` had propagated a twin row's NA) and six `TONGA_2019`
  station-5 rows (halved; `phyto_C` ratio 2.2–2.9 rather than exactly 2.0 because `nano_C`
  is a single-term `mutate()` and was never double-counted, while `pico_C`/`micro_C` were).
- `phyto_C` reproduces `pico_C + nano_C + micro_C` to 4.8e-13.

**Grain: `CRUISE`/`STATION`/`DEPTH`**, unique on all 210 rows and asserted with `stopifnot()`.
`CRUISE`/`STATION`/`BOTTLE` is *not* — 3 duplicated keys spanning 6 rows, all the flagged
TONGA_2019 station-5 collision (`5|18` at 40/79 m, `5|20` at 24/58 m, `5_11|9` at 90/398 m).
Those rows carry a **`BOTTLE_AMBIGUOUS = TRUE`** flag rather than being dropped, so a
downstream user can exclude them without rediscovering the problem. The build prints the
offending rows on every run.

Columns shipped: `CRUISE, STATION, BOTTLE, DEPTH, DATE, LAT, LON` + `pico_C, nano_C, micro_C,
phyto_C` + `TEMP, PSAL, CHL_470, BBP_700, CP` + context `biome, DEPTH_BIN, CLASS, POC` +
`BOTTLE_AMBIGUOUS`. `POC` was added beyond the plan's column list as the sanity-check
denominator for caveat 1; it is context only and not part of the complete-case filter (NA on
49 rows, and DARK_EDGE has none at all).

The dictionary carries the nine documented caveats, chief among them the flagged
**`phyto_C` > `POC` on 13.7%** of the 161 bottles with POC (`nano_C` alone on 5.6%, median
`phyto_C`/`POC` = 0.518) — the fixed 15 pg C/cell nanoeukaryote factor, reproduced faithfully
rather than corrected — plus the instrumental (not size-based) nano/micro boundary, the
exclusion of `crypto_ml` from `nano_C`, the mixed-cast basis of `CP`, the `C2_*` dead-code
finding, and the frame-wide `<= 0` nulling in `getBioData()`.

---

## Phase 5 — Optional; requires user sign-off before building

**Rebuild PERLE bottle optics from raw.** PERLE is the single largest recoverable pool —
**25 lost rows, more than Phase 3's 16.**

The cause is a source-coverage bottleneck, not a bug. **VERIFIED:** `getBioData()` takes
PERLE optics from `bioData/BOUSSOLE_PERLE.csv`, which has only **59 data rows** shared
between BOUSSOLE and PERLE — hence PERLE_1 showing just 5 of 95 bottles with optics.
Meanwhile `bioData/perles_origData.csv` holds **495 rows** with everything needed:
`CHL_MED/CHL_SLP/CHL_DRK`, `BBP_MED/BBP_SLP/BBP_DRK`, and `CTDTRNS` for beam attenuation.

This is a genuine scope expansion — a new bottle-optics source for three cruises, with its
own calibration decisions — so it is **not** part of the main plan. It would take the
deliverable to a ceiling of ~251 rows. Do not start it without asking.

Useful cross-check while here: `bioData/BOUSSOLE_PERLE.csv` already contains
`pico_carbon, nano_carbon, micro_carbon, CHL_470, BBP_700, CSTAR, temp, salinity, PRES` —
a pre-made version of the target dataset for BOUSSOLE+PERLE. So does
`bioData/flavien_final_boussole_perle.csv`. Both are independent references worth diffing
against.

---

## Verification

1. **Runs clean** — `run_pipeline.R` completes from a clean tree with no manual steps.
2. **Reproduction** — `compare_rebuild.R` shows committed vs rebuilt matching on all target
   columns within float tolerance, with every deviation attributed to a specific intentional
   change (Phase 1 constant, Phase 0d guard, Phase 2c grain fix).
3. **Intermediates** — `git diff --stat` after the run: `pigData_processed.csv`,
   `fcsData/totalFCS.csv`, `micro_comp.csv` (291 rows), `ALL_POC.csv` (404 rows) either
   unchanged or changed for a stated reason.
4. **Grain** — the Phase 2c assertion passes, or every violation is listed.
5. **Units** — spot-check `pico_C`, `nano_C`, `micro_C` are in µg C/L and in plausible ratio
   to co-located `POC` on the 367 bottles that have it.
6. **Interpolation** — the Phase 3 R²/bias/RMSE table is produced and reviewed *before* any
   interpolated value enters the deliverable.
7. **Deliverable** — `sizeclass_carbon_ctd.csv` has zero NAs in the required columns, a
   unique key on its declared grain, and a row count reconciling to 210 (+ up to 16).
   **DONE:** 210 rows, zero NAs, `CRUISE`/`STATION`/`DEPTH` unique, same 210 keys as the
   committed CSV. The "+ up to 16" is resolved to +0 by the Phase 3 recommendation.

## Files touched

| File | Change |
| --- | --- |
| `run_pipeline.R` | new — working directory + stage ordering (5 stages; stage 5 is the Phase 4 deliverable) |
| `compare_rebuild.R` | new — regression report vs committed CSV (DONE) |
| `CTD_data/profileOpticsExtract.R` | new — Phase 3 |
| `buildSizeClassDataset.R` | new — Phase 4 deliverable (DONE) |
| `sizeclass_carbon_ctd_DICTIONARY.md` | new — units, provenance, carbon factors, caveats (DONE) |
| `importScripts.R` | recovered `contrib_sw` constant (~line 336); optional optics fallback |
| `dataOrganizer.R` | `setwd()` L12; GEBCO guard L14; grain assertion/fix L21-52; `fwrite` L134-136 |
| `microscopy/microscopyScripts/microDataPrep.R` | `setwd()` L13 |
| `poc/pocDataPrep.R` | 12 macOS absolute paths → `phytofloat/` relative |

Outside the repo: **nothing**. The junction was abandoned (see 0a) — a `Phytofloat`
directory belonging to another project already occupies that name, and Windows'
case-insensitive paths made the original `phytofloat/` prefix resolve into it. All paths now
carry the explicit `phytofloat_nick/` prefix.

New outputs: `phytofloatData_rebuilt.csv`, `CTD_data/profile_optics_at_bottles.csv`,
`CTD_data/profile_optics_validation.csv`, `sizeclass_carbon_ctd.csv`,
`sizeclass_carbon_ctd_SUMMARY.csv`. The committed `phytofloatData.csv` is **read-only** for
this work.

## Style

Per `CLAUDE.md`: match the surrounding mixed idiom — dplyr pipelines alongside base-R
positional assignment and `for` loops with `print()` progress. No refactoring beyond what
the phases require. Do not source `fcsData/fscPrepper.R` or `fcsData/importScripts.R`;
they are superseded copies.
