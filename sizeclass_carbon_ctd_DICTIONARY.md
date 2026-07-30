# Data dictionary — `sizeclass_carbon_ctd.csv`

Size-fractionated phytoplankton carbon merged with co-located hydrography and bio-optics,
bottle-resolved, complete cases only.

**Produced by** `buildSizeClassDataset.R` from `phytofloatData_rebuilt.csv`, which is the
output of `run_pipeline.R` (see `PLAN_sizeclass_carbon_dataset.md`, Phases 0–3).
**210 rows, 21 columns, 12 cruises.** Generated 2026-07-30 on the Windows rebuild.

The rebuild reproduces the original macOS `phytofloatData.csv` exactly on every target
column except for three intentional changes, all documented in the plan: the recovered
`contrib_sw` constant (PERLE `BBP_700`, agreement to 2.6e-16), the absent GEBCO raster
(`bathymetry`, not shipped here), and the Phase 2c grain fix (8 of these 210 rows carry
corrected, halved carbon — see *Grain* below).

---

## Grain and keys

**Declared grain: `CRUISE` / `STATION` / `DEPTH`** — unique across all 210 rows, asserted at
build time.

`CRUISE / STATION / BOTTLE` is **not** unique: 3 keys are duplicated, spanning 6 rows, all
`TONGA_2019`. Station `5` was never split into `5_11` / `5_TW12` by cast, so one bottle
number maps to two casts at two depths (e.g. bottle 20 at 24 m and 58 m). Both rows carry
*identical* cytometry — the merge fanned a single measurement onto two bottles, and one of
the two is attributed to the wrong cast. The Phase 2c fix corrected the magnitude of those
sums (they had been double-counted); it did not resolve which row the measurement belongs
to. Those rows are flagged `BOTTLE_AMBIGUOUS = TRUE` rather than dropped.

Affected: `TONGA_2019 | 5 | 18` (40/79 m), `5 | 20` (24/58 m), `5_11 | 9` (90/398 m).

## Filter

Complete cases across `pico_C, nano_C, micro_C, TEMP, PSAL, DEPTH, CHL_470, BBP_700, CP`.
Zero NAs in those nine columns, asserted at build time. `phyto_C` is non-NA by construction
(it is their unguarded sum). `POC`, `DEPTH_BIN`, `biome` and `CLASS` are carried as free
context and are *not* part of the filter — `POC` is NA on 49 rows and `DEPTH_BIN` on 2.

NAB 2008 (329 rows in the master table) drops out automatically: it has no flow cytometry,
so `pico_C`/`nano_C` are always NA and it can never form a complete row.

---

## Columns

| Column | Units | Provenance |
| --- | --- | --- |
| `CRUISE` | — | canonical cruise name; see per-cruise counts below |
| `STATION` | — | canonicalized per cruise (`B` stripped from BOUSSOLE, `O` from OISO_33, `DE` from DARK_EDGE; TONGA station 5 split into `5_11`/`5_TW12` where the cast is known — see *Grain*) |
| `BOTTLE` | — | Niskin bottle number, snapped onto the pigment file's numbering by `bottle_matcher()` (`importScripts.R:804`, greedy nearest match within ±2) |
| `DEPTH` | m (see note) | `floor()`ed bottle depth from the HPLC pigment master file |
| `DATE` | ISO date | pigment master file |
| `LAT`, `LON` | decimal degrees | pigment master file |
| `pico_C` | µg C/L | flow cytometry → carbon; `proc_C + syn_C + peuk_C` |
| `nano_C` | µg C/L | flow cytometry → carbon; nanoeukaryotes only |
| `micro_C` | µg C/L | microscopy biovolume → carbon; `C_diatoms + C_dinoflagellates + C_ciliates + C_silicoflagellates` |
| `phyto_C` | µg C/L | `pico_C + nano_C + micro_C` |
| `TEMP` | °C | **bottle-level**, from the HPLC pigment master file — *not* from `CTD_data/` |
| `PSAL` | PSU (practical salinity) | bottle-level, pigment master file |
| `CHL_470` | mg/m³ (≡ µg/L) chlorophyll-a equivalent | `getBioData()`; sensor precedence v2 → v1 → reprocessed (`rem`) |
| `BBP_700` | m⁻¹ | `getBioData()`; same v2 → v1 → `rem` precedence. PERLE is recomputed from raw counts — see *PERLE BBP* |
| `CP` | m⁻¹ | beam attenuation; CSTAR preferred over C-Rover |
| `biome` | — | `other_data/mode_biomes.tif`: `EQ`, `OMZ`, `PDCM`, `SDCM`, `LCB`, `HCB`, plus `MED` assigned by hand to BOUSSOLE/PERLE. DARK_EDGE/TONGA_2019/KEBBAB2023 forced to `HCB` and SOCLIM/OISO_33 to `LCB` where the raster has no coverage |
| `DEPTH_BIN` | — | sampling target of the bottle: `SURF`, `DCM`, `SDCM`, or NA (2 rows) |
| `CLASS` | — | profile classification: `DCM` if total chlorophyll-a anywhere in the profile exceeds 1.3× the median above 20 m, else `BLOOM` |
| `POC` | µg C/L | measured particulate organic carbon, `poc/ALL_POC.csv`. Context/sanity-check only; NA on 49 rows |
| `BOTTLE_AMBIGUOUS` | logical | TRUE where `CRUISE/STATION/BOTTLE` is duplicated (6 rows, all TONGA_2019) |

**Depth vs pressure.** `DEPTH` comes from the pigment master file's `Depth_m`, which Phase 3
verified is identical (to 1e-6 over 686 rows) to the CTD files' `Presssion_Bottle` — i.e. it
is in practice the bottle *pressure* in dbar. Over the 0–398 dbar range here the difference
from true metres is small but real; no `gsw` conversion was applied.

---

## Carbon conversions

### Cytometry (`pico_C`, `nano_C`)

`cells/mL × pg C per cell ÷ 1e3 → µg C/L`. Fixed per-cell factors, applied at
`dataOrganizer.R:66-70`:

| Population | pg C/cell | Column |
| --- | --- | --- |
| Prochlorococcus | 0.029 | `proc_C` |
| Synechococcus | 0.080 | `syn_C` |
| picoeukaryotes | 0.73 | `peuk_C` |
| nanoeukaryotes | 15 | `nano_C` |
| heterotrophic bacteria | 0.015 | `hbac_C` (not shipped here) |

Cytometry was run in parallel at Roscoff (`ROS`) and Marseille (`MRS`). `pick_cyto_lab()`
(`importScripts.R:519`) collapses each pair per cruise and per population: whichever lab has
fewer NAs wins, and on a tie the lab whose counts correlate better with a diagnostic pigment
wins (Prochlorococcus vs divinyl-chlorophyll-a, Synechococcus vs zeaxanthin,
picoeukaryotes vs 19'-but/19'-hex/alloxanthin, nano vs fucoxanthin and total
chlorophyll-a). The `*_CYTO.csv` files carry A/B replicates, averaged at
`importScripts.R:14-17`.

Bead normalization (`beadsJoiner()`) is **commented out** of the pipeline, so no `*_norm`
columns exist and the counts are un-normalized.

### Microscopy (`micro_C`)

`cells/L × biovolume per cell → µm³/L`, then group-specific allometry, `÷ 1e6 → µg C/L`
(`microDataPrep.R:797-809`). Menden-Deuer & Lessard-style coefficients, C = a·V^b:

| Group | a | b |
| --- | --- | --- |
| ciliates | 0.216 | 0.939 |
| diatoms | 0.117 | 0.881 |
| dinoflagellates | 0.760 | 0.819 |
| silicoflagellates | 0.261 | 0.860 |
| all others (incl. `phaeocystis`) | 0.760 | 0.819 |

Two special-cased biovolumes precede this: silicoflagellates use a fixed 3288 µm³/cell and
`phaeocystis` a fixed 15 µm³/cell (`microDataPrep.R:788-789`).

`micro_C` sums the diatom, dinoflagellate, ciliate and silicoflagellate terms only —
`C_others` and `C_phaeocystis` are computed upstream but excluded.

**On the `C2_*` alternative (not shipped, but present in the master table as `micro_C2`):**
it is *intended* as a size-threshold alternative to the taxon-based coefficients, but is
**size-only in practice**. The two `biovolume_cell < 3000` / `>= 3000` conditions at
`microDataPrep.R:803-804` are exhaustive, so the taxon branches at lines 805-809 are dead
code and never evaluate. Treat `micro_C2` as a pure size split, not as a taxonomic variant.

### PERLE `BBP_700`

Recomputed from raw sensor counts (`importScripts.R:366-368`):

```
BBP_700 = ((BBP_MED - BBP_DRK) * BBP_SLP - contrib_sw) * 2*pi*1.076
```

`contrib_sw` (the seawater backscatter contribution) was read by the original author from
`fpFiles/Data/Boussole/contribution_sw.txt`, which is **not in the repository**. It was
recovered algebraically by inverting the equation above against the committed `BBP_700`
values and hard-coded as `2.5193696146e-05` (`importScripts.R:347`); see
`verify_contrib_sw.R`. The residual is constant, and the rebuilt PERLE `BBP_700` matches the
committed values to 2.6e-16 — so this is an exact recovery, not an estimate.

The `2*pi*1.076` χ factor applies to PERLE **only**. Phase 3 established by bit-for-bit
equality that the REFINE-family `BBP_700` values are already b_bp, not volume scattering β,
so no χ conversion is applied to them.

---

## Per-cruise row counts

| Cruise | Bottles | Stations | with `POC` | ambiguous bottle | depth range (dbar) | dates |
| --- | --- | --- | --- | --- | --- | --- |
| BOUSSOLE | 21 | 7 | 21 | 0 | 5–80 | 2020-12-09 → 2021-10-12 |
| CE22009 | 21 | 7 | 21 | 0 | 3–183 | 2022-05-19 → 2022-06-01 |
| DARK_EDGE | 21 | 8 | 0 | 0 | 2–80 | 2021-10-12 → 2021-10-25 |
| KEBBAB2023 | 20 | 10 | 20 | 0 | 0–70 | 2023-08-13 → 2023-09-02 |
| MEIO2022 | 13 | 5 | 8 | 0 | 19–140 | 2022-10-28 → 2022-11-27 |
| OISO_33 | 28 | 10 | 20 | 0 | 10–123 | 2023-01-27 → 2023-02-13 |
| PERLE_0 | 4 | 3 | 3 | 0 | 79–100 | 2018-06-14 → 2018-06-19 |
| PERLE_1 | 2 | 1 | 2 | 0 | 5–124 | 2018-10-19 |
| PERLE_2 | 5 | 3 | 5 | 0 | 4–110 | 2019-03-05 → 2019-03-10 |
| PIRATA2023 | 16 | 7 | 14 | 0 | 1–141 | 2023-03-10 → 2023-04-05 |
| SOCLIM | 33 | 11 | 33 | 0 | 4–251 | 2016-10-10 → 2016-10-25 |
| TONGA_2019 | 26 | 9 | 14 | 6 | 3–398 | 2019-11-03 → 2019-11-29 |
| **total** | **210** | **81** | **161** | **6** | **0–398** | **2016-10-10 → 2023-09-02** |

Also written as `sizeclass_carbon_ctd_SUMMARY.csv`.

## Value ranges

| Column | min | median | max |
| --- | --- | --- | --- |
| `pico_C` | 0.00104 | 2.260 | 43.50 |
| `nano_C` | 0.0213 | 10.35 | 253.5 |
| `micro_C` | 0.000386 | 0.913 | 99.53 |
| `phyto_C` | 0.837 | 18.90 | 264.1 |
| `TEMP` | -1.618 | 4.072 | 29.68 |
| `PSAL` | 26.72 | 34.69 | 39.70 |
| `DEPTH` | 0 | 60 | 398 |
| `CHL_470` | 0.001 | 0.4095 | 8.986 |
| `BBP_700` | 0.000212 | 0.001108 | 0.03679 |
| `CP` | 0.014 | 0.07525 | 1.573 |

---

## Caveats — read before using the carbon columns

1. **`phyto_C` exceeds co-located `POC` on 13.7% of the 161 bottles that have POC**
   (`nano_C` alone exceeds it on 5.6%, reaching 253 µg C/L; on the full master table
   `total_C` exceeds POC on 28.6% of bottles). Phytoplankton carbon cannot physically exceed
   total particulate organic carbon, so the fixed **15 pg C/cell nanoeukaryote factor is too
   coarse for at least some cruises**. Median `phyto_C`/`POC` is 0.518, which is plausible;
   the upper tail is not. This is a property of the committed method, faithfully reproduced —
   it is reported, not corrected. Any analysis leaning on absolute `nano_C` should either
   derive a cruise-specific per-cell factor or work in relative size-class fractions.

2. **The nano/micro boundary is instrumental, not a size cutoff.** `nano_C` is
   cytometry-only — the `*_NANO.xlsx` microscopy spreadsheets are never read by the
   pipeline. So the split between `nano_C` and `micro_C` is set by the cytometer's gating on
   one side and by what the microscopist counted on the other, with no agreed size threshold
   between the two methods. Double-counting or a gap at the boundary is possible and
   unquantified.

3. **`crypto_ml` is excluded from `nano_C`.** Cryptophytes are counted by both cytometry labs
   and resolved by `pick_cyto_lab()`, but `dataOrganizer.R` converts only `nano_ml` to
   carbon. Cryptophyte carbon is therefore in neither `nano_C` nor `micro_C`.

4. **Hydrography is bottle-level, by design.** `TEMP`/`PSAL` ride along in the HPLC pigment
   master file. The compiled CTD profiles (`CTD_data/compiled_data.csv`) are orphaned — no
   script reads them — so nothing here derives from profile-resolution hydrography, and
   there is no mixed-layer depth. This was a deliberate decision: the bottle-level values
   are ~97% complete on carbon-bearing bottles.

5. **`CP` sits on a mixed-cast basis.** Phase 3 found that `FINAL_DATA_REFINE.csv` — the
   source `getBioData()` reads — is *mostly* but not purely ascent: across 689 bottle rows
   its `cstar` matches the profile ascent value on 444 and the descent value on 146. Ascent
   and descent `CP` differ (descent-vs-bottle R² 0.833 against ascent-vs-bottle 0.983), so a
   minority of `CP` values are on the other cast leg from the majority. Not repaired.

6. **`getBioData()` nulls all non-positive values frame-wide** (`importScripts.R:387`,
   `bioData[bioData <= 0] = NA`). As a QC filter on the optics this is sound — Phase 3
   confirmed the values it removes are genuinely negative raw sensor counts — but it is
   applied to the entire frame, including that source's `depth`, `Latitude` and `Longitude`,
   so a surface sample at 0 dbar or a station at a negative longitude loses those fields
   there too. It does not affect the columns shipped here: `DEPTH`/`LAT`/`LON` come from the
   pigment master file, not from `getBioData()`, which is why `DEPTH` legitimately reaches 0.
   It does mean an optical measurement taken at exactly 0 dbar in that source cannot be
   joined, and it is one reason the `CHL_470`/`BBP_700`/`CP` coverage is lower than the
   hydrography's.

7. **No profile-interpolated optics are present.** `CTD_data/profileOpticsExtract.R` built
   and validated a profile→bottle optics interpolation (ascent, linear, no extrapolation;
   R² = 0.998 / 0.983 / 0.983 for `CHL_470` / `BBP_700` / `CP`, all `*_dz` ≤ 0.45 dbar) but
   it recovers only **1** of the 46 rows that fail the optics filter. Of the 3 rows a naive
   coalesce would fill, 2 have negative raw sensor values and were correctly QC-rejected.
   The remaining 43 are structurally unrecoverable: 31 have no CTD cast at all (BOUSSOLE,
   PERLE, TONGA_2019 station 2) and 12 sit on casts where the sensor was never installed
   (zero `cstar` *and* zero `crover` samples). The optics are missing because the instrument
   was not there. `CTD_data/profile_optics_at_bottles.csv` is retained as the validation
   record and as a bottle-matched profile-optics product in its own right, but nothing from
   it enters this file — so **every optical value here is a bottle measurement** and no
   `*_SRC` provenance column is needed.

8. **`bathymetry` is not shipped.** `other_data/GEBCO_2020_lowRes.nc` is not in the
   repository, so the lookup is skipped and the master table's `bathymetry` column is NA
   throughout. It is not a target column.

9. **The SOCLIM CTD backfill loop is a no-op** (`dataOrganizer.R:103-118`): it matches on
   `merged_data_C$bottle` after the column was renamed to `BOTTLE`, so `which()` always
   returns `integer(0)`. SOCLIM's 33 rows here therefore take `TEMP`/`PSAL` from the pigment
   master like every other cruise. Left unrepaired deliberately — fixing it would change the
   numbers the rebuild is validated against.
