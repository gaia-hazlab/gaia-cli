---
title: Datasets
---

| dataset | what | coverage | grid | time | group |
|---|---|---|---|---|---|
| [`synoptic`](#synoptic) | weather station reports | mostly US, Alaska included | stations | every report | `stations/synoptic` |
| [`nrcs`](#nrcs) | NRCS SNOTEL and SCAN station reports: soil moisture, snow | western US, Alaska; SCAN US-wide | stations | hourly | `stations/nrcs` |
| [`prism`](#prism) | PRISM daily precipitation and temperature | CONUS, 1981 on | 800 m | daily | `rasters/prism` |
| [`hrrr`](#hrrr) | NOAA HRRR analysis | CONUS, 2014-10 on | 3 km | hourly | `rasters/hrrr` |
| [`era5`](#era5) | ECMWF ERA5 reanalysis, single levels | global, 1940 on (a few months behind) | 0.25° | hourly | `rasters/era5` |
| [`stage4`](#stage4) | NCEP Stage IV precipitation | CONUS, 2002 on; Alaska, 2020-07 on | 4.8 km | daily, 6-hourly, hourly | `stage4/<accumulation>` |
| [`nlcd`](#nlcd) | Annual NLCD land cover | CONUS, 1985–2024 | 30 m | static | `rasters/nlcd` |
| [`dem`](#dem) | elevation | global (`cop30`), US (`usgs10m`) | 30 m, 10 m | static | `dem/<product>` |
| [`soil`](#soil) | soil properties | CONUS | 100 m, 30 m | static | `soil/<product>` |
| [`burn-severity`](#burn-severity) | BAER soil burn severity | CONUS, fires 2017 on | 20–30 m | static | `rasters/burn-severity` |
| [`sentinel1-rtc`](#sentinel1-rtc) | Sentinel-1 radar backscatter | global, 2014-10 on | 10 m | each pass | `rasters/sentinel1-rtc` |
| [`opera-rtc`](#opera-rtc) | OPERA Sentinel-1 radar backscatter (NASA Earthdata) | land north of 60° S, 2016-04 on | 30 m | each pass | `rasters/opera-rtc` |
| [`nisar-gcov`](#nisar-gcov) | NISAR L-band radar backscatter (NASA Earthdata) | global, 2025-11 on | 10–20 m | each pass | `rasters/nisar-gcov` |
| [`nisar-sme2`](#nisar-sme2) | NISAR soil moisture, provisional (NASA Earthdata) | global, 2025-11 on | 200 m | each frame | `rasters/nisar-sme2` |
| [`smap`](#smap) | SMAP L-band brightness temperature and soil moisture (NASA Earthdata) | global to 85°, 2015-03-31 on | 9 km | daily, AM and PM passes | `rasters/smap` |
| [`smap-l4`](#smap-l4) | SMAP Level-4 surface and root-zone soil moisture, model-assimilated (NASA Earthdata) | global to 85°, 2015-03-31 on | 9 km | 3-hourly means | `rasters/smap-l4` |
| [`sentinel2`](#sentinel2) | Sentinel-2 surface reflectance | global, 2015-06 on | 10 m | each pass | `rasters/sentinel2` |
| [`seismic`](#seismic) | seismic waveforms (EarthScope FDSN) | global | stations | native rate, raw counts | `waveforms/seismic/<rate>hz` |
| [`infrasound`](#infrasound) | infrasound waveforms (EarthScope FDSN) | global | sensors | native rate, raw counts | `waveforms/infrasound/<rate>hz` |

A dataset that the AOI or window misses (for example `prism` in Alaska) is skipped
with a warning. Licenses differ: check each group's `license` attribute before sharing
a store.

Variables keep their source's names (PRISM `ppt`, ERA5 `tp`), in SI units, in staged
and aligned stores. Quantities that several datasets have also carry a common name in
`gaia:common-name`:

| common name | variables |
|---|---|
| `precipitation` (mm) | `prism` `ppt`, `hrrr` `precipitation_surface`, `stage4` `apcp`, `era5` `tp`, `synoptic` `precip_accum` (a running total) |
| `temperature` (degC, 2 m air) | `prism` `tmean`, `hrrr` `temperature_2m`, `era5` `t2m` |
| `gamma0_hh`, `gamma0_hv`, `gamma0_vv`, `gamma0_vh` (linear power) | `sentinel1-rtc` and `opera-rtc` `hh`, `hv`, `vv`, `vh`; `nisar-gcov` `HHHH`, `HVHV`, `VVVV`, `VHVH` |

To select by common name, use [cf-xarray](https://cf-xarray.readthedocs.io) with
gaia's criteria:

```python
import cf_xarray as cfxr
from gaia_cli.datasets import cf_criteria

cfxr.set_options(custom_criteria=cf_criteria())
ds.cf["precipitation"]   # ppt in a PRISM group, tp in an ERA5 group
```

`ds.cf[...]` also takes CF standard names, e.g. `lwe_thickness_of_precipitation_amount`.

(synoptic)=
## Synoptic stations

Station reports from the [Synoptic Data](https://synopticdata.com) API. Requires a
`SYNOPTIC_TOKEN`.

- `precip_accum` (default) is staged as a running total in mm. Other Synoptic
  variables, such as `air_temp`, keep their Synoptic units.
- Every report is kept, as a CF ragged array. `gaia_cli.stations.to_grid(ds)` puts the
  reports on a regular hourly (or daily) grid, and `to_dataframe(ds)` gives one row per
  report.
- License: set by each station network.

(nrcs)=
## NRCS SNOTEL and SCAN

Hourly station reports from the NRCS [Air and Water Database](https://wcc.sc.egov.usda.gov/awdbRestApi/swagger-ui/index.html):
SNOTEL in the western mountains and Alaska, and SCAN across the US. No token needed.

- `--variables` takes AWDB element codes: `SMS` (default, volumetric soil moisture),
  `STO` (soil temperature), `WTEQ` (snow water equivalent), `SNWD` (snow depth),
  `PREC` (precipitation since October 1), `TOBS` (air temperature), ….
- Sensors below ground are named for their depth in cm: `SMS_5cm`, `SMS_10cm`,
  `SMS_20cm`, `SMS_51cm`, `SMS_102cm` (2, 4, 8, 20, 40 in). The `depth` attribute has
  the exact value.
- Units are SI: soil moisture in m³ m⁻³ (AWDB's percent / 100), mm, °C. Times are UTC
  (AWDB reports local standard time). Data NRCS marks suspect are left out.
- Closed stations are included when their record overlaps the window.
- Every report is kept, as a CF ragged array, like `synoptic`.
- License: U.S. public domain.

Other soil moisture sources, and why NRCS rather than Synoptic, are in the developer
notes ([soil-moisture.md](https://github.com/gaia-hazlab/gaia-cli/blob/main/dev/soil-moisture.md)).

(neon-soil)=
## NEON soil sensors

30-minute soil sensor data from the soil plots of [NEON](https://www.neonscience.org/data-collection/soils)
terrestrial sites (46 sites, from Alaska to Puerto Rico, since 2016), through NEON's
`neonutilities`. Requires a `NEON_TOKEN`, free from a
[NEON account](https://www.neonscience.org/resources/learning-hub/tutorials/neon-api-tokens-tutorial).

- `--variables`: `moisture` (default, `VSWCMean` in m³ m⁻³), `temperature`
  (`soilTempMean`, °C), `co2` (`soilCO2concentrationMean`, ppm), `heat-flux`
  (`SHFMean`, W m⁻²).
- Each sensor is a station: a site has five soil plots, each with sensors at several
  depths. `depth` (m below the surface), `site`, `plot` and `level`
  describe it; the station id is `<site>_<plot>_<level>_<variable>`.
- Times are UTC, the end of each 30-minute period. Values NEON flags (`finalQF = 1`)
  are left out.
- `--release`: `provisional` (default: the latest release plus newer provisional
  data), `current` (the latest release only) or a tag such as `RELEASE-2026`.
- Every value is kept, as a CF ragged array, like `synoptic`.
- License: CC0-1.0.

(neon-soil-properties)=
## NEON soil properties

Laboratory soil properties from samples at [NEON](https://www.neonscience.org/data-collection/soils)
terrestrial sites, by horizon or core, through `neonutilities`. Requires a `NEON_TOKEN`.
A static layer: every sample is kept, whatever its date, with `time` its collection date.

| `--product` | NEON product | samples | properties |
|---|---|---|---|
| `periodic` (default) | DP1.10086.001 | cores to 30 cm at plots around the tower, organic and mineral horizons, repeated since 2013 | gravimetric moisture, pH (water, CaCl2), organic C, total N, C:N, soil temperature, litter depth |
| `initial` | DP1.10047.001 | pits to about 1 m at up to 34 plots per site, by horizon, once (2015–2021) | texture fractions, coarse fragments, bulk density, water retention, C, N, S, pH, CEC and exchangeable bases, extractable Al, Fe, Mn, P, saturation extract ions, carbonates, gypsum |
| `megapit` | DP1.00096.001 | one pit per site to 2 m (3 m in Alaska), by horizon, once (2012–2018) | texture, bulk density, C, N, S and other chemistry |

- Each pit (`megapit`, `initial`) or plot (`periodic`) is a station; each sample is an
  observation with `top_depth` and `bottom_depth` (cm) and `horizon`. Several samples
  share a date, so read it with `gaia_cli.stations.to_dataframe(ds)`, not `to_grid`.
- Variables keep NEON's field names and units (`units` attribute, from NEON's
  variables table); replicates of a sample are averaged.
- Periodic cores incubated in the field for nitrogen mineralization are left out.
- `--release` as for `neon-soil`. License: CC0-1.0.

(prism)=
## PRISM

[PRISM](https://prism.oregonstate.edu) AN81d daily grids, 800 m, EPSG:4269.

- Variables: `ppt` (default, mm), `tmin`, `tmax`, `tmean` (degC).
- A **PRISM day** D covers 12:00 UTC on D−1 to 12:00 UTC on D. The value is stamped
  D 00:00, and `time_bounds` gives the true period.
- Read from a public cache of PRISM's grids, browsable in
  [STAC Browser](https://browser.moregeo.it/external/s3.kopah.uw.edu/gaia/public/prism/collection.json).
  Recent grids are re-released by PRISM for about 6 months; each value records its
  `prism_release` (8 is final).
- License: [PRISM terms of use](https://prism.oregonstate.edu/terms/).

(hrrr)=
## HRRR

NOAA High-Resolution Rapid Refresh analysis from
[dynamical.org](https://dynamical.org/catalog/noaa-hrrr-analysis/), 3 km, Lambert
Conformal Conic, hourly.

- Variable: `precipitation-surface` (default, staged as `precipitation_surface` in mm
  per hour), or any other in `gaia stage hrrr --help`.
- Precipitation is **hour-ending**: the value at 13:00 fell between 12:00 and 13:00
  UTC.
- Wind components are grid-relative, not east/north.
- License: CC-BY-4.0.

(era5)=
## ERA5

ECMWF [ERA5](https://doi.org/10.1002/qj.3803) hourly reanalysis on single levels,
read from [Earthmover](https://earthmover.io)'s Icechunk copy, 0.25°, EPSG:4326.
Requires a free Earthmover account: set `ARRAYLAKE_TOKEN` to an API key (Organization
Settings → API Clients), or run `arraylake auth login` once.

- Variables keep their ECMWF short names. By default: `tp` (total precipitation,
  mm), `sf` (snowfall, mm of water equivalent), `t2m` (2 m temperature, degC),
  `swvl1` and `swvl2` (soil water, 0–7 and 7–28 cm, m³ m⁻³) and `sd` (snow depth,
  mm of water equivalent).
- Others worth adding with `-v`: `d2m`, `u10`, `v10`, `sp` (to compare with HRRR;
  ERA5 winds are east/north), `ssrd` (solar radiation, for snowmelt), `stl1` (soil
  temperature, frozen ground), `cp`/`lsp` (convective and large-scale
  precipitation), `tcwv` (column water vapour). See `gaia stage era5 --help` for
  all of them.
- Not in this copy: daily `t2m` minimum and maximum (`gaia align` can derive them
  from hourly `t2m`), deeper soil water (`swvl3`, `swvl4`), runoff, snowmelt,
  evaporation, snow density and moisture transport (IVT).
- Every value is **hour-ending**, like HRRR: `tp` at 13:00 fell between 12:00 and
  13:00 UTC.
- The free copy is updated quarterly, so the latest months are missing.
- On glaciers ERA5 models a deep snowpack, so `sd` stays in the metres all year.
- `orography` (m) is the height of the model's terrain: smoothed, roughly each
  cell's mean. Every ERA5 surface value (`t2m`, `sf`, `sd`, ...) is valid at that
  height, not on the ground below it, and regridding onto a finer grid adds no
  terrain. In the mountains it is far below the peaks (around Peters Dome
  1,200–2,100 m against ~2,760 m at the source), so there ERA5 is too warm, puts
  too much of its precipitation down as rain, and spreads orographic precipitation
  over the whole cell. The usual first correction is a lapse rate:
  `t2m − 6.5 °C/km × (elevation − orography)`, with `elevation` from a DEM. Real
  lapse rates vary (inversions in valleys, Alaskan winters), so treat it as an
  estimate. On a map, `elevation − orography` says more than `orography` alone.
- ERA5 is a model run constrained by observations, not an interpolation of stations
  like PRISM. It assimilates surface stations (pressure, and 2 m temperature and
  humidity in its land-surface analysis) and, over the US from 2009, radar–gauge
  precipitation, but its `tp` is a short forecast and its values are cell means.
- License: CC-BY-4.0; keep the Copernicus `acknowledgement` attribute.

(stage4)=
## Stage IV

NCEP/EMC [Stage IV](https://gdex.ucar.edu/datasets/d507005/) radar and gauge
precipitation analyses, about 4.8 km, polar stereographic.

- Staged as `apcp` (GRIB's APCP, total precipitation) in mm, one group per
  `--accumulation`: `daily` (default,
  `stage4/daily`), `sixhourly` or `hourly`. The daily value stamped D covers 12:00 UTC on
  D−1 to 12:00 UTC on D, the same as a PRISM day. 6-hourly and hourly values are
  stamped at the end of their period, like HRRR.
- Hourly grids have no data over parts of the western US (including Washington) before
  2018: those steps are NaN, with a warning. Alaska has no hourly grids.
- The grid follows the AOI: CONUS from 2002, or Alaska from 2020-07-01. An Alaska
  window starting earlier is an error.
- Fetched from the NCAR GDEX archive, one day at a time, into a local cache
  (`./.cache/gaia/stage4` under the directory gaia runs in, or `STAGE4_CACHE`). Days
  missing from the archive are NaN.
- License: CC-BY-4.0.

(nlcd)=
## NLCD

USGS [Annual National Land Cover Database](https://www.usgs.gov/centers/eros/science/annual-national-land-cover-database),
30 m, one year (`--year`, default 2021). Classes are integer codes with CF
`flag_values`/`flag_meanings`. License: U.S. public domain.

(dem)=
## DEM

| `--product` | source | heights | coverage |
|---|---|---|---|
| `cop30` (default) | [Copernicus GLO-30](https://doi.org/10.5069/G9028PQB), surface model, 30 m | EGM2008 | global |
| `usgs10m` | [USGS 3DEP 1/3 arc-second](https://doi.org/10.5069/G98K778D), bare earth, 10 m | NAVD88 | US |

Heights are not converted between vertical datums. Each product is its own group, so
one store can hold both.

(soil)=
## Soil

| `--product` | source | variables |
|---|---|---|
| `solus100` (default) | [SOLUS100](https://doi.org/10.15482/USDA.ADC/25033856), 100 m, CC-BY-4.0 | surface clay, sand, silt, bulk density, pH, CEC, and depth to bedrock |
| `statsgo` | [STATSGO K-factor](https://doi.org/10.5066/P13WAPYV), 30 m from 1:250,000 polygons, public domain | `kffact`, soil erodibility |

(burn-severity)=
## Burn severity

USDA Forest Service [BAER](https://burnseverity.cr.usgs.gov/baer/) soil burn severity
maps, chosen by the AOI. Where several fires intersect it, choose one with `--fire`
(part of its name) and `--year`. Classes: 1 unburned to very low, 2 low, 3 moderate,
4 high. Each fire keeps its own grid. License: U.S. public domain.

(sentinel1-rtc)=
## Sentinel-1 RTC

Sentinel-1 radiometrically terrain-corrected backscatter from
[Planetary Computer](https://planetarycomputer.microsoft.com/dataset/sentinel-1-rtc),
10 m, in the scenes' UTM zone. No account needed.

- `vv` and `vh` (default; `--polarizations` also takes `hh`, `hv`): gamma0 as
  **linear power**; `10 * log10(vv)` gives dB.
- One time step per satellite pass, at the pass's start time. Each step records its
  `platform`, `orbit_state`, `relative_orbit` (track) and `absolute_orbit`, and
  `--orbit-state` and `--relative-orbit` keep only some of them.
- Sentinel-1B stopped in December 2021, so 2022–2024 has a 12-day repeat in most
  places.
- License: CC-BY-4.0.

```bash
gaia stage sentinel1-rtc -i aoi.geojson -s 2023-09-01 -e 2023-09-30 -o out --relative-orbit 131
```

In a stage file, keep only the last pass before and the first pass after an event, on
each track that has both:

```yaml
time: 2023-09-14T02:06:49Z
datasets:
  sentinel1-rtc:
    window:
      pre:  {before: 30d, select: last}
      post: {after: 30d,  select: first}
    match: relative_orbit
```

Each pass then has a `window` coordinate, `pre` or `post`.

(opera-rtc)=
## OPERA RTC

Sentinel-1 backscatter processed by JPL's
[OPERA](https://hyp3-docs.asf.alaska.edu/guides/opera_rtc_product_guide/) project,
one burst at a time, from ASF DAAC: 30 m, in the bursts' UTM zone. It's an
alternative to `sentinel1-rtc`, with the same options, coordinates and stage-file
windows. Needs a free [Earthdata Login](https://urs.earthdata.nasa.gov) account: set
`EARTHDATA_TOKEN` to a
[user token](https://urs.earthdata.nasa.gov/documentation/for_users/user_token),
which expires after 60 days.

- `vv` and `vh` (default; `--polarizations` also takes `hh`, `hv`): gamma0 as
  **linear power**.
- `mask` (default): the layover and shadow mask of the pass's track, from OPERA's
  static layers, as CF flags (`valid`, `shadow`, `layover`, `layover_and_shadow`,
  `no_data`). `--static` also takes `local_incidence_angle` (from the terrain normal)
  and `incidence_angle` (from the ellipsoid normal), in degrees, `number_of_looks`,
  `rtc_anf_gamma0_to_beta0` and `rtc_anf_gamma0_to_sigma0`. Each is a variable along
  `time`: every pass gets its track's layers, read only for the tracks of the chosen
  passes.
- One time step per pass, its bursts mosaicked, with the same `platform`,
  `orbit_state`, `relative_orbit` and `absolute_orbit` coordinates as
  `sentinel1-rtc`, plus `burst_ids`.
- From 2016-04-14 (OPERA's own processing from 2022), over land north of 60° S.
- License: CC0-1.0 (NASA Earthdata data use policy).

```bash
gaia stage opera-rtc -i aoi.geojson -s 2023-09-01 -e 2023-09-30 -o out --relative-orbit 131
gaia stage opera-rtc -i aoi.geojson -s 2023-09-01 -e 2023-09-30 -o out --static mask --static local_incidence_angle
```

(nisar-gcov)=
## NISAR GCOV

L-band (24 cm) backscatter from [NISAR](https://nisar-docs.asf.alaska.edu/gcov/)'s
geocoded polarimetric covariance product (GCOV), radiometrically terrain corrected,
from ASF DAAC: 10 m in 40 MHz mode (20 m in 20 MHz mode), in the frames' UTM zone.
Needs `EARTHDATA_TOKEN`, as `opera-rtc` does.

- `HHHH` and `HVHV` (default; `--terms` also takes `VVVV`, `VHVH` where quad-pol): the
  diagonal covariance terms of frequency A, gamma0 as **linear power**, like
  `sentinel1-rtc`'s `hh` and `hv`. Most land is imaged HH+HV, where Sentinel-1 is
  usually VV+VH: compare like with like through the common names above.
- `mask` (default): 0 where a sample isn't valid (partly focused), 255 outside the
  swath, else the subswath number. `--layers` also takes `numberOfLooks` and
  `rtcGammaToSigmaFactor` (gamma0 × factor = sigma0).
- `--maturity validated` (default) reads `NISAR_L2_GCOV_V1`, acquired from
  2026-10-21; `--maturity provisional` reads `NISAR_L2_GCOV_PROVISIONAL_V1`, mostly
  2026-06-17 to 2026-10-23 (to be superseded by reprocessing in 2027). A store never
  mixes the two.
- One time step per pass, its frames mosaicked, with the `platform`, `orbit_state`,
  `relative_orbit` and `absolute_orbit` coordinates, plus `frames` and
  `range_bandwidth`.
- Each frame's grids are read remotely from its HDF5 file (about 7 GB), in 4
  processes: a few seconds per pass.
- License: CC0-1.0 (NASA Earthdata data use policy).

```bash
gaia stage nisar-gcov -i aoi.geojson -s 2026-10-21 -e 2026-11-08 -o out
gaia stage nisar-gcov -i aoi.geojson -s 2026-07-01 -e 2026-10-20 -o out --maturity provisional --relative-orbit 172
```

(nisar-sme2)=
## NISAR SME2

Soil moisture retrieved from [NISAR](https://nisar-docs.asf.alaska.edu/sme2/)'s
L-band backscatter time series: JPL's Level-3 product (SME2), 200 m on EASE-Grid 2.0
Global (EPSG:6933), from ASF DAAC. Needs `EARTHDATA_TOKEN`, as `opera-rtc` does.

- **Provisional only.** `NISAR_L3_SME2_PROVISIONAL_V1` is the only release so far. It
  isn't fully calibrated, and a validated release is planned for 2027.
- Default variables:
  - `soilMoisture` (m³ m⁻³, 0.02–0.60) and `soilMoistureUncertainty`;
  - `retrievalQualityFlag`: bit 0 set means the retrieval isn't recommended; bits 1–3
    say which algorithms (PMI, TSR, DSG) contributed;
  - `surfaceQualityFlag`: water, urban, precipitation, snow, frozen ground, terrain and
    dense-vegetation bits.

  `--variables` also takes the ancillary `landCover`, `localIncidenceAngle` and
  `waterbodyFraction`.
- **One time step per frame, not per pass.** A pass's frames overlap, and each frame's
  retrieval differs in the overlap (by 0.03 m³ m⁻³ RMS over Odessa, WA), so they are
  kept apart rather than mosaicked. The coordinates `platform`, `orbit_state`,
  `relative_orbit`, `absolute_orbit` and `frame` are along `time`.
- No quality masking: −9999 is NaN, and the flags (int16, −9999 where missing) are for
  you to apply.
- Soil moisture has the CF standard name `volume_fraction_of_condensed_water_in_soil`,
  as `smap`'s, `era5`'s and `nrcs`'s do.
- Each frame's grids are read remotely from its HDF5 file (about 100 MB), in 4
  processes: a second or two per frame.
- License: CC0-1.0 (NASA Earthdata data use policy).

```bash
gaia stage nisar-sme2 -i aoi.geojson -s 2026-09-01 -e 2026-10-31 -o out
gaia stage nisar-sme2 -i aoi.geojson -s 2026-09-01 -e 2026-10-31 -o out --orbit-state ascending --variables soilMoisture --variables waterbodyFraction
```

(smap)=
## SMAP

L-band (1.4 GHz) radiometer brightness temperature and the soil moisture retrieved
from it, from NASA's [SMAP](https://nsidc.org/data/spl3smp_e/versions/6) mission:
NSIDC DAAC's enhanced Level-3 product (`SPL3SMP_E`, version 6), 9 km on EASE-Grid 2.0
Global (EPSG:6933). Needs `EARTHDATA_TOKEN`, as `opera-rtc` does.

- Default variables: `soil_moisture` and `soil_moisture_error` (m³ m⁻³, about the top
  5 cm), `tb_v_corrected` and `tb_h_corrected` (brightness temperature, K, with water
  bodies removed), and the bit flags `retrieval_qual_flag`, `tb_qual_flag_v`,
  `tb_qual_flag_h` and `surface_flag`. `--variables` takes any other grid of the files,
  e.g. `soil_moisture_scah`, `tb_v_uncorrected`, `surface_temperature`,
  `vegetation_opacity`; see `gaia stage smap --help`.
- Each variable comes twice: the morning (6 AM, descending) pass as named, the evening
  (6 PM, ascending) pass with `_pm`, e.g. `soil_moisture_pm`. `--orbit-state
  descending` or `ascending` reads one of them.
- One time step per UTC day, with `time_bounds` covering the day. Each cell is a
  snapshot taken when a swath crossed it, so over a large AOI one day's cells can be
  hours apart. SMAP sees a mid-latitude AOI every 2–3 days: on other days its cells
  are NaN.
- No quality masking: −9999 is NaN, and the flags (uint16, 65534 where missing) are
  for you to apply, with their `flag_masks` and `flag_meanings` attributes. Days
  missing from the archive are NaN, with a warning.
- Soil moisture has the CF standard name `volume_fraction_of_condensed_water_in_soil`,
  as `era5`'s `swvl1` and `swvl2` and `nrcs`'s `SMS` do:
  `ds.cf[["volume_fraction_of_condensed_water_in_soil"]]` selects both passes'.
- For root-zone soil moisture, or a value at every cell and step, see
  [`smap-l4`](#smap-l4), which compares the two.
- License: CC0-1.0 (NASA Earthdata data use policy).

```bash
gaia stage smap -i aoi.geojson -s 2025-09-01 -e 2025-09-10 -o out
gaia stage smap -i aoi.geojson -s 2025-09-01 -e 2025-09-10 -o out --orbit-state descending --variables soil_moisture
```

(smap-l4)=
## SMAP Level 4

Surface and root-zone soil moisture from NASA's
[SMAP Level-4](https://nsidc.org/data/spl4smgp/versions/8) product (`SPL4SMGP`,
version 8): SMAP's brightness temperatures assimilated into a land model, as 3-hour
means of every land cell, on `smap`'s 9 km EASE-Grid 2.0. Needs `EARTHDATA_TOKEN`.

It is a model run constrained by SMAP, not a retrieval. NASA GMAO runs its GEOS
Catchment land surface model on the 9 km grid, driven by the hourly 0.25° surface
meteorology of GMAO's own weather analysis (GEOS-FP). Every 3 hours an ensemble Kalman
filter corrects the model's soil moisture and temperature toward SMAP's L-band
brightness temperatures (`SPL1CTB`, both passes), except where the model has heavy
rain, frozen soil or snow. Those are the only observations it assimilates; it uses
neither ERA5 nor NLDAS.

|  | `smap` (Level 3) | `smap-l4` (Level 4) |
|---|---|---|
| Soil moisture | retrieved from each pass's brightness temperatures | Catchment's, corrected toward the brightness temperatures |
| Depth | about the top 5 cm | 0–5 cm, 0–100 cm, and to the model's bedrock |
| Coverage | cells under a swath: every 2–3 days at mid-latitudes | every land cell, every 3 hours |
| Time | snapshots at about 6 AM and 6 PM local | 3-hour means |
| Also | brightness temperatures, retrieval inputs, quality flags | the model's snow, soil temperature, fluxes and forcing |

The two aren't independent: both come from the same brightness temperatures, and
Version 8's radiative transfer model takes its parameters from Level 3's retrieval.
Level 4 doesn't take its average wetness from SMAP. Before assimilating SMAP's
brightness temperatures, it rescales them to the model's own seasonal and daily
cycle. SMAP therefore corrects departures from normal, such as a storm the forcing
missed or a dry spell, but not the normal level itself. Level 4's long-term mean at a
cell is Catchment's, and it can sit at a constant offset from Level 3 or an in situ
sensor. NASA's accuracy figures (unbiased RMSE) are computed after removing that
offset. To compare Level 4 with other soil moisture, use anomalies or correlations,
not absolute values.

- Default variables: `sm_surface` (0–5 cm), `sm_rootzone` (0–100 cm) and `sm_profile`
  (to the model's bedrock), all m³ m⁻³. `--variables` takes any other of the files' 45
  grids, e.g. `snow_mass`, `surface_temp`, `soil_temp_layer1`,
  `precipitation_total_surface_flux`, `sm_rootzone_wetness`; see
  `gaia stage smap-l4 --help`.
- Eight time steps a day, each the mean of the 3 hours ending at it (`time_bounds`,
  `cell_methods: "time: mean"`). Steps missing from the archive are NaN, with a warning.
- Each file stores each variable as one global chunk, so any AOI downloads all of it:
  about 4.3 MB per soil moisture variable and step, roughly 100 MB a day for the
  defaults. Long windows over small AOIs cost as much as global ones.
- Only `sm_surface` has the standard name `volume_fraction_of_condensed_water_in_soil`
  (its depth is `smap`'s `soil_moisture`'s); the deeper layers' `long_name` gives their
  depth.
- Precipitation (`precipitation_total_surface_flux`) drives the soil moisture most. It
  is GEOS-FP's, corrected to daily totals from NOAA CPC Unified gauges in North America
  (south to 13° N) for the whole record. The corrections taper off between 50° and 60°
  latitude, so most of Alaska and northern Canada get GEOS-FP's own. Elsewhere the
  corrections come from IMERG-Final through September 2025 and are absent after.
- License: CC0-1.0 (NASA Earthdata data use policy).

```bash
gaia stage smap-l4 -i aoi.geojson -s 2025-07-01 -e 2025-07-03 -o out
gaia stage smap-l4 -i aoi.geojson -s 2025-07-01 -e 2025-07-03 -o out --variables sm_surface snow_mass
```

(sentinel2)=
## Sentinel-2

Sentinel-2 Level-2A surface reflectance from
[Planetary Computer](https://planetarycomputer.microsoft.com/dataset/sentinel-2-l2a),
at 10 m in the scenes' UTM zone. No account needed.

- `--bands` by common name: `blue`, `green`, `red`, `nir`, `swir16` and `scl` by default;
  also `coastal`, `rededge1`–`3`, `nir08`, `nir09`, `swir22`. Reflectance is 0–1;
  20 m and 60 m bands are upsampled to 10 m.
- `scl` is the scene classification (clouds, shadows, snow, water, …) as CF flags; mask
  clouds with `ds.where(~ds.scl.isin([3, 8, 9, 10]))`.
- One time step per satellite pass, its tiles mosaicked. `--max-cloud-cover` skips
  tiles cloudier than a percentage; that is the cloud cover of the whole 110 km tile,
  not the AOI's.
- Like `sentinel1-rtc`, a stage file can keep the last pass before and the first after
  an event with `pre`/`post` windows, as in the [Sentinel-1 example](#sentinel1-rtc).
- License: Copernicus Sentinel data terms (free, with attribution).

```bash
gaia stage sentinel2 -i aoi.geojson -s 2023-09-01 -e 2023-09-30 -o out --max-cloud-cover 50
```
(seismic)=
## Seismic

Seismic waveforms from [EarthScope](https://www.earthscope.org)'s FDSN web services,
for the stations inside the AOI (use a circle, e.g. `radius_km: 250`, to limit the
distance).

- `--channel` (default `HH?,BH?`) lists channel codes in order of preference: each
  station keeps every channel of the first band it has, at its lowest location code.
  A station with HH and BH channels gives HHZ, HHN and HHE only. `--network`,
  `--station` and `--location` take FDSN codes with `?` and `*` wildcards.
- Stored as **raw counts at each channel's native rate**, one group per rate
  (`waveforms/seismic/50hz`, `.../100hz`), next to two tables: `sites` (one row per
  station position, with `distance_km` and `back_azimuth` from the stage file's
  `origin`, else the AOI's centroid) and `channels` (one row per channel requested,
  with its orientation, sensitivity and the group holding its data). Gaps are NaN on
  read.
- Samples snap to a grid starting at the window's start; `time_offset` gives each
  channel's true sample times, `time + time_offset`.
- With `node = tree["waveforms/seismic"]`, `gaia_cli.waveforms.to_physical(node,
  "50hz")` gives velocity (m/s) as counts / sensitivity, and
  `gaia_cli.waveforms.to_grid(node, rate=20)` puts every channel on one common grid.
- The window is read exactly, without the one-day padding of other datasets.
- License: set by each seismic network; `waveforms/seismic` lists its `networks`.

(infrasound)=
## Infrasound

Infrasound (pressure) waveforms from the same EarthScope services, stored like
[`seismic`](#seismic), in `waveforms/infrasound/<rate>hz` with `sites` and `channels`
tables.

- `--channel` (default `BDF,HDF`) lists channel codes in order of preference, chosen
  **per sensor position** rather than per station, so every element of an array is
  kept, whether its elements are stations (IM.I53H1 to H8) or location codes (AV.KENI
  01 to 06). Where one sensor has several streams (AK `EP` at 40 Hz and `20` at 20 Hz),
  the fastest is kept.
- `gaia_cli.waveforms.to_physical(node, "40hz")` gives pressure (Pa) as counts /
  sensitivity, the same as obspy's `remove_sensitivity`.
- License: set by each network; `waveforms/infrasound` lists its `networks`.
