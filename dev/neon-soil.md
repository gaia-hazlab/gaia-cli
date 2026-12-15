# NEON soil sensors

`gaia stage neon-soil` stages the 30-minute soil sensor data of the National
Ecological Observatory Network (NEON), from the products behind
<https://www.neonscience.org/data-collection/soils>:

| `--variables` | product | table | staged variable | units |
|---|---|---|---|---|
| `moisture` | DP1.00094.001 Soil water content and water salinity | `SWS_30_minute` | `VSWCMean` | m3 m-3 |
| `temperature` | DP1.00041.001 Soil temperature | `ST_30_minute` | `soilTempMean` | degC |
| `co2` | DP1.00095.001 Soil CO2 concentration | `SCO2C_30_minute` | `soilCO2concentrationMean` | ppm |
| `heat-flux` | DP1.00040.001 Soil heat flux plate | `SHF_30_minute` | `SHFMean` | W m-2 |

The table and column names come from NEON's documentation and the `neonutilities`
source, not from a download: the first run with a token (the online test
`test_neon_soil_at_wind_river`) confirms them. If NEON renames one, `construct_ragged`
raises a `KeyError` listing the columns it did get.

## Access

NEON's catalog endpoints (`/products`, `/sites`) are open, but `/data` returns
HTTP 403 without a token (checked 2026-12-15). A token is free with a NEON account
and goes in `NEON_TOKEN`.

The download uses NEON's own client, `neonutilities.load_by_product` (conda-forge),
rather than gaia code against `/data`: it follows NEON's file format changes, checks
file integrity and stacks the monthly files into one table per product. It writes
the monthly zip files to a temporary directory and returns DataFrames; nothing is
left on disk.

## What is staged

1. One request to `/sites` gives every site's reference point and the months each
   product has. Sites within 2 km (`SITE_BUFFER_M`) of the AOI with any month in
   the window are read: soil plots lie a few hundred metres from the reference
   point.
2. `load_by_product` per product, `timeindex=30`, basic package, months covering
   the padded window.
3. Each sensor's location is the plot's reference latitude and longitude moved by
   its `northOffset` and `eastOffset` (metres), from the `sensor_positions_<code>`
   table; `depth` is `-zOffset`. Where a sensor moved, the latest position is
   used. Sensors outside the AOI are dropped.
4. Values with the final quality flag set (`finalQF = 1`, or `VSWCFinalQF` for
   soil water) are left out. `time` is `endDateTime`, UTC.

Station ids are `<site>_<plot>_<level>_<variable>`, e.g. `WREF_001_501_VSWCMean`.
The plot is NEON's horizontal position (`HOR`, 001–005) and the level its vertical
position (`VER`, 501 and up, shallow to deep). Each station reports one variable,
because a level number does not mean the same depth for two products.

## Releases

`--release provisional` (default) asks for the latest release plus provisional
data published since, which events of the last year need. `current` is the
latest release alone (fixed, citable, DOI per product); a tag such as
`RELEASE-2026` pins one. The release is in the group's `version` attribute.

# NEON soil properties (`neon-soil-properties`)

Laboratory measurements on soil samples, one product per group
(`neon-soil-properties/<product>`). A static layer: NEON sampled most of this once,
years before any event, so every sample is staged and `time` is its collection date.

| product | NEON | first, last month (/products, 2026-12-15) | station | sample table | measurement tables, joined by |
|---|---|---|---|---|---|
| `megapit` | DP1.00096.001 | 2012-06, 2018-07 | `pitID` | `mgp_perhorizon` | `mgp_perbiogeosample`, `mgp_perbulksample` by `horizonID` |
| `initial` | DP1.10047.001 | 2015-09, 2021-10 | `pitID` | `spc_perhorizon` | `spc_biogeochem`, `spc_particlesize`, `spc_bulkdensity` by `horizonID` |
| `periodic` | DP1.10086.001 | 2013-06, 2026-11 | `plotID` | `sls_soilCoreCollection` | `sls_soilMoisture`, `sls_soilpH`, `sls_soilChemistry` by `sampleID` |

Joins follow NEON's quick-start guides
(<https://github.com/NEONScience/NEON-quick-start-guides>, `Table.joining.md`).
Coordinates come from `mgp_permegapit`, `spc_perplot` and the core table
(`decimalLatitude`, `decimalLongitude`, `elevation`), averaged per station.

What is staged as a property: every numeric field of the measurement tables except
sample bookkeeping (depth columns, coordinates, uncertainties, masses, volumes,
dimensions, ratios of solution to soil, replicate numbers; `NOT_PROPERTIES`), plus
`soilTemp` and `litterDepth` from periodic cores. Rows sharing a join key are
averaged: analytical replicates, or several bulk density clods in one horizon.
Units and descriptions come from the `variables_<code>` table that
`neonutilities` returns, so they are whatever NEON publishes (`percent`,
`gramsPerGram`, `centimolesPerKilogram`, …), not converted.

Field lists were read from the NMDC schema's copies of NEON's tables
(<https://github.com/microbiomedata/metadata_converter/tree/main/docs/neon>) and
NEON's Megapit tutorial, not from a download. That copy of `mgp_perbiogeosample`
lists only texture fields, but NEON's tutorial reads `carbonTot`, `nitrogenTot` and
`sulfurTot` from it, so the current table has chemistry too. Because properties are
taken from whatever numeric columns arrive, a field list that differs from these
copies changes what is staged, not whether it works.

Left out of `periodic`: cores incubated in the field for net N mineralization
(`nTransBoutType = tFinal`), and the KCl-extractable ammonium and nitrate tables
(`ntr_*`), whose incubated and initial samples need pairing to mean anything.

Not staged from NEON, and could be: root biomass and chemistry (DP1.10066.001 Megapit,
DP1.10067.001 periodic), soil microbe biomass (DP1.10104.001), and the `ntr_*`
nitrogen transformation rates.
