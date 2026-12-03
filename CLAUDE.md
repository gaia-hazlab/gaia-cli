# Claude Instructions

## Python Environment
Always use `pixi run python ...` when running Python commands. Do NOT create virtual environments (no `python -m venv`, `conda create`, `uv venv`, etc.). All Python execution should go through pixi.

## Common Commands

```bash
# Run tests
pixi run test
pixi run coverage    # tests + line coverage of src/gaia_cli (pytest-cov), fails below 90% (CI)
pixi run test-online # network smoke tests, marked @pytest.mark.online (skipped by default)

pixi run typecheck   # ty check src/

pixi run docs        # preview the MyST user docs (docs/); docs-build builds them
pixi run strip-notebooks  # examples/*.ipynb are committed without outputs; the docs build runs them

# Lint code & format
pixi run lint        # ruff check --fix + format, src and tests
pixi run lint-check  # the same, check only (CI)
```

## Code Style

This project uses [ruff](https://docs.astral.sh/ruff/) for linting and formatting.

- Run `pixi run lint` to check for issues; fix violations before committing
- Run `pixi run typecheck` to check type annotations
- Do not add type annotations, docstrings, or comments to code you did not change
- Keep changes minimal and focused — avoid refactoring unrelated code
- Prefer xarray operations (`sel`, `where`, `groupby` with grouper objects such as
  `BinGrouper`, `resample`, broadcasting over named dims) to converting to NumPy arrays
  with `.values` and indexing by hand, in code and notebooks alike

## Project Structure

- Source lives under `src/gaia_cli/` (src layout)

```
src/gaia_cli/
  __main__.py     # python -m gaia_cli entrypoint
  cli.py          # CLI app & subcommand registration
  runner.py       # "gaia stage": runs a stage file, preset or one dataset's flags; builds the dataset commands
  stagefile.py    # stage.yaml: read, validate, resolve; coverage checks
  aoi.py          # AOI forms: vector file, bbox, intersects, circle
  window.py       # times, durations and window grammar
  io.py           # Shared I/O: clipping, Zarr and STAC Item writing, object stores
  fetch.py        # HTTP get/post for every upstream request: default timeout, retries with backoff
  provenance.py   # provenance attributes and STAC Items
  stac.py         # Planetary Computer STAC search, SAS signing, odc-stac loading; scene grouping and selection
  earthdata.py    # NASA Earthdata: asf_search to pystac Items, ASF-signed COG URLs (EARTHDATA_TOKEN)
  dmrpp.py        # HDF5 reads through DAACs' DMR++ sidecars (VirtualiZarr), each file signed when read: smap, smap-l4
  catalog.py      # "gaia catalog rebuild"
  align.py        # "gaia align": time aggregation and regridding onto one grid
  check.py        # "gaia check": summarize a store's groups; report what align can't use
  regrid.py       # per-array spatial regridding methods
  presets/        # built-in stage files (conus-precip)
  stations.py     # ragged-array helpers for station data: to_dataframe, to_grid
  waveforms.py    # FDSN station/dataselect, miniSEED decoding; sites/channels tables + native-rate groups; the shared load(); to_physical, to_grid
  prism_cache/    # rolling S3 cache of PRISM COGs (no other gaia_cli imports)
  datasets/       # one module per data source (load(), EXTENT, KIND; see dev/adding-a-dataset.md)
    __init__.py   # DATASETS registry: name -> module
    synoptic.py   # Synoptic API station reports (CF ragged array)
    nrcs.py       # NRCS AWDB SNOTEL/SCAN hourly station reports: soil moisture by depth (CF ragged array)
    prism.py      # PRISM daily grids (from prism_cache); also `gaia prism fill`
    hrrr.py       # HRRR analysis (Icechunk)
    era5.py       # ERA5 hourly single levels (Earthmover Icechunk via arraylake; ARRAYLAKE_TOKEN)
    stage4.py     # NCEP Stage IV daily/6-hourly/hourly precipitation (GDEX archive, local cache)
    sentinel1_rtc.py  # Sentinel-1 RTC gamma0 per pass (Planetary Computer, via stac.py)
    sentinel2.py  # Sentinel-2 L2A reflectance and SCL per pass (Planetary Computer, via stac.py)
    opera_rtc.py  # OPERA RTC-S1 gamma0 bursts per pass, plus static layers (ASF, via earthdata.py)
    smap.py       # SMAP L3 (SPL3SMP_E) daily 9 km; EASE-Grid, CMR search and dataset assembly shared with smap_l4
    smap_l4.py    # SMAP L4 (SPL4SMGP) 3-hourly surface and root-zone soil moisture (via dmrpp.py, smap.py)
    seismic.py    # EarthScope FDSN waveforms, raw counts per sample rate (uses waveforms.py)
    infrasound.py # EarthScope FDSN pressure, the same layout; array elements kept per position
    nlcd.py, dem.py, soil.py, burn_severity.py   # static layers

tests/          # pytest suite; test_online.py needs network
docs/           # user docs (MyST, GitHub Pages): keep concise; reference.md is generated
dev/            # developer notes: design, roadmap, per-dataset details
```


