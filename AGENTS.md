# gaia-cli: instructions for coding agents

gaia-cli is a Python package and CLI (`gaia`) that stages geospatial datasets for an
event (an area of interest and a time window) into one analysis-ready Zarr store.

**Read `CONTRIBUTING.md` before making changes.** It has the setup, the code style and
the checks to run before a change is done. This file adds only what is specific to agents.

## Environment

- Run Python through pixi: `pixi run python ...`, `pixi run gaia ...`.
- Do NOT create virtual environments (no `python -m venv`, `conda create`, `uv venv`, etc.).
- Don't edit `pixi.lock` by hand.

## Changes

- Keep diffs small and focused on one change. Don't refactor, reformat or "clean up"
  unrelated code in the same PR; suggest a follow-up instead.
- Don't add type annotations, docstrings or comments to code you did not change.
- Edit `.ipynb` files as JSON carefully and keep them valid.
- Never commit tokens or credentials.

## Project structure

Source lives under `src/gaia_cli/` (src layout).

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
examples/       # example notebooks and stage files, run by the docs build
```

## GitHub interaction guidelines

- **NEVER impersonate the user on GitHub**: sign off comments with something like
  "[This is <tool name> on behalf of Jane Doe]".
- Never create issues or pull requests on the gaia-cli GitHub repository unless explicitly instructed.
- Never post "update" messages, progress reports or explanatory comments on GitHub
  issues/PRs unless specifically instructed.
- Don't comment on an issue to ask to be assigned or to announce that you are working on
  it. Just open the PR and reference the issue in its description.
- Don't reference upstream projects' issues or pull requests (e.g. `pydata/xarray#123`)
  in comments, PR descriptions or commit messages unless directed to: GitHub posts a
  backlink on the upstream thread.
- Never run the staging workflows (`gh workflow run`) or write to shared object storage
  unless explicitly instructed.
- When creating commits, include a co-authorship trailer for the tool, e.g.
  `Co-authored-by: Claude <noreply@anthropic.com>`.
