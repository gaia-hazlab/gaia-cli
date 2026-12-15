# gaia-cli development setup

gaia-cli is a Python package and CLI (`gaia`) that stages geospatial datasets for an
event (an area of interest and a time window) into one analysis-ready Zarr store. See
`CONTRIBUTING.md` for the human-facing guide and `dev/` for design and per-dataset notes.

## Environment

The environment is managed with [pixi](https://pixi.sh) and defined in `pyproject.toml`
(locked in `pixi.lock`). CI uses the same environment.

- Run Python through pixi: `pixi run python ...`, `pixi run gaia ...`.
- Do NOT create virtual environments (no `python -m venv`, `conda create`, `uv venv`, etc.).
- Add or change dependencies with `pixi add <package>`, which updates both
  `pyproject.toml` and `pixi.lock`. Commit both; don't edit `pixi.lock` by hand.

## Common commands

```bash
# Tests
pixi run test
pixi run coverage    # tests + line coverage of src/gaia_cli (pytest-cov), fails below 90% (CI)
pixi run test-online # network smoke tests, marked @pytest.mark.online (skipped by default)

pixi run typecheck   # ty check src/

# Lint & format
pixi run lint        # ruff check --fix + format, src and tests
pixi run lint-check  # the same, check only (CI)

# Docs
pixi run docs        # preview the MyST user docs (docs/); docs-build builds them
pixi run strip-notebooks  # examples/*.ipynb are committed without outputs; the docs build runs them
```

CI runs `coverage`, `typecheck`, `lint-check` and `nbstripout --verify examples/*.ipynb`.
Run them before proposing a change as done.

## Code style

- [ruff](https://docs.astral.sh/ruff/) for linting and formatting; fix violations before committing.
- Keep diffs small and focused on one change. Don't refactor, reformat or "clean up"
  unrelated code in the same PR; suggest a follow-up instead.
- Don't add type annotations, docstrings or comments to code you did not change.
- Prefer xarray operations (`sel`, `where`, `groupby` with grouper objects such as
  `BinGrouper`, `resample`, broadcasting over named dims) to converting to NumPy arrays
  with `.values` and indexing by hand, in code and notebooks alike.
- Staged data uses SI units: convert imperial sources at load time, and name depths
  in centimetres (`soil_moisture_51cm`).
- Add tests for new behaviour under `tests/`. Tests that need the network are marked
  `@pytest.mark.online` and live in `tests/test_online.py`.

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

## Docs and notebooks

- `docs/` is user-facing: keep it concise. `docs/reference.md` is generated from the CLI
  (`pixi run docs-reference`); don't edit it by hand.
- Design notes, caveats and per-dataset details go in `dev/`. A new dataset follows
  `dev/adding-a-dataset.md` and gets a `dev/<dataset>.md` note.
- `examples/*.ipynb` are committed without outputs: run `pixi run strip-notebooks`.
  Edit `.ipynb` files as JSON carefully and keep them valid.

## Credentials and data

- Never commit tokens or credentials (`.env`, `~/.aws/credentials`). Datasets read
  `SYNOPTIC_TOKEN`, `ARRAYLAKE_TOKEN` and `EARTHDATA_TOKEN` from the environment.
- Scratch outputs go to `s3://gaia-scratch/` on Kopah (public, 30-day lifecycle); see
  `dev/README.md`.

## GitHub interaction guidelines

- **NEVER impersonate the user on GitHub**: sign off comments with something like
  "[This is <tool name> on behalf of Jane Doe]".
- Never create issues or pull requests on the gaia-cli GitHub repository unless explicitly instructed.
- Never post "update" messages, progress reports or explanatory comments on GitHub
  issues/PRs unless specifically instructed.
- Don't comment on an issue to ask to be assigned or to announce that you are working on
  it. Just open the PR and reference the issue in its description.
- Never run the staging workflows (`gh workflow run`) or write to shared object storage
  unless explicitly instructed.
- When creating commits, include a co-authorship trailer for the tool, e.g.
  `Co-authored-by: Claude <noreply@anthropic.com>`.
