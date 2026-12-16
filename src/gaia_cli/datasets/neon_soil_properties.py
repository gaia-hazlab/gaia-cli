"""Soil physical and chemical properties sampled at NEON sites, by horizon.

Laboratory measurements on soil samples from National Ecological Observatory Network
(NEON) terrestrial sites, through NEON's own client (``neonutilities``): texture,
bulk density, carbon, nitrogen, pH, cation exchange, extractable elements and more.
Three products, each its own group: ``megapit`` (one deep pit per site, to 2 m),
``initial`` (pits at up to 34 plots per site, about 1 m) and ``periodic`` (cores to
30 cm, repeated). Every sample is kept, whatever its date. Requires NEON_TOKEN.
See dev/neon-soil.md.

Examples
--------
    $ gaia stage neon-soil-properties -i wa.geojson -o wref-soil
    $ gaia stage neon-soil-properties -i wa.geojson -p megapit -o wref-soil
"""

import logging
import re
from collections.abc import Mapping, Sequence
from enum import Enum
from typing import NamedTuple

import geopandas as gpd
import pandas as pd
import xarray as xr
from shapely.geometry import Point

from .. import provenance, stations
from . import neon_soil
from .neon_soil import NEON_API, _table, _token, get_sites

log = logging.getLogger(__name__)

TOKENS = neon_soil.TOKENS

VARIANT = "product"
KIND = "stations"
# Distributed plots spread over a whole site, several km from its reference point
SITE_BUFFER_M = 20_000


class Product(str, Enum):
    """NEON soil property products."""

    periodic = "periodic"
    initial = "initial"
    megapit = "megapit"


class Spec(NamedTuple):
    code: str  # NEON data product ID
    title: str
    samples: str  # one row per staged sample (horizon or core)
    station: str  # the sampling location: a pit or a plot
    locations: str  # the table with each station's coordinates
    key: str  # joins measurement tables to samples
    top: str  # sample top and bottom depths, cm
    bottom: str
    horizon: str  # horizon name, or organic/mineral
    measurements: tuple[str, ...]


SPECS = {
    Product.megapit: Spec(
        "DP1.00096.001",
        "Soil physical and chemical properties, Megapit",
        "mgp_perhorizon",
        "pitID",
        "mgp_permegapit",
        "horizonID",
        "horizonTopDepth",
        "horizonBottomDepth",
        "horizonName",
        ("mgp_perbiogeosample", "mgp_perbulksample"),
    ),
    Product.initial: Spec(
        "DP1.10047.001",
        "Soil physical and chemical properties, distributed initial characterization",
        "spc_perhorizon",
        "pitID",
        "spc_perplot",
        "horizonID",
        "horizonTopDepth",
        "horizonBottomDepth",
        "horizonName",
        ("spc_biogeochem", "spc_particlesize", "spc_bulkdensity"),
    ),
    Product.periodic: Spec(
        "DP1.10086.001",
        "Soil physical and chemical properties, periodic",
        "sls_soilCoreCollection",
        "plotID",
        "sls_soilCoreCollection",
        "sampleID",
        "sampleTopDepth",
        "sampleBottomDepth",
        "horizon",
        ("sls_soilMoisture", "sls_soilpH", "sls_soilChemistry"),
    ),
}
# Numeric fields that describe the sample or how it was measured, not the soil
NOT_PROPERTIES = re.compile(
    r"Depth$|Latitude|Longitude|Uncertainty|^elevation|^easting|^northing|"
    r"Coordinate|HorizonProportion|Mass$|Vol$|^(water|cacl)pHRatio$|Diameter$|"
    r"Length$|Width$|Volume$|Weight$|^optDensityOxalate$|RepNum(ber)?$|^sample(Bearing|"
    r"Distance)$|^dryMassFraction$|^airDryOvenDryRatio$"
)
# Written by hand from NEON's /products endpoint (2026-12-15): 47 terrestrial sites
# each; Megapits from 2012-06, periodic cores to the present
EXTENT = {
    "spatial": {"bbox": [[-156.7, 17.9, -66.8, 71.3]]},
    "temporal": {"interval": [["2012-06-01T00:00:00Z", None]]},
}
PROVENANCE = {
    "description": "Laboratory soil properties by horizon or core from NEON "
    "terrestrial sites: every sample, with its depths and collection date.",
    "license": "CC0-1.0",
    "providers": [
        {
            "name": "National Ecological Observatory Network (NEON), operated by "
            "Battelle for the U.S. National Science Foundation",
            "roles": ["producer", "processor", "host", "licensor"],
            "url": "https://www.neonscience.org",
        }
    ],
}


def source_attrs(
    ds: xr.Dataset, spec: Spec, release: str, dois: Sequence[str] = ()
) -> dict:
    """Provenance attributes for samples *ds* of *spec* (from :func:`load`)."""
    links = [
        provenance.link(
            "license",
            "https://creativecommons.org/publicdomain/zero/1.0/",
            type="text/html",
        ),
        provenance.link("via", f"{NEON_API}/products/{spec.code}"),
        provenance.link(
            "describedby",
            f"https://data.neonscience.org/data-products/{spec.code}",
            type="text/html",
        ),
    ]
    lineage = (
        f"tables of {spec.code} downloaded and stacked with "
        f"neonutilities.load_by_product; {', '.join(spec.measurements)} averaged "
        f"per {spec.key} and joined to {spec.samples}; one station per {spec.station}"
    )
    if spec.samples == "sls_soilCoreCollection":
        lineage += "; nitrogen-incubation cores (nTransBoutType tFinal) left out"
    attrs = {
        "title": f"NEON {spec.title}",
        **PROVENANCE,
        "processing:lineage": lineage,
        "version": release,
        "links": links,
        **provenance.time_extent(ds),
    }
    return neon_soil.cite(attrs, dois)


def load_product(
    code: str, sites: list[str], release: str
) -> Mapping[str, pd.DataFrame]:
    """NEON's stacked tables of product *code* at *sites*, every month."""
    from neonutilities import load_by_product  # heavy import, only when staging

    return load_by_product(
        code,
        site=sites,
        package="basic",
        release="current" if release == "provisional" else release,
        include_provisional=release == "provisional",
        check_size=False,
        progress=False,
        token=_token(),
    )


def properties(table: pd.DataFrame, exclude: set[str]) -> list[str]:
    """The numeric soil property columns of *table*."""
    return [
        str(c)
        for c in table.columns
        if pd.api.types.is_numeric_dtype(table[c])
        and not pd.api.types.is_bool_dtype(table[c])
        and c not in exclude
        and not NOT_PROPERTIES.search(str(c))
    ]


def _variables(tables: Mapping[str, pd.DataFrame], code: str) -> pd.DataFrame:
    """NEON's description and units of each field, by field name."""
    name = f"variables_{code.split('.')[1]}"
    if name not in tables:
        return pd.DataFrame(columns=["description", "units"])
    v = tables[name].drop_duplicates("fieldName").set_index("fieldName")
    return v.reindex(columns=["description", "units"])


def construct_ragged(
    tables: Mapping[str, pd.DataFrame], spec: Spec, aoi: gpd.GeoDataFrame
) -> xr.Dataset:
    """Every sample of *spec* at locations in *aoi*, as a CF contiguous ragged array.

    Parameters
    ----------
    tables : mapping
        The tables from :func:`load_product`.
    spec : Spec
        The product, from :data:`SPECS`.
    aoi : geopandas.GeoDataFrame
        Area of interest; locations outside it are dropped.

    Returns
    -------
    xarray.Dataset
        Station variables (``station``, the pit or plot ID; ``site``,
        ``elevation`` in m, ``row_size``) along ``geometry``, with an xvec index;
        along ``obs``, one row per sample: ``time`` (collection date, UTC),
        ``top_depth`` and ``bottom_depth`` (cm), ``horizon`` and every numeric
        property of the measurement tables, averaged over a sample's replicates.
        Several samples share a date, one per horizon.
    """
    samples = _table(tables, spec.samples).copy()
    if "nTransBoutType" in samples:  # incubated in the field for weeks
        samples = samples[samples.nTransBoutType.fillna("") != "tFinal"]
    samples = samples.drop_duplicates(spec.key)
    columns = {
        "time": pd.to_datetime(samples.collectDate, utc=True).dt.tz_localize(None),
        "top_depth": samples[spec.top].astype(float),
        "bottom_depth": samples[spec.bottom].astype(float),
        "horizon": samples[spec.horizon].fillna("").astype(str),
    }
    table = pd.DataFrame(columns, index=samples.index)
    table["_key"], table["_station"] = samples[spec.key], samples[spec.station]
    sample_fields = {spec.key, spec.top, spec.bottom}
    # Field measurements on periodic cores
    staged = [c for c in ("soilTemp", "litterDepth") if c in samples]
    for column in staged:
        table[column] = samples[column].astype(float)
    for name in spec.measurements:
        if name not in tables:
            log.info("%s: no table %s", spec.code, name)
            continue
        measured = tables[name]
        if spec.key not in measured:
            raise KeyError(f"{name} has no {spec.key}; columns: {', '.join(measured)}")
        new = [c for c in properties(measured, sample_fields) if c not in table]
        means = measured.groupby(spec.key)[new].mean()
        table = table.merge(means, left_on="_key", right_index=True, how="left")
        staged += new

    locations = _table(tables, spec.locations)
    locations = locations.groupby(spec.station).agg(
        site=("siteID", "first"),
        lat=("decimalLatitude", "mean"),
        lon=("decimalLongitude", "mean"),
        elevation=("elevation", "mean"),
    )
    area = aoi.to_crs("EPSG:4326").union_all()
    meta, reports = [], []
    for station, rows in table.groupby("_station", sort=True):
        if station not in locations.index:
            continue
        where = locations.loc[station]
        point = Point(float(where.lon), float(where.lat))
        if not point.within(area):
            continue
        report = rows.drop(columns=["_key", "_station"])
        report = report.dropna(subset=["time"]).set_index("time").sort_index()
        if report.empty:
            continue
        reports.append(report)
        meta.append(
            {
                "station": str(station),
                "site": str(where.site),
                "elevation": float(where.elevation),
                "geometry": point,
            }
        )
    if not reports:
        raise ValueError(f"no NEON {spec.code} sampling location in the AOI")

    stations_ds = xr.Dataset.from_dataframe(pd.DataFrame(meta).set_index("station"))
    ds = stations.ragged(stations_ds.set_coords("geometry"), reports)
    ds["site"].attrs["long_name"] = "NEON site code"
    ds["elevation"].attrs = {"long_name": "elevation of the location", "units": "m"}
    ds["horizon"].attrs["long_name"] = (
        "organic (O) or mineral (M) horizon"
        if spec.horizon == "horizon"
        else "soil horizon designation"
    )
    for name in ("top_depth", "bottom_depth"):
        ds[name].attrs = {
            "long_name": f"{name.split('_')[0]} of the sample below the soil surface",
            "units": "cm",
            "positive": "down",
        }
    described = _variables(tables, spec.code)
    for name in staged:
        if name not in ds:
            continue
        attrs = {"neon_field": name}
        if name in described.index:
            row = described.loc[name]
            if isinstance(row.description, str):
                attrs["long_name"] = row.description
            if isinstance(row.units, str):
                attrs["units"] = row.units
        ds[name].attrs = attrs
    return ds


# CLI entrypoint


def load(
    aoi: gpd.GeoDataFrame,
    product: Product = Product.periodic,
    release: str = "provisional",
) -> xr.Dataset:
    """Every sample of NEON soil property *product* at locations in *aoi*.

    Parameters
    ----------
    aoi : geopandas.GeoDataFrame
        Area of interest polygon.
    product : Product
        ``periodic`` (cores to 30 cm, repeated: moisture, pH, carbon, nitrogen),
        ``initial`` (pits at many plots, about 1 m, once: texture, bulk density,
        full chemistry) or ``megapit`` (one pit per site, to 2 m, once).
    release : str
        ``provisional`` (default: the latest release plus newer provisional data),
        ``current`` (the latest release only) or a release tag such as
        ``RELEASE-2026``.

    Returns
    -------
    xarray.Dataset
        A CF contiguous ragged array, one station per pit or plot and one
        observation per sample; :func:`gaia_cli.stations.to_dataframe` gives
        the table.
    """
    _token()
    spec = SPECS[Product(product)]
    sites = get_sites(aoi, None, None, [spec.code], buffer_m=SITE_BUFFER_M)
    if not sites:
        raise ValueError(f"no NEON site with {spec.code} near the AOI")
    log.info("NEON sites near the AOI: %s", ", ".join(sites))
    tables = load_product(spec.code, sites, release)
    ds = construct_ragged(tables, spec, aoi)
    ds.attrs = source_attrs(ds, spec, release, neon_soil.release_dois(tables))
    return ds
