"""Soil moisture, temperature, CO2 and heat flux from NEON soil sensors.

The 30-minute means from the soil plots of National Ecological Observatory Network
(NEON) terrestrial sites, through NEON's own client (``neonutilities``). Each
sensor, at one plot and depth, is a station; data NEON flags (``finalQF``) are left
out. Requires NEON_TOKEN (https://www.neonscience.org/resources/learning-hub/tutorials/neon-api-tokens-tutorial).
See dev/neon-soil.md.

Examples
--------
    $ gaia stage neon-soil -i wa.geojson -s 2025-10-01 -e 2025-12-31 -o wref-soil
    $ gaia stage neon-soil -i wa.geojson -s 2026-11-01 -e 2026-11-30 -v moisture temperature -r provisional -o wref-soil
"""

import logging
import os
import re
from collections.abc import Mapping, Sequence
from typing import Literal, NamedTuple

import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr
from shapely.geometry import Point

from .. import fetch, provenance, stations

log = logging.getLogger(__name__)

NEON_API = "https://data.neonscience.org/api/v0"
# The DOI field of a BibTeX citation; empty for provisional data
DOI_RE = re.compile(r"doi\s*=\s*\{([^}]+)\}")
TOKEN_URL = "https://www.neonscience.org/resources/learning-hub/tutorials/neon-api-tokens-tutorial"
TOKENS = {"NEON_TOKEN": f"a NEON API token, {TOKEN_URL}"}
# Sites are chosen by their reference point; soil plots lie within a few hundred
# metres of it, so sites this close to the AOI are read and their sensors clipped
SITE_BUFFER_M = 2000


class Product(NamedTuple):
    code: str  # NEON data product ID
    table: str  # the 30-minute table neonutilities returns
    mean: str  # the staged variable: the 30-minute mean
    flag: str  # final quality flag, 1 = fail
    units: str
    standard_name: str
    long_name: str
    # NEON's (mean, flag) columns to read, most preferred first; the staged
    # variable keeps the name *mean* whichever pair the table carries
    fields: tuple[tuple[str, str], ...] = ()

    def columns(self, data: pd.DataFrame) -> tuple[str, str]:
        """The (mean, flag) columns of *data* to stage: the first pair present."""
        for mean, flag in (*self.fields, (self.mean, self.flag)):
            if {mean, flag} <= set(data.columns) and data[mean].notna().any():
                return mean, flag
        missing = {self.mean, self.flag} - set(data.columns) or {self.mean}
        raise KeyError(
            f"{self.table} has no {', '.join(sorted(missing))}; "
            f"columns: {', '.join(data.columns)}"
        )


Quantity = Literal["moisture", "temperature", "co2", "heat-flux"]
PRODUCTS: dict[str, Product] = {
    "moisture": Product(
        "DP1.00094.001",
        "SWS_30_minute",
        "VSWCMean",
        "VSWCFinalQF",
        "m3 m-3",
        "volume_fraction_of_condensed_water_in_soil",
        "volumetric soil water content",
        # Releases from 2026 replace VSWCMean with a soil-specific and a factory
        # calibration; the soil-specific one is NEON's recommended value
        (("VSWCsoilSpecificMean", "VSWCsoilSpecificFinalQF"),),
    ),
    "temperature": Product(
        "DP1.00041.001",
        "ST_30_minute",
        "soilTempMean",
        "finalQF",
        "degC",
        "soil_temperature",
        "soil temperature",
    ),
    "co2": Product(
        "DP1.00095.001",
        "SCO2C_30_minute",
        "soilCO2concentrationMean",
        "finalQF",
        "ppm",
        "",
        "soil CO2 concentration",
    ),
    "heat-flux": Product(
        "DP1.00040.001",
        "SHF_30_minute",
        "SHFMean",
        "finalQF",
        "W m-2",
        "downward_heat_flux_in_soil",
        "soil heat flux",
    ),
}
# Shared with SMAP and NRCS, so ds.cf["volume_fraction_of_condensed_water_in_soil"]
# finds each
COMMON_NAMES = {p.mean: p.standard_name for p in PRODUCTS.values() if p.standard_name}
# Written by hand from NEON's /sites endpoint (2026-12-15): the 46 sites with soil
# sensors, from Utqiagvik, Alaska, to Puerto Rico and Hawaii; the first month of
# any of the four products is 2016-04
EXTENT = {
    "spatial": {"bbox": [[-156.7, 17.9, -66.8, 71.3]]},
    "temporal": {"interval": [["2016-04-01T00:00:00Z", None]]},
}
KIND = "stations"
PROVENANCE = {
    "title": "NEON soil sensor observations",
    "description": "30-minute means of soil water content, soil temperature, soil "
    "CO2 concentration and soil heat flux at the soil plots of NEON terrestrial "
    "sites (data products DP1.00094.001, DP1.00041.001, DP1.00095.001, "
    "DP1.00040.001).",
    "license": "CC0-1.0",
    "providers": [
        {
            "name": "National Ecological Observatory Network (NEON), operated by "
            "Battelle for the U.S. National Science Foundation",
            "roles": ["producer", "processor", "host", "licensor"],
            "url": "https://www.neonscience.org",
        }
    ],
    "processing:lineage": "30-minute means downloaded and stacked with "
    "neonutilities.load_by_product; values with finalQF = 1 left out; each sensor "
    "(site, soil plot, depth) one station of a CF contiguous ragged array, located "
    "from the sensor_positions table; time is the end of each 30-minute period, UTC",
}


def release_dois(tables: Mapping[str, object]) -> list[str]:
    """DOIs in the BibTeX citations neonutilities returns (``citation_*``).

    Each NEON release of a product has a DOI; provisional data has none.
    """
    dois = []
    for name, cit in tables.items():
        if name.startswith("citation_") and isinstance(cit, str):
            m = DOI_RE.search(cit)
            if m and m[1] not in dois:
                dois.append(m[1])
    return dois


def cite(attrs: dict, dois: Sequence[str]) -> dict:
    """*attrs* with a ``cite-as`` link per release DOI, and ``sci:doi`` when
    there is exactly one (several products have no single DOI)."""
    if not dois:
        return attrs
    attrs = provenance.with_doi(attrs, *dois)
    if len(dois) > 1:
        del attrs["sci:doi"]
    return attrs


def source_attrs(ds: xr.Dataset, release: str, dois: Sequence[str] = ()) -> dict:
    """Provenance attributes for sensor data *ds* (from :func:`load`)."""
    # Links never include the token, which neonutilities sends as a header
    links = [
        provenance.link(
            "license",
            "https://creativecommons.org/publicdomain/zero/1.0/",
            type="text/html",
        ),
        provenance.link("via", f"{NEON_API}/data"),
        provenance.link(
            "describedby",
            "https://www.neonscience.org/data-collection/soils",
            type="text/html",
        ),
    ]
    attrs = {
        **PROVENANCE,
        "version": release,
        "links": links,
        **provenance.time_extent(ds),
    }
    return cite(attrs, dois)


def _token() -> str:
    token = os.environ.get("NEON_TOKEN")
    if not token:
        raise ValueError(
            "NEON_TOKEN environment variable not set. NEON needs an API token to "
            f"download data: {TOKEN_URL}"
        )
    return token


def get_sites(
    aoi: gpd.GeoDataFrame,
    start_date: str | None,
    end_date: str | None,
    codes: Sequence[str],
    buffer_m: float = SITE_BUFFER_M,
) -> list[str]:
    """NEON sites within *buffer_m* of *aoi* with any of the products *codes* in
    the window, or at any time when the window is None."""
    response = fetch.get(f"{NEON_API}/sites", timeout=60)
    response.raise_for_status()
    table = pd.DataFrame(response.json()["data"])
    sites = gpd.GeoDataFrame(
        table,
        geometry=gpd.points_from_xy(table.siteLongitude, table.siteLatitude),
        crs="EPSG:4326",
    )
    area = aoi.to_crs(aoi.estimate_utm_crs()).buffer(buffer_m).union_all()
    sites = sites[sites.to_crs(aoi.estimate_utm_crs()).within(area)]
    first = pd.Timestamp(start_date).strftime("%Y-%m") if start_date else ""
    last = pd.Timestamp(end_date).strftime("%Y-%m") if end_date else "9999"

    def available(products) -> bool:
        return any(
            p["dataProductCode"] in codes
            and any(first <= m <= last for m in p["availableMonths"])
            for p in products
        )

    return sorted(sites[sites.dataProducts.map(available)].siteCode)


def load_product(
    code: str, sites: list[str], start_date: str, end_date: str, release: str
) -> Mapping[str, pd.DataFrame]:
    """NEON's stacked tables of product *code* at *sites*, by month, 30-minute only."""
    from neonutilities import load_by_product  # heavy import, only when staging

    return load_by_product(
        code,
        site=sites,
        startdate=pd.Timestamp(start_date).strftime("%Y-%m"),
        enddate=pd.Timestamp(end_date).strftime("%Y-%m"),
        package="basic",
        release="current" if release == "provisional" else release,
        include_provisional=release == "provisional",
        timeindex=30,
        check_size=False,
        progress=False,
        token=_token(),
    )


def _table(tables: Mapping[str, pd.DataFrame], name: str) -> pd.DataFrame:
    if name not in tables:
        raise KeyError(f"NEON returned no table {name}; got {', '.join(tables)}")
    return tables[name]


def _positions(tables: Mapping[str, pd.DataFrame], code: str) -> pd.DataFrame:
    """One row per sensor: siteID, HOR, VER, depth (m) and a Point.

    Where a sensor moved, the latest position is kept.
    """
    table = _table(tables, f"sensor_positions_{code.split('.')[1]}").copy()
    if "horizontalPosition" not in table:  # older files: one HOR.VER column
        hor_ver = table["HOR.VER"].astype(str).str.split(".", expand=True)
        table["horizontalPosition"], table["verticalPosition"] = hor_ver[0], hor_ver[1]
    for column in ("horizontalPosition", "verticalPosition"):
        table[column] = table[column].astype(str).str.zfill(3)
    if "positionStartDateTime" in table:
        table = table.sort_values("positionStartDateTime")
    keys = ["siteID", "horizontalPosition", "verticalPosition"]
    table = table.drop_duplicates(keys, keep="last")
    lat = table.locationReferenceLatitude.astype(float)
    lon = table.locationReferenceLongitude.astype(float)
    north = table.get("northOffset", 0.0)
    east = table.get("eastOffset", 0.0)
    # Offsets are metres, small enough for a local spherical approximation
    lat2 = lat + np.asarray(north, dtype=float) / 111_320.0
    lon2 = lon + np.asarray(east, dtype=float) / (111_320.0 * np.cos(np.radians(lat)))
    return pd.DataFrame(
        {
            **{k: table[k].to_numpy() for k in keys},
            "depth": -table.zOffset.astype(float).to_numpy(),
            "elevation": (
                table.locationReferenceElevation.astype(float)
                + table.zOffset.astype(float)
            ).to_numpy(),
            "geometry": [Point(x, y) for x, y in zip(lon2, lat2)],
        }
    )


def construct_ragged(
    tables: Mapping[str, Mapping[str, pd.DataFrame]],
    aoi: gpd.GeoDataFrame,
    start_date: str,
    end_date: str,
) -> xr.Dataset:
    """Every unflagged 30-minute mean in the window, at sensors in *aoi*.

    Parameters
    ----------
    tables : mapping
        For each quantity (a key of :data:`PRODUCTS`), the tables from
        :func:`load_product`.
    aoi : geopandas.GeoDataFrame
        Area of interest; sensors outside it are dropped.
    start_date, end_date : str
        The window, inclusive, in UTC.

    Returns
    -------
    xarray.Dataset
        Station variables (``station``, ``<site>_<plot>_<level>_<variable>``;
        ``site``, ``plot``, ``level``, ``depth`` in m below the surface,
        ``elevation`` in m, ``row_size``) along ``geometry``, with an xvec index;
        ``time`` (end of each 30-minute period, UTC) and the staged variables along
        ``obs``. Each station reports one variable.
    """
    start, end = pd.Timestamp(start_date), pd.Timestamp(end_date)
    area = aoi.to_crs("EPSG:4326").union_all()
    meta, reports, staged, fields = [], [], [], {}
    for quantity, product_tables in tables.items():
        product = PRODUCTS[quantity]
        data = _table(product_tables, product.table)
        mean, flag = product.columns(data)
        fields[product.mean] = mean
        positions = _positions(product_tables, product.code)
        data = data.assign(
            horizontalPosition=data.horizontalPosition.astype(str).str.zfill(3),
            verticalPosition=data.verticalPosition.astype(str).str.zfill(3),
            time=pd.to_datetime(data.endDateTime, utc=True).dt.tz_localize(None),
        )
        good = (data[flag] != 1) & data[mean].notna()
        data = data[good & (data.time >= start) & (data.time <= end)]
        by_sensor = dict(
            list(data.groupby(["siteID", "horizontalPosition", "verticalPosition"]))
        )
        for _, sensor in positions.iterrows():
            if not sensor.geometry.within(area):
                continue
            key = (sensor.siteID, sensor.horizontalPosition, sensor.verticalPosition)
            rows = by_sensor.get(key)
            if rows is None:
                continue
            table = (
                rows.set_index("time")[[mean]]
                .rename(columns={mean: product.mean})
                .astype("float64")
                .sort_index()
            )
            reports.append(table[~table.index.duplicated(keep="last")])
            meta.append(
                {
                    "station": f"{sensor.siteID}_{sensor.horizontalPosition}_"
                    f"{sensor.verticalPosition}_{product.mean}",
                    "site": sensor.siteID,
                    "plot": sensor.horizontalPosition,
                    "level": sensor.verticalPosition,
                    "depth": sensor.depth,
                    "elevation": sensor.elevation,
                    "geometry": sensor.geometry,
                }
            )
        staged.append(product)
    if not reports:
        raise ValueError("no NEON soil sensor in the AOI reported in the window")

    stations_ds = xr.Dataset.from_dataframe(pd.DataFrame(meta).set_index("station"))
    ds = stations.ragged(stations_ds.set_coords("geometry"), reports)
    ds["site"].attrs["long_name"] = "NEON site code"
    ds["plot"].attrs["long_name"] = "NEON soil plot (horizontal position, HOR)"
    ds["level"].attrs["long_name"] = "NEON sensor level (vertical position, VER)"
    ds["depth"].attrs = {
        "long_name": "sensor depth below the soil surface",
        "units": "m",
        "positive": "down",
    }
    ds["elevation"].attrs = {"long_name": "sensor elevation", "units": "m"}
    for product in staged:
        if product.mean in ds:
            attrs = {
                "long_name": f"30-minute mean {product.long_name}",
                "units": product.units,
                "cell_methods": "time: mean (interval: 30 minutes)",
                "neon_product": product.code,
                "neon_field": fields[product.mean],
            }
            if product.standard_name:
                attrs["standard_name"] = product.standard_name
            ds[product.mean].attrs = attrs
    return ds


# CLI entrypoint


def load(
    aoi: gpd.GeoDataFrame,
    start_date: str,
    end_date: str,
    variables: tuple[Quantity, ...] = ("moisture",),
    release: str = "provisional",
) -> xr.Dataset:
    """Every unflagged 30-minute mean of *variables* at NEON soil sensors in *aoi*.

    Parameters
    ----------
    aoi : geopandas.GeoDataFrame
        Area of interest polygon.
    start_date : str
        Start date/time, UTC (parseable by pandas.Timestamp).
    end_date : str
        End date/time, UTC (parseable by pandas.Timestamp).
    variables : list of str
        Quantities: ``moisture`` (VSWCMean, m3 m-3), ``temperature``
        (soilTempMean, degC), ``co2`` (soilCO2concentrationMean, ppm),
        ``heat-flux`` (SHFMean, W m-2).
    release : str
        ``provisional`` (default: the latest release plus newer provisional data,
        which recent events need), ``current`` (the latest release only) or a
        release tag such as ``RELEASE-2026``.

    Returns
    -------
    xarray.Dataset
        A CF contiguous ragged array, one station per sensor;
        :func:`gaia_cli.stations.to_grid` and :func:`gaia_cli.stations.to_dataframe`
        give other views of it.
    """
    _token()
    codes = [PRODUCTS[q].code for q in variables]
    sites = get_sites(aoi, start_date, end_date, codes)
    if not sites:
        raise ValueError(f"no NEON site with {', '.join(variables)} near the AOI")
    log.info("NEON sites near the AOI: %s", ", ".join(sites))
    tables: dict[str, Mapping[str, pd.DataFrame]] = {}
    for quantity in variables:
        log.info("downloading %s (%s)", quantity, PRODUCTS[quantity].code)
        tables[quantity] = load_product(
            PRODUCTS[quantity].code, sites, start_date, end_date, release
        )
    ds = construct_ragged(tables, aoi, start_date, end_date)
    dois = [d for t in tables.values() for d in release_dois(t)]
    ds.attrs = source_attrs(ds, release, list(dict.fromkeys(dois)))
    return ds
