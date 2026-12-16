import json

import geopandas as gpd
import neonutilities
import numpy as np
import pandas as pd
import pytest
from shapely.geometry import box

from gaia_cli import fetch, io, stations
from gaia_cli.datasets import neon_soil

# WREF's reference point; its soil plots are a few hundred metres away
LAT, LON = 45.82, -121.95
AOI = gpd.GeoDataFrame(
    geometry=[box(LON - 0.05, LAT - 0.05, LON + 0.05, LAT + 0.05)], crs="EPSG:4326"
)


def _positions(code="00094", rows=None):
    rows = rows or [
        ("WREF", "001", "501", -0.06, 100.0, 50.0, "2016-01-01"),
        ("WREF", "001", "502", -0.16, 100.0, 50.0, "2016-01-01"),
    ]
    return pd.DataFrame(
        {
            "siteID": [r[0] for r in rows],
            "horizontalPosition": [r[1] for r in rows],
            "verticalPosition": [r[2] for r in rows],
            "zOffset": [r[3] for r in rows],
            "northOffset": [r[4] for r in rows],
            "eastOffset": [r[5] for r in rows],
            "positionStartDateTime": pd.to_datetime([r[6] for r in rows]),
            "locationReferenceLatitude": LAT,
            "locationReferenceLongitude": LON,
            "locationReferenceElevation": 350.0,
        }
    )


def _data(mean="VSWCMean", flag="VSWCFinalQF", ver=("501", "502")):
    ends = pd.date_range("2025-11-30 23:30", periods=4, freq="30min", tz="UTC")
    frames = []
    for v in ver:
        frames.append(
            pd.DataFrame(
                {
                    "siteID": "WREF",
                    "horizontalPosition": "001",
                    "verticalPosition": v,
                    "startDateTime": ends - pd.Timedelta("30min"),
                    "endDateTime": ends,
                    mean: [0.30, 0.31, np.nan, 0.33],
                    flag: [0, 0, 0, 1],
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def _tables():
    return {
        "moisture": {
            "SWS_30_minute": _data(),
            "sensor_positions_00094": _positions(),
        }
    }


class FakeResponse:
    def __init__(self, data):
        self.data = data

    def raise_for_status(self):
        pass

    def json(self):
        return self.data


def _site(code, lat, lon, months):
    return {
        "siteCode": code,
        "siteLatitude": lat,
        "siteLongitude": lon,
        "dataProducts": [
            {"dataProductCode": "DP1.00094.001", "availableMonths": months}
        ],
    }


def test_registered():
    from gaia_cli.datasets import DATASETS

    assert DATASETS["neon-soil"] is neon_soil
    assert neon_soil.KIND == "stations"
    assert "NEON_TOKEN" in neon_soil.TOKENS


def test_load_needs_a_token(monkeypatch):
    monkeypatch.delenv("NEON_TOKEN", raising=False)
    with pytest.raises(ValueError, match="NEON_TOKEN"):
        neon_soil.load(AOI, "2025-12-01", "2025-12-01T23:59:59")


def test_get_sites_keeps_nearby_sites_with_data_in_the_window(monkeypatch):
    sites = [
        _site("WREF", LAT, LON, ["2025-11", "2025-12"]),
        _site("NEAR", LAT + 0.06, LON, ["2025-12"]),  # ~1 km outside, in the buffer
        _site("FAR", 40.0, -105.0, ["2025-12"]),
        _site("GAP", LAT, LON + 0.01, ["2024-06"]),  # nothing in the window
    ]
    monkeypatch.setattr(fetch, "get", lambda url, **kw: FakeResponse({"data": sites}))
    got = neon_soil.get_sites(AOI, "2025-12-01", "2025-12-31", ["DP1.00094.001"])
    assert got == ["NEAR", "WREF"]


def test_load_product_asks_for_provisional_30_minute_data(monkeypatch):
    calls = {}

    def fake(dpid, **kwargs):
        calls.update(kwargs, dpid=dpid)
        return {}

    monkeypatch.setenv("NEON_TOKEN", "secret")
    monkeypatch.setattr(neonutilities, "load_by_product", fake)
    neon_soil.load_product(
        "DP1.00094.001", ["WREF"], "2025-11-28", "2026-01-02", "provisional"
    )
    assert calls["dpid"] == "DP1.00094.001"
    assert (calls["startdate"], calls["enddate"]) == ("2025-11", "2026-01")
    assert calls["release"] == "current" and calls["include_provisional"]
    assert calls["timeindex"] == 30 and calls["check_size"] is False
    assert calls["token"] == "secret"

    neon_soil.load_product(
        "DP1.00094.001", ["WREF"], "2025-11-28", "2026-01-02", "RELEASE-2026"
    )
    assert calls["release"] == "RELEASE-2026" and not calls["include_provisional"]


def test_construct_ragged_one_station_per_sensor():
    ds = neon_soil.construct_ragged(_tables(), AOI, "2025-12-01", "2025-12-01T23:59:59")
    assert list(ds.station.values) == [
        "WREF_001_501_VSWCMean",
        "WREF_001_502_VSWCMean",
    ]
    np.testing.assert_allclose(ds.depth, [0.06, 0.16])
    np.testing.assert_allclose(ds.elevation, [349.94, 349.84])
    # 23:30 is before the window, NaN and flagged values are dropped
    assert ds.row_size.values.tolist() == [1, 1]
    df = stations.to_dataframe(ds)
    assert df.time.tolist() == [pd.Timestamp("2025-12-01 00:00")] * 2
    assert df.VSWCMean.tolist() == [0.31, 0.31]
    assert ds.VSWCMean.attrs["units"] == "m3 m-3"
    assert ds.VSWCMean.attrs["standard_name"] == (
        "volume_fraction_of_condensed_water_in_soil"
    )
    # Offsets of 100 m north and 50 m east from the reference point
    point = ds.geometry.values[0]
    assert point.y == pytest.approx(LAT + 100 / 111_320)
    assert point.x > LON


def test_construct_ragged_drops_sensors_outside_the_aoi():
    small = gpd.GeoDataFrame(
        geometry=[box(LON - 0.001, LAT - 0.001, LON + 0.0001, LAT + 0.0001)],
        crs="EPSG:4326",
    )
    with pytest.raises(ValueError, match="no NEON soil sensor"):
        neon_soil.construct_ragged(_tables(), small, "2025-12-01", "2025-12-02")


def test_positions_reads_hor_ver_and_keeps_the_latest_position():
    table = _positions(
        rows=[
            ("WREF", "001", "501", -0.05, 0.0, 0.0, "2016-01-01"),
            ("WREF", "001", "501", -0.07, 0.0, 0.0, "2020-01-01"),
        ]
    )
    table["HOR.VER"] = ["001.501", "001.501"]
    table = table.drop(columns=["horizontalPosition", "verticalPosition"])
    got = neon_soil._positions({"sensor_positions_00094": table}, "DP1.00094.001")
    assert len(got) == 1
    assert got.depth.item() == pytest.approx(0.07)
    assert (got.horizontalPosition.item(), got.verticalPosition.item()) == (
        "001",
        "501",
    )


def test_construct_ragged_names_missing_tables_and_columns():
    with pytest.raises(KeyError, match="no table SWS_30_minute"):
        neon_soil.construct_ragged(
            {"moisture": {"sensor_positions_00094": _positions()}},
            AOI,
            "2025-12-01",
            "2025-12-02",
        )
    tables = _tables()
    tables["moisture"]["SWS_30_minute"] = _data(mean="VSWC")
    with pytest.raises(KeyError, match="no VSWCMean; columns"):
        neon_soil.construct_ragged(tables, AOI, "2025-12-01", "2025-12-02")


def test_soil_specific_moisture_is_staged_as_vswc_mean():
    # Releases from 2026 have no VSWCMean, only soil-specific and factory values
    tables = _tables()
    tables["moisture"]["SWS_30_minute"] = _data(
        mean="VSWCsoilSpecificMean", flag="VSWCsoilSpecificFinalQF"
    ).assign(VSWCfactoryMean=0.9, VSWCfactoryFinalQF=0)
    ds = neon_soil.construct_ragged(tables, AOI, "2025-12-01", "2025-12-02")
    assert stations.to_dataframe(ds).VSWCMean.tolist() == [0.31, 0.31]
    assert ds.VSWCMean.attrs["neon_field"] == "VSWCsoilSpecificMean"


def test_load_sets_provenance_and_encodes_for_the_store(monkeypatch):
    monkeypatch.setenv("NEON_TOKEN", "secret-token-123")
    monkeypatch.setattr(neon_soil, "get_sites", lambda *a: ["WREF"])
    temperature = {
        "ST_30_minute": _data("soilTempMean", "finalQF", ver=("501",)),
        "sensor_positions_00041": _positions(
            rows=[("WREF", "001", "501", -0.02, 0.0, 0.0, "2016-01-01")]
        ),
    }
    by_code = {
        "DP1.00094.001": _tables()["moisture"],
        "DP1.00041.001": temperature,
    }
    monkeypatch.setattr(neon_soil, "load_product", lambda code, *a: by_code[code])
    ds = neon_soil.load(
        AOI, "2025-12-01", "2025-12-01T23:59:59", ("moisture", "temperature")
    )
    assert ds.sizes["geometry"] == 3
    assert ds.soilTempMean.attrs["units"] == "degC"
    assert ds.attrs["version"] == "provisional"
    assert ds.attrs["license"] == "CC0-1.0"
    assert ds.attrs["start_datetime"] == "2025-12-01T00:00:00Z"
    assert "secret-token-123" not in json.dumps(ds.attrs)

    encoded = io.encode_cf(ds)
    assert "geometry_container" in encoded
    assert encoded.attrs == ds.attrs


def test_load_raises_without_sites(monkeypatch):
    monkeypatch.setenv("NEON_TOKEN", "token")
    monkeypatch.setattr(neon_soil, "get_sites", lambda *a: [])
    with pytest.raises(ValueError, match="no NEON site"):
        neon_soil.load(AOI, "2025-12-01", "2025-12-02")


RELEASE_CITATION = """@misc{https://doi.org/10.48443/a1b2-c3d4,
  doi = {10.48443/A1B2-C3D4},
  url = {https://data.neonscience.org/data-products/DP1.00094.001/RELEASE-2026},
  title = {Soil water and salinity (DP1.00094.001)},
}"""
PROVISIONAL_CITATION = """@misc{DP1.00094.001/provisional,
  doi = {},
  title = {Soil water and salinity (DP1.00094.001)},
}"""


def test_release_dois_come_from_the_citations():
    tables = {
        "citation_00094_RELEASE-2026": RELEASE_CITATION,
        "citation_00094_PROVISIONAL": PROVISIONAL_CITATION,
        "SWS_30_minute": pd.DataFrame(),
    }
    assert neon_soil.release_dois(tables) == ["10.48443/A1B2-C3D4"]
    assert (
        neon_soil.release_dois({"citation_00094_PROVISIONAL": PROVISIONAL_CITATION})
        == []
    )


def test_cite_one_or_several_release_dois():
    one = neon_soil.cite({"links": []}, ["10.48443/a"])
    assert one["sci:doi"] == "10.48443/a"
    several = neon_soil.cite({"links": []}, ["10.48443/a", "10.48443/b"])
    assert "sci:doi" not in several
    assert len([lk for lk in several["links"] if lk["rel"] == "cite-as"]) == 2
    assert neon_soil.cite({"links": []}, []) == {"links": []}
