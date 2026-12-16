import json

import geopandas as gpd
import neonutilities
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from shapely.geometry import box

from gaia_cli import runner, stations
from gaia_cli.datasets import neon_soil_properties as nsp

LAT, LON = 45.82, -121.95
AOI = gpd.GeoDataFrame(
    geometry=[box(LON - 0.05, LAT - 0.05, LON + 0.05, LAT + 0.05)], crs="EPSG:4326"
)


def _variables(code, rows):
    return {
        f"variables_{code}": pd.DataFrame(
            rows, columns=["table", "fieldName", "description", "units"]
        )
    }


def periodic_tables():
    cores = pd.DataFrame(
        {
            "siteID": "WREF",
            "plotID": ["WREF_001", "WREF_001", "WREF_001", "WREF_099"],
            "sampleID": ["s-O", "s-M", "s-inc", "s-far"],
            "collectDate": pd.to_datetime(
                ["2024-07-01", "2024-07-01", "2024-08-01", "2024-07-01"], utc=True
            ),
            "horizon": ["O", "M", "M", "M"],
            "sampleTopDepth": [0.0, 5.0, 0.0, 0.0],
            "sampleBottomDepth": [5.0, 30.0, 30.0, 30.0],
            "nTransBoutType": [None, "tInitial", "tFinal", None],
            "soilTemp": [12.1, 12.1, 13.0, 9.0],
            "decimalLatitude": [LAT, LAT, LAT, 40.0],
            "decimalLongitude": [LON, LON, LON, -105.0],
            "elevation": 360.0,
            "coordinateUncertainty": 20.0,
        }
    )
    moisture = pd.DataFrame(
        {
            "sampleID": ["s-O", "s-M", "s-inc"],
            "soilMoisture": [1.8, 0.45, 0.5],
            "boatMass": [1.0, 1.0, 1.0],
        }
    )
    ph = pd.DataFrame({"sampleID": ["s-M"], "soilInWaterpH": [5.1]})
    chemistry = pd.DataFrame(
        {
            "sampleID": ["s-M", "s-M"],  # analytical replicates
            "organicCPercent": [4.0, 5.0],
            "analyticalRepNum": [1, 2],
            "analyticalRepNumber": [1, 2],
        }
    )
    return {
        "sls_soilCoreCollection": cores,
        "sls_soilMoisture": moisture,
        "sls_soilpH": ph,
        "sls_soilChemistry": chemistry,
        **_variables(
            "10086",
            [
                (
                    "sls_soilMoisture",
                    "soilMoisture",
                    "Gravimetric water content",
                    "gramsPerGram",
                ),
                (
                    "sls_soilChemistry",
                    "organicCPercent",
                    "Percent organic carbon",
                    "percent",
                ),
            ],
        ),
    }


def megapit_tables():
    pit = pd.DataFrame(
        {
            "siteID": ["WREF"],
            "pitID": ["WREF_mgp"],
            "decimalLatitude": [LAT + 0.01],
            "decimalLongitude": [LON],
            "elevation": [380.0],
            "collectDate": pd.to_datetime(["2016-06-15"], utc=True),
        }
    )
    horizons = pd.DataFrame(
        {
            "siteID": "WREF",
            "pitID": "WREF_mgp",
            "horizonID": ["h1", "h2"],
            "horizonName": ["A", "Bw"],
            "horizonTopDepth": [0.0, 20.0],
            "horizonBottomDepth": [20.0, 95.0],
            "collectDate": pd.to_datetime(["2016-06-15"] * 2, utc=True),
        }
    )
    biogeo = pd.DataFrame(
        {
            "horizonID": ["h1", "h2"],
            "biogeoTopDepth": [0.0, 20.0],
            "carbonTot": [8.2, 1.1],
            "clayTotal": [12.0, 18.0],
        }
    )
    bulk = pd.DataFrame(
        {
            "horizonID": ["h1", "h1", "h2"],
            "bulkDensExclCoarseFrag": [0.7, 0.9, 1.2],
            "bulkDensVolume": [100.0, 100.0, 100.0],
        }
    )
    return {
        "mgp_permegapit": pit,
        "mgp_perhorizon": horizons,
        "mgp_perbiogeosample": biogeo,
        "mgp_perbulksample": bulk,
    }


def test_registered_as_a_static_variant():
    from gaia_cli.datasets import DATASETS

    assert DATASETS["neon-soil-properties"] is nsp
    assert nsp.VARIANT == "product" and nsp.KIND == "stations"
    assert "NEON_TOKEN" in nsp.TOKENS


def test_periodic_one_station_per_plot_one_obs_per_core():
    ds = nsp.construct_ragged(periodic_tables(), nsp.SPECS[nsp.Product.periodic], AOI)
    assert ds.station.values.tolist() == ["WREF_001"]  # WREF_099 is outside
    df = stations.to_dataframe(ds)
    # The incubated core is left out; O and M horizons share a date
    assert df.horizon.tolist() == ["O", "M"]
    assert df.time.tolist() == [pd.Timestamp("2024-07-01")] * 2
    assert df.top_depth.tolist() == [0.0, 5.0]
    assert df.soilMoisture.tolist() == [1.8, 0.45]
    assert np.isnan(df.soilInWaterpH[0]) and df.soilInWaterpH[1] == 5.1
    assert df.organicCPercent.tolist()[1] == 4.5  # replicates averaged
    assert df.soilTemp.tolist() == [12.1, 12.1]
    # Bookkeeping fields are not soil properties
    assert "boatMass" not in ds and "analyticalRepNum" not in ds
    assert "analyticalRepNumber" not in ds
    assert "coordinateUncertainty" not in ds
    assert ds.soilMoisture.attrs["units"] == "gramsPerGram"
    assert ds.organicCPercent.attrs["long_name"] == "Percent organic carbon"
    assert ds.top_depth.attrs["units"] == "cm"


def test_megapit_one_obs_per_horizon_with_bulk_density_averaged():
    ds = nsp.construct_ragged(megapit_tables(), nsp.SPECS[nsp.Product.megapit], AOI)
    df = stations.to_dataframe(ds)
    assert ds.station.values.tolist() == ["WREF_mgp"]
    assert df.horizon.tolist() == ["A", "Bw"]
    assert df.carbonTot.tolist() == [8.2, 1.1]
    assert df.bulkDensExclCoarseFrag.tolist() == pytest.approx([0.8, 1.2])
    assert "bulkDensVolume" not in ds and "biogeoTopDepth" not in ds
    assert "units" not in ds.carbonTot.attrs  # no variables table given


def test_missing_join_key_and_empty_aoi():
    tables = megapit_tables()
    tables["mgp_perbulksample"] = tables["mgp_perbulksample"].drop(columns="horizonID")
    with pytest.raises(KeyError, match="mgp_perbulksample has no horizonID"):
        nsp.construct_ragged(tables, nsp.SPECS[nsp.Product.megapit], AOI)
    far = gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)], crs="EPSG:4326")
    with pytest.raises(ValueError, match="no NEON DP1.00096.001"):
        nsp.construct_ragged(megapit_tables(), nsp.SPECS[nsp.Product.megapit], far)


def test_missing_measurement_table_is_skipped():
    tables = megapit_tables()
    del tables["mgp_perbulksample"]
    ds = nsp.construct_ragged(tables, nsp.SPECS[nsp.Product.megapit], AOI)
    assert "carbonTot" in ds and "bulkDensExclCoarseFrag" not in ds


def test_load_product_reads_every_month(monkeypatch):
    calls = {}
    monkeypatch.setenv("NEON_TOKEN", "secret")
    monkeypatch.setattr(
        neonutilities, "load_by_product", lambda dpid, **kw: calls.update(kw) or {}
    )
    nsp.load_product("DP1.10047.001", ["WREF"], "current")
    assert "startdate" not in calls and calls["release"] == "current"
    assert not calls["include_provisional"] and calls["token"] == "secret"


def test_load_needs_a_token_and_a_site(monkeypatch):
    monkeypatch.delenv("NEON_TOKEN", raising=False)
    with pytest.raises(ValueError, match="NEON_TOKEN"):
        nsp.load(AOI)
    monkeypatch.setenv("NEON_TOKEN", "token")
    monkeypatch.setattr(nsp, "get_sites", lambda *a, **kw: [])
    with pytest.raises(ValueError, match="no NEON site with DP1.10086.001"):
        nsp.load(AOI)


def test_stage_writes_each_product_to_its_own_group(tmp_path, monkeypatch):
    monkeypatch.setenv("NEON_TOKEN", "secret-token-123")
    monkeypatch.setattr(nsp, "get_sites", lambda *a, **kw: ["WREF"])
    by_code = {"DP1.10086.001": periodic_tables(), "DP1.00096.001": megapit_tables()}
    monkeypatch.setattr(nsp, "load_product", lambda code, *a: by_code[code])
    config = tmp_path / "stage.yaml"
    config.write_text(
        f"""
name: wref
aoi: {{bbox: [{LON - 0.05}, {LAT - 0.05}, {LON + 0.05}, {LAT + 0.05}]}}
datasets:
  neon-soil-properties/periodic: {{}}
  neon-soil-properties/megapit: {{}}
"""
    )
    runner.stage(config=str(config), output_path=str(tmp_path / "out"))
    tree = xr.open_datatree(tmp_path / "out" / "wref.zarr", engine="zarr")
    periodic = tree["neon-soil-properties/periodic"].to_dataset()
    assert stations.to_dataframe(periodic).horizon.tolist() == ["O", "M"]
    megapit = tree["neon-soil-properties/megapit"]
    assert megapit.attrs["title"].startswith("NEON Soil physical")
    assert megapit.attrs["version"] == "provisional"
    assert "secret-token-123" not in json.dumps(megapit.attrs)
