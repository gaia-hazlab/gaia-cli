import geopandas as gpd
import numpy as np
import pytest
import rioxarray  # noqa: F401  registers the .rio accessor
import xarray as xr
from shapely.geometry import box

from gaia_cli import io, stagefile
from gaia_cli.aoi import load_aoi
from gaia_cli.datasets import soil
from gaia_cli.datasets.soil import Product

# Near Bolt Creek, WA, in the SOLUS grid's CRS (CONUS Albers)
X0, Y0 = -1890000.0, 3000000.0


@pytest.fixture
def local_solus(tmp_path, monkeypatch):
    """Small 100 m GeoTIFFs with SOLUS's dtypes and nodata, in place of the COGs.

    Every layer holds 0..99 times its scalar, with nodata in the first cell. The
    RPI files are float32 with SOLUS's float nodata, except depth to bedrock's.
    """
    paths = {}
    for spec in soil.layers().values():
        if spec["file"].endswith("_rpi.tif") and spec["scalar"] == 100:
            dtype, nodata = "float32", np.float32(-3.4e38)
        elif spec["scalar"] == 1:
            dtype, nodata = "uint8", 255
        elif spec["scalar"] == 1000:  # bedrock RPI: uint16 in SOLUS, but 99000
            dtype, nodata = "uint32", 4294967295
        else:
            dtype, nodata = "uint16", 65535
        values = (np.arange(100).reshape(10, 10) * spec["scalar"]).astype(dtype)
        values[0, 0] = nodata
        da = xr.DataArray(
            values,
            dims=("y", "x"),
            coords={
                "y": Y0 - 50 - 100 * np.arange(10),
                "x": X0 + 50 + 100 * np.arange(10),
            },
        )
        da = da.rio.write_crs("EPSG:5070").rio.write_nodata(nodata)
        paths[spec["file"]] = tmp_path / spec["file"]
        da.rio.to_raster(paths[spec["file"]])
    monkeypatch.setattr(soil, "_url", lambda file: str(paths[file]))


@pytest.fixture
def local_statsgo(tmp_path, monkeypatch):
    """A small 30 m float32 GeoTIFF in NAD27 Albers, like the STATSGO COG: NaN
    nodata in the first row, the -0.1 code in the first column."""
    values = np.full((10, 10), 0.28, dtype="float32")
    values[:, 5:] = 0.24
    values[:, 0] = -0.1
    values[0, :] = np.nan
    da = xr.DataArray(
        values,
        dims=("y", "x"),
        coords={"y": Y0 - 15 - 30 * np.arange(10), "x": X0 + 15 + 30 * np.arange(10)},
    )
    da = da.rio.write_crs("EPSG:5069").rio.write_nodata(np.nan)
    path = tmp_path / "statsgo-KFFACT.tif"
    da.rio.to_raster(path)
    monkeypatch.setattr(soil, "STATSGO_URL", str(path))


def statsgo_fixture():
    return gpd.GeoDataFrame(geometry=[box(X0, Y0 - 300, X0 + 300, Y0)], crs="EPSG:5069")


def whole_fixture():
    return gpd.GeoDataFrame(
        geometry=[box(X0, Y0 - 1000, X0 + 1000, Y0)], crs="EPSG:5070"
    )


def test_load_decodes_scaled_integers(local_solus):
    ds = soil.load(whole_fixture())

    assert set(ds.data_vars) == set(soil.layers())
    assert len(ds.data_vars) == 6 * 7 * 4 + 4  # six properties at 7 depths, bedrock
    assert ds.rio.crs.to_epsg() == 5070  # native grid, not reprojected
    assert (ds.sizes["y"], ds.sizes["x"]) == (10, 10)
    for da in ds.data_vars.values():
        assert np.isnan(da.values[0, 0])  # nodata is masked
        np.testing.assert_allclose(da.values[9, 9], 99)  # stored 99 * scalar
    assert ds.claytotal.attrs["units"] == "percent"
    assert ds.claytotal_rpi.attrs["units"] == "1"
    assert ds.ph1to1h2o.attrs["depth"] == "0 cm"
    assert ds.ph1to1h2o_150cm_high.attrs["depth"] == "150 cm"
    assert ds.ph1to1h2o_150cm_high.attrs["solus:estimate"] == "high"
    assert "<name>_rpi" in ds.attrs["gaia:uncertainty"]
    assert ds.attrs["license"] == "CC-BY-4.0"
    rels = {lk["rel"] for lk in ds.attrs["links"]}
    assert {"via", "license", "cite-as", "describedby"} <= rels


def test_depths_and_estimates_select_layers(local_solus):
    ds = soil.load(whole_fixture(), depths=("30cm",), estimates=("prediction",))
    # landlab's names are kept: no suffix for the prediction
    assert set(ds.data_vars) == {"anylithicdpt"} | {
        f"{p}_30cm" for p in soil.SOLUS_LAYERS if p != "anylithicdpt"
    }
    ds = soil.load(whole_fixture(), depths=("0cm",), estimates=("prediction",))
    assert set(ds.data_vars) == set(soil.SOLUS_LAYERS)


def test_layer_files_and_scalars_follow_the_layer_table():
    spec = soil.layers()
    assert spec["claytotal_30cm_rpi"]["file"] == "claytotal_30_cm_rpi.tif"
    assert spec["claytotal_30cm_rpi"]["scalar"] == 100  # not the prediction's 1
    assert spec["cec7_low"]["scalar"] == 10  # bounds share the prediction's
    assert spec["anylithicdpt_rpi"] == {
        "file": "anylithicdpt_cm_rpi.tif",
        "scalar": 1000,
        "attrs": spec["anylithicdpt_rpi"]["attrs"],
    }


def test_store_keeps_the_source_integers(local_solus, tmp_path):
    ds = soil.load(whole_fixture())
    path = tmp_path / "t.zarr"
    io.save_datatree(xr.DataTree.from_dict({"soil/solus100": ds}), str(path))

    raw = xr.open_zarr(path, group="soil/solus100", mask_and_scale=False)
    assert raw.claytotal.dtype == "uint8"
    assert raw.claytotal_rpi.dtype == "float32"  # float in the source
    assert raw.ph1to1h2o.dtype == "uint16"
    assert int(raw.ph1to1h2o.values[9, 9]) == 9900
    assert int(raw.ph1to1h2o.values[0, 0]) == 65535
    # Readers decode to the same values load() returned
    back = xr.open_zarr(path, group="soil/solus100").load()
    for name in ds.data_vars:
        np.testing.assert_allclose(back[name].values, ds[name].values, rtol=1e-6)


AOI = "aoi: {bbox: [-121.6, 47.6, -121.0, 47.9]}\n"


def config(tmp_path, datasets):
    path = tmp_path / "stage.yaml"
    path.write_text(f"name: x\n{AOI}datasets:\n{datasets}")
    return str(path)


def test_stage_file_key_names_the_product_and_group(tmp_path):
    cfg = stagefile.load_config(config(tmp_path, "  soil: {}\n"))
    (req,) = cfg.requests
    assert req.name == "soil/solus100"  # a bare soil is solus100
    assert req.options["product"] == Product.solus100
    assert stagefile.group(req) == "soil/solus100"
    assert req.windows == []


def test_stage_file_depths_and_estimates(tmp_path):
    cfg = stagefile.load_config(
        config(tmp_path, "  soil: {depths: [0cm, 30cm], estimates: prediction}\n")
    )
    assert cfg.requests[0].options["depths"] == ("0cm", "30cm")
    assert cfg.requests[0].options["estimates"] == ("prediction",)
    with pytest.raises(stagefile.StageFileError) as e:
        stagefile.load_config(config(tmp_path, "  soil: {depths: [25cm]}\n"))
    assert any("'25cm' is not one of" in p for p in e.value.problems)


def test_unknown_product(tmp_path):
    with pytest.raises(stagefile.StageFileError) as e:
        stagefile.load_config(config(tmp_path, "  soil/soilgrids: {}\n"))
    assert (
        "soil/soilgrids: 'soilgrids' is not one of solus100, statsgo"
        in e.value.problems
    )


def test_extent_is_conus_only():
    def outside(bbox):
        req = stagefile.Request("soil/solus100", {"bbox": bbox}, [], {})
        return stagefile.outside_extent(req, load_aoi({"bbox": bbox}))

    assert outside([-121.6, 47.6, -121.0, 47.9]) is None  # Bolt Creek
    assert "outside the dataset's extent" in outside([-152.2, 62.75, -150.2, 63.55])


def test_statsgo_masks_the_missing_code(local_statsgo):
    ds = soil.load(statsgo_fixture(), product=Product.statsgo)

    assert list(ds.data_vars) == ["kffact"]
    assert ds.rio.crs.to_epsg() == 5069  # native NAD27 grid, not reprojected
    kf = ds.kffact.values
    assert np.isnan(kf[0]).all()  # nodata
    assert np.isnan(kf[:, 0]).all()  # -0.1, no K factor
    np.testing.assert_allclose(np.unique(kf[~np.isnan(kf)]), [0.24, 0.28])
    assert ds.kffact.dtype == "float32"
    assert ds.kffact.attrs["gaia:regrid-method"] == "nearest"
    assert ds.attrs["sci:doi"] == "10.5066/P13WAPYV"
    rels = {lk["rel"] for lk in ds.attrs["links"]}
    assert {"via", "license", "cite-as", "describedby"} <= rels


def test_both_products_stage_into_one_store(local_solus, local_statsgo, tmp_path):
    path = tmp_path / "t.zarr"
    io.save_datatree(
        xr.DataTree.from_dict(
            {
                "soil/solus100": soil.load(whole_fixture()),
                "soil/statsgo": soil.load(statsgo_fixture(), product="statsgo"),
            }
        ),
        str(path),
    )

    back = xr.open_zarr(path, group="soil/statsgo").load()
    assert back.kffact.dtype == "float32"
    assert np.isnan(back.kffact.values[:, 0]).all()
    assert back.kffact.attrs["gaia:regrid-method"] == "nearest"
    assert "claytotal" in xr.open_zarr(path, group="soil/solus100")


def test_stage_file_statsgo_key(tmp_path):
    cfg = stagefile.load_config(
        config(tmp_path, "  soil/solus100: {}\n  soil/statsgo: {}\n")
    )
    assert [stagefile.group(r) for r in cfg.requests] == [
        "soil/solus100",
        "soil/statsgo",
    ]
    assert cfg.requests[1].options["product"] == Product.statsgo
