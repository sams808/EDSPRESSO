"""Regression tests on the developer's reference file (a real APEX project, not in the repository). The expected
values come from `reference_check` in tests/local_paths.json (gitignored): they were read off the APEX software and
verified in docs/FORMAT.md. Skipped when the file or its expected values are absent."""

import csv
import json

import numpy as np
import pytest

from edspresso.core.checks import check_analysis, check_field
from edspresso.core.metadata import methods_text
from edspresso.export.metadata import export_metadata
from edspresso.export.paths import default_output_dir


@pytest.fixture(scope="module")
def ref(local_values):
    v = local_values.get("reference_check")
    if not v:
        pytest.skip("no reference_check values in tests/local_paths.json")
    return v


def _field(project, name):
    return next(f for _, f in project.iter_fields() if f.name == name)


def test_tree(project, ref):
    assert project.name == ref["project"]
    assert project.product_version == ref["product_version"]
    assert [s.name for s in project.specimens] == ref["specimens"]
    assert [f.name for _, f in project.iter_fields()] == ref["fields"]
    assert all(len(f.analyses) == 1 and f.analyses[0].name == "Full Area 1" for _, f in project.iter_fields())
    assert all(a.sampling_region_type == 4 and a.kind == "Full Area" for _, _, a in project.iter_analyses())
    assert not project.extras and not project.root_extras


def test_spectra(project, ref):
    for _, f, a in project.iter_analyses():
        sp = a.spectrum
        assert sp.counts.shape == (4096,) and sp.counts.dtype == np.int32
        assert sp.ev_per_channel == 10.0 and sp.offset_ev == 0.0
        assert sp.energy_kev[-1] == pytest.approx(40.95)
        assert sp.hv_kv == ref["hv_kv"]
        assert sp.count_rate_kcps == pytest.approx(sp.counts.sum() / sp.live_time_s / 1000, rel=1e-3)
        assert sp.dead_time_recorded is None  # SPC.DeadTime == 0: not recorded


def test_alternative_order_field_values(project, ref):
    a = _field(project, ref["alt_field"]).analyses[0]
    sp = a.spectrum
    assert sp.live_time_s == pytest.approx(ref["alt_live_time_s"], abs=5e-4)
    assert sp.wd_mm == pytest.approx(ref["alt_wd_mm"])
    assert sp.takeoff_deg == pytest.approx(ref["alt_takeoff_deg"], abs=1e-4)
    assert sp.resolution_ev == pytest.approx(ref["resolution_ev"], abs=0.01)
    assert sp.collect_time.strftime("%Y-%m-%d %H:%M:%S") == ref["alt_collect_time"]
    # SPCXML field order differs in this field: values must still come out by name
    q = a.quant
    assert a.quant.raw is not None and list(q.symbols) == ref["alt_symbols"]
    assert list(q.shell) == ref["alt_shells"]
    assert q.wt_frac.sum() == pytest.approx(1.0, abs=1e-5)
    assert a.quant.raw["NumberofPeakStrips"] == ref["alt_peak_strips"]


def test_quant_matches_spc_weight_fraction(project):
    for _, _, a in project.iter_analyses():
        n = a.quant.z.size
        assert np.allclose(a.quant.wt_frac, a.spc_header["WeightFraction"][:n], atol=1e-6)
        assert list(a.quant.z) == a.spectrum.z_identified


def test_images(project, ref):
    for _, f in project.iter_fields():
        img = f.image
        assert list(img.shape) == ref["image_shape"] and img.data.dtype == np.uint8
        assert img.detector == ref["detector"]
        assert img.pixel_um_x == pytest.approx(ref["pixel_um"][0], abs=1e-5)
        assert img.pixel_um_y == pytest.approx(ref["pixel_um"][1], abs=1e-5)
        # pixel size consistent with the field size (FORMAT.md 4)
        assert img.pixel_um_x == pytest.approx(img.field_width_mm * 1000 / img.shape[1], rel=1e-6)
        assert img.pixel_um_y == pytest.approx(img.field_height_mm * 1000 / img.shape[0], rel=1e-6)


def test_image_exports(project, ref, tmp_path):
    import base64
    import io
    import re

    import tifffile
    from PIL import Image

    from edspresso.export.image import export_micrograph, read_tiff_pixel_um, write_raw_tiff
    from edspresso.plot.image import MicrographOptions

    f = _field(project, ref["alt_field"])
    tif = write_raw_tiff(f.image, tmp_path / "field_raw.tif")[0]
    assert np.array_equal(tifffile.imread(tif), f.image.data)
    px, py = read_tiff_pixel_um(tif)
    assert px == pytest.approx(f.image.pixel_um_x, rel=1e-12) and py == pytest.approx(f.image.pixel_um_y, rel=1e-12)
    export_micrograph(f, tmp_path / "field", MicrographOptions())
    rec = json.loads((tmp_path / "field.json").read_text(encoding="utf-8"))
    n = ref["alt_scale_bar_um"]
    assert rec["scale_bar"]["length_um"] == n and rec["scale_bar"]["label"] == f"{n} µm"
    assert rec["info_bar"]["text"] == ref["alt_info_bar"]
    svg = (tmp_path / "field.svg").read_text(encoding="utf-8")
    im = np.asarray(Image.open(io.BytesIO(base64.b64decode(re.findall(r'base64,([^"]+)"', svg)[0]))))
    assert np.array_equal(im[..., 0], f.image.data)  # every stored grey level maps to itself


def test_image_saturation_flag(project, ref):
    msgs = [fl for fl in check_field(_field(project, ref["alt_field"])) if "limit" in fl.message]
    assert len(msgs) == 1 and msgs[0].level == "warning"
    assert f"{ref['alt_saturated_pixels']} pixels" in msgs[0].message


def test_flags(project, ref):
    for _, f, a in project.iter_analyses():
        levels = {fl.level for fl in check_field(f) + check_analysis(a)}
        assert "error" not in levels
    msgs = [fl.message for fl in check_analysis(_field(project, ref["alt_field"]).analyses[0])]
    assert any(f"zero result: {ref['alt_zero_result']}" in m for m in msgs)


def test_methods_text_only_file_values(project, ref):
    t = methods_text(project)
    for s in ref["methods_strings"]:
        assert s in t, s
    assert t.count("[not in file]") == ref["methods_not_in_file"]  # SEM model, detector model, beam current


def test_metadata_export(project, ref, tmp_path):
    written = export_metadata(project, tmp_path)
    assert len(written) == ref["metadata_files"]
    rows = list(csv.DictReader((tmp_path / f"{project.name}_summary.csv").open(encoding="utf-8")))
    assert [r["field"] for r in rows] == ref["fields"]
    alt = ref["fields"].index(ref["alt_field"])
    assert float(rows[alt]["live_time_s"]) == pytest.approx(ref["alt_live_time_s"], abs=5e-4)
    name = ref["alt_field"]
    d = json.loads((tmp_path / name / f"{name}__Full_Area_1.metadata.json").read_text(encoding="utf-8"))
    assert d["source_file"].endswith(".edaxh5") and d["processing"] == []
    assert d["raw"]["analysis"]["SPC"]["LiveTime"] == pytest.approx(ref["alt_live_time_s"], abs=5e-4)
    assert "SpectrumCounts" not in d["raw"]["analysis"]["SPC"]


def test_default_output_dir_skips_raw(ref_path):
    out = default_output_dir(ref_path)
    assert out.parent.name == "processed" and out.name == ref_path.stem
    assert out.parent.parent == ref_path.parent.parent  # sibling of raw/, not inside it


def test_file_opened_read_only(project):
    assert project._file.mode == "r"
