# Tests of the TDT signatures and records, and of `tdt --generate` with a
# stand-in for glow (the real generation needs SALOME).
import re
import shutil
from pathlib import Path

import pytest
import yaml

from starterDD.DDModel.DragonCalculationScheme import DragonCalculationScheme
from starterDD.DDModel.helpers import associate_material_to_rod_ID
from starterDD.InterfaceToDD import case_generator
from starterDD.InterfaceToDD.tdt_files import (TDT_DEFINING_KEYS, read_tdt_record,
                                               signature_differences, tdt_record_path,
                                               tdt_signature, tdt_state, write_tdt_record)
from starterDD.Workflow import CodeToCodeStudy

from conftest import (GE14_CALC_SCHEME_1L_YAML, GE14_COMPOSITIONS_YAML,
                      GE14_DOM_GEOMETRY_YAML, GE14_INPUTS_DIR, GE14_TDT_DIR)
from test_study import _study

ASSEMBLY = GE14_INPUTS_DIR / "ASSEMBLY"
SCHEMES = GE14_INPUTS_DIR / "STUDIES" / "schemes"
GEOM = ASSEMBLY / "GEOM_GE14_DOM_DIAG.yaml"
MATS = ASSEMBLY / "material_compos_00.yaml"


@pytest.fixture
def scheme():
    return DragonCalculationScheme.from_yaml(
        str(SCHEMES / "CALC_SCHEME_2L_PT_3x3_IC_3x3_6x6_DOM.yaml"))


def _hash(scheme, step, geom=GEOM, mats=MATS, **params):
    return tdt_signature(geom, mats, scheme.with_step(step, **params).get_step(step))["hash"]


# ── signature ──────────────────────────────────────────────────────────────

def test_defining_keys_cover_what_glow_builder_reads():
    """An option that glow_builder starts to read must enter the signature."""
    source = Path(case_generator.__file__).parent.parent / "GeometryBuilder" / "glow_builder.py"
    read = set(re.findall(r"\bcalculation_step\.(\w+)", source.read_text()))
    radial = {"radial_scheme", "radial_params", "radial_overrides"}
    keys = {"apply_radii": radial, "get_sectorization_for_pin": {"sectorization"},
            "get_water_rod_sectorization": {"sectorization"},
            "get_vanished_rod_sectorization": {"sectorization"}}
    used = set().union(*(keys.get(name, {name}) for name in read))
    assert used <= TDT_DEFINING_KEYS
    assert TDT_DEFINING_KEYS <= DragonCalculationScheme.STEP_KEYS


@pytest.mark.parametrize("params", [
    dict(num_angles_2d=24), dict(line_density=80.0), dict(batch_size=10),
    dict(anisotropy_level=2), dict(tdt_file_id="other")])
def test_tracking_parameters_do_not_change_the_signature(scheme, params):
    assert _hash(scheme, "FLUXL1", **params) == _hash(scheme, "FLUXL1")


@pytest.mark.parametrize("params", [
    dict(macro_assignment=[["MACRO01"] * 10] * 10), dict(export_macros=False),
    dict(mix_numbering_strategy="by_material"),
    dict(sectorization={"enabled": True, "fuel_pins": {"sectors": [1] * 6 + [8],
                                                       "angles": [0] * 6 + [22.5]}})])
def test_geometry_parameters_change_the_signature(scheme, params):
    assert _hash(scheme, "FLUXL1", **params) != _hash(scheme, "FLUXL1")


def test_one_sector_everywhere_is_no_sectorization(scheme):
    """Both give the same TDT file (checked on the GE14 files)."""
    ones = {"enabled": True, "windmill": True,
            "fuel_pins": {"sectors": [1] * 7, "angles": [0] * 7},
            "Gd_pins": {"sectors": [1] * 9, "angles": [0] * 9},
            "water_rods": {"sectors": [1] * 3, "angles": [0] * 3}}
    assert _hash(scheme, "SSH", sectorization=ones) == _hash(scheme, "SSH")
    ones["fuel_pins"]["sectors"][-1] = 8
    assert _hash(scheme, "SSH", sectorization=ones) != _hash(scheme, "SSH")


def test_signature_ignores_comments_and_compositions(scheme, tmp_path):
    geom = tmp_path / "geom.yaml"
    geom.write_text("# another comment\n" + GEOM.read_text())
    assert _hash(scheme, "SSH", geom=geom) == _hash(scheme, "SSH")
    for void in ("40", "80"):
        assert _hash(scheme, "SSH", mats=ASSEMBLY / f"material_compos_{void}.yaml") \
            == _hash(scheme, "SSH")
    data = yaml.safe_load(GEOM.read_text())
    data["PIN_GEOMETRY"]["clad_radius"] += 0.001
    geom.write_text(yaml.safe_dump(data))
    assert _hash(scheme, "SSH", geom=geom) != _hash(scheme, "SSH")


@pytest.mark.parametrize("lattice", ["PSZ", "PSZ-C"])
def test_psz_geometries(lattice):
    """Full-length GE14 lattice: 92 fuel rods with a material each; the
    controlled one only adds the control cross."""
    path = ASSEMBLY / f"GEOM_GE14_{lattice}_DIAG.yaml"
    geom = yaml.safe_load(path.read_text())
    rods = [r for row in geom["ASSEMBLY_GEOMETRY"]["lattice_description"] for r in row]
    assert sum(r != "WROD" for r in rods) == 92
    names = associate_material_to_rod_ID(str(MATS), str(path))
    assert set(rods) - {"WROD"} <= set(names)
    assert ("CONTROL_CROSS_GEOMETRY" in geom) == (lattice == "PSZ-C")
    base = yaml.safe_load((ASSEMBLY / "GEOM_GE14_PSZ_DIAG.yaml").read_text())
    assert {k: v for k, v in geom.items() if k != "CONTROL_CROSS_GEOMETRY"} == base


# ── records ────────────────────────────────────────────────────────────────

def test_record_states(scheme, tmp_path):
    f = tmp_path / "x.dat"
    sig = tdt_signature(GEOM, MATS, scheme.get_step("SSH"))
    other = tdt_signature(GEOM, MATS, scheme.get_step("FLUXL1"))
    assert tdt_state(f, sig) == "missing"
    f.write_text("1\n")
    assert tdt_state(f, sig) == "unrecorded"
    write_tdt_record(f, sig)
    assert tdt_state(f, sig) == "ok" and tdt_state(f, other) == "mismatch"
    assert signature_differences(read_tdt_record(f)["signature"], other) == ["macro_assignment"]
    assert str(tmp_path) not in tdt_record_path(f).read_text()      # no machine path
    f.write_text("2\n")
    assert tdt_state(f, sig) == "edited"


def test_committed_ge14_files_match_their_schemes(tmp_path):
    """The committed TDT files have records, and those match the study."""
    st = CodeToCodeStudy.from_yaml(
        GE14_INPUTS_DIR / "STUDIES" / "GE14_2L_PT3x3_IC3x3_6x6_HZP_HFP.yaml",
        variables={"STUDY_ROOT": str(tmp_path)}, site=False, codes=False)
    assert [r["state"] for r in st.tdt_files()] == ["ok"] * 9


# ── generation with a stand-in for glow ────────────────────────────────────

@pytest.fixture
def fake_glow(monkeypatch):
    """Writes the committed file of the step instead of building it."""
    built = []

    def build(assembly_model, calculation_step, output_path, output_file_name):
        step = calculation_step
        name = f"{output_file_name}_{step.tracking}" + ("_MACRO" if step.export_macros else "")
        built.append(step.name)
        calculation_step.macro_assignment = "modified in place"     # must not leak
        source = f"GE14_DOM_{step.name}_{step.spatial_method}_{step.tracking}"
        shutil.copy(next(Path(GE14_TDT_DIR).glob(f"{source}*.dat")),
                    Path(output_path) / f"{name}.dat")
    monkeypatch.setattr(case_generator, "GLOW_AVAILABLE", True)
    monkeypatch.setattr(case_generator, "build_full_assembly_geometry", build, raising=False)
    monkeypatch.setattr(case_generator, "is_gui_available", lambda: False, raising=False)
    monkeypatch.setattr(case_generator, "clear_salome_study", lambda: built.append("clear"),
                        raising=False)
    return built


def _generation_study(root, tdt, **kw):
    return _study(root, assemblies={"GE14_DOM": dict(
        geometry=GE14_DOM_GEOMETRY_YAML, materials=GE14_COMPOSITIONS_YAML, tdt_path=tdt,
        scheme=GE14_CALC_SCHEME_1L_YAML)}, **kw)


def test_generate_missing_files(tmp_path, fake_glow):
    tdt = tmp_path / "tdt"
    st = _generation_study(tmp_path, tdt)
    assert [r["result"] for r in st.generate_tdt_files(dry_run=True)] == ["planned"] * 2
    assert not tdt.exists() and not fake_glow

    assert [r["result"] for r in st.generate_tdt_files()] == ["generated"] * 2
    assert fake_glow == ["SSH", "clear", "FLUX", "clear"]     # once for the two conditions
    assert [r["state"] for r in st.tdt_files()] == ["ok", "ok"] and st.print_tdt_files()
    assert len(list(tdt.iterdir())) == 4                # files and records, nothing else
    assert st.generate_tdt_files() == []                # kept
    assert not (st.directory / "GE14_DOM").exists()     # no procedures

    st.case("GE14_DOM", "1L", "HZP").tdt_files["FLUX"].unlink()
    (row,) = st.generate_tdt_files()
    assert (row["step"], row["result"], fake_glow[4:]) == (
        "FLUX", "generated", ["FLUX", "clear"])
    assert {r["result"] for r in st.generate_tdt_files(force=True)} == {"identical"}
    st.generate(conditions="HZP")                       # the files are usable


@pytest.mark.parametrize("gui, keep, cleared", [
    (True, None, False), (False, None, True), (True, False, True), (False, True, False)])
def test_study_is_kept_for_inspection_with_the_interface(tmp_path, fake_glow, monkeypatch,
                                                         gui, keep, cleared):
    monkeypatch.setattr(case_generator, "is_gui_available", lambda: gui)
    _generation_study(tmp_path, tmp_path / "tdt").generate_tdt_files(keep_study=keep)
    assert ("clear" in fake_glow) == cleared


def test_generate_into_another_folder_compares(tmp_path, fake_glow):
    tdt = tmp_path / "tdt"
    shutil.copytree(GE14_TDT_DIR, tdt)
    st = _generation_study(tmp_path, tdt)
    f = st.case("GE14_DOM", "1L", "HZP").tdt_files["FLUX"]
    f.write_text(f.read_text() + "* changed\n")
    before = {p: p.read_bytes() for p in tdt.iterdir()}
    rows = st.generate_tdt_files(into=tmp_path / "new")
    assert {r["step"]: r["result"] for r in rows} == {"SSH": "identical", "FLUX": "different"}
    assert all(r["path"].parent == tmp_path / "new" / "GE14_DOM" for r in rows)
    assert {p: p.read_bytes() for p in tdt.iterdir()} == before


def test_scheme_change_is_detected(tmp_path, fake_glow, capsys):
    """A TDT-defining change without a new tdt_file_id does not go unnoticed."""
    tdt = tmp_path / "tdt"
    _generation_study(tmp_path, tdt).generate_tdt_files()
    change = {"steps": {"FLUX": {"sectorization": {"enabled": False}}}}
    st = _generation_study(tmp_path, tdt, variants={"flat": change})
    assert {r["state"] for r in st.tdt_files()} == {"ok", "mismatch"}
    assert not st.print_tdt_files()
    assert "differs in: sectorization" in capsys.readouterr().out
    with pytest.warns(UserWarning, match="other parameters"):
        st.generate(conditions="HZP")

    both = _generation_study(tmp_path, tdt, variants={"1L": {}, "flat": change})
    assert not both.print_tdt_files()
    with pytest.raises(ValueError, match="tdt_file_id"):
        both.generate_tdt_files(force=True)


def test_failed_export_leaves_no_file(tmp_path, monkeypatch):
    def build(output_path, output_file_name, **kw):
        (Path(output_path) / "partial.dat").write_text("x")
        raise RuntimeError("SALOME")
    monkeypatch.setattr(case_generator, "GLOW_AVAILABLE", True)
    monkeypatch.setattr(case_generator, "build_full_assembly_geometry", build, raising=False)
    tdt = tmp_path / "tdt"
    with pytest.raises(RuntimeError, match="SALOME"):
        _generation_study(tmp_path, tdt).generate_tdt_files()
    assert list(tdt.iterdir()) == []


def test_generation_without_glow(tmp_path, monkeypatch):
    monkeypatch.setattr(case_generator, "GLOW_AVAILABLE", False)
    with pytest.raises(ImportError, match="SALOME"):
        _generation_study(tmp_path, tmp_path / "tdt").generate_tdt_files()
