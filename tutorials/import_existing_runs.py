# Tutorial: use Dragon and Serpent2 runs that you already have
#
# A code-to-code study normally writes and runs its own inputs
# (AT10_4x4_code_to_code.py, code_to_code_study.py). Runs made before, or
# outside starterDD, can be imported instead: nothing is run again.
#
# This script imports one Dragon COMPO and one Serpent2 run of the GE14 DOM
# lattice (HFP, 0 % void) and compares them. The Serpent2 input uses an older
# detector naming, which starterDD identifies from the detector cards.
#
# It runs anywhere in a few seconds: the two runs are a small extract committed
# in tests/data/ge14_mini. The extract has the detectors of 4 pins out of 51, so
# only keff can be compared. Complete runs also give the rates of every pin.
#
# For your own runs, list them in a file (template docs/imports.example.yaml):
#   python -m starterDD.Workflow STUDY.yaml import-serpent --from my_runs.local.yaml
#   python -m starterDD.Workflow STUDY.yaml import-dragon  --from my_runs.local.yaml
#   python -m starterDD.Workflow STUDY.yaml post
#
# Post-treatment: pip install -e ".[post]"
# Results: tutorials/results/import_existing_runs/ (git-ignored).
#
# Date : 12/12/2026

import gzip
import shutil
from pathlib import Path

import yaml

from starterDD.Workflow import CodeToCodeStudy

PROJECT_ROOT = Path(__file__).resolve().parent.parent
ASSEMBLY = PROJECT_ROOT / "data" / "BWRProgressionProblems" / "GE14_inputs" / "ASSEMBLY"
EXISTING = PROJECT_ROOT / "tests" / "data" / "ge14_mini"
OUT = PROJECT_ROOT / "tutorials" / "results" / "import_existing_runs"


def title(text):
    print("\n" + f" {text} ".center(72, "="))


title("1. The study")
# It describes the runs to compare: geometry, materials, scheme, temperatures,
# void fraction. They must be those of the existing runs.
study = CodeToCodeStudy(
    name="GE14_DOM_imported",
    root=OUT,
    assemblies={"GE14_DOM": dict(
        case_name="GE14_DOM_DIAG",
        geometry=ASSEMBLY / "GEOM_GE14_DOM_DIAG.yaml",
        materials=ASSEMBLY / "material_compos_00.yaml",
        scheme=ASSEMBLY / "CALC_SCHEME_1L.yaml",
        tdt_path=OUT)},                     # not read: Dragon is not run
    conditions={"HFP": dict(
        coolant={"00": ASSEMBLY / "material_compos_00.yaml"},
        fuel_temperature=[900.0], coolant_temperature=[600.0])},
    variants={"1L": {}},
    spec=dict(preset="pin_rates", isotopes=["U235", "U238", "Gd155", "Gd157"]),
)
(case,) = study.cases()
print(f"case {case.key}, statepoint(s) {[sp.label for sp in case.statepoints]}")

title("2. The list of existing runs")
# The committed COMPO is compressed; a Dragon run folder holds it as a plain file.
run_folder = OUT / "existing_dragon_run"
run_folder.mkdir(parents=True, exist_ok=True)
with gzip.open(EXISTING / "_CPO_GE14_DOM_DIAG_mini.gz", "rb") as src, \
        open(run_folder / "_CPO_GE14_DOM_DIAG", "wb") as dst:
    shutil.copyfileobj(src, dst)
runs_file = OUT / "my_runs.local.yaml"
runs_file.write_text(yaml.safe_dump({
    "serpent": {"GE14_DOM": {"HFP_00": str(EXISTING / "GE14_DOM_00_endfb8r1.serp.gz")}},
    "dragon": {case.key: str(run_folder)},
}))
print(runs_file.read_text())

title("3. Import")
# The runs are linked into the study folder, not copied. The statepoints of the
# COMPO are checked against those of the study.
study.load_imports(runs_file)
study.import_serpent_references(overwrite=True)
study.import_dragon_runs(force=True)
study.print_status()

title("4. Comparison")
rows = study.post_process()
for r in rows:
    if r["item"] == "keff" and r["status"] == "ok":
        print(f"{r['statepoint']}: Dragon {r['dragon']:.5f}, Serpent2 {r['serpent']:.5f} "
              f"+/- {r['sigma']:.1f} pcm, difference {r['delta']:+.0f} pcm")
print("The other lines of the report are the pin rates: they cannot be compared here,\n"
      "because the extract has the detectors of 4 pins out of 51.")
