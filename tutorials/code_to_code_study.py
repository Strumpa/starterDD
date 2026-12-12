# Tutorial: a DRAGON5 / Serpent2 code-to-code study with starterDD
#
# A study is the product  assemblies x scheme variants x operating conditions.
# Each (assembly, variant, condition) is one DRAGON case (one multi-statepoint
# COMPO); each statepoint gets one Serpent2 reference, shared by all variants.
# The study keeps a record per case and a study_manifest.yaml, so that runs
# can be split over cluster jobs, skipped when done, and post-processed from
# the manifest alone.
#
#   Part A  runs anywhere (committed data only, ~5 s): a small study built in
#           Python (GE14 DOM, 1L scheme, committed TDT files):
#           instancing, cases and statepoints, dry run, Serpent2 inputs,
#           status / manifest, adding a variant, post-processing calls.
#   Part B  the GE14 2L study of data/BWRProgressionProblems/GE14_inputs/STUDIES/
#           GE14_2L_PT3x3_IC3x3_6x6_HZP_HFP.yaml (DOM, DOM-C, VAN x HZP, HFP).
#           By default: dry run of the 6 DRAGON cases and writing of the 12
#           Serpent2 inputs. --run runs DRAGON, --run-serpent runs Serpent2.
#
# Needed for part B: DRAGLIB_DIR and SERPENT_XS, and DRAGON_EXEC / SERPENT_EXEC
# to run the codes (site file ~/.config/starterDD/site.yaml, template
# docs/site.example.yaml, or environment variables). The TDT files are in the
# repository (tutorials/glow_tdt_data/GE14), glow is not needed.
# Post-treatment: pip install -e ".[post]"
#
# Part B uses light settings: 2-group rates per pin in both codes, 200 000
# neutrons x 500 active / 100 inactive cycles in Serpent2. The study file holds
# the settings of a full study (pin spectra, converged statistics) as comments.
#
# Everything is in the study folder, printed by `status`:
#   <assembly>/dragon/<variant>/<condition>/   DRAGON cases (case.yaml, runs)
#   references/<assembly>/<library>/<sp>/      Serpent2 references
#   post/                                      study.h5, summary.csv, figures/
# By default under tutorials/results/code_to_code_study/ (git-ignored), the same
# folder as the command line below.
#
# Run:
#   python tutorials/code_to_code_study.py                          # A, then B (dry)
#   python tutorials/code_to_code_study.py --part B --run --run-serpent \
#          --assembly GE14_DOM --condition HZP --threads 10 --serpent-threads 32
#          # one DRAGON case, its Serpent2 reference(s), then the comparison
#
# The same steps from the shell, one case per cluster job:
#   python -m starterDD.Workflow STUDY.yaml status
#   python -m starterDD.Workflow STUDY.yaml tdt              # TDT files: present / missing
#   python -m starterDD.Workflow STUDY.yaml run --dry-run
#   python -m starterDD.Workflow STUDY.yaml run --assembly GE14_VAN --condition HFP --threads 10
#   python -m starterDD.Workflow STUDY.yaml serpent          # write the Serpent2 inputs
#   python -m starterDD.Workflow STUDY.yaml run-serpent --assembly GE14_VAN --statepoint HFP_40 --threads 32
#   python -m starterDD.Workflow STUDY.yaml post
#   python -m starterDD.Workflow STUDY.yaml figures
#
# Runs you already have can be imported instead of being run again, see
# docs/imports.example.yaml.
#
# Date : 15/11/2026, updated 12/12/2026

import argparse
from pathlib import Path

import yaml

from starterDD.Workflow import (CodeToCodeStudy, StudyAssembly, StudyCondition,
                                StudyVariant)

PROJECT_ROOT = Path(__file__).resolve().parent.parent
GE14 = PROJECT_ROOT / "data" / "BWRProgressionProblems" / "GE14_inputs"
ASSEMBLY = GE14 / "ASSEMBLY"
STUDY_YAML = GE14 / "STUDIES" / "GE14_2L_PT3x3_IC3x3_6x6_HZP_HFP.yaml"
RESULTS = PROJECT_ROOT / "tutorials" / "results" / "code_to_code_study"
REF_TDT = PROJECT_ROOT / "tests" / "reference_tdt_files" / "GE14"


def title(text):
    print("\n" + f" {text} ".center(72, "="))


def show_tree(root: Path, depth: int = 6):
    """Print the study folder, without procedures/inputs contents."""
    for p in sorted(root.rglob("*")):
        rel = p.relative_to(root)
        if len(rel.parts) > depth or {"procedures", "inputs"} & set(rel.parts[:-1]):
            continue
        print("   " + "  " * (len(rel.parts) - 1) + p.name + ("/" if p.is_dir() else ""))


# =====================================================================
# PART A - a small study built in Python (committed data)
# =====================================================================
def part_a(out: Path):
    # -----------------------------------------------------------------
    # A.1  Instancing: assemblies, conditions, variants, spec
    # -----------------------------------------------------------------
    title("A.1 Instancing a study")
    coolant = {v: ASSEMBLY / f"material_compos_{v}.yaml" for v in ("00", "40", "80")}
    study = CodeToCodeStudy(
        name="GE14_DOM_1L_demo",
        root=out,
        # One lattice: geometry, materials, TDT folder and its base scheme.
        assemblies={"GE14_DOM": StudyAssembly(
            name="GE14_DOM",
            geometry=ASSEMBLY / "GEOM_GE14_DOM.yaml",
            materials=ASSEMBLY / "material_compositions.yaml",
            tdt_path=REF_TDT,
            scheme=ASSEMBLY / "CALC_SCHEME_1L.yaml")},
        # Conditions = branch values. The coolant statepoints carry the exact
        # benchmark isotopics of each file (COOLANT entry).
        conditions={
            "HZP": StudyCondition("HZP", coolant={"00": coolant["00"]},
                                  fuel_temperature=[600.0], coolant_temperature=[600.0]),
            "HFP": StudyCondition("HFP", coolant=coolant,
                                  fuel_temperature=[900.0], coolant_temperature=[600.0]),
        },
        # Variants = step changes applied to every assembly's base scheme.
        variants={"1L_base": StudyVariant("1L_base", description="scheme as in the YAML")},
        # The spec sets the DRAGON outputs of every case and the Serpent detectors.
        spec=dict(preset="pin_rates", isotopes=["U235", "U238", "Gd155", "Gd157"]),
        library="endfb8r1",
        draglib={"draglibendfb8r1SHEM295": "endfb8r1_295"},
        serpent_settings=dict(neutrons_per_cycle=100000, active_cycles=500, inactive_cycles=100),
    )
    for case in study.cases():
        print(f"{case.key:28s} variant_tag={case.scheme.variant_tag}")
        for sp in case.statepoints:
            print(f"    {sp.label:8s} {sp.params}")
        print(f"    outputs: {[o.name for o in case.scheme.outputs]}")
        print(f"    folder : {case.directory.relative_to(out)}")

    # -----------------------------------------------------------------
    # A.2  Dry run: procedures + staged inputs, no DRAGON execution
    # -----------------------------------------------------------------
    title("A.2 DRAGON dry run (full tree, no execution)")
    print(study.run_dragon(dry_run=True))
    # study.run_dragon(num_threads=10) runs DRAGON; completed cases are then
    # skipped by later calls unless force=True (or their inputs changed).

    # -----------------------------------------------------------------
    # A.3  Serpent2 references: one input per (assembly, statepoint)
    # -----------------------------------------------------------------
    title("A.3 Serpent2 inputs (written, not run)")
    refs = study.write_serpent_references()      # only the new ones (existing are kept)
    for r in refs:
        print(f"   {r.input_path.relative_to(out)}")
    ref40 = study.registry.find("GE14_DOM", study.library, "HFP_40")
    print("reference.yaml of HFP_40:")
    print(yaml.safe_dump({k: ref40.meta[k] for k in ("statepoint", "coolant_composition",
                                                      "settings", "spec")}, sort_keys=False))
    print("coverage problems:", study.check_references() or "none")
    # Executing them: study.run_serpent(num_threads=N) runs `sss2 -omp N <input>`
    # in each reference folder (Part B: --run-serpent). A dry run only checks
    # the executable and the 'set acelib/declib/nfylib' paths of each input:
    # 'not_ready' here, since the demo inputs have no nuclear data paths.
    print("Serpent2 dry run:", study.run_serpent(dry_run=True, statepoints=["HFP_40"]))

    show_tree(study.directory)

    # -----------------------------------------------------------------
    # A.4  Status and manifest
    # -----------------------------------------------------------------
    title("A.4 Status and study_manifest.yaml")
    study.print_status()
    man = yaml.safe_load(study.manifest_path.read_text())
    print(yaml.safe_dump(man["cases"][1], sort_keys=False, width=100)[:1200], "...")

    # -----------------------------------------------------------------
    # A.5  Extending the study with a variant: the references are reused
    # -----------------------------------------------------------------
    title("A.5 Adding a variant")
    study2 = CodeToCodeStudy(
        name=study.name, root=out, assemblies=study.assemblies, conditions=study.conditions,
        variants={"1L_base": study.variants["1L_base"],
                  "1L_12az": StudyVariant("1L_12az", steps={"FLUX": {"num_angles_2d": 12}},
                                          description="12 azimuthal angles in the flux step")},
        spec=study.spec, library=study.library, draglib=study.draglib,
        serpent_settings=study.serpent_settings)
    study2.run_dragon(dry_run=True, variants="1L_12az")      # only the new cases
    study2.write_serpent_references()                       # nothing new: same statepoints
    study2.print_status()

    # -----------------------------------------------------------------
    # A.6  Post-processing (once DRAGON and Serpent have run)
    # -----------------------------------------------------------------
    title("A.6 Post-processing")
    rows = study2.post_process()
    print({r["status"] for r in rows})
    print("Once a case is completed and its references have _det0.m/_res.m, the same call\n"
          "writes post/study.h5, summary.csv and summary.json (keff, normalisation, pin\n"
          "rates, spectra), and study2.figures() draws post/figures/ from study.h5 alone.\n"
          "Default normalisation: fission_source (assembly nu-fission, same factor for\n"
          "every isotope set); references without 'void' responses fall back to\n"
          "power_subset, reported in the 'normalisation' row.\n"
          "An existing COMPO is used without re-running DRAGON with\n"
          "study2.import_dragon_run('GE14_DOM', '1L_base', 'HFP', '<run folder or _CPO_ file>').")


# =====================================================================
# PART B - the GE14 2L PT 3x3 / IC 3x3_6x6 study, HZP and HFP
# =====================================================================
def part_b(args):
    title("B.1 Reading the study file")
    # Machine paths (DRAGLIB_DIR, SERPENT_XS, DRAGON_EXEC...) come from the site
    # file of this machine, the environment, or --set; never from the committed
    # study file. `python -m starterDD.Workflow STUDY.yaml vars` shows each
    # value and where it comes from.
    variables = {"STUDY_ROOT": str(args.root.resolve() / "B_GE14_HZP_HFP")} if args.root else None
    try:
        study = CodeToCodeStudy.from_yaml(STUDY_YAML, variables=variables)
    except KeyError as exc:
        print(f"{exc.args[0]}\npart B skipped.")
        return
    sel = dict(assemblies=args.assembly, conditions=args.condition)
    s = study.serpent_settings
    print(f"DRAGON outputs    : {study.spec.names()}\n"
          f"Serpent2 detectors: {study.reference_spec().names()}\n"
          f"Serpent2 statistics: {s.get('neutrons_per_cycle')} neutrons x "
          f"{s.get('active_cycles')} active / {s.get('inactive_cycles')} inactive cycles")
    study.print_status()

    title("B.2 DRAGON: dry run of the selected cases")
    study.run_dragon(dry_run=True, **sel)

    title("B.3 Serpent2 references: one input per statepoint")
    study.write_serpent_references(**sel)        # existing references are kept
    print("coverage problems:", study.check_references(**sel) or "none")
    if not args.run_serpent:
        # Check the executable and the nuclear data paths of every input now,
        # rather than in a cluster job.
        study.run_serpent(dry_run=True, num_threads=args.serpent_threads, **sel)

    if args.run:
        title("B.4 DRAGON: running the selected cases")
        print(study.run_dragon(num_threads=args.threads, **sel))

    if args.run_serpent:
        title("B.4b Serpent2: running the references")
        # One run per statepoint, in its reference folder (sss2 -omp N <input>,
        # log in <input>.log). References with results are skipped.
        print(study.run_serpent(num_threads=args.serpent_threads, **sel))

    title("B.5 Post-processing and figures")
    # Cases with a DRAGON result (also 'stale' ones: inputs changed since the run)
    if any(c.compo_path is not None for c in study.cases(**sel)):
        study.post_process(**sel)
        for f in study.figures():
            print("   ", f.relative_to(study.directory))
    else:
        print("No DRAGON result yet (--run).")
    study.print_status()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="DRAGON5 / Serpent2 code-to-code study (GE14)")
    ap.add_argument("--part", choices=["A", "B", "AB"], default="AB")
    ap.add_argument("--root", type=Path, default=None,
                    help="results folder (default tutorials/results/code_to_code_study)")
    ap.add_argument("--run", action="store_true", help="part B: run DRAGON")
    ap.add_argument("--threads", type=int, default=None)
    ap.add_argument("--assembly", action="append", help="part B selection (repeatable)")
    ap.add_argument("--condition", action="append", help="part B selection (repeatable)")
    ap.add_argument("--run-serpent", action="store_true",
                    help="part B: run Serpent2 on the references of the selection")
    ap.add_argument("--serpent-threads", type=int, default=None,
                    help="part B: sss2 -omp N (default: the study file's serpent/dragon threads)")
    args = ap.parse_args()
    if "A" in args.part:
        part_a((args.root or RESULTS) / "A_python_api")
    if "B" in args.part:
        part_b(args)
