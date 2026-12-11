# Tutorial: a small, complete DRAGON5 / Serpent2 code-to-code study
#
# ATRIUM-10 4x4 sub-assembly (16 pins, 2 with Gd) at 0, 40 and 80 % void:
#   - one DRAGON case: 2-level scheme, one COMPO with 3 statepoints;
#   - three Serpent2 references, one per statepoint, with light statistics;
#   - comparison: keff, 2-group rates per pin, figures.
#
# The study is described in data/ATRIUM10_inputs/STUDIES/AT10_4x4_2L_void.yaml.
# This script runs its steps in order. The GE14 study (code_to_code_study.py)
# shows the other features: several lattices, imported runs, fine spectra.
#
# Needed: DRAGLIB_DIR and SERPENT_XS, and DRAGON_EXEC / SERPENT_EXEC to run the
# codes (site file ~/.config/starterDD/site.yaml, template
# docs/site.example.yaml, or environment variables). The TDT files are in the
# repository, glow is not needed. Post-treatment: pip install -e ".[post]"
#
# Everything in one job:
#   python tutorials/AT10_4x4_code_to_code.py --run --threads 10 --run-serpent --serpent-threads 30
#
# Or in separate jobs:
#   1. python tutorials/AT10_4x4_code_to_code.py              # generate, dry run
#   2. in parallel if wanted, one job each:
#      python tutorials/AT10_4x4_code_to_code.py --run --threads 10
#      python tutorials/AT10_4x4_code_to_code.py --run-serpent --statepoint HFP_00 --serpent-threads 30
#      (same for HFP_40 and HFP_80)
#   3. python tutorials/AT10_4x4_code_to_code.py              # compare, once the jobs are finished
# Finished runs are kept and skipped. Step 1 comes first because it writes the
# Serpent2 inputs that the jobs share. A job that runs only a part of the study
# does not compare: parallel jobs would write the same post/study.h5.
#
# Results: tutorials/results/AT10_4x4_code_to_code/ (git-ignored).
#
# Date : 11/12/2026

import argparse
from pathlib import Path

from starterDD.Workflow import CodeToCodeStudy

PROJECT_ROOT = Path(__file__).resolve().parent.parent
STUDY_YAML = PROJECT_ROOT / "data" / "ATRIUM10_inputs" / "STUDIES" / "AT10_4x4_2L_void.yaml"


def title(text):
    print("\n" + f" {text} ".center(72, "="))


def check_statepoint_pairing(rows):
    """Is each DRAGON statepoint closest to its own Serpent2 reference?

    Prints the keff difference (pcm) of every DRAGON / Serpent2 pair. keff
    changes much more between void fractions than between the codes, so the
    smallest difference of each line must be the one with the same label. A
    permuted COMPO parameter or a wrong coolant in a deck breaks this."""
    keff = {r["statepoint"]: r for r in rows if r["item"] == "keff" and r["status"] == "ok"}
    if len(keff) < 2:
        print("Needs at least two compared statepoints.")
        return None
    print("DRAGON \\ Serpent2" + "".join(f"{s:>12}" for s in keff))
    ok = True
    for d, rd in keff.items():
        diff = {s: 1e5 * (rd["dragon"] - rs["serpent"]) for s, rs in keff.items()}
        ok &= min(diff, key=lambda s: abs(diff[s])) == d
        print(f"{d:<17}" + "".join(f"{v:12.0f}" for v in diff.values()))
    print("pairing:", "ok" if ok else "WRONG: a statepoint matches another one's reference")
    return ok


def main(args):
    title("1. The study")
    try:
        study = CodeToCodeStudy.from_yaml(STUDY_YAML)
    except KeyError as exc:                  # a machine path is not defined
        print(exc.args[0])
        return 1
    (case,) = study.cases()
    for sp in case.statepoints:
        print(f"   {sp.label}: {sp.params}")
    print("DRAGON outputs    :", study.spec.names())
    print("Serpent2 detectors:", study.reference_spec().names())

    title("2. DRAGON: one case, three statepoints")
    # Without --run, the procedures are written and staged but not executed. A
    # Serpent2-only job leaves the case alone: DRAGON may be running elsewhere.
    if args.run or not args.run_serpent:
        print(study.run_dragon(dry_run=not args.run, num_threads=args.threads))
    else:
        print("Serpent2-only job, skipped.")

    title("3. Serpent2: one input per statepoint")
    study.write_serpent_references()         # existing references are kept
    for sp in case.statepoints:
        ref = study.registry.find("AT10_4x4", study.library, sp.label)
        print(f"   {sp.label}: coolant {ref.meta['coolant_composition']}")
    print("coverage problems:", study.check_references() or "none")
    # A dry run checks the executable and the nuclear data paths.
    print(study.run_serpent(dry_run=not args.run_serpent, num_threads=args.serpent_threads,
                            statepoints=args.statepoint))

    title("4. Comparison")
    # fission_source factor: about 0.5 here. The pins on the diagonal have half
    # the DRAGON volume of the mirrored pairs, which the post-treatment reads as
    # a half assembly. DRAGON totals are doubled, the differences in % are not
    # affected.
    if args.run != args.run_serpent or args.statepoint:
        print("Partial job: call the script without options when all jobs are finished.")
    elif case.compo_path is None:
        print("No DRAGON result yet (--run).")
    else:
        rows = study.post_process()
        for r in rows:
            if r["item"] == "keff" and r["status"] == "ok":
                print(f"   {r['statepoint']}: DRAGON {r['dragon']:.5f}, Serpent2 "
                      f"{r['serpent']:.5f} +/- {r['sigma']:.0f} pcm, difference {r['delta']:+.0f} pcm")
        title("5. Statepoint pairing")
        check_statepoint_pairing(rows)
        for f in study.figures():
            print("   ", f.relative_to(study.directory))
    study.print_status()
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="AT10 4x4 code-to-code study at 0/40/80 %% void")
    ap.add_argument("--run", action="store_true", help="run DRAGON")
    ap.add_argument("--threads", type=int, default=None, help="DRAGON threads")
    ap.add_argument("--run-serpent", action="store_true", help="run Serpent2")
    ap.add_argument("--serpent-threads", type=int, default=None, help="sss2 -omp N")
    ap.add_argument("--statepoint", action="append",
                    help="Serpent2 statepoint to run (repeatable), e.g. HFP_40; default all")
    raise SystemExit(main(ap.parse_args()))
