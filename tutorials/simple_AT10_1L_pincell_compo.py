# Example of a simple DRAGON 1 level flux calulation scheme with starterDD
# Generate a glow geometry with a single AT10 pincell,
# Run dragon with a RSE+IC self shielding step + direct 295g MOC flux calculation.

# Date : 11/03/2026
# R.Guasch

from pathlib import Path
import os
import sys

try:
    from glow.support.types import GeometryType, PropertyType
    from starterDD.starterDD.InterfaceToDD.case_generator import DragonCase
    GLOW_AVAILABLE = True
except ImportError:
    GLOW_AVAILABLE = False
    from starterDD.InterfaceToDD.case_generator import DragonCase

# =====================================================================
# Configuration paths — anchored to the project root so the script
# works regardless of the working directory it is launched from.
#
# Inside glow/SALOME, __file__ is not defined (the script is exec'd
# in an embedded interpreter), so we fall back to the well-known
# Docker mount point.
# =====================================================================
try:
    PROJECT_ROOT = Path(__file__).resolve().parent.parent
except NameError:
    # Running inside glow/SALOME — CWD is /home/user/data/
    PROJECT_ROOT = Path("/home/user/data/starterDD")

AT10_INPUTS = PROJECT_ROOT / "data" / "ATRIUM10_inputs" / "PINCELL"
DRAGON_EXEC = os.environ.get('dragon_exec', 'path/to/dragon_executable')
DRAGLIBS_PATH = Path(os.environ.get('DRAGLIB_DIR', "/path/to/draglibs"))

RESULTS = PROJECT_ROOT / "tutorials" / "results"
OUTPUT = RESULTS / "procedures" / "AT10_24UOX_1L"
OUTPUT.mkdir(parents=True, exist_ok=True)
# Dry run by default: the inputs are generated but Dragon is not executed.
# With --run, Dragon runs; it needs $dragon_exec and $DRAGLIB_DIR.
run_dragon = "--run" in sys.argv
run_glow = False  # Set to True to regenerate the TDT files (inside glow/SALOME only)
# The TDT files (geometry read by Dragon) are in the repository. Regenerated
# ones go to the output folder, the committed files are not overwritten.
TDT_FILES = OUTPUT if run_glow else PROJECT_ROOT / "tutorials" / "glow_tdt_data" / "AT10_pincell" / "1L_scheme"

AT10_compo_test_case = DragonCase(
        case_name="AT10_24UOX",
        call_glow=run_glow,
        draglib_name_to_alias={
            "draglibJeff3p1p1SHEM295_v5p1": "J311_295",
        },
        config_yamls={
            "MATS": str(AT10_INPUTS / "material_compositions.yaml"),
            "GEOM": str(AT10_INPUTS / "GEOM_24UOX.yaml"),
            "CALC_SCHEME": str(AT10_INPUTS / "CALC_SCHEME_1L.yaml"),
        },
        output_path=str(OUTPUT),
        tdt_path=str(TDT_FILES),
    )

# Step 1: Generate CLE2000 procedures (x2m + c2m files)
result = AT10_compo_test_case.generate_cle2000_procedures()

# =====================================================================
# Step 2: Execute the case with the Dragon runner
#
# The runner replaces the manual rdragon + .access + .save workflow.
# It handles: executable resolution, input staging (TDT files,
# draglibs), execution in a temp directory, output collection,
# and traceability (manifest + config archival).
#
# Requirements:
#   - Dragon executable: set $dragon_exec or pass explicitly
#   - Draglib files: set $DRAGLIBS directory or pass draglib_paths
#
# Use dry_run=True to stage everything without executing Dragon.
# =====================================================================

# --- Option A: dry run (no Dragon execution) -----------------------
# Useful for verifying the setup before running.
#
if not run_dragon:
    dry_result = AT10_compo_test_case.run(
        draglib_paths={
            "draglibJeff3p1p1SHEM295_v5p1": (DRAGLIBS_PATH / "draglibJeff3p1p1SHEM295_v5p1"),
        }, # if None, read from the $DRAGLIBS env var, and selected name + alias in the case config.
        results_root=str(RESULTS),
        dry_run=True,
    )
    print(f"Dry run directory: {dry_result.run_directory}")

# --- Option B: full execution --------------------------------------
# Requires $dragon_exec and draglib files to be available.
#
if run_dragon:
    print("Running Dragon... This may take a few moments.")
    print(f"Using Dragon executable: {DRAGON_EXEC}")
    run_result = AT10_compo_test_case.run(
        dragon_executable=DRAGON_EXEC,  # or None to use $dragon_exec
        draglib_paths={
            "draglibJeff3p1p1SHEM295_v5p1": (DRAGLIBS_PATH / "draglibJeff3p1p1SHEM295_v5p1"),
        },
        results_root=str(RESULTS),
        num_threads=1,
    )
    print(f"Draglibs path used: {DRAGLIBS_PATH / 'draglibJeff3p1p1SHEM295_v5p1'}")
    print("Dragon run completed.")
    print(f"Success: {run_result.success}")
    print(f"keff:    {run_result.kinf}")
    print(f"Time:    {run_result.wall_time_seconds:.1f}s")
    print(f"Results: {run_result.run_directory}")
#
# Results directory structure:
#   results/
#   └── AT10_24UOX/
#       └── RSE_IC_1L_MOC_5sp/
#           ├── 2026-03-12T14-32-07/
#           │   ├── run_manifest.yaml
#           │   ├── inputs/           (frozen config yamls)
#           │   ├── procedures/       (generated CLE2000 files)
#           │   ├── AT10_24UOX.result   (Dragon listing)
#           │   └── _CPO_AT10_24UOX     (COMPO output)
#           └── latest -> 2026-03-12T14-32-07/
