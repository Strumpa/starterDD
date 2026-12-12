# Example of a simple DRAGON 1 level flux calulation scheme with starterDD
# 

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
# Configuration paths (relative to the project root)
# =====================================================================
try:
    PROJECT_ROOT = Path(__file__).resolve().parent.parent
except NameError:
    # Running inside glow/SALOME — CWD is /home/user/data/
    PROJECT_ROOT = Path("/home/user/data/starterDD")
GE14_INPUTS = PROJECT_ROOT / "data" / "BWRProgressionProblems" / "GE14_inputs" / "ASSEMBLY"
DRAGON_EXEC = os.environ.get('dragon_exec', None)
DRAGLIBS_PATH = Path(os.environ.get('DRAGLIB_DIR', "/path/to/draglibs"))

# Dry run by default: the inputs are generated but Dragon is not executed.
# With --run, Dragon runs; it needs $dragon_exec and $DRAGLIB_DIR.
run_dragon = "--run" in sys.argv
run_glow = False  # Set to True to regenerate the TDT files (inside glow/SALOME only)
RESULTS = PROJECT_ROOT / "tutorials" / "results"
OUTPUT = RESULTS / "procedures" / "GE14_DOM_1L"
OUTPUT.mkdir(parents=True, exist_ok=True)
# The TDT files (geometry read by Dragon) are in the repository. Regenerated
# ones go to the output folder, the committed files are not overwritten.
TDT_FILES = OUTPUT if run_glow else PROJECT_ROOT / "tests" / "reference_tdt_files" / "GE14"

GE14_DOM_test_case = DragonCase(
        case_name="GE14_DOM",
        call_glow=run_glow,
        draglib_name_to_alias={
            "draglibendfb8r1SHEM295_v5p1": "endfb8r1_295",
        },
        config_yamls={
            "MATS": str(GE14_INPUTS / "material_compositions.yaml"),
            "GEOM": str(GE14_INPUTS / "GEOM_GE14_DOM.yaml"),
            "CALC_SCHEME": str(GE14_INPUTS / "CALC_SCHEME_1L.yaml"),
        },
        output_path=str(OUTPUT),
        tdt_path=str(TDT_FILES),
    )

# Step 1: Generate CLE2000 procedures (x2m + c2m files)
result = GE14_DOM_test_case.generate_cle2000_procedures()
print("Generated procedures:", result)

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
if not run_dragon:
    dry_result = GE14_DOM_test_case.run(
         draglib_paths={
             "draglibendfb8r1SHEM295_v5p1": (DRAGLIBS_PATH / "draglibendfb8r1SHEM295_v5p1"),
         },
         results_root=str(RESULTS),
         dry_run=True,
    )
    print(f"Dry run directory: {dry_result.run_directory}")
# --- Option B: full execution --------------------------------------
# Requires $dragon_exec and draglib files to be available.
if run_dragon:
     run_result = GE14_DOM_test_case.run(
         dragon_executable=DRAGON_EXEC,  # or None to use $dragon_exec
         draglib_paths={
             "draglibendfb8r1SHEM295_v5p1": (DRAGLIBS_PATH / "draglibendfb8r1SHEM295_v5p1"),
         },
         results_root=str(RESULTS),
         num_threads=1,
     )
     print(f"Success: {run_result.success}")
     print(f"keff:    {run_result.kinf}")
     print(f"Time:    {run_result.wall_time_seconds:.1f}s")
     print(f"Results: {run_result.run_directory}")

# Results directory structure:
#   results/
#   └── GE14_DOM/
#       └── RSE_IC_1L_MOC_5sp/
#           ├── 2026-03-12T14-32-07/
#           │   ├── run_manifest.yaml
#           │   ├── inputs/           (frozen config yamls)
#           │   ├── procedures/       (generated CLE2000 files)
#           │   ├── GE14_DOM.result   (Dragon listing)
#           │   └── _CPO_GE14_DOM     (COMPO output)
#           └── latest -> 2026-03-12T14-32-07/
