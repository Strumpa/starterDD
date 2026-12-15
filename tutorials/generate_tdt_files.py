"""Generate the missing TDT files (geometries read by Dragon) of a study with glow.

glow needs SALOME, so run this script there. Elsewhere it only lists what
would be generated. The folder that contains the ``glow`` package and
``starterDD`` is called GLOW_DIR below.

In the Python console of SALOME (graphical interface), from GLOW_DIR::

    exec(open("starterDD/tutorials/generate_tdt_files.py").read())

Without the graphical interface, with a Docker image of SALOME::

    docker run --rm -v GLOW_DIR:/work -w /work --entrypoint salome IMAGE \\
        -t starterDD/tutorials/generate_tdt_files.py args:STUDY.yaml,--assembly,GE14_VAN

The script and ``args:`` are two separate words; the arguments after ``args:``
are separated by commas, without spaces. STUDY.yaml is a path inside the
container: a study of another repository must be under GLOW_DIR (for example
``glow_data/studies/...``) or mounted too. Only the TDT folders of the study need
to be writable, so GLOW_DIR can be mounted read-only (``:ro``) with each TDT
folder mounted again on top of it, writable. Do not pass ``--user`` with the
``simvia`` images: their Python packages are installed for the user of the image,
and are no longer found (``No module named 'shapely'``).

The arguments are those of ``python -m starterDD.Workflow STUDY.yaml tdt
--generate``. Useful ones: ``--assembly NAME``, ``--dry-run`` (list the files
that would be generated), ``--force`` (replace existing files) and ``--into DIR``
(generate **every** file of the study in DIR, the existing ones included, and
compare them with the current ones, which are kept). Without ``--force`` or
``--into`` only the missing files are generated.

Memory: SALOME keeps every geometry that it builds, 0.7 to 1.5 GB per GE14 file.
With the graphical interface they stay in the study, to inspect the macros and the
mesh: generate one lattice at a time (``--assembly``). Without it, the study is
cleared after each file, which frees part of the memory: 4 GB after the 9 files
of the GE14 study, 6 GB after 15. ``--keep-study`` and ``--clear-study`` override
this. Run one container at a time, and one lattice per run for large studies.

Each file comes with a record, ``<file>.yaml``, of the geometry it was made for.
``tdt`` uses it to detect files that no longer match their scheme.
"""
import sys
from pathlib import Path

try:
    REPO = Path(__file__).resolve().parent.parent
except NameError:                       # exec() in the console of SALOME
    REPO = Path.cwd() / "starterDD"

# Change these two lines when the script is run from the console of SALOME.
STUDY = (REPO / "data/BWRProgressionProblems/GE14_inputs/STUDIES"
         / "GE14_2L_PT3x3_IC3x3_6x6_HZP_HFP.yaml")
OPTIONS = []                            # e.g. ["--assembly", "GE14_VAN"]

for folder in (REPO.parent, REPO):      # glow, starterDD
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))

from starterDD.InterfaceToDD.case_generator import GLOW_AVAILABLE
from starterDD.Workflow.study import main

args = sys.argv[1:]
if not (args and args[0].endswith((".yaml", ".yml"))):      # e.g. the arguments of SALOME
    args = [str(STUDY), *OPTIONS]
if not GLOW_AVAILABLE and "--dry-run" not in args:
    print("glow is not available here: listing only.")
    args.append("--dry-run")
main([args[0], "tdt", "--generate", *args[1:]])
