"""Every tutorial runs on a fresh clone: no glow, no code, no machine path."""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
TUTORIALS = sorted(p.stem for p in (REPO / "tutorials").glob("*.py"))
#: Studies that stop early with the list of undefined paths, and their exit code.
NEED_PATHS = {"AT10_4x4_code_to_code": 1, "code_to_code_study": 0}
PATH_VARS = ("DRAGLIB_DIR", "DRAGLIBS_DIR", "DRAGLIBS", "SERPENT_XS", "dragon_exec",
             "DRAGON_EXEC", "SERPENT_EXEC", "sss2", "STUDY_ROOT", "STARTERDD_TEST_DATA")


@pytest.fixture
def clone(tmp_path):
    """The scripts are copied and the data linked, so that the results of the
    working copy are not touched."""
    tut = tmp_path / "repo" / "tutorials"
    tut.mkdir(parents=True)
    for p in (REPO / "tutorials").glob("*.py"):
        shutil.copy(p, tut)
    (tut / "glow_tdt_data").symlink_to(REPO / "tutorials" / "glow_tdt_data")
    shutil.copytree(REPO / "data", tut.parent / "data",
                    ignore=shutil.ignore_patterns("*.local.yaml"))
    (tut.parent / "tests").symlink_to(REPO / "tests")
    return tut


@pytest.mark.parametrize("name", TUTORIALS)
def test_tutorial_on_a_fresh_clone(clone, tmp_path, name):
    env = {k: v for k, v in os.environ.items() if k not in PATH_VARS}
    env.update(STARTERDD_SITE="", PYTHONPATH=str(REPO), MPLBACKEND="Agg")
    r = subprocess.run([sys.executable, str(clone / f"{name}.py")], cwd=tmp_path, env=env,
                       capture_output=True, text=True, timeout=300)
    assert r.returncode == NEED_PATHS.get(name, 0), (r.stdout + r.stderr)[-3000:]
    if name in NEED_PATHS:
        assert "${DRAGLIB_DIR}" in r.stdout
    if name == "import_existing_runs":
        assert "difference -117 pcm" in r.stdout
    # nothing is written outside the results folder
    assert {p.name for p in tmp_path.iterdir()} == {"repo"}
    assert {p.name for p in clone.iterdir() if p.is_dir()} <= {"results", "glow_tdt_data"}
