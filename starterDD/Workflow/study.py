# -*- coding: utf-8 -*-
"""DRAGON5 / Serpent2 code-to-code studies (plan §3.9, phase P5).

A :class:`CodeToCodeStudy` is the product

    assemblies × scheme variants × operating conditions

- an **assembly** is a geometry + materials + TDT folder + base scheme (the
  base schemes of GE14 DOM, DOM-C and VAN differ by their meshing);
- a **variant** is a set of step changes applied to every assembly's base
  scheme (``DragonCalculationScheme.set_step``), e.g. another SSH macro
  grouping or another L1 method. It cannot add or remove a step: a scheme of
  another structure (1L instead of 2L) belongs to another study, which can
  share the Serpent2 references (``references_root``);
- a **condition** (``HZP``, ``HFP``) is a set of branch values: the coolant
  statepoints with their exact benchmark isotopics
  (``with_coolant_statepoints``), the fuel and coolant temperatures.

Each (assembly, variant, condition) is **one DRAGON case**, i.e. one
CLE-2000 procedure set and one multi-statepoint COMPO. Each statepoint gets a
label ``<condition>_<coolant label>`` (``HFP_40``) that names its Serpent2
reference, which is shared by every variant::

    <root>/<study>/
        study_manifest.yaml        rebuilt from the case records by every command
        study_config.yaml          the study definition (absolute paths)
        references/<assembly>/<library>/<sp_label>/     Serpent2 references
        <assembly>/dragon/<variant>/<condition>/
            case.yaml              case record (status, runs, statepoints)
            scheme.yaml            resolved scheme
            procedures/            generated CLE-2000 files
            <timestamp>/  latest   DragonRunner run folders
        post/                      study.h5, summary.csv, summary.json

Each case writes **only its own** ``case.yaml``; ``study_manifest.yaml`` is an
aggregate rewritten atomically, so several cluster jobs can run different
cases of one study at the same time. A completed case is skipped unless
``force=True`` or its inputs changed (``fingerprint``: resolved scheme hash,
geometry and material file hashes, library, case name; and the TDT files,
whose hashes are recorded apart).

Serpent2 references come from three routes:

- :meth:`CodeToCodeStudy.write_serpent_references` writes the inputs and
  :meth:`CodeToCodeStudy.run_serpent` runs them (``sss2 -omp N``);
- :meth:`CodeToCodeStudy.import_serpent_references` registers existing runs;
- :meth:`CodeToCodeStudy.resolve_serpent_references` does both, statepoint by
  statepoint: it imports the runs that exist, reports the missing ones and
  writes their inputs.

Existing DRAGON COMPOs are registered with
:meth:`CodeToCodeStudy.import_dragon_run` (no re-run;
``<case>/imported_<time>/``, ``origin: imported``).

Post-processing (:meth:`CodeToCodeStudy.post_process`) writes ``post/study.h5``;
figures are made from that file alone (:mod:`.study_figures`).

Command line (one case per cluster job)::

    python -m starterDD.Workflow STUDY.yaml status
    python -m starterDD.Workflow STUDY.yaml vars       # ${NAME} values and their source
    python -m starterDD.Workflow STUDY.yaml tdt        # TDT files: present, missing, wrong geometry
    python -m starterDD.Workflow STUDY.yaml tdt --generate --dry-run   # in SALOME, without --dry-run
    python -m starterDD.Workflow STUDY.yaml run --assembly GE14_DOM --condition HFP --threads 10
    python -m starterDD.Workflow STUDY.yaml import-dragon --from RUNS.yaml    # or: existing COMPOs
    python -m starterDD.Workflow STUDY.yaml serpent           # write Serpent2 inputs
    python -m starterDD.Workflow STUDY.yaml run-serpent --assembly GE14_DOM --statepoint HFP_40 --threads 10
    python -m starterDD.Workflow STUDY.yaml import-serpent --from RUNS.yaml   # or: existing Serpent2 runs
    python -m starterDD.Workflow STUDY.yaml post
    python -m starterDD.Workflow STUDY.yaml figures
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import itertools
import json
import os
import re
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple, Union

import yaml

from ..DDModel.DragonCalculationScheme import DragonCalculationScheme

PathLike = Union[str, Path]

MANIFEST_FILE = "study_manifest.yaml"
CONFIG_FILE = "study_config.yaml"
CASE_FILE = "case.yaml"
SCHEME_FILE = "scheme.yaml"
PROCEDURES_DIR = "procedures"

#: Draglib file → CLE-2000 alias, per library (the GE14 runs' names).
DEFAULT_DRAGLIBS = {
    "endfb8r1": {"draglibendfb8r1SHEM295_v5p1": "endfb8r1295"},
    "jeff311": {"draglibJeff3p1p1SHEM295_v5p1": "J311_295"},
}

#: Label prefix of a multi-valued branch without labels (``TF900``).
_BRANCH_SHORT = {"fuel_temperature": "TF", "coolant_temperature": "TC",
                 "coolant_density": "D", "burnup": "BU"}
_BRANCH_NAMES = {"fuel_temperature": "Fuel temperature variation",
                 "coolant_temperature": "Coolant temperature variation"}
_LABEL_RE = re.compile(r"^[A-Za-z0-9_.+-]+$")
_VAR_RE = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}")


def _check_label(kind: str, label: str) -> str:
    label = str(label)
    if not _LABEL_RE.match(label):
        raise ValueError(f"{kind} '{label}' is used in folder names: use letters, digits "
                         "and _ - . + only.")
    return label


def _now() -> str:
    return _dt.datetime.now().isoformat(timespec="seconds")


def _sha256(path: PathLike) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _atomic_write_yaml(path: Path, data: Any) -> None:
    """Write YAML through a temporary file and ``os.replace``, so readers
    never see a half-written file (concurrent cluster jobs)."""
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(yaml.safe_dump(data, sort_keys=False, default_flow_style=None, width=100))
    os.replace(tmp, path)


def _rel(path: Optional[PathLike], base: Path) -> Optional[str]:
    if path is None:
        return None
    try:
        return os.path.relpath(path, base)
    except ValueError:          # other drive (Windows)
        return str(path)


def _plain(obj):
    """YAML-safe copy (numpy scalars, tuples, paths)."""
    if isinstance(obj, Mapping):
        return {str(k): _plain(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_plain(v) for v in obj]
    if isinstance(obj, Path):
        return str(obj)
    if hasattr(obj, "item") and not isinstance(obj, (str, bytes)):
        return obj.item()
    return obj


# ─────────────────────────────────────────────────────────────────────────────
# Study building blocks
# ─────────────────────────────────────────────────────────────────────────────


@dataclass
class StudyAssembly:
    """One lattice of the study.

    Args:
        name: Label (folder names, Serpent reference ``assembly``), e.g.
            ``"GE14_DOM"``.
        geometry: GEOM YAML (``DragonCase`` ``GEOM``).
        materials: MATS YAML. The coolant isotopics of each statepoint come
            from the condition, the rest from this file.
        tdt_path: Folder holding the TDT files of this lattice.
        scheme: Base scheme (YAML path or object). ``None``: the study's.
        case_name: DRAGON case name (x2m, ``_CPO_<case_name>``, TDT prefix).
            Default: *name*.
        tdt_base_name: TDT file prefix if it differs from *case_name*.
        steps: ``{step: {yaml_key: value}}`` changes applied to the base
            scheme of this lattice only (``set_step``).
    """

    name: str
    geometry: PathLike
    materials: PathLike
    tdt_path: PathLike
    scheme: Optional[Union[PathLike, DragonCalculationScheme]] = None
    case_name: Optional[str] = None
    tdt_base_name: Optional[str] = None
    steps: Dict[str, Dict[str, Any]] = field(default_factory=dict)

    def __post_init__(self):
        self.name = _check_label("Assembly", self.name)
        self.geometry = Path(self.geometry)
        self.materials = Path(self.materials)
        self.tdt_path = Path(self.tdt_path)
        if self.scheme is not None and not isinstance(self.scheme, DragonCalculationScheme):
            self.scheme = Path(self.scheme)
        self.case_name = self.case_name or self.name
        self.steps = {k: dict(v) for k, v in (self.steps or {}).items()}

    def to_dict(self) -> dict:
        d = {"geometry": str(self.geometry), "materials": str(self.materials),
             "tdt_path": str(self.tdt_path), "case_name": self.case_name}
        if isinstance(self.scheme, Path):
            d["scheme"] = str(self.scheme)
        elif self.scheme is not None:
            d["scheme"] = f"<object: {self.scheme.name}>"
        if self.tdt_base_name:
            d["tdt_base_name"] = self.tdt_base_name
        if self.steps:
            d["steps"] = _plain(self.steps)
        return d


@dataclass
class StudyVariant:
    """Changes of the scheme steps shared by every assembly.

    The changes are merged into each assembly's base scheme
    (``DragonCalculationScheme.set_step``): nested blocks such as
    ``sectorization`` key by key, so a lattice keeps the sub-blocks the
    variant does not give. A block for rods that a lattice does not have
    (``vanished_rods``) is ignored there. A variant cannot add or remove a
    step: a scheme of another structure (1L instead of 2L) is the base scheme
    of another study. Such studies can share their Serpent2 references
    (``references_root``).

    Args:
        name: Folder label, e.g. ``"2L_PT3x3_IC3x3_6x6"``.
        steps: ``{step: {yaml_key: value}}`` (``set_step``); empty = the
            base schemes as they are.
        description: Free text.
    """

    name: str
    steps: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    description: str = ""

    def __post_init__(self):
        self.name = _check_label("Variant", self.name)
        self.steps = {k: dict(v) for k, v in (self.steps or {}).items()}

    def to_dict(self) -> dict:
        d: Dict[str, Any] = {"description": self.description}
        if self.steps:
            d["steps"] = _plain(self.steps)
        return d


@dataclass
class StudyCondition:
    """Operating condition: the branch values of one DRAGON case.

    Args:
        name: Label, e.g. ``"HFP"``; it prefixes the statepoint labels.
        coolant: ``{label: source}``, a material YAML (its ``COOLANT``
            entry) or a composition dict, one per coolant statepoint
            (``with_coolant_statepoints``). ``None``: keep the scheme's
            coolant density branch.
        fuel_temperature: Fuel temperatures (K). ``None``: keep the scheme's.
        coolant_temperature: Coolant (and moderator) temperatures (K).
        densities: ``{label: rho}`` PARA values, default: from the isotopics.
        description: Free text.
    """

    name: str
    coolant: Optional[Mapping[str, Union[PathLike, Mapping[str, float]]]] = None
    fuel_temperature: Optional[Sequence[float]] = None
    coolant_temperature: Optional[Sequence[float]] = None
    densities: Optional[Mapping[str, float]] = None
    description: str = ""

    def __post_init__(self):
        self.name = _check_label("Condition", self.name)
        if self.coolant is not None:
            self.coolant = {_check_label("Coolant statepoint", k):
                            (v if isinstance(v, Mapping) else str(v))
                            for k, v in self.coolant.items()}
        for attr in ("fuel_temperature", "coolant_temperature"):
            v = getattr(self, attr)
            if v is not None:
                setattr(self, attr, [float(x) for x in (v if isinstance(v, (list, tuple)) else [v])])

    def apply(self, scheme: DragonCalculationScheme) -> DragonCalculationScheme:
        """Copy of *scheme* with this condition's branch values."""
        s = scheme
        if self.coolant is not None:
            s = s.with_coolant_statepoints(dict(self.coolant), densities=self.densities)
        for btype in ("fuel_temperature", "coolant_temperature"):
            vals = getattr(self, btype)
            if vals is not None:
                s = s.with_branch_values(btype, vals, name=_BRANCH_NAMES[btype])
        return s if s is not scheme else scheme.copy()

    def to_dict(self) -> dict:
        d: Dict[str, Any] = {"description": self.description}
        if self.coolant is not None:
            d["coolant"] = _plain(self.coolant)
        for attr in ("fuel_temperature", "coolant_temperature", "densities"):
            if getattr(self, attr) is not None:
                d[attr] = _plain(getattr(self, attr))
        return d


@dataclass
class StudyStatepoint:
    """One statepoint of a case."""

    label: str
    values: Dict[str, float]           # {branch_type: value}
    params: Dict[str, float]           # {COMPO PARA name: value}

    def to_dict(self) -> dict:
        return {"label": self.label, "values": _plain(self.values),
                "compo_parameters": _plain(self.params)}


def case_statepoints(scheme: DragonCalculationScheme, prefix: str) -> List[StudyStatepoint]:
    """Statepoints of the branch grid of *scheme* (loop order), labelled
    ``<prefix>_<branch labels>``. A labelled branch contributes its label; an
    unlabelled one contributes ``TF900``-like parts only if it has several
    values."""
    branches = scheme.get_ordered_branches()
    out = []
    for idx in itertools.product(*[range(len(b.values)) for b in branches]):
        values, params, parts = {}, {}, [prefix]
        for b, i in zip(branches, idx):
            v = b.values[i]
            values[b.type] = v
            params[b.para_name] = v
            if b.labels:
                parts.append(b.labels[i])
            elif len(b.values) > 1:
                parts.append(f"{_BRANCH_SHORT.get(b.type, b.type)}{v:g}")
        out.append(StudyStatepoint(_check_label("Statepoint", "_".join(parts)), values, params))
    if len({sp.label for sp in out}) != len(out):
        raise ValueError(f"Statepoint labels are not unique: {[sp.label for sp in out]}")
    return out


@dataclass
class StudyCase:
    """One DRAGON case: (assembly, variant, condition) and its resolved scheme."""

    study: "CodeToCodeStudy" = field(repr=False)
    assembly: StudyAssembly
    variant: StudyVariant
    condition: StudyCondition
    scheme: DragonCalculationScheme = field(repr=False)

    @property
    def key(self) -> str:
        return f"{self.assembly.name}/{self.variant.name}/{self.condition.name}"

    @property
    def case_name(self) -> str:
        return self.assembly.case_name

    @property
    def directory(self) -> Path:
        return (self.study.directory / self.assembly.name / "dragon"
                / self.variant.name / self.condition.name)

    @property
    def statepoints(self) -> List[StudyStatepoint]:
        return case_statepoints(self.scheme, self.condition.name)

    @property
    def fingerprint(self) -> str:
        """Hash of everything that changes the DRAGON results of this case."""
        d = {"scheme": self.scheme.content_hash(16),
             "geometry": self.study._file_hash(self.assembly.geometry),
             "materials": self.study._file_hash(self.assembly.materials),
             "case_name": self.case_name, "tdt_base_name": self.assembly.tdt_base_name,
             "draglib": self.study.draglib,
             "structural_temperature": self.study.structural_temperature}
        blob = json.dumps(d, sort_keys=True).encode()
        return hashlib.sha256(blob).hexdigest()[:16]

    # ── record ─────────────────────────────────────────────────────────────
    @property
    def record_path(self) -> Path:
        return self.directory / CASE_FILE

    @property
    def record(self) -> dict:
        p = self.record_path
        return (yaml.safe_load(p.read_text()) or {}) if p.exists() else {}

    def write_record(self, rec: dict) -> None:
        self.directory.mkdir(parents=True, exist_ok=True)
        rec["updated"] = _now()
        _atomic_write_yaml(self.record_path, _plain(rec))

    @property
    def status(self) -> str:
        """``planned``, ``generated``, ``dry_run``, ``completed`` or
        ``failed``; ``stale`` when the inputs changed since then."""
        rec = self.record
        if not rec:
            return "planned"
        if rec.get("fingerprint") != self.fingerprint or self.tdt_changes(rec):
            return "stale"
        return rec.get("status", "planned")

    # ── TDT files ──────────────────────────────────────────────────────────
    @property
    def tdt_files(self) -> Dict[str, Path]:
        """``{step: TDT file it reads}`` (the files may not exist)."""
        from ..InterfaceToDD.tdt_files import tdt_step_filename
        base = self.assembly.tdt_base_name or self.case_name
        return {s.name: self.assembly.tdt_path / tdt_step_filename(base, s)
                for s in self.scheme.get_trackable_steps()}

    @property
    def tdt_signatures(self) -> Dict[str, dict]:
        """``{step: signature}``: the geometry that each TDT file must contain."""
        from ..InterfaceToDD.tdt_files import tdt_signature
        return {s.name: tdt_signature(self.assembly.geometry, self.assembly.materials, s)
                for s in self.scheme.get_trackable_steps()}

    def tdt_hashes(self) -> Dict[str, str]:
        """``{step: hash}`` of the TDT files that exist."""
        return {step: self.study._file_hash(f) for step, f in self.tdt_files.items()
                if f.exists()}

    def tdt_changes(self, rec: Optional[dict] = None) -> List[str]:
        """Steps whose TDT file differs from the one recorded in
        ``case.yaml``. Records without hashes (cases generated before
        2026-12-12, imported runs) and absent files are not compared."""
        old = (self.record if rec is None else rec).get("tdt_sha256")
        if not old:
            return []
        new = self.tdt_hashes()
        return [step for step, h in old.items() if step in new and new[step] != h]

    @property
    def run_directory(self) -> Optional[Path]:
        """Folder of the last completed DRAGON run (``None`` if none)."""
        cur = self.record.get("current_run")
        return None if cur is None else self.directory / cur

    @property
    def compo_path(self) -> Optional[Path]:
        run = self.run_directory
        if run is None:
            return None
        p = run / f"_CPO_{self.case_name}"
        if p.exists():
            return p
        hits = sorted(q for q in run.glob("_CPO_*") if q.suffix != ".h5")
        return hits[0] if len(hits) == 1 else None

    def reference_folder(self, sp: StudyStatepoint) -> Path:
        from ..PostTreatment.references import SerpentReference
        return SerpentReference.folder(self.study.references_root, self.assembly.name,
                                       self.study.library, sp.label)


# ─────────────────────────────────────────────────────────────────────────────
# Config helpers
# ─────────────────────────────────────────────────────────────────────────────


def _expand(obj, variables: Mapping[str, str], where: str = ""):
    """Substitute ``${NAME}`` in every string of *obj* (recursively)."""
    if isinstance(obj, str):
        def sub(m):
            name = m.group(1)
            if name not in variables:
                raise KeyError(f"Undefined variable ${{{name}}}{' in ' + where if where else ''}; "
                               "define it under 'variables:', in the environment, or pass "
                               "variables={...}.")
            return str(variables[name])
        for _ in range(10):           # variables may reference variables
            new = _VAR_RE.sub(sub, obj)
            if new == obj:
                return new
            obj = new
        raise ValueError(f"Variable expansion does not terminate: {obj}")
    if isinstance(obj, Mapping):
        return {k: _expand(v, variables, where or str(k)) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_expand(v, variables, where) for v in obj]
    return obj


# ── machine-specific variables: site file and local overlay ──────────────────
#
# Committed study files must not hold machine paths (cluster accounts, local
# home folders). Those live in files that are never committed:
#   - the site file, one per machine, shared by every study:
#     $STARTERDD_SITE, else ~/.config/starterDD/site.yaml;
#   - <study>.local.yaml next to a study file (git-ignored), for that study.
# Both hold a single ``variables:`` mapping. See docs/site.example.yaml.

#: Environment variable naming the site file (empty string: no site file).
SITE_ENV = "STARTERDD_SITE"
#: Default site file.
DEFAULT_SITE_FILE = Path("~/.config/starterDD/site.yaml")
#: Suffix of the per-study local overlay (``STUDY.yaml`` -> ``STUDY.local.yaml``).
LOCAL_SUFFIX = ".local.yaml"
#: Variable that sets ``dragon: executable`` when the study file leaves it null.
DRAGON_EXEC_VAR = "DRAGON_EXEC"
#: Variable that sets ``serpent: executable`` when the study file leaves it null.
SERPENT_EXEC_VAR = "SERPENT_EXEC"

#: Variable sources, lowest precedence first.
VARIABLE_SOURCES = ("study", "site", "local", "environment", "explicit")


def site_file_path(site: Union[PathLike, bool, None] = None) -> Optional[Path]:
    """The site file in use, or ``None``.

    *site*: a path (must exist), ``False`` (no site file), or ``None``:
    ``$STARTERDD_SITE`` (empty = none; must exist otherwise), else
    ``~/.config/starterDD/site.yaml`` if it exists.
    """
    if site is False:
        return None
    origin = "site="
    if site is None or site is True:
        env = os.environ.get(SITE_ENV)
        if env is None:
            default = DEFAULT_SITE_FILE.expanduser()
            return default if default.is_file() else None
        if not env.strip():
            return None
        site, origin = env, "$" + SITE_ENV
    p = Path(site).expanduser()
    if not p.is_file():
        raise FileNotFoundError(f"Site file {p} (from {origin}) not found.")
    return p


def local_overlay_path(study_path: PathLike) -> Path:
    """``STUDY.local.yaml`` next to ``STUDY.yaml``."""
    p = Path(study_path)
    return p.with_name(p.stem + LOCAL_SUFFIX)


def _read_variables_file(path: Path, kind: str) -> Dict[str, str]:
    """The ``variables:`` mapping of a site / local file (``~`` expanded)."""
    raw = yaml.safe_load(path.read_text()) or {}
    if not isinstance(raw, Mapping) or set(raw) - {"variables"}:
        raise KeyError(f"{kind} file {path}: only a 'variables:' mapping is allowed.")
    out = {}
    for k, v in (raw.get("variables") or {}).items():
        if not _VAR_RE.fullmatch("${" + str(k) + "}"):
            raise KeyError(f"{kind} file {path}: invalid variable name '{k}'.")
        v = str(v)
        out[str(k)] = os.path.expanduser(v) if v.startswith("~") else v
    return out


def _referenced(obj) -> set:
    """Names of the ``${NAME}`` in the strings of *obj*."""
    if isinstance(obj, str):
        return set(_VAR_RE.findall(obj))
    if isinstance(obj, Mapping):
        return set().union(*(_referenced(v) for v in obj.values())) if obj else set()
    if isinstance(obj, list):
        return set().union(*(_referenced(v) for v in obj)) if obj else set()
    return set()


def _parse_requires(raw) -> Dict[str, str]:
    if raw is None:
        return {}
    if isinstance(raw, Mapping):
        return {str(k): "" if v is None else str(v) for k, v in raw.items()}
    if isinstance(raw, list):
        return {str(k): "" for k in raw}
    raise TypeError("'requires:' is a list of variable names or a {name: description} mapping.")


def resolve_study_variables(path: PathLike, variables: Optional[Mapping[str, str]] = None,
                            site: Union[PathLike, bool, None] = None,
                            raw: Optional[Mapping] = None) -> Dict[str, Dict[str, Any]]:
    """Every variable a study file uses, with its value and source.

    Precedence, highest first: *variables* (``--set``), the environment,
    ``<study>.local.yaml``, the site file, the study's ``variables:`` block.
    Returns ``{name: {value, source, required, description}}`` for the
    variables referenced by the file (transitively) or listed under
    ``requires:``; a missing one has ``value=None, source="missing"``.
    """
    path = Path(path).resolve()
    if raw is None:
        raw = yaml.safe_load(path.read_text()) or {}
    layers: Dict[str, Tuple[Dict[str, str], str]] = {}
    layers["study"] = ({k: str(v) for k, v in (raw.get("variables") or {}).items()}, str(path))
    sp = site_file_path(site)
    layers["site"] = (_read_variables_file(sp, "Site") if sp else {}, str(sp) if sp else "")
    lp = local_overlay_path(path)
    layers["local"] = (_read_variables_file(lp, "Local") if lp.is_file() else {},
                       str(lp) if lp.is_file() else "")
    layers["environment"] = ({k: v for k, v in os.environ.items()
                              if _VAR_RE.fullmatch("${" + k + "}")}, "")
    layers["explicit"] = ({k: str(v) for k, v in (variables or {}).items()}, "")

    merged: Dict[str, Tuple[str, str]] = {}
    for src in VARIABLE_SOURCES:
        values, where = layers[src]
        for k, v in values.items():
            merged[k] = (v, src if not where else f"{src} ({where})")

    requires = _parse_requires(raw.get("requires"))
    body = {k: v for k, v in raw.items() if k not in ("variables", "requires")}
    names = _referenced(body) | set(requires)
    if DRAGON_EXEC_VAR in merged and not (raw.get("dragon") or {}).get("executable"):
        names.add(DRAGON_EXEC_VAR)                 # used as dragon: executable
    if SERPENT_EXEC_VAR in merged and not (raw.get("serpent") or {}).get("executable"):
        names.add(SERPENT_EXEC_VAR)                # used as serpent: executable
    todo, seen = list(names), set()
    while todo:                                    # variables may reference variables
        n = todo.pop()
        if n in seen:
            continue
        seen.add(n)
        if n in merged:
            todo.extend(_VAR_RE.findall(merged[n][0]))
    out = {}
    for n in sorted(seen):
        value, src = merged.get(n, (None, "missing"))
        out[n] = {"value": value, "source": src, "required": n in requires,
                  "description": requires.get(n, "")}
    return out


class StudyVariableError(KeyError):
    """Undefined ``${NAME}`` in a study file (readable multi-line message)."""

    def __str__(self) -> str:
        return str(self.args[0]) if self.args else ""


def _missing_variables_error(path: Path, table: Mapping[str, Mapping[str, Any]],
                             site: Union[PathLike, bool, None]) -> Optional[KeyError]:
    missing = [n for n, r in table.items() if r["source"] == "missing"]
    if not missing:
        return None
    lines = [f"{path.name}: undefined variable(s):"]
    for n in missing:
        d = table[n]["description"]
        lines.append(f"  ${{{n}}}" + (f"  - {d}" if d else ""))
    try:
        sp = site_file_path(site) or DEFAULT_SITE_FILE.expanduser()
    except FileNotFoundError:
        sp = DEFAULT_SITE_FILE.expanduser()
    lines.append("Define them (highest precedence first) with --set NAME=VALUE / variables={...}, "
                 f"in the environment, in {local_overlay_path(path).name} next to the study "
                 f"file, or in the site file {sp} ('variables:' mapping; template: "
                 "docs/site.example.yaml). Committed study files must not hold machine paths.")
    return StudyVariableError("\n".join(lines))


#: Spec keys renamed on 2026-11-15 -> their new name.
_RENAMED_SPEC_KEYS = {"keff_isotopes": "fuel_isotopes_inventory",
                      "pins_fine": "serpent_fine_pins"}
_SPEC_KEYS = ("preset", "isotopes", "fine_mesh", "fuel_isotopes_inventory",
              "serpent_fine_pins", "global_totals")


def spec_from_config(cfg):
    """``ComparisonSpec`` from a config value: ``None`` (keep the scheme
    outputs), a spec, or ``{preset, isotopes, fine_mesh,
    fuel_isotopes_inventory, serpent_fine_pins, global_totals}``
    (:meth:`ComparisonSpec.preset`)."""
    from ..PostTreatment.spec import ComparisonSpec
    if cfg is None or cfg == "from_scheme":
        return None
    if isinstance(cfg, ComparisonSpec):
        return cfg
    cfg = dict(cfg)
    old = [k for k in cfg if k in _RENAMED_SPEC_KEYS]
    if old:
        raise KeyError("Renamed spec key(s): " + ", ".join(
            f"'{k}' -> '{_RENAMED_SPEC_KEYS[k]}'" for k in old) + ".")
    unknown = set(cfg) - set(_SPEC_KEYS)
    if unknown:
        raise KeyError(f"Unknown spec key(s) {sorted(unknown)}; known {list(_SPEC_KEYS)}.")
    preset = cfg.pop("preset", "integrated")
    if "isotopes" not in cfg:
        raise KeyError("A spec needs 'isotopes'.")
    isotopes = cfg.pop("isotopes")
    return ComparisonSpec.preset(preset, isotopes, **cfg)


# ─────────────────────────────────────────────────────────────────────────────
# Study
# ─────────────────────────────────────────────────────────────────────────────


class CodeToCodeStudy:
    """DRAGON5 cases over assemblies × variants × conditions, their Serpent2
    references, the manifest and the post-processing.

    Args:
        name: Study label (folder name).
        root: Parent folder of the study folder.
        assemblies: ``{name: StudyAssembly or dict of its arguments}``.
        conditions: ``{name: StudyCondition or dict}``.
        variants: ``{name: StudyVariant or dict}``; default one variant
            ``"base"`` without changes.
        scheme: Default base scheme for assemblies without their own.
        spec: ``ComparisonSpec`` (or its config dict) that sets the DRAGON
            outputs of every case (``spec.apply_to``). ``None``: keep the
            schemes' ``CALCULATION_OUTPUTS``.
        reference_spec: Spec of the Serpent2 detectors. Default: the union of
            the case specs. Give a finer one (e.g. 295g) to make references
            reusable by 1L variants.
        library: Nuclear-data evaluation (Serpent suffixes, Q-values,
            reference folders).
        draglib: ``{draglib file: CLE-2000 alias}``; default
            :data:`DEFAULT_DRAGLIBS` of *library*.
        draglib_paths: ``{draglib file: path}``; default ``$DRAGLIB_DIR``...
            (``DragonRunner``).
        dragon_executable: Default ``$dragon_exec`` / ``$DRAGON_EXEC``.
        num_threads: OpenMP threads of each DRAGON run.
        references_root: Serpent reference registry, default
            ``<study>/references``. Several studies may share one if they
            have the same assemblies, statepoints, library and
            *reference_spec*: each reference is then written and run once,
            and the other studies find it (``exists, kept``).
        serpent_settings: ``S2_Settings`` attributes of generated references
            (``acelib``, ``neutrons_per_cycle``, ``active_cycles``...).
        serpent_executable: Serpent2 executable of :meth:`run_serpent`;
            default ``$SERPENT_EXEC``, ``$sss2``, ``sss2`` on the PATH.
        serpent_num_threads: OpenMP threads of each Serpent2 run (``-omp``);
            default *num_threads*.
        reaction_mts: ``{isotope: [MT, ...]}``, the partial reactions the ACE
            data of the library has, for isotopes missing from
            ``physics_data.SERPENT_DETECTOR_MTS`` (YAML ``serpent:
            reaction_mts:``).
        structural_temperature: Clad, box and other structures (K).
        post_processing: Defaults of :meth:`post_process`.
        source: YAML file the study was read from (recorded only).
    """

    def __init__(self, name: str, root: PathLike,
                 assemblies: Mapping[str, Union[StudyAssembly, Mapping]],
                 conditions: Mapping[str, Union[StudyCondition, Mapping]],
                 variants: Optional[Mapping[str, Union[StudyVariant, Mapping]]] = None,
                 scheme: Optional[Union[PathLike, DragonCalculationScheme]] = None,
                 spec=None, reference_spec=None, library: str = "endfb8r1",
                 draglib: Optional[Mapping[str, str]] = None,
                 draglib_paths: Optional[Mapping[str, PathLike]] = None,
                 dragon_executable: Optional[PathLike] = None, num_threads: int = 1,
                 references_root: Optional[PathLike] = None,
                 serpent_settings: Optional[Mapping[str, Any]] = None,
                 reaction_mts: Optional[Mapping[str, Sequence[int]]] = None,
                 serpent_executable: Optional[PathLike] = None,
                 serpent_num_threads: Optional[int] = None,
                 structural_temperature: float = 600.0,
                 post_processing: Optional[Mapping[str, Any]] = None,
                 source: Optional[PathLike] = None):
        self.name = _check_label("Study", name)
        self.root = Path(root).expanduser().resolve()
        self.assemblies = self._build(assemblies, StudyAssembly)
        self.conditions = self._build(conditions, StudyCondition)
        self.variants = self._build(variants or {"base": {}}, StudyVariant)
        if not self.assemblies or not self.conditions:
            raise ValueError("A study needs at least one assembly and one condition.")
        self.scheme = (Path(scheme) if scheme is not None
                       and not isinstance(scheme, DragonCalculationScheme) else scheme)
        self.spec_config = spec if isinstance(spec, Mapping) else None
        self.reference_spec_config = reference_spec if isinstance(reference_spec, Mapping) else None
        self.spec = spec_from_config(spec)
        self._reference_spec = spec_from_config(reference_spec)
        self.library = library
        if draglib is None:
            if library not in DEFAULT_DRAGLIBS:
                raise KeyError(f"No default draglib for library '{library}'; pass draglib=.")
            draglib = DEFAULT_DRAGLIBS[library]
        self.draglib = dict(draglib)
        self.draglib_paths = {k: str(v) for k, v in (draglib_paths or {}).items()}
        self.dragon_executable = None if dragon_executable is None else str(dragon_executable)
        self.num_threads = int(num_threads)
        self.references_root = (Path(references_root).expanduser().resolve()
                                if references_root else self.directory / "references")
        self.serpent_settings = dict(serpent_settings or {})
        self.reaction_mts = {str(k): [int(m) for m in v] for k, v in (reaction_mts or {}).items()}
        self.serpent_executable = None if serpent_executable is None else str(serpent_executable)
        self.serpent_num_threads = int(serpent_num_threads or self.num_threads)
        self.structural_temperature = float(structural_temperature)
        self.post_processing = dict(post_processing or {})
        self.source = None if source is None else Path(source).resolve()
        #: ``{assembly: {label: .serp}}`` of the study file's ``serpent: import:``.
        self.serpent_imports: Dict[str, Dict[str, Path]] = {}
        #: ``{"<assembly>/<variant>/<condition>": COMPO or run folder}`` of the
        #: study file's ``dragon: import:`` (:meth:`import_dragon_runs`).
        self.dragon_imports: Dict[str, Path] = {}
        #: ``{name: {value, source}}`` of the ``${NAME}`` of the study file
        #: (:meth:`from_yaml`), recorded in ``study_config.yaml``.
        self.variables: Dict[str, Dict[str, Any]] = {}
        self._schemes: Dict[str, DragonCalculationScheme] = {}
        self._cases: Dict[str, StudyCase] = {}
        self._hashes: Dict[str, str] = {}
        self._lattices: Dict[str, Any] = {}

    @staticmethod
    def _build(items, cls):
        out = {}
        for k, v in (items or {}).items():
            obj = v if isinstance(v, cls) else cls(name=k, **dict(v or {}))
            if obj.name != k:
                raise ValueError(f"{cls.__name__} key '{k}' differs from its name '{obj.name}'.")
            out[k] = obj
        return out

    # ── construction from YAML ─────────────────────────────────────────────
    @classmethod
    def from_yaml(cls, path: PathLike, variables: Optional[Mapping[str, str]] = None,
                  site: Union[PathLike, bool, None] = None, codes: bool = True,
                  **overrides) -> "CodeToCodeStudy":
        """Read a study file (see ``data/BWRProgressionProblems/GE14_inputs/
        STUDIES`` for an example).

        ``${NAME}`` is replaced by, in order of precedence: *variables*, the
        environment, ``<study>.local.yaml`` next to the file, the site file
        (*site*, else ``$STARTERDD_SITE``, else ``~/.config/starterDD/site.yaml``;
        ``site=False`` for none), then the file's ``variables:`` block. Machine
        paths belong in the local / site files, never in committed study files.
        ``requires: {NAME: description}`` lists the variables the file needs;
        every missing one is reported at once. ``$DRAGON_EXEC`` from these
        sources sets ``dragon: executable`` when the file leaves it null.
        Relative paths are relative to the YAML file. *overrides* replace
        constructor arguments (e.g. ``root=``, ``num_threads=``).
        ``codes=False`` leaves out the ``dragon:`` and ``serpent:`` sections
        and the variables only they need, to inspect the cases on a machine
        without the codes; such a study cannot run anything.
        """
        path = Path(path).resolve()
        raw = yaml.safe_load(path.read_text()) or {}
        if not codes:
            raw = {k: v for k, v in raw.items() if k not in ("dragon", "serpent", "requires")}
        table = resolve_study_variables(path, variables, site=site, raw=raw)
        err = _missing_variables_error(path, table, site)
        if err is not None:
            raise err
        raw.pop("variables", None)
        raw.pop("requires", None)
        allvars = {n: r["value"] for n, r in table.items()}
        cfg = _expand(raw, allvars)
        base = path.parent

        def p(value):
            if value is None:
                return None
            q = Path(str(value)).expanduser()
            return q if q.is_absolute() else (base / q).resolve()

        known = {"study", "dragon", "serpent", "spec", "reference_spec", "scheme",
                 "assemblies", "variants", "conditions", "post_processing"}
        unknown = set(cfg) - known
        if unknown:
            raise KeyError(f"{path.name}: unknown section(s) {sorted(unknown)}; known {sorted(known)}.")
        st = dict(cfg.get("study") or {})
        dr = dict(cfg.get("dragon") or {})
        se = dict(cfg.get("serpent") or {})

        assemblies = {}
        for name, a in (cfg.get("assemblies") or {}).items():
            a = dict(a)
            for k in ("geometry", "materials", "tdt_path", "scheme"):
                if k in a:
                    a[k] = p(a[k])
            assemblies[name] = a
        conditions = {}
        for name, c in (cfg.get("conditions") or {}).items():
            c = dict(c)
            if c.get("coolant") is not None:
                c["coolant"] = {str(k): (v if isinstance(v, Mapping) else p(v))
                                for k, v in c["coolant"].items()}
            conditions[name] = c

        draglib_paths = dict(dr.get("draglib_paths") or {})
        if dr.get("draglib_dir"):
            for lib in (dr.get("draglib") or DEFAULT_DRAGLIBS.get(st.get("library", "endfb8r1"), {})):
                draglib_paths.setdefault(lib, p(dr["draglib_dir"]) / lib)

        kwargs = dict(
            name=st.get("name", path.stem), root=p(st.get("root", ".")),
            assemblies=assemblies, conditions=conditions, variants=cfg.get("variants"),
            scheme=p(cfg.get("scheme")), spec=cfg.get("spec"),
            reference_spec=cfg.get("reference_spec"),
            library=st.get("library", "endfb8r1"), draglib=dr.get("draglib"),
            draglib_paths={k: p(v) for k, v in draglib_paths.items()},
            dragon_executable=p(dr.get("executable") or allvars.get(DRAGON_EXEC_VAR)),
            num_threads=dr.get("num_threads", 1),
            references_root=p(se.get("references_root")),
            serpent_settings=se.get("settings"), reaction_mts=se.get("reaction_mts"),
            serpent_executable=p(se.get("executable") or allvars.get(SERPENT_EXEC_VAR)),
            serpent_num_threads=se.get("num_threads"),
            structural_temperature=dr.get("structural_temperature", 600.0),
            post_processing=cfg.get("post_processing"), source=path)
        kwargs.update(overrides)
        study = cls(**kwargs)
        study.serpent_imports = {a: {str(lab): p(f) for lab, f in sps.items()}
                                 for a, sps in (se.get("import") or {}).items()}
        study.dragon_imports = {str(k): p(v) for k, v in (dr.get("import") or {}).items()}
        study.variables = {n: {"value": r["value"], "source": r["source"]}
                           for n, r in table.items()}
        return study

    def load_imports(self, path: PathLike, variables: Optional[Mapping[str, str]] = None,
                     site: Union[PathLike, bool, None] = None) -> None:
        """Read the list of existing runs to import from its own file, so that
        the study file does not depend on them (template:
        ``docs/imports.example.yaml``)::

            serpent:
              GE14_DOM: {HFP_00: path/to/run.serp}
            dragon:
              GE14_DOM/<variant>/HFP: path/to/run_folder

        ``${NAME}`` is resolved as in :meth:`from_yaml`; relative paths are
        relative to the file. The lists replace those of the study file; a
        section that is absent leaves the study's list unchanged.
        """
        path = Path(path).expanduser().resolve()
        raw = yaml.safe_load(path.read_text()) or {}
        unknown = set(raw) - {"serpent", "dragon", "variables", "requires"}
        if unknown:
            raise KeyError(f"{path.name}: unknown section(s) {sorted(unknown)}; "
                           "known ['dragon', 'serpent'].")
        table = resolve_study_variables(path, variables, site=site, raw=raw)
        err = _missing_variables_error(path, table, site)
        if err is not None:
            raise err
        allvars = {n: r["value"] for n, r in table.items()}

        def p(value) -> Path:
            return path.parent / Path(_expand(str(value), allvars)).expanduser()

        if raw.get("serpent") is not None:
            self.serpent_imports = {str(a): {str(lab): p(f) for lab, f in sps.items()}
                                    for a, sps in raw["serpent"].items()}
        if raw.get("dragon") is not None:
            self.dragon_imports = {str(k): p(f) for k, f in raw["dragon"].items()}

    # ── paths, cached inputs ───────────────────────────────────────────────
    @property
    def directory(self) -> Path:
        return self.root / self.name

    @property
    def manifest_path(self) -> Path:
        return self.directory / MANIFEST_FILE

    @property
    def registry(self):
        from ..PostTreatment.references import ReferenceRegistry
        return ReferenceRegistry(self.references_root)

    def _file_hash(self, path: PathLike) -> str:
        key = str(Path(path).resolve())
        if key not in self._hashes:
            self._hashes[key] = _sha256(path)[:16]
        return self._hashes[key]

    def _base_scheme(self, asm: StudyAssembly) -> DragonCalculationScheme:
        src = asm.scheme if asm.scheme is not None else self.scheme
        if src is None:
            raise ValueError(f"Assembly '{asm.name}' has no scheme and the study has no default.")
        if isinstance(src, DragonCalculationScheme):
            return src
        key = str(src)
        if key not in self._schemes:
            self._schemes[key] = DragonCalculationScheme.from_yaml(key)
        return self._schemes[key]

    def lattice(self, assembly: Union[str, StudyAssembly]):
        """``PinLattice`` of an assembly (pin numbering of the DRAGON case)."""
        from ..PostTreatment.lattice_maps import PinLattice
        asm = self.assemblies[assembly] if isinstance(assembly, str) else assembly
        if asm.name not in self._lattices:
            self._lattices[asm.name] = PinLattice.from_inputs(asm.geometry, asm.materials,
                                                              name=asm.case_name)
        return self._lattices[asm.name]

    # ── cases ──────────────────────────────────────────────────────────────
    def _resolve_scheme(self, asm: StudyAssembly, var: StudyVariant,
                        cond: StudyCondition) -> DragonCalculationScheme:
        s = self._base_scheme(asm).copy()
        for step, params in asm.steps.items():
            s.set_step(step, **params)
        for step, params in var.steps.items():
            s.set_step(step, **params)
        s = cond.apply(s)
        if self.spec is not None:
            s = self.spec.apply_to(s)
        return s.validate()

    def case(self, assembly: str, variant: str, condition: str) -> StudyCase:
        key = f"{assembly}/{variant}/{condition}"
        if key not in self._cases:
            asm, var, cond = (self.assemblies[assembly], self.variants[variant],
                              self.conditions[condition])
            self._cases[key] = StudyCase(self, asm, var, cond,
                                         self._resolve_scheme(asm, var, cond))
        return self._cases[key]

    @staticmethod
    def _pick(names: Iterable[str], selected) -> List[str]:
        names = list(names)
        if selected is None:
            return names
        selected = [selected] if isinstance(selected, str) else list(selected)
        unknown = set(selected) - set(names)
        if unknown:
            raise KeyError(f"Unknown {sorted(unknown)}; known {names}.")
        return [n for n in names if n in selected]

    def cases(self, assemblies=None, variants=None, conditions=None) -> List[StudyCase]:
        """Cases in assembly, variant, condition order (optionally filtered by
        name or list of names)."""
        return [self.case(a, v, c)
                for a in self._pick(self.assemblies, assemblies)
                for v in self._pick(self.variants, variants)
                for c in self._pick(self.conditions, conditions)]

    def case_spec(self, case: StudyCase, resolve_pins: bool = True):
        """Observables of one case: the study spec, or the scheme outputs,
        with pin selectors (``serpent_fine_pins: diagonal``) resolved on the
        assembly lattice unless *resolve_pins* is False."""
        from ..PostTreatment.spec import ComparisonSpec
        spec = self.spec if self.spec is not None else ComparisonSpec.from_scheme(case.scheme)
        if resolve_pins and spec.pins_unresolved:
            spec = spec.resolve_pins(self.lattice(case.assembly))
        return spec

    def reference_spec(self):
        """Spec of the Serpent detectors: explicit, or the union of the case
        specs (a reference must serve every variant)."""
        from ..PostTreatment.spec import ComparisonSpec
        if self._reference_spec is not None:
            return self._reference_spec
        if self.spec is not None:
            return self.spec
        return ComparisonSpec.union(*[self.case_spec(c, resolve_pins=False)
                                      for c in self.cases()])

    # ── DRAGON ─────────────────────────────────────────────────────────────
    def dragon_case(self, case: StudyCase):
        """``DragonCase`` of a study case (procedures not generated yet)."""
        from ..InterfaceToDD.case_generator import DragonCase
        asm = case.assembly
        dc = DragonCase(case_name=asm.case_name, call_glow=False,
                        draglib_name_to_alias=dict(self.draglib),
                        config_yamls={"MATS": str(asm.materials), "GEOM": str(asm.geometry),
                                      "CALC_SCHEME": case.scheme.copy()},
                        output_path=str(case.directory / PROCEDURES_DIR),
                        tdt_path=str(asm.tdt_path), tdt_base_name=asm.tdt_base_name)
        # Fuel temperature, coolant/moderator temperature and density come
        # from the branch loop of the x2m; this sets the structures.
        dc.set_non_fuel_temperatures(structural_temperature=self.structural_temperature)
        return dc

    def tdt_files(self, assemblies=None, variants=None, conditions=None) -> List[Dict[str, Any]]:
        """The TDT files that the selected cases read, each one once:
        ``{path, exists, state, differs, used_by: ["<assembly>/<variant>:<step>", ...]}``.

        *state* is the one of :func:`~starterDD.InterfaceToDD.tdt_files.tdt_state`,
        or ``conflict`` when the cases need different geometries under that
        name. *differs* names what does not match."""
        from ..InterfaceToDD.tdt_files import (read_tdt_record, signature_differences,
                                               tdt_state)
        rows: Dict[Path, Dict[str, Any]] = {}
        seen = set()
        for case in self.cases(assemblies, variants, conditions):
            if (case.assembly.name, case.variant.name) in seen:     # conditions share the files
                continue
            seen.add((case.assembly.name, case.variant.name))
            signatures = case.tdt_signatures
            for step, f in case.tdt_files.items():
                sig = signatures[step]
                user = f"{case.assembly.name}/{case.variant.name}:{step}"
                row = rows.get(f)
                if row is None:
                    state = tdt_state(f, sig)
                    old = read_tdt_record(f)["signature"] if state == "mismatch" else sig
                    rows[f] = {"path": f, "exists": f.exists(), "state": state,
                               "differs": signature_differences(old, sig),
                               "signature": sig, "used_by": [user]}
                    continue
                row["used_by"].append(user)
                if sig["hash"] != row["signature"]["hash"]:
                    row["state"] = "conflict"
                    row["differs"] = signature_differences(row["signature"], sig)
        return list(rows.values())

    def print_tdt_files(self, assemblies=None, variants=None, conditions=None) -> bool:
        """Print :meth:`tdt_files`; True if every file is there and none is
        known to be wrong."""
        rows = self.tdt_files(assemblies, variants, conditions)
        folder = None
        for r in rows:
            if r["path"].parent != folder:
                folder = r["path"].parent
                print(folder)
            state = r["state"] if r["state"] in ("ok", "unrecorded") else r["state"].upper()
            print(f"  {state:<10}  {r['path'].name}")
            print(f"              {', '.join(r['used_by'])}")
            if r["differs"]:
                print(f"              differs in: {', '.join(r['differs'])}")
        states = [r["state"] for r in rows]
        n = sum(not r["exists"] for r in rows)
        print(f"{len(rows) - n} of {len(rows)} TDT files present")
        if n:
            print("Missing files are generated by `tdt --generate` with glow, in SALOME "
                  "(tutorials/generate_tdt_files.py). If they are elsewhere, change "
                  "'tdt_path:'.")
        if "unrecorded" in states:
            print("unrecorded: no record of the geometry, so it is not checked.")
        if "edited" in states:
            print("EDITED: the content changed since the file was generated.")
        if "mismatch" in states:
            print("MISMATCH: made for other parameters than those of the scheme. Give the "
                  "step another tdt_file_id, or replace the file (tdt --generate --force).")
        if "conflict" in states:
            print("CONFLICT: variants that need different geometries read the same file. "
                  "Give their steps different tdt_file_id.")
        return not set(states) & {"missing", "edited", "mismatch", "conflict"}

    def generate_tdt_files(self, assemblies=None, variants=None, conditions=None,
                           force: bool = False, into: Optional[PathLike] = None,
                           dry_run: bool = False,
                           keep_study: Optional[bool] = None) -> List[Dict[str, Any]]:
        """Generate the missing TDT files with glow (in SALOME), with their
        records. No DRAGON procedure is written.

        Files that exist are kept, unless *force*. With *into*, every selected
        file is generated in ``<into>/<assembly>/`` instead and compared with
        the current one, which is not touched. *dry_run* only lists the files.

        *keep_study*: keep the geometries in the SALOME study for inspection
        (``True``) or clear it after each file to free the memory (``False``).
        By default they are kept only with the graphical interface of SALOME.

        Returns one row per file: ``{path, step, result}``, *result* being
        ``planned``, ``generated``, ``identical`` or ``different`` (from the
        file that existed).
        """
        from ..InterfaceToDD.tdt_files import file_sha256
        rows = self.tdt_files(assemblies, variants, conditions)
        conflicts = [r for r in rows if r["state"] == "conflict"]
        if conflicts:
            raise ValueError("Variants need different geometries in the same TDT file; give "
                             "their steps different tdt_file_id:\n" + "\n".join(
                                 f"  {r['path'].name}: {', '.join(r['used_by'])} "
                                 f"(differ in {', '.join(r['differs'])})" for r in conflicts))
        todo = {r["path"] for r in rows if force or into is not None or not r["exists"]}
        out: List[Dict[str, Any]] = []
        for case in self.cases(assemblies, variants, conditions):
            files = {step: f for step, f in case.tdt_files.items() if f in todo}
            if not files:
                continue
            todo -= set(files.values())
            folder = case.assembly.tdt_path if into is None else Path(into) / case.assembly.name
            if dry_run:
                out += [{"path": folder / f.name, "step": step, "result": "planned"}
                        for step, f in files.items()]
                continue
            before = {step: file_sha256(f) for step, f in files.items() if f.exists()}
            written = self.dragon_case(case).export_tdt_files(
                steps=list(files), folder=folder, keep_study=keep_study)
            self._hashes.clear()                    # cached hashes of the replaced files
            for step, path in written.items():
                result = ("generated" if step not in before else
                          "identical" if file_sha256(path) == before[step] else "different")
                out.append({"path": Path(path), "step": step, "result": result})
        for r in out:                               # last: glow prints a lot
            print(f"[tdt] {r['result']:<10} {r['path']}")
        if not out:
            print("[tdt] every TDT file is present, nothing to generate")
        return out

    def _check_tdt_records(self, case: StudyCase) -> None:
        """Warn when a TDT file is known not to be the one the scheme needs."""
        from ..InterfaceToDD.tdt_files import tdt_state
        signatures = case.tdt_signatures
        for step, f in case.tdt_files.items():
            state = tdt_state(f, signatures[step])
            if state in ("mismatch", "edited"):
                warnings.warn(f"{case.key}, step {step}: {f.name} "
                              + ("was generated for other parameters than those of the scheme"
                                 if state == "mismatch" else
                                 "changed since it was generated")
                              + "; see the `tdt` command.", stacklevel=2)

    def _generate_case(self, case: StudyCase):
        case.directory.mkdir(parents=True, exist_ok=True)
        rec = case.record
        keep_status = case.status == "completed"
        self._check_tdt_records(case)
        dc = self.dragon_case(case)
        dc.generate_cle2000_procedures()
        case.scheme.to_yaml(case.directory / SCHEME_FILE,
                            header=f"study: {self.name}\ncase: {case.key}")
        if not keep_status:         # else the hashes are those of the completed run
            rec["tdt_sha256"] = case.tdt_hashes()
        rec.update({
            "key": case.key, "assembly": case.assembly.name, "variant": case.variant.name,
            "condition": case.condition.name, "case_name": case.case_name,
            "fingerprint": case.fingerprint, "variant_tag": case.scheme.variant_tag,
            "descriptor": case.scheme.descriptor(), "scheme": SCHEME_FILE,
            "statepoints": [sp.to_dict() for sp in case.statepoints],
            "generated": {"time": _now(), "procedures": PROCEDURES_DIR,
                          "files": sorted(os.listdir(case.directory / PROCEDURES_DIR)),
                          "tdt_files": dict(dc.tdt_files_used)},
            "status": rec["status"] if keep_status else "generated",
        })
        case.write_record(rec)
        return dc

    def generate(self, assemblies=None, variants=None, conditions=None,
                 force: bool = False) -> List[StudyCase]:
        """Write the CLE-2000 procedures of the selected cases (needs the TDT
        files, not DRAGON). Up-to-date cases are skipped unless *force*."""
        done = []
        for case in self.cases(assemblies, variants, conditions):
            if not force and case.status in ("generated", "dry_run", "completed"):
                print(f"[study] {case.key}: up to date ({case.status})")
                continue
            print(f"[study] {case.key}: generating procedures")
            self._generate_case(case)
            done.append(case)
        self.write_manifest()
        return done

    def run_dragon(self, num_threads: Optional[int] = None, dry_run: bool = False,
                   force: bool = False, assemblies=None, variants=None, conditions=None,
                   stop_on_error: bool = False) -> Dict[str, str]:
        """Generate and run the selected cases, one after the other.

        Completed, up-to-date cases are skipped unless *force*. *dry_run*
        stages everything (procedures, TDT links, manifest) without running
        DRAGON, so the whole tree can be checked first. A failing case is
        recorded and the next one starts, unless *stop_on_error*.

        Returns ``{case key: status}``.
        """
        out: Dict[str, str] = {}
        for case in self.cases(assemblies, variants, conditions):
            if not force and case.status == "completed":
                print(f"[study] {case.key}: completed, skipped (force=True to re-run)")
                out[case.key] = "skipped"
                continue
            if dry_run and not force and case.compo_path is not None:
                # A dry run must not replace the status of a case that has
                # results (e.g. a stale case: inputs changed since its run).
                print(f"[study] {case.key}: {case.status}, has a DRAGON result "
                      f"({_rel(case.run_directory, case.directory)}); dry run skipped "
                      "(force=True to re-stage)")
                out[case.key] = "skipped"
                continue
            print(f"[study] {case.key}: {'dry run' if dry_run else 'running DRAGON'} "
                  f"({len(case.statepoints)} statepoints)")
            error = None
            try:
                dc = self._generate_case(case)
                res = dc.run(dragon_executable=self.dragon_executable,
                             draglib_paths=self.draglib_paths or None,
                             results_root=str(case.directory),
                             num_threads=num_threads or self.num_threads,
                             dry_run=dry_run, run_subdirs=[])
                entry = {"timestamp": Path(res.run_directory).name,
                         "run_directory": _rel(res.run_directory, case.directory),
                         "dry_run": dry_run, "success": bool(res.success),
                         "return_code": res.return_code,
                         "wall_time_seconds": float(res.wall_time_seconds),
                         "kinf": res.kinf}
                status = "dry_run" if dry_run else ("completed" if res.success else "failed")
            except Exception as exc:            # recorded, then next case
                error = exc
                entry = {"timestamp": _dt.datetime.now().strftime("%Y-%m-%dT%H-%M-%S"),
                         "dry_run": dry_run, "success": False,
                         "error": f"{type(exc).__name__}: {exc}"}
                status = "failed"
            entry["fingerprint"] = case.fingerprint
            rec = case.record
            rec.setdefault("runs", []).append(entry)
            rec["status"] = status
            if status == "completed":
                rec["tdt_sha256"] = case.tdt_hashes()
                rec["current_run"] = entry["run_directory"]
            case.write_record(rec)
            self.write_manifest()
            out[case.key] = status
            print(f"[study] {case.key}: {status}"
                  + (f" ({entry['error']})" if "error" in entry else "")
                  + (f", kinf = {entry['kinf']}" if entry.get("kinf") else ""))
            if error is not None and stop_on_error:
                raise error
        return out

    # ── Serpent2 references ────────────────────────────────────────────────
    def _serpent_settings(self, case: StudyCase, sp: StudyStatepoint):
        from ..InterfaceToDD.Serpent2_exports import S2_Settings
        s = S2_Settings()
        s.set_nuclear_data_evaluation(self.library)
        for k, v in self.serpent_settings.items():
            if not hasattr(s, k):
                raise KeyError(f"Unknown Serpent setting '{k}' (an S2_Settings attribute).")
            setattr(s, k, v)
        vals = ", ".join(f"{k}={v:g}" for k, v in sp.values.items())
        s.title = f"{case.case_name} {sp.label} - starterDD study {self.name} ({vals})"
        return s

    def _reference_cases(self, assemblies=None, conditions=None) -> List[StudyCase]:
        """One case per (assembly, condition): references do not depend on
        the DRAGON variant."""
        first = next(iter(self.variants))
        return [self.case(a, first, c) for a in self._pick(self.assemblies, assemblies)
                for c in self._pick(self.conditions, conditions)]

    def write_serpent_references(self, assemblies=None, conditions=None,
                                 overwrite: bool = False) -> list:
        """Write one Serpent2 input per (assembly, statepoint) in the
        registry, with the detectors of :meth:`reference_spec` and the
        statepoint applied as in DRAGON (``Serpent2Model.from_dragon_case``).
        Existing references, generated or imported, are kept unless
        *overwrite*. Serpent2 itself is not run."""
        from ..InterfaceToDD.Serpent2_exports import Serpent2Model
        from ..PostTreatment.references import REFERENCE_FILE, SerpentReference
        spec = self.reference_spec()
        created = []
        for case in self._reference_cases(assemblies, conditions):
            dc = None
            for sp in case.statepoints:
                folder = case.reference_folder(sp)
                if (folder / REFERENCE_FILE).exists() and not overwrite:
                    print(f"[study] reference {_rel(folder, self.references_root)}: exists, kept")
                    continue
                dc = dc or self.dragon_case(case)
                model = Serpent2Model.from_dragon_case(
                    dc, statepoint=dict(sp.values), spec=spec, library=self.library,
                    settings=self._serpent_settings(case, sp),
                    structural_temperature=self.structural_temperature,
                    reaction_mts=self.reaction_mts or None)
                ref = SerpentReference.create(self.references_root, case.assembly.name,
                                              self.library, sp.label, model, spec=spec,
                                              overwrite=overwrite)
                print(f"[study] reference {_rel(ref.input_path, self.references_root)}: written")
                created.append(ref)
        gaps = self.check_references(assemblies=assemblies, conditions=conditions)
        for k, v in gaps.items():
            warnings.warn(f"Serpent reference {k}: {v}", stacklevel=2)
        self.write_manifest()
        return created

    def import_serpent_references(self, mapping: Optional[Mapping[str, Mapping[str, PathLike]]] = None,
                                  link: bool = True, overwrite: bool = False,
                                  pin_resolver=None) -> list:
        """Register existing Serpent2 runs (decision 8, no re-run):
        ``{assembly: {statepoint label: .serp path}}``, default the list read
        by :meth:`load_imports` or the ``serpent: import:`` block of the study
        file. Nothing is imported if a listed input does not exist."""
        from ..PostTreatment.references import REFERENCE_FILE, SerpentReference
        mapping = mapping if mapping is not None else self.serpent_imports
        absent = [f"  {a}/{label}: {f}" for a, sps in mapping.items()
                  for label, f in sps.items() if not Path(f).exists()]
        if absent:
            raise FileNotFoundError("Serpent2 runs to import not found (nothing imported):\n"
                                    + "\n".join(absent))
        labels = {a: {sp.label for c in self.cases(assemblies=a) for sp in c.statepoints}
                  for a in self.assemblies}
        out = []
        for asm, sps in mapping.items():
            if asm not in self.assemblies:
                raise KeyError(f"Unknown assembly '{asm}' in the Serpent imports.")
            for label, serp in sps.items():
                if label not in labels[asm]:
                    warnings.warn(f"{asm}: '{label}' is not a statepoint of the study "
                                  f"({sorted(labels[asm])}); imported anyway.", stacklevel=2)
                folder = SerpentReference.folder(self.references_root, asm, self.library, label)
                if (folder / REFERENCE_FILE).exists() and not overwrite:
                    print(f"[study] reference {asm}/{self.library}/{label}: exists, kept")
                    continue
                out.append(SerpentReference.import_existing(
                    serp, self.references_root, asm, self.library, label, link=link,
                    pin_resolver=pin_resolver, overwrite=overwrite))
                print(f"[study] reference {asm}/{self.library}/{label}: imported from {serp}")
        self.write_manifest()
        return out

    def resolve_serpent_references(self, assemblies=None, conditions=None,
                                   write_missing: bool = True, overwrite: bool = False,
                                   link: bool = True, pin_resolver=None) -> Dict[str, str]:
        """Give every selected statepoint a reference, each on its own:
        import the matching run of the ``serpent: import:`` block when it is
        there with its results, report the statepoints left without one, and
        write a new input for those (*write_missing*; Serpent2 is not run).

        Existing references are kept. *overwrite* replaces them by the
        matching existing run, except generated ones that already have
        results. Returns ``{"<assembly>/<sp>": status}``: ``imported``,
        ``kept``, ``written`` (new input, to run) or ``missing``.
        """
        from ..PostTreatment.references import REFERENCE_FILE, SerpentReference
        out: Dict[str, str] = {}
        missing: Dict[str, str] = {}
        for case in self._reference_cases(assemblies, conditions):
            asm = case.assembly.name
            for sp in case.statepoints:
                key = f"{asm}/{sp.label}"
                serp = self.serpent_imports.get(asm, {}).get(sp.label)
                problem = _import_problem(serp)
                folder = case.reference_folder(sp)
                if (folder / REFERENCE_FILE).exists():
                    ref = SerpentReference.open(folder)
                    done = ref.meta.get("origin") == "generated" and ref.has_results
                    if problem or not overwrite or done:
                        out[key] = "kept"
                        print(f"[study] reference {key}: exists ({ref.meta.get('origin')}, "
                              f"{'has results' if ref.has_results else 'no results yet'}), kept")
                        continue
                if problem:
                    out[key], missing[key] = "missing", problem
                    continue
                self.import_serpent_references({asm: {sp.label: serp}}, link=link,
                                               overwrite=overwrite, pin_resolver=pin_resolver)
                out[key] = "imported"
        if missing:
            print(f"[study] {len(missing)} of {len(out)} statepoints have no Serpent2 "
                  "reference to import:")
            for key, why in missing.items():
                print(f"[study]     {key}: {why}")
        if missing and write_missing:
            print("[study] writing new Serpent2 inputs for them (to run with `run-serpent`):")
            # existing references, the imported ones included, are kept
            for ref in self.write_serpent_references(assemblies, conditions):
                out[f"{ref.meta['assembly']}/{ref.meta['sp_label']}"] = "written"
        self.write_manifest()
        return out

    def run_serpent(self, num_threads: Optional[int] = None, dry_run: bool = False,
                    force: bool = False, assemblies=None, conditions=None,
                    statepoints: Optional[Sequence[str]] = None,
                    stop_on_error: bool = False) -> Dict[str, str]:
        """Execute Serpent2 on the generated references (``sss2 -omp N``,
        :class:`~starterDD.InterfaceToDD.serpent_runner.Serpent2Runner`), one
        after the other, in their reference folders.

        References with results are skipped unless *force*; imported ones
        (existing runs) are never run. *statepoints* selects labels
        (``["HFP_40"]``), e.g. one statepoint per cluster job. *dry_run*
        checks the executable and the nuclear data paths of each input.
        Returns ``{"<assembly>/<sp>": status}`` (``completed``, ``failed``,
        ``skipped``, ``dry_run``, ``not_ready`` (dry run: executable or
        nuclear data missing), ``no reference``).
        """
        from ..InterfaceToDD.serpent_runner import Serpent2Runner
        from ..PostTreatment.references import REFERENCE_FILE, SerpentReference
        runner = Serpent2Runner(self.serpent_executable,
                                num_threads=num_threads or self.serpent_num_threads)
        wanted = None if statepoints is None else {str(s) for s in statepoints}
        out: Dict[str, str] = {}
        for case in self._reference_cases(assemblies, conditions):
            for sp in case.statepoints:
                if wanted is not None and sp.label not in wanted:
                    continue
                key = f"{case.assembly.name}/{sp.label}"
                folder = case.reference_folder(sp)
                if not (folder / REFERENCE_FILE).exists():
                    print(f"[study] serpent {key}: no reference (`serpent` writes the input, "
                          "`import-serpent` registers an existing run)")
                    out[key] = "no reference"
                    continue
                ref = SerpentReference.open(folder)
                if not dry_run and not force and ref.has_results:
                    print(f"[study] serpent {key}: has results, skipped (force to re-run)")
                    out[key] = "skipped"
                    continue
                if not dry_run:
                    print(f"[study] serpent {key}: running {ref.input_path.name} "
                          f"(-omp {runner.num_threads})")
                res = ref.run_serpent(runner=runner, dry_run=dry_run, force=force)
                out[key] = res.status
                k = (f", keff = {res.keff[0]:.6f} +/- {res.keff[1] * res.keff[0] * 1e5:.1f} pcm"
                     if res.keff else "")
                t = f", {res.wall_time_seconds / 60:.1f} min" if res.status in ("completed", "failed") else ""
                print(f"[study] serpent {key}: {res.status}{k}{t}"
                      + (f" ({res.message})" if res.message else ""))
                if res.status == "failed" and stop_on_error:
                    raise RuntimeError(f"Serpent2 {key} failed: {res.message}")
        self.write_manifest()
        return out

    # ── existing DRAGON runs ───────────────────────────────────────────────
    def check_dragon_compo(self, case: StudyCase, compo_path: PathLike,
                           cache: bool = True) -> Tuple[List[str], List[str]]:
        """``(problems, notes)`` of using *compo_path* as the COMPO of *case*.

        Problems: a DRAGON output that :meth:`post_process` reads is missing
        (the fuel 1-group output, the coarsest PIN output, the ALL flux
        outputs), a statepoint of the case matches no (or several)
        calculation, or the COMPO lacks a parameter needed to tell the
        statepoints apart. Permuted parameter names (issue 15, COMPOs written
        before 2026-11-15) show up as unmatched statepoints: repair them with
        ``PostTreatment.compo_repair`` first. Notes: other missing outputs,
        parameters that cannot be checked (constant in the case).
        """
        from ..PostTreatment.compo_reader import CompoReader
        problems: List[str] = []
        notes: List[str] = []
        spec = self.case_spec(case)
        used = set(_post_processed_observables(spec))
        with CompoReader(compo_path, cache=cache) as compo:
            outs = []
            for o in spec:
                if not o.dragon:
                    continue
                try:
                    outs.append(_dragon_output(compo, o))
                except KeyError as exc:
                    (problems if o.name in used else notes).append(
                        f"{o.name}: {exc}" + ("" if o.name in used else " (not post-processed)"))
            sps = case.statepoints
            for out in outs:
                have = compo.parameters(out)
                missing = sorted({k for sp in sps for k in sp.params} - set(have))
                varying = [k for k in missing if len({sp.params[k] for sp in sps}) > 1]
                if varying:
                    problems.append(f"{out}: no COMPO parameter(s) {varying}: cannot tell "
                                    f"the {len(sps)} statepoints apart")
                    continue
                if missing:
                    notes.append(f"{out}: no COMPO parameter(s) {missing} (constant in the "
                                 "case, values not checked)")
                calcs = {}
                for sp in sps:
                    try:
                        calcs[sp.label] = compo.calc_index(out, _selection(compo, out, sp))
                    except Exception as exc:
                        problems.append(f"{out} {sp.label}: {exc}"
                                        + (" (permuted parameter names? see compo_repair)"
                                           if "match" in str(exc) else ""))
                if len(set(calcs.values())) < len(calcs):
                    problems.append(f"{out}: statepoints {calcs} share calculations")
        return problems, notes

    def import_dragon_run(self, assembly: str, variant: str, condition: str,
                          source: PathLike, link: bool = True, force: bool = False,
                          check: bool = True) -> StudyCase:
        """Register an existing DRAGON COMPO as the result of a case, without
        running DRAGON (post-processing only).

        *source* is a COMPO file or a run folder (``_CPO_<case_name>``, or its
        only ``_CPO_*``). The COMPO (and its ``.h5`` cache when present) is
        linked (copied if not *link*) into ``<case>/imported_<time>/``, so
        the case looks like a completed run (``origin: imported`` in
        ``case.yaml``). With *check*, :meth:`check_dragon_compo` must find no
        problem. If the run folder has an archived scheme
        (``inputs/CALC_SCHEME_resolved.yaml``), its hash is compared with the
        case scheme and recorded as ``scheme_match``. A completed case is
        kept unless *force*.
        """
        import shutil
        from ..PostTreatment.compo_reader import default_cache_path
        case = self.case(assembly, variant, condition)
        src = Path(source).expanduser().resolve()
        if src.is_dir():
            run_dir = src
            compo = src / f"_CPO_{case.case_name}"
            if not compo.exists():
                hits = sorted(q for q in src.glob("_CPO_*") if q.suffix != ".h5")
                if len(hits) != 1:
                    raise FileNotFoundError(f"{src}: {'no' if not hits else 'several'} "
                                            f"_CPO_* file(s) {[h.name for h in hits]}; "
                                            "give the COMPO file.")
                compo = hits[0]
        else:
            run_dir, compo = src.parent, src
        if not compo.exists():
            raise FileNotFoundError(f"COMPO not found: {compo}")
        if case.status == "completed" and not force:
            print(f"[study] {case.key}: completed, kept (force=True to import {compo})")
            return case

        stamp =_dt.datetime.now().strftime("%Y-%m-%dT%H-%M-%S")
        folder = case.directory / f"imported_{stamp}"
        folder.mkdir(parents=True, exist_ok=False)
        dest = folder / f"_CPO_{case.case_name}"
        pairs = [(compo, dest)]
        if default_cache_path(compo).exists():
            pairs.append((default_cache_path(compo), default_cache_path(dest)))
        for a, b in pairs:
            if link:
                b.symlink_to(a)
            else:
                shutil.copy2(a, b)
        notes: List[str] = []
        if check:
            problems, notes = self.check_dragon_compo(case, dest)
            if problems:
                shutil.rmtree(folder)
                raise ValueError(f"{compo} cannot be the COMPO of {case.key}:\n  "
                                 + "\n  ".join(problems))
        scheme_match = None
        archived = run_dir / "inputs" / "CALC_SCHEME_resolved.yaml"
        if archived.exists():
            try:
                scheme_match = (DragonCalculationScheme.from_yaml(str(archived)).content_hash(16)
                                == case.scheme.content_hash(16))
            except Exception as exc:          # recorded, not fatal
                warnings.warn(f"{archived}: cannot compare schemes ({exc}).", stacklevel=2)
            if scheme_match is False:
                warnings.warn(f"{case.key}: the imported run's scheme differs from the "
                              "case scheme (scheme_match: false).", stacklevel=2)
        info = {"source": str(compo), "linked": link, "imported": _now(),
                "source_size": compo.stat().st_size, "run_directory": str(run_dir),
                "scheme_match": scheme_match, "notes": notes}
        _atomic_write_yaml(folder / "import.yaml", info)
        case.scheme.to_yaml(case.directory / SCHEME_FILE,
                            header=f"study: {self.name}\ncase: {case.key}")
        rec = case.record
        rec.update({
            "key": case.key, "assembly": case.assembly.name, "variant": case.variant.name,
            "condition": case.condition.name, "case_name": case.case_name,
            "fingerprint": case.fingerprint, "variant_tag": case.scheme.variant_tag,
            "descriptor": case.scheme.descriptor(), "scheme": SCHEME_FILE,
            "statepoints": [sp.to_dict() for sp in case.statepoints],
            "status": "completed", "origin": "imported", "current_run": folder.name,
        })
        rec.pop("tdt_sha256", None)        # the TDT files of an imported run are not known
        rec.setdefault("runs", []).append({
            "timestamp": stamp, "run_directory": folder.name, "dry_run": False,
            "success": True, "imported_from": str(compo), "scheme_match": scheme_match,
            "fingerprint": case.fingerprint})
        case.write_record(rec)
        self.write_manifest()
        print(f"[study] {case.key}: imported {compo}")
        return case

    def import_dragon_runs(self, mapping: Optional[Mapping[str, PathLike]] = None,
                           **kwargs) -> List[StudyCase]:
        """:meth:`import_dragon_run` for ``{"<assembly>/<variant>/<condition>":
        COMPO or run folder}``, default the study file's ``dragon: import:``
        block."""
        mapping = mapping if mapping is not None else self.dragon_imports
        out = []
        for key, src in mapping.items():
            parts = str(key).split("/")
            if len(parts) != 3:
                raise KeyError(f"DRAGON import key '{key}' must be <assembly>/<variant>/<condition>.")
            out.append(self.import_dragon_run(*parts, source=src, **kwargs))
        return out

    def check_references(self, assemblies=None, variants=None, conditions=None) -> Dict[str, Any]:
        """``{"<assembly>/<sp>/<variant>": problem}`` for every statepoint
        whose reference is missing or does not cover the case spec. Empty =
        every case can be post-processed once Serpent has run."""
        from ..PostTreatment.references import REFERENCE_FILE, SerpentReference
        problems: Dict[str, Any] = {}
        for case in self.cases(assemblies, variants, conditions):
            spec = self.case_spec(case)
            n_pins = self.lattice(case.assembly).n_pins
            for sp in case.statepoints:
                key = f"{case.assembly.name}/{sp.label}/{case.variant.name}"
                folder = case.reference_folder(sp)
                if not (folder / REFERENCE_FILE).exists():
                    problems[key] = "missing"
                    continue
                gaps = SerpentReference.open(folder).coverage(spec, n_pins=n_pins)
                if gaps:
                    problems[key] = {k: "; ".join(v) for k, v in gaps.items()}
        return problems

    # ── manifest and status ────────────────────────────────────────────────
    def to_dict(self) -> dict:
        """The study definition (absolute paths)."""
        return _plain({
            "study": {"name": self.name, "root": str(self.root), "library": self.library,
                      "source": None if self.source is None else str(self.source)},
            "variables": self.variables,
            "dragon": {"draglib": self.draglib, "draglib_paths": self.draglib_paths,
                       "executable": self.dragon_executable, "num_threads": self.num_threads,
                       "structural_temperature": self.structural_temperature},
            "serpent": {"references_root": str(self.references_root),
                        "executable": self.serpent_executable,
                        "num_threads": self.serpent_num_threads,
                        "settings": self.serpent_settings, "reaction_mts": self.reaction_mts},
            "spec": self.spec_config if self.spec_config is not None else
            (None if self.spec is None else self.spec.names()),
            "reference_spec": self.reference_spec_config,
            "scheme": None if self.scheme is None else str(self.scheme),
            "assemblies": {k: a.to_dict() for k, a in self.assemblies.items()},
            "variants": {k: v.to_dict() for k, v in self.variants.items()},
            "conditions": {k: c.to_dict() for k, c in self.conditions.items()},
            "post_processing": self.post_processing,
        })

    def manifest_dict(self) -> dict:
        """Everything post-processing needs: per case, its status, run folder,
        COMPO and, per statepoint, the COMPO parameters and the reference."""
        from .. import __version__
        from ..PostTreatment.references import REFERENCE_FILE, SerpentReference
        cases = []
        for case in self.cases():
            sps = []
            for sp in case.statepoints:
                folder = case.reference_folder(sp)
                exists = (folder / REFERENCE_FILE).exists()
                d = sp.to_dict()
                d.update(reference=_rel(folder, self.directory), reference_exists=exists,
                         reference_has_results=exists and SerpentReference.open(folder).has_results)
                sps.append(d)
            cases.append({
                "key": case.key, "assembly": case.assembly.name, "variant": case.variant.name,
                "condition": case.condition.name, "case_name": case.case_name,
                "directory": _rel(case.directory, self.directory), "status": case.status,
                "variant_tag": case.scheme.variant_tag, "fingerprint": case.fingerprint,
                "run_directory": _rel(case.run_directory, self.directory),
                "compo": _rel(case.compo_path, self.directory),
                "statepoints": sps,
            })
        try:
            ref_spec = self.reference_spec().names()
        except Exception as exc:              # reported, not fatal for the manifest
            ref_spec = f"<error: {exc}>"
        return _plain({
            "study": self.name, "updated": _now(), "starterDD_version": __version__,
            "library": self.library, "draglib": self.draglib,
            "references_root": _rel(self.references_root, self.directory),
            "spec": None if self.spec is None else self.spec.names(),
            "reference_spec": ref_spec, "cases": cases,
        })

    def write_manifest(self) -> Path:
        self.directory.mkdir(parents=True, exist_ok=True)
        _atomic_write_yaml(self.directory / CONFIG_FILE, self.to_dict())
        _atomic_write_yaml(self.manifest_path, self.manifest_dict())
        return self.manifest_path

    def status(self) -> List[Dict[str, Any]]:
        """One row per case: status, statepoints, references written / with
        results, last run."""
        from ..PostTreatment.references import REFERENCE_FILE, SerpentReference
        rows = []
        for case in self.cases():
            refs = [case.reference_folder(sp) for sp in case.statepoints]
            opened = [SerpentReference.open(r) for r in refs if (r / REFERENCE_FILE).exists()]
            origins = sorted({ref.meta.get("origin", "?") for ref in opened})
            runs = case.record.get("runs") or [{}]
            rows.append({"case": case.key, "status": case.status,
                         "statepoints": ",".join(sp.label for sp in case.statepoints),
                         "references": f"{len(opened)}/{len(refs)}",
                         "ref_origin": ",".join(origins) or "-",
                         "serpent_results": f"{sum(ref.has_results for ref in opened)}"
                                            f"/{len(refs)}",
                         "last_run": runs[-1].get("timestamp", "")})
        return rows

    def print_status(self) -> None:
        """The :meth:`status` table, after the study and reference folders
        (DRAGON cases and Serpent references are looked up there only)."""
        rows = self.status()
        print(f"study folder     : {self.directory}")
        print(f"references folder: {self.references_root}")
        cols = list(rows[0])
        width = {c: max(len(c), *(len(str(r[c])) for r in rows)) for c in cols}
        print("  ".join(c.ljust(width[c]) for c in cols))
        for r in rows:
            print("  ".join(str(r[c]).ljust(width[c]) for c in cols))
        print("ref_origin: 'generated' = inputs written by `serpent` (to run), "
              "'imported' = existing runs registered by `import-serpent`.")

    # ── post-processing ────────────────────────────────────────────────────
    def post_process(self, isotope_sets: Optional[Sequence[Sequence[str]]] = None,
                     normalisation: Optional[str] = None, assemblies=None, variants=None,
                     conditions=None, out_dir: Optional[PathLike] = None) -> List[dict]:
        """Code-to-code comparison of every completed case against its
        references that have results. Writes ``post/study.h5`` (needs h5py),
        ``summary.csv`` and ``summary.json``; returns the summary rows.

        Per statepoint: keff (the FUEL 1-group output vs ``IMP_KEFF``); the
        normalisation; pin rates on the coarsest PIN observable (macroscopic
        rates if the spec scores them, and per isotope set if it scores
        isotopes); spectra of the ALL flux observables. Statepoints that
        cannot be compared get a row with the reason in ``status``.

        *normalisation* (default ``fission_source``): a whole-assembly method
        (``fission_source``, ``fission``, ``absorption``), computed once per
        statepoint from the macroscopic rates (``global_totals`` of the spec)
        and applied to every rate comparison of that statepoint, or a subset
        method (``power_subset``, ``absorption_subset``, ``fission_subset``,
        ``pin_average``). A reference without the needed ``void`` responses
        (legacy runs) falls back to ``power_subset``, reported in the
        ``normalisation`` row and in ``study.h5``.
        """
        from ..PostTreatment.comparison import NORMALISATIONS
        from ..PostTreatment.compo_reader import CompoReader
        from ..PostTreatment.references import REFERENCE_FILE, SerpentReference
        from ..PostTreatment.reports import DEFAULT_ISOTOPE_SETS

        pp = self.post_processing
        isotope_sets = [list(s) for s in (isotope_sets or pp.get("isotope_sets")
                                          or DEFAULT_ISOTOPE_SETS)]
        normalisation = normalisation or pp.get("normalisation", "fission_source")
        if normalisation == "power":
            normalisation = "power_subset"
        if normalisation not in NORMALISATIONS:
            raise ValueError(f"Unknown normalisation '{normalisation}' ({', '.join(NORMALISATIONS)}).")
        out = Path(out_dir) if out_dir is not None else self.directory / "post"
        out.mkdir(parents=True, exist_ok=True)
        try:
            import h5py
        except ImportError:
            h5py = None
            warnings.warn("h5py not installed: study.h5 is not written.", stacklevel=2)
        h5 = h5py.File(out / "study.h5", "w") if h5py is not None else None
        rows: List[dict] = []
        try:
            if h5 is not None:
                h5.attrs["study"] = self.name
                h5.attrs["library"] = self.library
                h5.attrs["normalisation"] = normalisation
                h5.attrs["created"] = _now()
            for case in self.cases(assemblies, variants, conditions):
                base = {"assembly": case.assembly.name, "variant": case.variant.name,
                        "condition": case.condition.name}
                compo_path = case.compo_path
                if compo_path is None:
                    rows.append({**base, "item": "case", "status": f"no COMPO ({case.status})"})
                    continue
                compo = CompoReader(compo_path)
                spec = self.case_spec(case)
                lattice = self.lattice(case.assembly)
                leakage = sorted({s.leakage_model for s in case.scheme.get_trackable_steps()
                                  if getattr(s, "leakage_model", None)})
                if h5 is not None:
                    _write_lattice(h5, case.assembly.name, lattice)
                    cg = h5.require_group(case.key)
                    cg.attrs["spec"] = json.dumps(_spec_description(spec))
                    cg.attrs["leakage_model"] = ",".join(leakage)
                    cg.attrs["status"] = case.status
                    cg.attrs["origin"] = case.record.get("origin", "run")
                try:
                    for sp in case.statepoints:
                        row0 = {**base, "statepoint": sp.label}
                        folder = case.reference_folder(sp)
                        if not (folder / REFERENCE_FILE).exists():
                            rows.append({**row0, "item": "statepoint", "status": "no reference"})
                            continue
                        ref = SerpentReference.open(folder)
                        if not ref.has_results:
                            rows.append({**row0, "item": "statepoint",
                                         "status": "reference not run yet"})
                            continue
                        grp = None
                        if h5 is not None:
                            grp = h5.require_group(f"{case.key}/{sp.label}")
                            grp.attrs["compo"] = str(compo_path)
                            grp.attrs["reference"] = str(folder)
                            for k, v in sp.params.items():
                                grp.attrs[f"param_{k}"] = v
                        rows += _compare_statepoint(compo, ref, spec, lattice, sp, self.library,
                                                    isotope_sets, normalisation, row0, grp,
                                                    leakage=leakage)
                finally:
                    compo.close()
        finally:
            if h5 is not None:
                h5.close()
        _write_summary(rows, out)
        print(f"[study] post-processing: {len(rows)} rows -> {out}")
        for line in _post_status_report(rows, self.directory):
            print(line)
        return rows

    def figures(self, post_dir: Optional[PathLike] = None, **kwargs) -> List[Path]:
        """Figures from ``<post_dir>/study.h5`` (default ``<study>/post``),
        see :func:`study_figures.study_figures` (``items=``, ``quantities=``).
        Prints why when there is nothing to draw."""
        from .study_figures import study_figures
        post = Path(post_dir) if post_dir is not None else self.directory / "post"
        h5 = post / "study.h5"
        if not h5.exists():
            raise FileNotFoundError(f"{h5} not found: run `post` first (study folder "
                                    f"{self.directory}).")
        written = study_figures(h5, **kwargs)
        if written:
            print(f"[study] figures: {len(written)} written")
        else:
            print(f"[study] figures: nothing to draw, {h5} holds no comparison. The 'status' "
                  f"column of {post / 'summary.csv'} says why (see the `post` report).")
        return written


# ─────────────────────────────────────────────────────────────────────────────
# Post-processing helpers
# ─────────────────────────────────────────────────────────────────────────────

#: What to do about a post-processing row status (by its start).
POST_STATUS_HINTS = {
    "no COMPO": "no DRAGON result for these cases in this study folder. Run them (`run`), "
                "import an existing COMPO (`import-dragon`), or, if they were run under "
                "another study root (e.g. by the tutorial), point to it with "
                "--set STUDY_ROOT=<that root>.",
    "no reference": "no Serpent2 reference for these statepoints: `serpent` writes new inputs, "
                    "`import-serpent --from FILE` registers existing runs.",
    "reference not run yet": "these references are Serpent2 inputs written by `serpent` and "
                             "not run: `run-serpent`. To use existing runs instead: "
                             "`import-serpent --force --from FILE`.",
}


def _import_problem(serp: Optional[PathLike]) -> str:
    """Why the Serpent2 run *serp* cannot be imported as a reference with
    results (``""`` if it can)."""
    from ..PostTreatment._io import strip_gz
    if serp is None:
        return "no entry in 'serpent: import:'"
    src = Path(serp)
    if not src.exists():
        return f"file not found: {src}"
    base = strip_gz(src.resolve())
    absent = [suf for suf in ("_det0.m", "_res.m")
              if not any(base.with_name(base.name + suf + gz).exists() for gz in ("", ".gz"))]
    return f"run without {' / '.join(absent)}: {src}" if absent else ""


def _status_key(status: str) -> str:
    """Short form of a row status, for counting (drops the details of errors
    and notes)."""
    key = str(status).split(":")[0]
    return key.split(" (")[0] if len(key) > 40 else key


def _post_status_report(rows: Sequence[dict], study_dir: Path) -> List[str]:
    """Lines summarising the row statuses of :meth:`CodeToCodeStudy.post_process`,
    with a hint for each status that prevents a comparison."""
    from collections import Counter
    counts = Counter(_status_key(r.get("status", "")) for r in rows)
    lines = [f"[study]   {n:4d} x {k}" for k, n in sorted(counts.items(), key=lambda kv: -kv[1])]
    for start, hint in POST_STATUS_HINTS.items():
        if any(k.startswith(start) for k in counts):
            lines.append(f"[study] '{start}': {hint}")
    if not counts.get("ok"):
        lines.append(f"[study] nothing was compared (study folder {study_dir}).")
    return lines


SUMMARY_COLUMNS = ["assembly", "variant", "condition", "statepoint", "item", "observable",
                   "isotopes", "quantity", "group", "dragon", "serpent", "sigma", "delta",
                   "mean", "rms", "min", "max", "max_abs", "pin_max_abs", "mesh",
                   "normalisation", "factor", "status"]


def _spec_description(spec) -> List[dict]:
    """JSON-able description of the observables (``study.h5`` attribute):
    which pins the Serpent detectors cover (``serpent_pins``, ``None`` =
    all), isotopes, macroscopic rates."""
    return [{"name": o.name, "output": o.dragon_name, "spatial": o.spatial,
             "n_groups": o.n_groups, "isotopes": list(o.isotopes),
             "serpent": list(o.serpent), "serpent_isotopes": list(o.micro_isotopes),
             "macro": list(o.macro), "dragon": o.dragon,
             "serpent_pins": None if o.pins is None else [int(p) for p in o.pins]}
            for o in spec]


def _write_lattice(h5, assembly: str, lattice) -> None:
    """``/<assembly>/lattice``: pin positions, so that maps can be drawn
    from ``study.h5`` alone."""
    import numpy as np
    g = h5.require_group(assembly)
    if "lattice" in g:
        return
    lg = g.create_group("lattice")
    lg["ordered_pins"] = np.array(lattice.ordered_pins, dtype=int)
    lg["positions"] = np.array([(p, i, j) for p, pos in sorted(lattice.positions.items())
                                for (i, j) in pos], dtype=int)
    lg.attrs["shape"] = list(lattice.shape)
    lg.attrs["symmetry"] = lattice.symmetry or ""
    lg.attrs["material"] = json.dumps({str(k): v for k, v in lattice.material.items()})


def _dragon_output(compo, obs) -> str:
    from ..PostTreatment.spec import find_output
    return obs.dragon_name if obs.dragon_name in compo.outputs() else find_output(compo, obs.name)


def _selection(compo, output: str, sp: StudyStatepoint) -> Dict[str, float]:
    """COMPO selection of *sp*: the parameters this output has."""
    have = compo.parameters(output)
    return {k: v for k, v in sp.params.items() if k in have}


def _with_mesh_fallback(fn, *args, **kwargs):
    """Compare on the DRAGON mesh; on the common mesh if the reference grid
    does not refine it (legacy SHEM295 references)."""
    from ..PostTreatment.physics_data import MeshMismatchError
    try:
        return fn(*args, mesh="dragon", **kwargs), "dragon"
    except MeshMismatchError:
        return fn(*args, mesh="common", **kwargs), "common"


def _isotope_source(ref, obs, isotopes, n_pins: int) -> str:
    """Serpent observable of *ref* giving *obs* for these *isotopes* only, so
    that a reference scoring fewer isotopes than the DRAGON edit (e.g. the
    legacy GE14 ones, without U234/U236) still serves the sets it covers."""
    from ..PostTreatment.spec import ComparisonSpec, Observable
    sub = ComparisonSpec([Observable(obs.spatial, obs.bounds_eV, list(isotopes), serpent=("rr",),
                                     dragon=False, pins=obs.pins, tag=obs.tag,
                                     reactions=obs.reactions)])
    return ref.source(sub, obs.name, "rr", n_pins=n_pins)


def _group_rows(row0: dict, stats: List[dict], err, pins, mesh: str) -> List[dict]:
    import numpy as np
    out = []
    for g, st in enumerate(stats):
        e = err[:, g]
        ok = np.isfinite(e)
        i = int(np.nanargmax(np.abs(np.where(ok, e, np.nan)))) if ok.any() else None
        out.append({**row0, "group": g + 1, "mean": st.get("mean"), "rms": st.get("rms"),
                    "min": st.get("min"), "max": st.get("max"),
                    "max_abs": None if i is None else float(abs(e[i])),
                    "pin_max_abs": None if i is None or pins is None else pins[i],
                    "mesh": mesh, "status": "ok"})
    return out


def _keff_observables(spec) -> list:
    return [o for o in spec if o.spatial == "FUEL" and o.n_groups == 1 and o.dragon][:1]


def _pin_observables(spec) -> list:
    """The coarsest PIN observable with Serpent reaction rates (compared)."""
    return sorted((o for o in spec if o.spatial == "PIN" and "rr" in o.serpent and o.dragon),
                  key=lambda o: o.n_groups)[:1]


def _spectrum_observables(spec) -> list:
    return [o for o in spec if o.spatial == "ALL" and "flux" in o.serpent and o.dragon]


def _post_processed_observables(spec) -> List[str]:
    """Names of the observables whose DRAGON outputs post_process reads."""
    return [o.name for o in _keff_observables(spec) + _pin_observables(spec)
            + _spectrum_observables(spec)]


def _macro_source(ref, obs, quantities, n_pins: int) -> str:
    """Serpent observable of *ref* giving the macroscopic *quantities* of
    *obs* (whatever per-isotope responses it has)."""
    from ..PostTreatment.spec import ComparisonSpec, Observable
    sub = ComparisonSpec([Observable(obs.spatial, obs.bounds_eV, list(obs.isotopes),
                                     serpent=("rr",), dragon=False, pins=obs.pins, tag=obs.tag,
                                     macro=tuple(quantities), serpent_isotopes=())])
    return ref.source(sub, obs.name, "rr", n_pins=n_pins)


def _statepoint_normalisation(method: str, compo, ref, serp, spec, lattice,
                              sp: StudyStatepoint, leakage: Sequence[str]):
    """``(Normalisation or None, subset method, note)``. A whole-assembly
    *method* that the spec or the reference cannot provide falls back to
    ``power_subset`` (with the reason in *note*)."""
    from ..PostTreatment.comparison import (GLOBAL_NORMALISATIONS, compute_macro_rates,
                                            global_normalisation)
    if method not in GLOBAL_NORMALISATIONS:
        return None, method, ""
    spatial, q = GLOBAL_NORMALISATIONS[method]
    cands = sorted((o for o in spec if o.spatial == spatial and q in o.macro
                    and "rr" in o.serpent and o.dragon), key=lambda o: o.n_groups)
    reasons = []
    if not cands:
        reasons.append(f"the spec scores no {spatial} '{q}' (global_totals)")
    for o in cands:
        try:
            out = _dragon_output(compo, o)
            src = _macro_source(ref, o, [q], lattice.n_pins)
            cmp, _ = _with_mesh_fallback(compute_macro_rates, compo, out, serp, src,
                                         quantities=[q], lattice=lattice,
                                         sp=_selection(compo, out, sp))
            norm = global_normalisation(method, cmp, lattice.dragon_geometry_fraction)
            if method == "absorption" and leakage:
                norm.note = (f"DRAGON flux with leakage model {','.join(leakage)}: the "
                             "absorption balance includes leakage if the buckling is non-zero")
                warnings.warn(f"{sp.label}: {norm.note}.", stacklevel=3)
            return norm, method, norm.note
        except Exception as exc:          # next candidate, then fallback
            reasons.append(f"{o.name}: {type(exc).__name__}: {exc}")
    return None, "power_subset", f"fallback to power_subset ({'; '.join(reasons)})"


def _compare_statepoint(compo, ref, spec, lattice, sp: StudyStatepoint, library: str,
                        isotope_sets, normalisation: str, row0: dict, grp,
                        leakage: Sequence[str] = ()) -> List[dict]:
    import numpy as np
    from ..PostTreatment.comparison import (compare_keff, compare_spectra, compute_macro_rates,
                                            compute_pin_rates)
    rows: List[dict] = []
    serp = ref.run()
    n_pins = lattice.n_pins

    def failed(item, obs, exc):
        rows.append({**row0, "item": item, "observable": obs,
                     "status": f"error: {type(exc).__name__}: {exc}"})

    # keff
    for o in _keff_observables(spec):
        try:
            out = _dragon_output(compo, o)
            k = compare_keff(compo, out, serp, _selection(compo, out, sp))
            rows.append({**row0, "item": "keff", "observable": out, "dragon": k.dragon,
                         "serpent": k.serpent, "sigma": k.sigma_pcm, "delta": k.delta_pcm,
                         "status": "ok"})
            if grp is not None:
                g = grp.require_group("keff")
                for a in ("dragon", "serpent", "sigma_pcm", "delta_pcm"):
                    g.attrs[a] = getattr(k, a)
                g.attrs["estimator"] = k.estimator
                g.attrs["output"] = out
        except Exception as exc:
            failed("keff", o.name, exc)

    # normalisation: one factor per statepoint for every rate comparison
    norm, subset, note = _statepoint_normalisation(normalisation, compo, ref, serp, spec,
                                                   lattice, sp, leakage)
    factor = None if norm is None else norm.factor
    used = normalisation if norm is not None else subset
    nrow = {**row0, "item": "normalisation", "quantity": normalisation, "normalisation": used,
            "status": "ok" if not note else note}
    if norm is not None:
        nrow.update(observable=norm.output, dragon=norm.dragon_total, serpent=norm.serpent_total,
                    sigma=100.0 * norm.serpent_rel_err, factor=norm.factor)
    rows.append(nrow)
    if grp is not None:
        g = grp.require_group("normalisation")
        g.attrs["requested"] = normalisation
        g.attrs["method"] = used
        g.attrs["note"] = note
        if norm is not None:
            for a in ("factor", "dragon_total", "serpent_total", "serpent_rel_err"):
                g.attrs[a] = getattr(norm, a)
            g.attrs["output"] = norm.output
            g.attrs["observable"] = norm.observable

    # macroscopic rates without a whole-assembly factor: shape only
    # (pin_average) or the total fission of the compared pins (default)
    m_method = "pin_average" if used == "pin_average" else None

    # pin rates on the coarsest PIN observable with Serpent reaction rates
    for o in _pin_observables(spec):
        try:
            out = _dragon_output(compo, o)
            sel = _selection(compo, out, sp)
        except Exception as exc:
            failed("pin_rates", o.name, exc)
            continue
        src = None
        if o.macro:
            try:
                src = _macro_source(ref, o, o.macro, n_pins)
            except KeyError as exc:          # e.g. legacy references: no 'void' responses
                rows.append({**row0, "item": "macro_rates", "observable": out,
                             "status": f"not scored by the reference: {exc}"})
        if src is not None:
            try:
                cmp, mesh = _with_mesh_fallback(compute_macro_rates, compo, out, serp, src,
                                                quantities=list(o.macro), lattice=lattice, sp=sel)
                for q in cmp.quantities:
                    err = cmp.errors(q, m_method, factor)
                    k = factor if factor is not None else cmp.normalisation_factor(m_method, q)
                    r0 = {**row0, "item": "macro_rates", "observable": out, "isotopes": "all",
                          "quantity": q, "normalisation": used, "factor": k}
                    rows += _group_rows(r0, cmp.stats(q, m_method, factor), err,
                                        cmp.regions, mesh)
                    if grp is not None:
                        g = grp.require_group(f"macro_rates/{o.name}/{q}")
                        g["dragon"], g["serpent"] = cmp.dragon[q], cmp.serpent[q]
                        g["serpent_err"], g["errors"] = cmp.serpent_err[q], err
                        g.attrs["pins"] = [int(p) for p in cmp.regions]
                        g.attrs["bounds_eV"] = cmp.bounds_eV
                        g.attrs["normalisation"] = used
                        g.attrs["factor"] = k
            except Exception as exc:
                failed("macro_rates", o.name, exc)
        if not o.micro_isotopes:
            continue
        for isos in isotope_sets:
            name = "+".join(isos)
            try:
                src = _isotope_source(ref, o, isos, n_pins)
                cmp, mesh = _with_mesh_fallback(compute_pin_rates, compo, out, serp, src,
                                                list(isos), lattice, library, sp=sel)
                quantities = ["absorption"] + (["fission", "fission_over_absorption"]
                                               if cmp.has_fission else [])
                for q in quantities:
                    err = cmp.errors(q, subset, factor)
                    k = (None if q == "fission_over_absorption" else
                         factor if factor is not None else cmp.normalisation_factor(subset, q))
                    r0 = {**row0, "item": "pin_rates", "observable": out, "isotopes": name,
                          "quantity": q, "normalisation": used, "factor": k}
                    rows += _group_rows(r0, cmp.stats(q, subset, factor), err, cmp.pins, mesh)
                    if grp is not None:
                        g = grp.require_group(f"pin_rates/{o.name}/{name}/{q}")
                        g["dragon"], g["serpent"] = cmp.dragon.get(q), cmp.serpent.get(q)
                        g["errors"] = err
                        g.attrs["pins"] = list(cmp.pins)
                        g.attrs["bounds_eV"] = cmp.bounds_eV
                        g.attrs["normalisation"] = used
                        if k is not None:
                            g.attrs["factor"] = k
            except Exception as exc:
                failed("pin_rates", f"{o.name} {name}", exc)

    # spectra of the ALL flux observables
    for o in _spectrum_observables(spec):
        try:
            out = _dragon_output(compo, o)
            src = ref.source(spec, o.name, "flux")
            cmp, mesh = _with_mesh_fallback(compare_spectra, compo, out, serp, src,
                                            sp=_selection(compo, out, sp))
            e = cmp.errors()[0]
            ok = np.isfinite(e)
            rows.append({**row0, "item": "spectrum", "observable": out, "group": "all",
                         "mean": float(np.mean(e[ok])), "rms": float(np.sqrt(np.mean(e[ok] ** 2))),
                         "min": float(np.min(e[ok])), "max": float(np.max(e[ok])),
                         "max_abs": float(np.max(np.abs(e[ok]))), "mesh": mesh, "status": "ok"})
            if grp is not None:
                g = grp.require_group(f"spectra/{o.name}")
                g["dragon"], g["serpent"] = cmp.dragon[0], cmp.serpent[0]
                g["serpent_rel_err"], g["errors"] = cmp.serpent_rel_err[0], e
                g.attrs["bounds_eV"] = cmp.bounds_eV
        except Exception as exc:
            failed("spectrum", o.name, exc)
    return rows


def _write_summary(rows: List[dict], out: Path) -> None:
    import csv
    with open(out / "summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=SUMMARY_COLUMNS, delimiter=";", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in SUMMARY_COLUMNS})
    (out / "summary.json").write_text(json.dumps(_plain(rows), indent=1, default=str))


# ─────────────────────────────────────────────────────────────────────────────
# Command line
# ─────────────────────────────────────────────────────────────────────────────


def print_variables(table: Mapping[str, Mapping[str, Any]]) -> None:
    """Print ``resolve_study_variables`` output: name, value, source."""
    if not table:
        print("(no variables)")
        return
    w = max(len(n) for n in table) + 1
    for n, r in table.items():
        flag = "*" if r.get("required") else " "
        value = "<MISSING>" if r["value"] is None else r["value"]
        print(f"{flag}{n:<{w}} {value}\n {'':<{w}} <- {r['source']}"
              + (f"  [{r['description']}]" if r.get("description") else ""))
    print("(* = listed under 'requires:')")


def main(argv: Optional[Sequence[str]] = None) -> int:
    import argparse
    ap = argparse.ArgumentParser(
        prog="python -m starterDD.Workflow",
        description="Generate / run the DRAGON cases of a code-to-code study, write its "
                    "Serpent2 references, post-process.")
    ap.add_argument("study_yaml")
    ap.add_argument("command", choices=["status", "vars", "tdt", "generate", "run", "serpent",
                                        "run-serpent", "import-serpent", "import-dragon",
                                        "check", "post", "figures", "manifest"])
    ap.add_argument("--assembly", action="append", help="repeat to select several")
    ap.add_argument("--variant", action="append")
    ap.add_argument("--condition", action="append")
    ap.add_argument("--statepoint", action="append",
                    help="run-serpent: statepoint label (repeat), e.g. HFP_40")
    ap.add_argument("--threads", type=int, default=None,
                    help="OpenMP threads of DRAGON (run) or Serpent2 (run-serpent)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--force", action="store_true", help="re-generate / re-run / overwrite")
    ap.add_argument("--generate", action="store_true",
                    help="tdt: generate the missing files with glow (in SALOME); with "
                         "--dry-run, list them")
    study_opt = ap.add_mutually_exclusive_group()
    study_opt.add_argument("--keep-study", dest="keep_study", action="store_true", default=None,
                           help="tdt --generate: keep the geometries in the SALOME study to "
                                "inspect them (default with the graphical interface)")
    study_opt.add_argument("--clear-study", dest="keep_study", action="store_false",
                           help="tdt --generate: clear the SALOME study after each file to "
                                "free the memory (default without interface)")
    ap.add_argument("--into", default=None, metavar="DIR",
                    help="tdt --generate: generate every file in DIR and compare with the "
                         "current ones")
    ap.add_argument("--set", action="append", default=[], metavar="VAR=VALUE",
                    help="value of a ${VAR} of the study file")
    ap.add_argument("--site", default=None, metavar="PATH",
                    help=f"site file of machine paths (default ${SITE_ENV}, else "
                         f"{DEFAULT_SITE_FILE}); 'none' for no site file")
    ap.add_argument("--from", dest="imports", default=None, metavar="FILE",
                    help="import-serpent / import-dragon: file listing the existing runs "
                         "(template docs/imports.example.yaml); default the study file's "
                         "'import:' blocks")
    a = ap.parse_args(argv)
    if a.imports and a.command not in ("import-serpent", "import-dragon"):
        ap.error("--from is for import-serpent and import-dragon")
    if a.generate and a.command != "tdt":
        ap.error("--generate is for tdt")
    if a.into and not a.generate:
        ap.error("--into is for tdt --generate")
    if a.keep_study is not None and not a.generate:
        ap.error("--keep-study and --clear-study are for tdt --generate")
    variables = dict(s.split("=", 1) for s in a.set)
    site = False if a.site in ("none", "") else a.site
    if a.command == "vars":
        table = resolve_study_variables(a.study_yaml, variables, site=site)
        print_variables(table)
        return 1 if any(r["source"] == "missing" for r in table.values()) else 0
    study = CodeToCodeStudy.from_yaml(a.study_yaml, variables=variables, site=site,
                                      codes=a.command != "tdt")
    sel = dict(assemblies=a.assembly, variants=a.variant, conditions=a.condition)
    if a.generate:
        try:
            study.generate_tdt_files(force=a.force, into=a.into, dry_run=a.dry_run,
                                     keep_study=a.keep_study, **sel)
        except (ImportError, ValueError) as exc:
            print(exc)
            return 1
        return 0
    if a.command == "tdt":
        return 0 if study.print_tdt_files(**sel) else 1
    if a.command == "status":
        study.print_status()
    elif a.command == "generate":
        study.generate(force=a.force, **sel)
    elif a.command == "run":
        res = study.run_dragon(num_threads=a.threads, dry_run=a.dry_run, force=a.force, **sel)
        return 0 if all(v in ("completed", "dry_run", "skipped") for v in res.values()) else 1
    elif a.command == "serpent":
        study.write_serpent_references(assemblies=a.assembly, conditions=a.condition,
                                       overwrite=a.force)
    elif a.command == "run-serpent":
        res = study.run_serpent(num_threads=a.threads, dry_run=a.dry_run, force=a.force,
                                assemblies=a.assembly, conditions=a.condition,
                                statepoints=a.statepoint)
        return 0 if res and all(v in ("completed", "dry_run", "skipped") for v in res.values()) else 1
    elif a.command in ("import-serpent", "import-dragon"):
        serpent = a.command == "import-serpent"
        try:
            if a.imports:
                study.load_imports(a.imports, variables=variables, site=site)
            if not (study.serpent_imports if serpent else study.dragon_imports):
                print(f"No existing run listed: {a.command} --from FILE "
                      "(template docs/imports.example.yaml).")
                return 1
            if serpent:
                study.import_serpent_references(overwrite=a.force)
            else:
                study.import_dragon_runs(force=a.force)
        except (FileNotFoundError, StudyVariableError) as exc:
            print(exc)
            return 1
    elif a.command == "figures":
        try:
            written = study.figures()
        except FileNotFoundError as exc:
            print(exc)
            return 1
        for f in written:
            print(f)
        return 0 if written else 1
    elif a.command == "check":
        problems = study.check_references(**sel)
        for k, v in problems.items():
            print(f"{k}: {v}")
        print("all references cover their cases" if not problems else f"{len(problems)} problem(s)")
    elif a.command == "post":
        study.post_process(**sel)
    elif a.command == "manifest":
        print(study.write_manifest())
    return 0


__all__ = ["CodeToCodeStudy", "StudyAssembly", "StudyVariant", "StudyCondition",
           "StudyStatepoint", "StudyCase", "case_statepoints", "spec_from_config",
           "DEFAULT_DRAGLIBS", "MANIFEST_FILE", "CASE_FILE", "SUMMARY_COLUMNS", "main",
           "SERPENT_EXEC_VAR", "DRAGON_EXEC_VAR",
           "resolve_study_variables", "site_file_path", "local_overlay_path",
           "print_variables", "SITE_ENV", "DEFAULT_SITE_FILE"]
