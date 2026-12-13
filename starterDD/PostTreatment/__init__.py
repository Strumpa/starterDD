"""PostTreatment module - post-treatment of Dragon cases and comparison with
Serpent2.

Readers and data:

- :mod:`.pylcm`: LCM objects (ASCII parser, path access, HDF5 cache).
- :mod:`.compo_reader`: statepoint-aware MULTICOMPO reader.
- :mod:`.serpent_reader`: Serpent2 det0/res/input readers and detector
  manifests (including manifests inferred from legacy inputs).
- :mod:`.physics_data`: reactions, Q-values, energy meshes, condensation.

Comparison:

- :mod:`.spec`: the compared observables, from which the DRAGON outputs and
  the Serpent2 detectors are derived.
- :mod:`.references`: registry of Serpent2 references, one per statepoint.
- :mod:`.lattice_maps`: pin positions, multiplicities and 2D maps.
- :mod:`.comparison`: keff, pin rates, macroscopic rates, spectra and their
  normalisation.
- :mod:`.plotting`: figures of the comparison objects (needs matplotlib).

Legacy results:

- :mod:`.reports`: files of the original GE14 analysis driver.
- :mod:`.compo_repair`: repair of COMPOs with permuted parameter names.

Whole studies (both codes, several cases): :mod:`starterDD.Workflow`.
"""

from .pylcm import Pylcm, LcmChars, LcmH5
from .compo_reader import CompoReader, Statepoint, StatepointError, open_compo
from .serpent_reader import (
    DetectorManifest,
    ManifestEntry,
    PinResolver,
    SerpentRun,
    Tally,
    parse_serpent_input,
    read_det,
    read_res,
)
from . import physics_data
from .lattice_maps import PinLattice
from .comparison import (
    KeffComparison, PinRateComparison, SpectrumComparison,
    compare_keff, compare_spectra, compute_pin_rates,
    MacroRateComparison, compute_macro_rates,
    Normalisation, NormalisationError, global_normalisation,
)
from .spec import ComparisonSpec, Observable, find_output
from .references import ReferenceRegistry, SerpentReference, ReferenceCoverageError

# Figures: ``from starterDD.PostTreatment import plotting`` (needs matplotlib).

__all__ = [
    "PinLattice", "KeffComparison", "PinRateComparison", "SpectrumComparison",
    "compare_keff", "compare_spectra", "compute_pin_rates",
    "Pylcm", "LcmChars", "LcmH5",
    "CompoReader", "Statepoint", "StatepointError", "open_compo",
    "DetectorManifest", "ManifestEntry", "PinResolver", "SerpentRun", "Tally",
    "parse_serpent_input", "read_det", "read_res",
    "physics_data",
    "ComparisonSpec", "Observable", "find_output",
    "MacroRateComparison", "compute_macro_rates",
    "Normalisation", "NormalisationError", "global_normalisation",
    "ReferenceRegistry", "SerpentReference", "ReferenceCoverageError",
]
