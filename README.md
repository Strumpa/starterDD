### starterDD
## A starter pack for Donjon&Dragon : deterministic neutron transport open-source codes
## Dragon and Donjon are part of the Version5 environment developed at Polytechnique Montréal and hosted on the OECD/NEA gitlab : https://git.oecd-nea.org/dragon/5.1 [1]


## StarterDD is :
A python package aiming to provide a user-friendly experience for Dragon and Donjon users. 
## The main modules are : 
- DDModel : allows users to define an Donjon&Dragon model based on an input yaml file
    - The Dragon model handles fuel regions sub-divisions for self-shielding problems, physical property assignment and isotopic library definition in CLE-2000 format.
    - The Donjon model allows to build 3D cartesian core geometries from a 2D core layout and associated axial layout descriptors provided in YAML format.
    - The DragonCalculationScheme model allows to create CalculationSteps and associate a SECTORIZED geometry to the DragonModel's TECHNOLOGICAL geometry based on selected discretization options.
- GeometryBuilder : uses the GLOW application developed by newcleo, available at https://github.com/newcleo-dev-team/glow for surface element geometry definition of complex lattice geometries [2].
    - Support for rounded corner BWR assemblies.
    - Support for control crosses.

- InterfaceToDD : allows users to interface the starterDD functionalities to the Version5 (Donjon&Dragon) environment. As of 16/03/2026 Dragon can be executed directly from starterDD. 
    - Specify a path to a Dragon executable in file or as a "dragon_exec" (or "DRAGON_EXEC") environment variable,
    - Specify a path to draglibs, zipped or unzipped, in file or as a "DRAGLIBS_DIR" (or "DRAGLIB_DIR", "DRAGLIBS") environment variable,
    - Execute the Dragon case and save time stamped results.
    - Supported calculation schemes : 1 level (self-shielding + flux) and 2 levels (self-shielding + first level flux, condensation with optional SPH correction, second level flux). Flux steps can use IC, CP or MOC. Several statepoints (temperatures, coolant densities) can be calculated in one COMPO.
    - Export the same model to Serpent2 and run it.

- PostTreatment : reads Dragon COMPOs and Serpent2 outputs and compares them (keff, reaction rates per pin, spectra).

- Workflow : code-to-code studies over several assemblies, calculation schemes and statepoints, described in one YAML file. Run with `python -m starterDD.Workflow STUDY.yaml <command>`.

# To install starterDD 

- git clone https://github.com/Strumpa/starterDD.git
- cd starterDD
- pip install .
- optional : `pip install ".[post]"` for post-treatment (h5py, matplotlib), `pip install ".[docs]"` to build the documentation

Machine paths (executables, nuclear data) used by the studies go into `~/.config/starterDD/site.yaml`, see docs/site.example.yaml.

# To build the documentation 
- cd docs
- make html

# To open the documentation : 
open ``_build/html/index.html`` in your browser
or use one of the following commands: 
- python -m http.server --directory _build/html/
- sphinx-autobuild . ./_build/html

# To run tests
pytest

# Examples

Examples are available in the tutorials/ folder
- simple_4x4_minicore : simple CoreModel with 4x4 2D layout consisting of 3 different assembly types, defined by 3 axial layouts.
- simple_AT10_1/2L_pincell_compo : single AT10 fuel pin example for Dragon COMPO generation with 1 or 2 levels schemes. 
- AT10_4x4_mix_splitting, AT10_4x4_no_mix_splitting : 2 levels scheme on an AT10 4x4 sub-assembly, with and without a change of mix numbering between the levels.
- simple_GE14_1L_scheme : GE14 DOM assembly from BWR Progression Problems [3], geometry built with glow. Example 1L level flux scheme with IC self-shielding and MOC flux scheme on the fine energy mesh.
- simplified_GE14_model : simplified GE14 model adapted from BWR Progression Problems [3]
- AT10_4x4_code_to_code : small Dragon / Serpent2 study, AT10 4x4 sub-assembly at 0, 40 and 80 % void.
- code_to_code_study : Dragon / Serpent2 study of the GE14 lattices (DOM, DOM-C, VAN). Existing runs can be imported, see docs/imports.example.yaml.
- post_treatment_code_to_code : post-treatment of existing Dragon and Serpent2 results.

# References
- [1] DRAGON5 and DONJON5, the contribution of École Polytechnique de Montréal to the SALOME platform, A. Hébert (2014). Available at  https://git.oecd-nea.org/dragon/5.1
- [2] GLOW by Davide Manzione and Daniele Tomatis : Open source Geometry Layout Oriented Workflow developed by newcleo. Available at https://github.com/newcleo-dev-team/glow 
- [3] Chase Lawing, Scott Palmtag, and Mehdi Asgari, "BWR Progression Problems," Oak Ridge National Laboratory, ORNL/TM-2020/1792 (Sept 2021). Data available at https://github.com/cdlawing1/BWRProgressionProblemInputs 


## To be implemented [11/12/2026] : 
- full "abstract" reactor model to support multi-physics.
- full reactor database creation with DRAGON to support DONJON full core calculations : need to implement support for burnup calculations.
- Support for colorsets / minicore 2D geometries for Dragon.
- python to CLE-2000 generator for Donjon : create a full Donjon case from the python model (done for Dragon). 
