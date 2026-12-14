# GE14 TDT files

Geometry files read by Dragon (SALT:) for the GE14 study
`data/BWRProgressionProblems/GE14_inputs/STUDIES/GE14_2L_PT3x3_IC3x3_6x6_HZP_HFP.yaml`.
They are committed so that the study runs without glow and SALOME.

| Folder | Geometry (`GE14_inputs/ASSEMBLY/`) | Scheme (`GE14_inputs/STUDIES/schemes/`) |
|---|---|---|
| `GE14_DOM` | `GEOM_GE14_DOM_DIAG.yaml` | `CALC_SCHEME_2L_PT_3x3_IC_3x3_6x6_DOM.yaml` |
| `GE14_DOM-C` | `GEOM_GE14_DOM-C_DIAG.yaml` | `CALC_SCHEME_2L_PT_3x3_IC_3x3_6x6_DOM-C.yaml` |
| `GE14_VAN` | `GEOM_GE14_VAN_DIAG.yaml` | `CALC_SCHEME_2L_PT_3x3_IC_3x3_6x6_VAN.yaml` |

One file per calculation step, named
`<case name>_<tdt_file_id>_<spatial method>_<tracking>[_MACRO].dat`:
`SSH_3x3` (self-shielding), `FLUXL1_3x3_6x6` (first level flux), `FLUXL2_...`
(second level flux). They do not depend on temperatures or void fraction: both
conditions use the same files.

Generated on 2026-12-12 with glow in SALOME. Changing the geometry, the radii,
the sectorization or the macros of a step requires new files. With another glow
version, the elements may come in a different order for the same geometry.

Each file has a record, `<file>.yaml`: the geometry and the parameters that it was
made for, and the glow version. `python -m starterDD.Workflow STUDY.yaml tdt` uses
it to check the files against the schemes. To generate files, see
`tutorials/generate_tdt_files.py`.

`SHA256SUMS` lists the checksums: `sha256sum -c SHA256SUMS`.
