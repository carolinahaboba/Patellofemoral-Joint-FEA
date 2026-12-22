# The patient settings file `pfj_case.yaml`

Every patient folder gets a small text file `pfj_case.yaml`. It holds the settings of that
patient that differ from the defaults. The first `build` creates it with the knee side; some
commands add lines to it (`pick`, `fixsurface`, `fix-penetration`). You can also edit it
with Notepad.

Rules for editing:
* Indent with **2 spaces** per level, never with tabs.
* A section (e.g. `abaqus:`) appears only once. Add new lines under the existing one.
* Lists are written in square brackets: `[6, 0, 3]`.
* **Delete a line to go back to the default.**

A typical file:
```
side: R          # L or R
points:
  RF: picked_points/RF
  INFPAT: picked_points/INFPAT
  SUPPAT: picked_points/SUPPAT
  TIBTUB: picked_points/TIBTUB
soft_tissue:
  geometry: points
abaqus:
  double_precision: true
```

## Patient

| Setting | Default | Meaning |
|---|---|---|
| `side: L` / `side: R` | asked at the first `build` | knee side. Medial and lateral (MPFL side, internal/external rotation sign) follow from it. |
| `id: "123456"` | the STL name before `_FEM-B` / `_FEMB` | model name: `Job-<id>` |
| `variants: [NoTTO, TTO]` | `[NoTTO]` | which models `build` / `run` / `post` / `all` make for this patient |

## Landmark points

| Setting | Default | Meaning |
|---|---|---|
| `points:` → `RF:`, `INFPAT:`, `SUPPAT:`, `TIBTUB:` | the folders `RF`, `INFPAT`, `SUPPAT`, `TIBTUB` | where the landmark points are. `pick` sets these to `picked_points/...`. Delete them to go back to the 3D Slicer folders. |
| `soft_tissue:` → `geometry: points` | `stm` | `points`: tendon and quadriceps membrane start and end exactly on the landmark rows (set by `pick`). `stm`: the original construction, where the points steer the structures. |
| `points_source: proposal` | `folders` | use the automatic landmark proposals instead of point folders (as in the `AutoPoints` variant) |
| `picking:` → `rf_anterior: 13` etc. | see `pfj/picker.py` | distances used by the automatic landmark proposals |

## Model

| Setting | Default | Meaning |
|---|---|---|
| `soft_tissue:` → `tto_anterior_mm: 10` | `0` | tendon insertion moved anteriorly (what the `TTO` variant does) |
| `femur_csys:` → `medial_epicondyle: [x, y, z]`, `lateral_epicondyle: [x, y, z]` | automatic | epicondyles given by hand (scan coordinates, mm) instead of the automatic search |
| `femur_csys:` → `epicondyle_min_cart_dist: 3` | `3` | epicondyles are searched only on bone at least this far (mm) from the cartilage |
| `plane:` → `gap: 0.2` | `0` | gap (mm) between the tibial plane and the femoral cartilage at the start |
| `plane:` → `method: stm` | `condyles` | `condyles`: tangent to both condyles, level front-to-back. `stm`: the older 3-point plane. |
| `mpfl:` → `femur_point: [x, y, z]`, `patella_point: [x, y, z]` | medial epicondyle / medial patella border | MPFL attachments given by hand (the nearest mesh nodes are used) |
| `mpfl:` → `n_wires: 3`, `spacing: 1.75` | `3`, `1.75` mm | number of MPFL wires and their spacing |
| `loads:` → `quad_connector_force`, `mpfl_connector_force`, `tibia_force` | `-3`, `-3`, `50` | loads of the quadriceps and MPFL connectors and of the tibia |

## Running Abaqus

| Setting | Default | Meaning |
|---|---|---|
| `abaqus:` → `double_precision: false` | `true` | `false` = single precision Abaqus/Explicit run (default: double, see README, section 3.5) |
| `abaqus:` → `cpus: 8` | `18` | default number of CPUs (the CPU question at `run` still overrides it) |
| `abaqus:` → `command: abq2023` | `abq2024` | Abaqus command on this computer |

## Troubleshooting (written by the fix commands)

| Setting | Written by | Meaning |
|---|---|---|
| `mesh:` → `repair_articular: true` | `fixsurface` | pinched spots of the articular cartilage surface are left out of the contact surface |
| `patella:` → `translate: [x, y, z]` | `fix-penetration` | patella moved (mm) so that it does not start inside the femoral cartilage |

`fix-condyles` and `fix-pfcartilage` change the cartilage STL files instead (originals in
`troubleshoot_backup\`). See [TROUBLESHOOTING.md](TROUBLESHOOTING.md).

## Validation against a hand-built model

| Setting | Meaning |
|---|---|
| `soft_tissue:` → `from_inp: "<job .inp>"` | patellar tendon and quadriceps membrane nodes taken from that job |
| `mesh:` → `from_inp: "<job .inp>"` | femur and patella meshes (cartilage hexes + bone shells) taken from that job instead of the Sculpt meshes, so both models have the same mesh. The articular contact surfaces (`CARTILAGEART`) are taken from that job as well, face by face, when it has them. The bone volume for the mass is the volume inside the bone shells |

| `rigid:` → `femur:` / `patella:` `{rp, mass, inertia}` | reference point, mass and rotary inertia `[I11, I22, I33, I12, I13, I23]` as in that job (default: computed from the mesh, reference point at the centre of mass); `tibia: {rp}` = the tibia rigid-body reference node (default: tibia centroid) |
| `steps:` → `mass_scaling_dt_steps: [dt1, dt2, dt3]` | mass-scaling time step of each step (default: `mass_scaling_dt` for all) |
| `loads:` → `tibia_force_step: 3` | step in which the tibia load starts (default 1, tibia transl) |
| `loads:` → `quad_connector_amplitude`, `mpfl_connector_amplitude` | amplitude of the connector loads (default none) |
| `amplitudes_extra:` | amplitudes of that job that the template does not have (`name`, `options`, `values`) |
| `friction:` | friction coefficient per interaction property, e.g. `{IntProp-1: 0.0001}` (default: the template's values) |

All of these are written by the cohort tool of PFJ-FEA-GridPostProcessing (private companion repository) for model B.

## Variants

A variant is a second model of the same patient with some settings changed. Its results go
to `pfj_out\<variant name>\`. Built-in variants: `NoTTO` (the normal model), `TTO`,
`AutoPoints`. Define your own under `variant_defs:`, for example a single-precision copy:
```
variant_defs:
  Single:
    abaqus:
      double_precision: false
```
then `python -m pfj all "<patient folder path>" --variants Single`.

All defaults are in `pfj/config.py`.
