# PFJ-FEA

Automated pipeline for patient-specific finite element models of the **patellofemoral
joint**. From the segmented femur, patella, tibia and cartilage it:
* builds a run-ready Abaqus/Explicit model of a squat from 0 to 90° of knee flexion;
* runs it;
* extracts the contact results as CSV files.

Everything except Abaqus is Python; no manual Abaqus/CAE, Cubit or MATLAB work is needed.

**Step-by-step procedure: [Detailed SOP.md](Detailed%20SOP.md).**

## With or without MRI landmark points
The patellar tendon and the quadriceps (VI) are attached at 4 landmark rows. They can be:
* **A.** picked on the patient's **MRI** in 3D Slicer, so the soft-tissue attachments are
  patient-specific; or
* **B.** placed **on the segmentations** with the built-in 3D point picker
  (`python -m pfj pick`), starting from automatic proposals. No MRI is needed, but the
  soft-tissue attachments then follow fixed rules and are only approximately
  patient-specific.

The contact results depend strongly on these attachments, so use one option for a whole
study and report which one (see the SOP).

## What the pipeline does

| Step | Command | Replaces (manual workflow) |
|---|---|---|
| Landmark points (option B) | `pick` | 3D Slicer on the MRI |
| Hexahedral meshes of bone + cartilage | `sculpt` | Coreform Cubit GUI + Sculpt by hand |
| Soft tissue (patellar tendon + VI) | inside `build` | MATLAB script |
| Model assembly: parts, rigid bodies, mass and inertia, femur coordinate system, MPFL, tibial plane, contact, steps, loads, outputs | `build` | Abaqus/CAE, 1–2 h of clicking |
| Run | `run` | Abaqus job submission |
| Results as CSV files | `post` | extraction scripts by hand |
| TTO model (tendon insertion 10 mm anterior) | `--variants TTO` | a second manual model |

Only the segmentation (and, for option A, the MRI landmark points) stays manual.

## Install (once, on the computer with Abaqus)
```
git clone https://github.com/carolinahaboba/PFJ-FEA.git
cd PFJ-FEA
python -m pip install -r requirements.txt
python -m pip install pyvista            (optional: point picker)
```
Python ≥ 3.8 (not the Abaqus Python, which is used automatically for the extraction).
Needs Abaqus (command `abq2024`) and Coreform Sculpt; both can be changed in `pfj/config.py`.

## Quick start
The patient folder holds the STL files `<name>_FEM-B.stl`, `_FEM-C`, `_PAT-B`, `_PAT-C`,
`_TIB-B` (and, for option A, the point folders `RF`, `INFPAT`, `SUPPAT`, `TIBTUB`).
```
python -m pfj pick   "<patient folder path>"     (option B only)
python -m pfj sculpt "<patient folder path>"
python -m pfj build  "<patient folder path>"     (asks LEFT/RIGHT once; check pfj_out\NoTTO\qc_model.png)
python -m pfj run    "<patient folder path>"
python -m pfj post   "<patient folder path>"     (CSV files in pfj_out\NoTTO\OUT)
```
`python -m pfj all "<patient folder path 1>" "<patient folder path 2>" ...` builds, runs and
extracts several patients in a row.

## Post-processing
`post` ends with generic CSV files (columns: [docs/OUTPUT_CSV.md](docs/OUTPUT_CSV.md)). The
Rush analyses are in a separate repository, **PFJ-FEA-RushPostProcessing**:
* 3 × 3 grids on the patella and the trochlea;
* tables per frame and per 15° band;
* GIF and 15° window figures;
* comparisons between models.

## Documentation
* [Detailed SOP.md](Detailed%20SOP.md) – procedure, from installation to results.
* [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md) – known Abaqus errors, why they happen,
  and the fix commands.
* [docs/OUTPUT_CSV.md](docs/OUTPUT_CSV.md) – the CSV files.
* [docs/AUTOMATION_RULES.md](docs/AUTOMATION_RULES.md) – how each manual step became a rule.
* [docs/MATLAB_PORT_NOTES.md](docs/MATLAB_PORT_NOTES.md) – the soft-tissue construction.

## Patient data
This repository is public and contains code only. `.gitignore` blocks STL, point, mesh,
model, result and image files, so patient data stays on the lab computers. The only data
file tracked is `pfj/data/template.inp`, which holds materials and amplitudes and no patient
data.

## Layout
```
pfj/              Python package (no Abaqus needed)
  io.py             STL / point / mesh readers
  soft_tissue.py    patellar tendon + VI, tibial plane points
  mesh.py           bone / cartilage parts, surfaces, mass properties
  landmarks.py      femur coordinate system, MPFL nodes, tibial plane
  assemble.py       writes the Abaqus job
  pipeline.py       build, QC figure, report
  picker.py         3D landmark picker
  troubleshoot.py   fix tools for failing jobs
  match_manual.py   validation against a model built by hand
  data/template.inp
abaqus/           scripts run with Abaqus Python (result extraction, inp -> cae)
tests/            validation against a hand-built model
```

## Contact
Errors, questions or suggestions: Carolina Haboba, carolina.haboba@hotmail.com, or open an
issue on GitHub.
