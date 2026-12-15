# PFJ-FEA

[![tests](https://github.com/carolinahaboba/Patellofemoral-Joint-FEA/actions/workflows/tests.yml/badge.svg)](https://github.com/carolinahaboba/Patellofemoral-Joint-FEA/actions/workflows/tests.yml)
[![licence: MIT](https://img.shields.io/badge/licence-MIT-green)](LICENSE)
![version](https://img.shields.io/badge/version-1.0.0-blue)
![python](https://img.shields.io/badge/python-3.8%2B-blue)

**Automated patient-specific finite element models of the patellofemoral joint.**

PFJ-FEA turns the segmented bones and cartilage of a knee into a run-ready Abaqus/Explicit
model of a squat (0–90° of knee flexion), runs it, and extracts the patellofemoral contact
mechanics. It does this with a few commands, without manual work in Abaqus/CAE, Cubit or
MATLAB.

<p align="center">
  <img src="docs/workflow.svg" alt="PFJ-FEA workflow: patient inputs, landmarks in 3D, hexahedral meshes, model assembly, Abaqus simulation, contact results" width="900">
</p>

**Contents:** [Highlights](#highlights) · [Verification](#verification) ·
[Requirements](#requirements) · [Quick start](#quick-start) ·
[Procedure](#procedure-step-by-step) · [Troubleshooting](#7-troubleshooting) ·
[Documentation](#documentation) · [Related repositories](#related-repositories) ·
[Contact](#contact)

## Highlights

* **End to end:** from segmentation (STL) to contact results (CSV) in five commands:
  `pick`, `sculpt`, `build`, `run`, `post`.
* **Patient-specific geometry:** hexahedral bone and cartilage meshes (Coreform Sculpt),
  rigid bodies with their own mass and inertia, and a femur coordinate system from the bony
  epicondyles.
* **Soft tissue:** patellar tendon and quadriceps membrane, plus the medial patellofemoral
  ligament (MPFL). If an MRI with good sequence quality is available, the attachment
  landmarks can be picked on it and used directly. Otherwise they are placed on the
  segmentations with the built-in 3D picker, so no MRI is needed.
* **Quality control:** a QC image and a build report for every model, and plausibility
  warnings for unusual geometry.
* **Troubleshooting tools:** commands for the typical failures of explicit contact models
  (pinched cartilage surfaces, distorted elements, initial penetration).
* **Model variants:** e.g. a tibial tubercle osteotomy (TTO) model of the same knee, built
  and run the same way.

## Verification

The pipeline was built from a manual workflow (segmentation → MATLAB → Cubit → Abaqus/CAE),
which had been validated against cadaver experiments (Haboba, Turinske et al., in
submission; contact: carolina.haboba@hotmail.com). It was checked against models of the same
knees built by hand:

* **Same inputs, same model, same outputs:** when the pipeline is given the choices made by
  hand (soft tissue, femur axes, tibial plane, MPFL), it reproduces the hand-built model. The
  0–90° means of contact force, area, mean, p95 and maximum pressure agree within 1 %, every
  15° window within 5 %, and the curves correlate with r ≥ 0.96.
* **Soft tissue:** identical to the original MATLAB implementation (node positions within
  0.0001 mm).
* **Mass properties and reference points:** identical to the hand-built models.

The comparisons also showed that the contact results are sensitive to the assembly choices,
such as the soft-tissue attachments and the femur axes. The pipeline therefore makes these
choices with fixed, documented rules, the same way for every patient.

## Requirements

| | Tested with | Licence / how to get it |
|---|---|---|
| Operating system | Windows | commercial (Microsoft) |
| Abaqus | Abaqus/Explicit 2024 (`abq2024`) | **commercial licence** (Dassault Systèmes SIMULIA). Universities usually have a licence server: ask your IT or research-computing team for access and the installer. |
| Meshing | Coreform Sculpt 2023.8 (part of Coreform Cubit) | **commercial licence** (Coreform). Academic licences are available: see coreform.com or ask your institution. |
| MPI for Sculpt | Microsoft MPI | open source / free: download "Microsoft MPI" from Microsoft's website and install `msmpisetup.exe` |
| Python | 3.8 or newer (any distribution, e.g. WinPython; not the Abaqus Python) | open source: python.org or winpython.github.io |
| Python packages | numpy, scipy, matplotlib, pillow; pyvista for the 3D picker | open source: installed with `python -m pip install -r requirements.txt` (and `pyvista`), see [Install](#1-install-once-per-computer) |
| Git | Git for Windows | open source: git-scm.com, or the installer from github.com/git-for-windows/git/releases |
| Landmarks on the MRI (optional) | 3D Slicer | open source: slicer.org |

## Quick start

```
python -m pfj pick   "<patient folder path>"     check / edit the landmarks in 3D
python -m pfj sculpt "<patient folder path>"     hexahedral meshes
python -m pfj build  "<patient folder path>"     Abaqus model + qc_model.png + build_report.txt
python -m pfj run    "<patient folder path>"     Abaqus/Explicit
python -m pfj post   "<patient folder path>"     contact results as CSV files
```
Each step is explained below.

---

# Procedure (step by step)

All commands go in a **Command Prompt** (Start → `cmd`) on a computer that meets the
[requirements](#requirements).

### With or without MRI landmark points
The patellar tendon and the quadriceps membrane are attached at 4 landmark rows: the
quadriceps (RF), inferior patella (INFPAT), superior patella (SUPPAT) and tibial tubercle
(TIBTUB) attachment points. They can be defined in two ways:

| | **A. MRI landmark points** (3D Slicer) | **B. Points on the segmentations** (`pick`) |
|---|---|---|
| Needs | the MRI and 3D Slicer | only the segmentations (STL) |
| Tendon / quadriceps attachments | read from the patient's own soft tissue | proposed by fixed rules from the bone shape; can be adjusted by hand |
| Personalisation | patient-specific bones and cartilage, and patient-specific soft-tissue attachment points (landmarks); the soft tissue itself is idealised | patient-specific bones and cartilage; attachment points estimated from the bone shape (approximately patient-specific); the soft tissue itself is idealised |

**How landmarks are identified.** All automatic landmarks are found with deterministic
geometric rules on the segmented surfaces (extreme points along anatomical directions, with
fixed offsets in mm), so the same segmentation always gives the same model, with no training
data or random steps. The femur axes and the femoral MPFL attachment come from the bony
epicondyles (the most medial and most lateral points of the femur bone, away from the
cartilage), and in option B the tendon and quadriceps rows are the most anterior points of the
patella, tibial tubercle and femur at set heights (all rules in
[docs/AUTOMATION_RULES.md](docs/AUTOMATION_RULES.md)).

The choice affects the results. The contact area and pressures depend strongly on where the
soft tissue is attached. In validation models, hand adjustments of a few millimetres (the
quadriceps position and other assembly choices) changed the contact area by up to about
25 %, while the contact force and the proximo-distal contact path hardly changed. Use one
option for a whole study, and report which one.

### The patient folder path
Every command needs the **path of the patient folder**: the folder that holds that patient's
STL files (and, for option A, the point folders). It is written here as
`"<patient folder path>"`. Type the real path, **inside quotes**, e.g.
```
python -m pfj build "D:\FEA\Patients\Patient_012"
```
To get it without typing: in File Explorer, **Shift + right-click** the patient folder →
**Copy as path**, then right-click in the Command Prompt to paste it (the quotes are
included). Paste each command on **one line**: if a long command wraps when pasted, paste it
into Notepad first and check it.

## 1. Install (once per computer)
Needs Git for Windows and Python ≥ 3.8 (check with `python --version`).
```
cd C:\AbaqusTemp
git clone https://github.com/carolinahaboba/Patellofemoral-Joint-FEA.git PFJ-FEA
cd PFJ-FEA
python -m pip install -r requirements.txt
python -m pip install pyvista          (for the 3D landmark picker)
```
The repository is cloned into a folder named `PFJ-FEA`; the commands below assume that name.
The Abaqus command is `abq2024` and Sculpt's MPI is in `C:\Program Files\Microsoft MPI`. If
your computer differs, change `pfj\config.py` (`abaqus: command`, `sculpt: mpiexec`).

## 2. Every time you start working
```
cd C:\AbaqusTemp\PFJ-FEA
git pull
```

## 3. One patient

### 3.1 Patient folder
```
<patient folder>\
  <name>_FEM-B.stl   femur bone
  <name>_FEM-C.stl   femoral cartilage
  <name>_PAT-B.stl   patella bone
  <name>_PAT-C.stl   patellar cartilage
  <name>_TIB-B.stl   tibia bone
  RF\  INFPAT\  SUPPAT\  TIBTUB\    option A only: 4 points each, one .fcsv per point (3D Slicer)
```
The STL names may also be written without the dash and with the knee side at the end, and
the styles may be mixed: `<name>_FEM-B.stl`, `<name>_FEMB.stl`, `<name>_FEM_B.stl`,
`<name>_FEMB_L.stl` (upper or lower case). The model name is the part before the code:
`<name>_FEMB_L.stl` → `Job-<name>`. The bone and cartilage STLs of a structure must share the
bone–cartilage interface (as exported from the segmentation).

### 3.2 Landmark points
* **Option A (MRI):** pick the 4 rows in 3D Slicer on the MRI and save them in the folders
  above (RF, INFPAT, SUPPAT, TIBTUB).
* **Option B (no MRI):** nothing to prepare.

Then, for both options, check (and if needed edit) the rows in 3D:
```
python -m pfj pick "<patient folder path>"
```
It first asks where the rows start from (only the available choices are shown; Enter = the
one marked):
```
Start the landmark rows from:
  1  automatic proposal on the segmentations
  2  MRI points (3D Slicer folders RF, INFPAT, SUPPAT, TIBTUB)
  3  the points saved last time (picked_points)
```
A 3D window opens with the bones (semi-transparent), the cartilage and 4 rows of points:

| Row | Marks |
|---|---|
| INFPAT | patella end of the patellar tendon |
| TIBTUB | tibia end of the patellar tendon |
| SUPPAT | patella end of the quadriceps membrane |
| RF | proximal end of the quadriceps membrane |

* The tendon and the quadriceps membrane start and end exactly on the rows and are redrawn
  each time you release a sphere.
* **Starting from the MRI points**, the rows are placed where the MRI points put the tendon
  and the quadriceps membrane, and the MRI points themselves are shown as small dark dots. If
  they are already good, just click **SAVE**. The model is then practically the same as the
  one built directly from the MRI points (tendon within about 1 mm on average, quadriceps
  membrane within 0.2 mm).
* **To edit:** drag an **end** sphere to change a row's width or direction, or the **white
  middle** sphere to move the whole row. The 4 points always stay on a straight line.
  **RESET** goes back to the starting rows.
* Click **SAVE**, then close the window. The rows are saved in
  `<patient folder>\picked_points\` (your Slicer folders are not changed), and the patient's
  `pfj_case.yaml` is set to use them.

To skip the question, add `--start auto`, `--start mri` or `--start saved`.
`python -m pfj pick "<patient folder path>" --image` only saves a picture of the rows.
Without `pick`, `build` uses the MRI points directly (option A) with the original
construction of the tendon and the quadriceps membrane.

### 3.3 Mesh the femur and the patella
```
python -m pfj sculpt "<patient folder path>"
```
Coreform Sculpt makes hexahedral meshes (0.8 mm) of bone + cartilage:
`femur_<name>.e`, `patella_<name>.e`. It takes a few minutes.

### 3.4 Build the Abaqus model
```
python -m pfj build "<patient folder path>"
```
The first time, it asks whether the knee is **LEFT or RIGHT** (type `L` or `R`); the answer
is saved. Output in `<patient folder>\pfj_out\NoTTO\`:

| File | Content |
|---|---|
| `Job-<name>.inp` | the complete Abaqus/Explicit model, ready to run |
| `qc_model.png` | **check it before running**: tendon, quadriceps membrane, MPFL, epicondyles, femur axes, tibial plane and its contact points on the condyles |
| `build_report.txt` | side, landmark source, masses, inertias, axes, MPFL nodes, plane, warnings |

**Optional – open the model in Abaqus/CAE** (to check it, or to run it from CAE):
```
python -m pfj cae "<patient folder path>"
```
It writes `pfj_out\NoTTO\model-<name>.cae`. Open it with Abaqus/CAE (**File → Open**); the
model is `Model-<name>` in the Model Tree. It contains the model imported from
`Job-<name>.inp` and a job `Job-<name>` with the same CPUs and precision as `pfj run`.
* **Checking only:** look at parts, sets, constraints, steps, BCs and loads, then close CAE
  without saving. Run with `python -m pfj run` as usual.
* **Running from CAE:** CAE writes the results where it was started, so start CAE from the
  `pfj_out\NoTTO\` folder: type `cd "<patient folder path>\pfj_out\NoTTO"`, then
  `abq2024 cae`. Then open the `.cae` and use **Job Manager → Submit**. The `.odb` then
  lands next to the `.inp`, and `python -m pfj post` finds it. If the `.odb` ends up
  elsewhere, extract it with `python -m pfj post "<patient folder path>" --odb "<path of the .odb>"`.
* Changes made in CAE are **not** copied back to the pipeline. If you change the model in
  CAE, the `.odb` belongs to that changed model; the next `build` writes the original
  model again.

### 3.5 Run Abaqus
```
python -m pfj run "<patient folder path>"
```
It asks **Number of CPUs for Abaqus [press Enter for 18]** (or give `--cpus 18`).
Progress: open `pfj_out\NoTTO\Job-<name>.sta` in Notepad.

**Single or double precision.** PFJ-FEA runs Abaqus/Explicit in **double precision** (about
16 significant digits) by default: the rounding errors of the many small time increments do
not add up, and a knee that is close to an instability does not fail on rounding alone (in
the validation cohort, one knee failed in single precision and ran in double). It takes about
20–50 % longer than single precision (about 7 digits, the Abaqus default) and the result
files are larger. Use the same precision for every patient of a study.

The choice can be changed per patient in its `pfj_case.yaml` (in the patient folder, open it
with Notepad):

* **Single precision for this patient:** add these two lines at the end of the file, with no
  spaces before `abaqus:` and 2 spaces before `double_precision`:
  ```
  abaqus:
    double_precision: false
  ```
  If the file already has an `abaqus:` line (e.g. with `cpus:`), do not add a second one;
  only add `  double_precision: false` under it:
  ```
  abaqus:
    cpus: 18
    double_precision: false
  ```
  Save, then `build` and `run` as usual.
* **Back to double precision:** delete the `double_precision: false` line (and `abaqus:` if
  nothing else is under it).
* **Both, to compare them on the same patient:** keep the normal (double) model and add a
  variant that runs in single precision:
  ```
  variant_defs:
    Single:
      abaqus:
        double_precision: false
  ```
  Then `python -m pfj all "<patient folder path>" --variants Single`. The single-precision
  model goes to `pfj_out\Single\`, next to `pfj_out\NoTTO\`. If the file already has a
  `variant_defs:` line (e.g. from another variant), add only the `Single:` block under it,
  indented by 2 spaces.

The Command Prompt shows `double=both` in the Abaqus command line when double precision is
on.

### 3.6 Extract the results (CSV files)
```
python -m pfj post "<patient folder path>"
```
The contact results are written to `<patient folder>\pfj_out\NoTTO\OUT\`, and the list of
files is printed:

| File | Content |
|---|---|
| `patella_contact_raw.csv` | every frame × every patellar articular facet: flexion, pressure, area |
| `femur_contact_raw.csv` | every contacting femoral facet: flexion, pressure, area, distance to the patella contact |
| `femur_geom_xyz.csv` | centre and area of every femoral articular facet |
| `grid_geometry.csv` | patellar facets: position (proximo-distal, medio-lateral) and 3 × 3 grid cell |
| `grid_pressure_<ID>.csv` | patella 3 × 3 grid per frame: pressure, contact area, peak, force |
| `peak_track.csv` | per frame: flexion angle and position of the patella's peak pressure |

Column details: [docs/OUTPUT_CSV.md](docs/OUTPUT_CSV.md).
`python -m pfj post "<patient folder path>" --odb "<file.odb>"` extracts any other `.odb`
the same way (into `pfj_out\extracted\<odb name>\OUT\`).

## 4. Model variants
* **TTO** (tibial tubercle osteotomy: tendon insertion 10 mm anterior):
  ```
  python -m pfj all "<patient folder path>" --variants TTO
  ```
  `all` = build + run + post. Output in `pfj_out\TTO\`.
* **Both at once:** `--variants NoTTO,TTO`. Or put `variants: [NoTTO, TTO]` in the patient's
  `pfj_case.yaml`.
* **AutoPoints:** the landmark rows are the automatic proposals of option B, used without
  editing.

## 5. Several patients in a row
```
python -m pfj all "<patient folder path 1>" "<patient folder path 2>" "<patient folder path 3>"
```
The LEFT/RIGHT question (for each patient) and the CPU question are asked at the start; then
everything runs unattended.

## 6. The patient settings file `pfj_case.yaml`
Each patient folder gets a small text file `pfj_case.yaml`. It holds the knee side, plus any
setting changed for that patient (variants, picked points, precision, troubleshooting
fixes). Open it with Notepad. Delete a line to go back to the default. Every setting, with
its default and an example: [docs/CASE_FILE.md](docs/CASE_FILE.md).

## 7. Troubleshooting
* **Sculpt hangs after an ERROR:** press Ctrl + C (or close the window), then run
  `taskkill /F /IM psculpt.exe /IM sculpt.exe /IM mpiexec.exe`.
* **"Point folder … not found":** the message lists the folders it found; rename the point
  folder (RF, INFPAT, SUPPAT, TIBTUB), or use option B.
* **Abaqus: "Surface …CARTILAGEART … contains complex intersections and/or discontinuous
  normals":** the cartilage mesh has pinched spots at its rim. Run
  `python -m pfj fixsurface "<patient folder path>"`, then `python -m pfj run "<patient folder path>"`.
* **The job stops with "excessively distorted" elements, or the patella jumps at the
  start:** open the `.odb` in Abaqus/Viewer and show the element set `ErrElem…` to see where
  the bad elements are. Then:

  | Where | Check (changes nothing) | Fix |
  |---|---|---|
  | femoral cartilage at the condyles (tibial plane) | `python -m pfj fix-condyles "<patient folder path>" --check-only` | `fix-condyles`, then `sculpt --new-sculpt-inputs`, `build`, `run` |
  | patellar or trochlear cartilage | `python -m pfj fix-pfcartilage "<patient folder path>" --check-only` | `fix-pfcartilage`, then `sculpt --new-sculpt-inputs`, `build`, `run` |
  | patella inside the femur at the start | `python -m pfj fix-penetration "<patient folder path>" --check-only` | `fix-penetration`, then `run` |

  Why these errors happen and what each fix changes:
  [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md).
* **Anything else:** see [Contact](#contact).

---

## Documentation

* [docs/AUTOMATION_RULES.md](docs/AUTOMATION_RULES.md): how each manual step became a rule,
  and how it was checked.
* [docs/CASE_FILE.md](docs/CASE_FILE.md): every per-patient setting in `pfj_case.yaml`.
* [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md): known Abaqus errors, why they happen,
  and the fix commands.
* [docs/OUTPUT_CSV.md](docs/OUTPUT_CSV.md): the result files.
* [docs/MATLAB_PORT_NOTES.md](docs/MATLAB_PORT_NOTES.md): the soft-tissue construction.

## Related repositories

* [PFJ-FEA-GridPostProcessing](https://github.com/carolinahaboba/PFJ-FEA-GridPostProcessing): turns the CSV files of `post` into 3 × 3 patella and
  trochlea contact grids, tables for statistics, GIFs, 15° window figures and comparisons
  between models of the same knee (e.g. NoTTO vs TTO, automatic vs hand-built).
* [TKA-wear-simulation-FEA](https://github.com/carolinahaboba/TKA-wear-simulation-FEA):
  finite element wear simulation of total knee replacement inserts (ISO 14243-1).

## Patient data

This repository contains code only. `.gitignore` blocks segmentation, landmark, mesh, model,
result and image files, so patient data stays on the lab computers. The only data file is
`pfj/data/template.inp` (materials and loading curves, no patient data).

## Tests

`tests/` builds complete models from a small synthetic knee (boxes, no patient data) and
checks the geometric rules: landmark rows, epicondyles, tibial plane, cartilage surfaces, and
the written Abaqus job. They run automatically on every push (badge at the top). To run them
locally: `python -m pip install pytest`, then `python -m pytest tests`.

## Repository layout
```
pfj/                Python package (no Abaqus needed)
  pipeline.py         build: soft tissue, landmarks, assembly, QC figure, report
  soft_tissue.py      patellar tendon + quadriceps membrane
  mesh.py             bone / cartilage parts, surfaces, mass properties
  landmarks.py        epicondyles, femur coordinate system, MPFL nodes, tibial plane
  assemble.py         writes the Abaqus job
  picker.py           3D landmark picker
  troubleshoot.py     fix tools for failing jobs
  io.py, inp_parts.py readers (STL, landmarks, meshes, Abaqus jobs)
  data/template.inp   materials and loading curves
abaqus/             Abaqus Python scripts (result extraction, .inp -> .cae)
docs/               documentation and the workflow diagram
tests/              automated tests on a synthetic knee
```

## Citation

If you use PFJ-FEA, please cite it (see [CITATION.cff](CITATION.cff); GitHub shows a
"Cite this repository" button).

## Licence

MIT, see [LICENSE](LICENSE). Third-party software used by the pipeline (e.g. Abaqus, Coreform Sculpt) keeps its own licence.

## Contact

Errors, questions or suggestions: please let the author know, **Carolina Haboba,
carolina.haboba@hotmail.com**, or open an *Issue* on GitHub. It helps to include:
* the command you ran and the last lines of the Command Prompt (copied, or a screenshot);
* for Abaqus errors, the files `Job-<name>.msg` and `Job-<name>.dat` from `pfj_out\<variant>\`;
* `build_report.txt` and `pfj_case.yaml` of the patient.

Please do not send images, STL files or models of patients unless this has been agreed.
