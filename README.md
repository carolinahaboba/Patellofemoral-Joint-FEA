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
[Requirements](#requirements) · [Usage](#usage) · [Runbook](docs/RUNBOOK.md) · [Documentation](#documentation) · [Related repositories](#related-repositories) ·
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

* Windows, Python ≥ 3.8 with `requirements.txt` (+ `pyvista` for the 3D picker)
* Abaqus/Explicit 2024 and Coreform Sculpt 2023.8 (commercial licences), Microsoft MPI
* 3D Slicer, only for landmarks on the MRI

## Usage

```
git clone https://github.com/carolinahaboba/Patellofemoral-Joint-FEA.git PFJ-FEA
cd PFJ-FEA
python -m pip install -r requirements.txt pyvista
```
Abaqus command and MPI path: `pfj/config.py`.

A patient folder holds five STLs (`<name>_FEM-B`, `_FEM-C`, `_PAT-B`, `_PAT-C`, `_TIB-B`) and,
optionally, the 3D Slicer landmark folders `RF`, `INFPAT`, `SUPPAT`, `TIBTUB`.

| Command | Does |
|---|---|
| `python -m pfj pick "<folder>"` | landmark rows in 3D: from the MRI points or proposed on the bones; drag to edit |
| `python -m pfj sculpt "<folder>"` | 0.8 mm hexahedral meshes of femur and patella |
| `python -m pfj build "<folder>"` | Abaqus job + `qc_model.png` + `build_report.txt` (check the QC image) |
| `python -m pfj run "<folder>"` | Abaqus/Explicit, double precision |
| `python -m pfj post "<folder>"` | contact results as CSV ([columns](docs/OUTPUT_CSV.md)) |
| `python -m pfj all "<folder 1>" "<folder 2>" --variants NoTTO,TTO` | build + run + post, several patients and variants |

* Landmarks: contact area and pressure depend on where the soft tissue is attached, so use
  one landmark source (MRI or bones) for a whole study. Rules: [AUTOMATION_RULES](docs/AUTOMATION_RULES.md).
* Per-patient settings (side, variants, precision, fixes) live in `pfj_case.yaml`:
  [CASE_FILE](docs/CASE_FILE.md).
* Failing jobs: `fixsurface`, `fix-condyles`, `fix-pfcartilage`, `fix-penetration`
  (each with `--check-only`): [TROUBLESHOOTING](docs/TROUBLESHOOTING.md).
* **Step-by-step procedure, every command and option: [RUNBOOK](docs/RUNBOOK.md).**

---

## Documentation

* [docs/RUNBOOK.md](docs/RUNBOOK.md): step-by-step procedure, every command and option.
* [docs/AUTOMATION_RULES.md](docs/AUTOMATION_RULES.md): how each manual step became a rule,
  and how it was checked.
* [docs/CASE_FILE.md](docs/CASE_FILE.md): every per-patient setting in `pfj_case.yaml`.
* [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md): known Abaqus errors, why they happen,
  and the fix commands.
* [docs/OUTPUT_CSV.md](docs/OUTPUT_CSV.md): the result files.
* [docs/MATLAB_PORT_NOTES.md](docs/MATLAB_PORT_NOTES.md): the soft-tissue construction.

## Related repositories

* PFJ-FEA-GridPostProcessing (private, internal lab use): turns the CSV files of `post` into 3 × 3 patella and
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
