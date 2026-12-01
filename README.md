# PFJ-FEA

**Automated patient-specific finite element models of the patellofemoral joint.**

PFJ-FEA turns the segmented bones and cartilage of a knee into a run-ready Abaqus/Explicit
model of a squat (0–90° of knee flexion), runs it, and extracts the patellofemoral contact
mechanics. It does this with a few commands, without manual work in Abaqus/CAE, Cubit or
MATLAB. A model that took 1–2 hours of manual assembly is now built in minutes, the same way
for every patient.

<p align="center">
  <img src="docs/workflow.svg" alt="PFJ-FEA workflow: patient inputs, landmarks in 3D, hexahedral meshes, model assembly, Abaqus simulation, contact results" width="900">
</p>

## Highlights

* **End to end:** from segmentation (STL) to contact results (CSV) in five commands:
  `pick`, `sculpt`, `build`, `run`, `post`.
* **Patient-specific geometry:** hexahedral bone and cartilage meshes (Coreform Sculpt),
  rigid bodies with their own mass and inertia, and a femur coordinate system from the bony
  epicondyles.
* **Soft tissue:** patellar tendon and quadriceps (VI) membranes, plus the medial
  patellofemoral ligament (MPFL). They are attached either at landmarks picked on the MRI,
  or at landmarks placed on the segmentations with a built-in 3D picker, so no MRI is needed.
* **Automatic rules for every manual choice:** epicondyles, MPFL attachments, and a tibial
  plane tangent to both condyles. Each rule is documented, and each can be overridden per
  patient.
* **Quality control:** a QC image and a build report for every model, and plausibility
  warnings for unusual geometry.
* **Troubleshooting tools:** commands for the typical failures of explicit contact models
  (pinched cartilage surfaces, distorted elements, initial penetration).
* **Model variants:** e.g. a tibial tubercle osteotomy (TTO) model of the same knee, built
  and run the same way.

## Verification

The pipeline was built from a manual workflow (segmentation → MATLAB → Cubit → Abaqus/CAE),
which had been validated against cadaver experiments. It was checked against models of the
same knees built by hand:

* **Same inputs, same model:** when the pipeline is given the choices made by hand (soft
  tissue, femur axes, tibial plane, MPFL), it reproduces the hand-built model. The 0–90°
  means of contact force, area, mean, p95 and maximum pressure agree within 1 %, every 15°
  window within 5 %, and the curves correlate with r ≥ 0.96.
* **Soft-tissue construction:** identical to the original MATLAB implementation (node
  positions within 0.0001 mm).
* **Mass properties and reference points:** identical to the hand-built models.

The comparisons also showed that hand adjustments of a few millimetres (quadriceps position,
femur axes) change contact area and pressures by up to about 25 %. That is the main reason to
replace them with fixed, documented rules.

## Requirements

| | Tested with |
|---|---|
| Operating system | Windows |
| Abaqus | Abaqus/Explicit 2024 (`abq2024`) |
| Meshing | Coreform Sculpt 2023.8, Microsoft MPI |
| Python | 3.8 or newer (any distribution, e.g. WinPython; not the Abaqus Python) |
| Python packages | numpy, scipy, matplotlib, pillow (`requirements.txt`); pyvista for the 3D picker |

The Abaqus command and the Sculpt/MPI paths can be changed in `pfj/config.py`.

## Install

```
git clone https://github.com/carolinahaboba/PFJ-FEA.git
cd PFJ-FEA
python -m pip install -r requirements.txt
python -m pip install pyvista            (optional: 3D landmark picker)
```

## Quick start

A patient folder holds the segmentations `<name>_FEM-B.stl`, `_FEM-C`, `_PAT-B`, `_PAT-C`,
`_TIB-B` (bone and cartilage of femur and patella, tibia bone). For MRI landmarks it also
holds the point folders `RF`, `INFPAT`, `SUPPAT`, `TIBTUB` from 3D Slicer.
```
python -m pfj pick   "<patient folder path>"     check / edit the landmarks in 3D
python -m pfj sculpt "<patient folder path>"     hexahedral meshes
python -m pfj build  "<patient folder path>"     Abaqus model + qc_model.png + build_report.txt
python -m pfj run    "<patient folder path>"     Abaqus/Explicit
python -m pfj post   "<patient folder path>"     contact results as CSV files
```
`python -m pfj all "<folder 1>" "<folder 2>" ...` builds, runs and extracts several patients
in a row. `python -m pfj cae "<patient folder path>"` opens the model in Abaqus/CAE.

**Full procedure:** [Detailed SOP.md](Detailed%20SOP.md).

## Outputs

For every model, in `<patient folder>\pfj_out\<variant>\`:

| File | Content |
|---|---|
| `Job-<name>.inp` | the complete Abaqus/Explicit model |
| `qc_model.png` | tendon, quadriceps, MPFL, epicondyles, femur axes and tibial plane on the bones |
| `build_report.txt` | knee side, landmark source, masses, inertias, axes, MPFL nodes, plane, warnings |
| `OUT\*.csv` | contact pressure and area of every articular facet in every frame, for patella and femur, with the flexion angle ([columns](docs/OUTPUT_CSV.md)) |

## Documentation

* [Detailed SOP.md](Detailed%20SOP.md): procedure from installation to results.
* [docs/AUTOMATION_RULES.md](docs/AUTOMATION_RULES.md): how each manual step became a rule,
  and how it was checked.
* [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md): known Abaqus errors, why they happen,
  and the fix commands.
* [docs/OUTPUT_CSV.md](docs/OUTPUT_CSV.md): the result files.
* [docs/MATLAB_PORT_NOTES.md](docs/MATLAB_PORT_NOTES.md): the soft-tissue construction.

## Patient data

This repository contains code only. `.gitignore` blocks segmentation, landmark, mesh, model,
result and image files, so patient data stays on the lab computers. The only data file is
`pfj/data/template.inp` (materials and loading curves, no patient data).

## Repository layout
```
pfj/                Python package (no Abaqus needed)
  pipeline.py         build: soft tissue, landmarks, assembly, QC figure, report
  soft_tissue.py      patellar tendon + quadriceps (VI)
  mesh.py             bone / cartilage parts, surfaces, mass properties
  landmarks.py        epicondyles, femur coordinate system, MPFL nodes, tibial plane
  assemble.py         writes the Abaqus job
  picker.py           3D landmark picker
  troubleshoot.py     fix tools for failing jobs
  io.py, inp_parts.py readers (STL, landmarks, meshes, Abaqus jobs)
  data/template.inp   materials and loading curves
abaqus/             Abaqus Python scripts (result extraction, .inp -> .cae)
docs/               documentation and the workflow diagram
```

## Citation

If you use PFJ-FEA, please cite it (see [CITATION.cff](CITATION.cff); GitHub shows a
"Cite this repository" button).

## Contact

Carolina Haboba, carolina.haboba@hotmail.com. Errors, questions or suggestions are welcome,
by email or as a GitHub issue.
