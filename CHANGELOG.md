# Changelog

## Unreleased

* MIT licence (LICENSE, README, CITATION.cff).
* Documentation: links updated to the repository name `Patellofemoral-Joint-FEA` (cloned
  into a folder named `PFJ-FEA`), companion repositories listed in the README.
* Code clean-up: unused imports and variables removed (no change in behaviour).

## 1.0.0 – 2026-12-02

First public release.

* **Pipeline:** `pick` → `sculpt` → `build` → `run` → `post`, from segmented bones and
  cartilage (STL) to an Abaqus/Explicit squat model (0–90° knee flexion) and its contact
  results (CSV).
* **Landmarks:** from 3D Slicer on the MRI, or placed on the segmentations with the 3D picker
  (automatic proposal, drag to edit, live tendon and quadriceps preview).
* **Soft tissue:** patellar tendon and quadriceps membrane, either as in the original MATLAB
  construction or exactly between the landmark rows; MPFL wires.
* **Automatic assembly rules:** epicondyles on bone (horizontal search, away from
  cartilage), femur coordinate system, MPFL attachments, tibial plane tangent to both
  condyles and level front-to-back, rigid bodies with mass and inertia.
* **Quality control:** QC image, build report, plausibility warnings.
* **Variants:** TTO (tendon insertion 10 mm anterior), AutoPoints, user-defined variants, single
  or double precision per patient.
* **Troubleshooting tools:** `fixsurface`, `fix-condyles`, `fix-pfcartilage`,
  `fix-penetration`.
* **Abaqus/CAE:** `cae` writes a `.cae` with the model and a ready job.
* **Tests:** synthetic-geometry tests, including an end-to-end build, run on every push.
