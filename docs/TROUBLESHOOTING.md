# Troubleshooting

## Abaqus: "CARTILAGEART … contains complex intersections and/or discontinuous normals"

### What you see
The job stops right after the start. In the Command Prompt or in `Job-####.msg`/`.dat`:
```
***ERROR: Surface ASSEMBLY_FEMUR_1_CARTILAGEART specified under *CONTACT CLEARANCE
          ASSIGNMENT or *CONTACT INITIALIZATION ASSIGNMENT in step 1 contains complex
          intersections and/or discontinuous normals.
```
(It can also name `PATELLA_1_CARTILAGEART`.) The warnings around it (`TYPE=BELOW MIN mass
scaling will be ignored…`, `facet thicknesses … reduced … VI-1`) are normal and appear in
every model. They are not the problem.

### Why it happens
`CARTILAGEART` is the articular surface of the cartilage: every outer face of the cartilage
mesh that does not touch the bone. Abaqus uses it for the **contact initialization**
(interference fit) between femur, patella and tibial plane. For that it needs a clean,
single-sheet surface, where every edge is shared by at most two faces and the normals change
smoothly from one face to the next.

Sometimes the segmented cartilage has thin or pinched spots, usually at the **rim of the
cartilage** (notch, edges of the trochlea, small islands). After meshing with Sculpt, the
surface can then have:
* **non-manifold edges**: two cartilage blocks touching only along one edge, so 4 faces
  share the edge;
* **non-manifold vertices**: two parts of the surface touching only at one node;
* **sharp folds**: one element thick cartilage at the rim, where the surface turns back on
  itself (>120° between neighbouring faces).

Abaqus cannot decide which side is "outside" there and stops. This depends on the patient's
segmentation, not on the pipeline settings. The same mesh would fail the same way in a model
built by hand in Abaqus/CAE.

### What to do
```
python -m pfj fixsurface "<patient folder path>"
python -m pfj run "<patient folder path>"
```
(add the same `--variants …` you used, e.g. `--variants NoTTO,TTO`).

`fixsurface`:
1. switches the repair on for this patient (it writes `mesh: repair_articular: true` in
   `"<patient folder path>"\pfj_case.yaml`, so every later `build` / `all` for this patient keeps it);
2. rebuilds the job(s). The faces at those spots are left out of the `CARTILAGEART` surface,
   repeating until the surface is clean. **Only the surface changes:** the cartilage
   elements, the mesh and everything else in the model stay the same;
3. prints how many faces were removed and where, and writes it in `build_report.txt`
   (line "articular surface repair").

Usually a handful of faces at the cartilage rim are removed, far from the patellofemoral
contact, so the results are not affected. **Check:** if many faces are removed (more than
about 1% of the articular faces), or the printed positions are in the trochlear groove /
on the patella ridge, the segmentation should be fixed there instead (smooth or thicken the
cartilage in Slicer/Geomagic, then `sculpt` + `build` again).

To switch the repair off again, delete the two lines `mesh:` / `repair_articular: true` from
`pfj_case.yaml`.

If `fixsurface` reports **0 faces removed** and the error is still there, please contact the
author (see README, Contact) and include the femur `.e` file and the `.msg` file.

---

# The three common reasons a model fails during the run

These tools are **not** part of the normal `build` / `run`. Use them only when a job fails.
Each command has a `--check-only` option that only looks and changes nothing, so run that
first.

### Which one is it?
Abaqus/Explicit stops, and the `.sta` / `.msg` file shows a message like
`Elements have become excessively distorted` or
`The ratio of deformation speed to wave speed exceeds 1.0 in at least one element`.
Abaqus puts the failing elements in an element set (e.g. `ErrElemExcessDistortion`). Open the
`.odb` in Abaqus/Viewer → *Tools → Display Group → Create → Element sets →
ErrElem…* to see **where** they are:

| Where the bad elements are | When | Problem | Command |
|---|---|---|---|
| femoral cartilage, bottom of the condyles (touching the tibial plane) | usually during "tibia transl" or the squat | 1 | `fix-condyles` |
| patellar cartilage, or femoral cartilage in the trochlea | during "free pat" or the squat | 2 | `fix-pfcartilage` |
| patella–femur contact, right at the start (first frames of step 1), patella jumps | step 1 | 3 | `fix-penetration` |

If in doubt, run all three with `--check-only`. Each prints what it finds.

---

## Problem 1 – distorted femoral cartilage at the condyles (tibial plane)

**Why.** The tibia is a rigid plane pushed against the bottom of the femoral condyles. If the
segmented cartilage surface there is not smooth (steps from the MRI slices, small bumps),
Sculpt makes badly shaped hexahedra on it. When the plane squeezes them, they collapse and
Abaqus stops.

**Check:**
```
python -m pfj fix-condyles "<patient folder path>" --check-only
```
Prints the mesh quality of the femoral cartilage at the condyles: the minimum **scaled
Jacobian** (1 = perfect cube, below 0.2 = poor, 0 or less = inverted), how many elements are
below 0.2 / 0.1, and where the worst ones are. For reference, a validation model that runs fine has a
minimum of 0.24 and none below 0.2.

**Fix:**
```
python -m pfj fix-condyles "<patient folder path>"
python -m pfj sculpt "<patient folder path>" --new-sculpt-inputs
python -m pfj build  "<patient folder path>"
python -m pfj run    "<patient folder path>"
```
`fix-condyles` smooths the femoral cartilage STL (`…_FEM-C.stl`) only:
* in the lowest 8 mm of the cartilage along the femur z axis (the condyles that touch the
  plane), fading out over 3 mm around that region;
* only on the articular side. The cartilage–bone side is not moved, so cartilage and bone
  still fit.

It uses Taubin smoothing, which removes roughness without shrinking the shape. It prints how
much the surface moved (normally a few hundredths to tenths of a mm). The original STL is
copied once to `"<patient folder path>"\troubleshoot_backup\`. Then the femur is meshed again from the
smoothed STL.

Options:
* `--depth 12`: smooth a taller region (default 8 mm).
* `--iterations 30`: smooth more (default 10). Running the command again also smooths
  further.

---

## Problem 2 – distorted elements between patellar and femoral cartilage

**Why.** It is the same mechanism as problem 1, but in the patellofemoral contact: a rough
patellar cartilage, or a rough trochlea, gives poorly shaped elements that collapse under the
patellofemoral contact pressure.

**Check:**
```
python -m pfj fix-pfcartilage "<patient folder path>" --check-only
```
Mesh quality of the whole patellar cartilage and of the femoral cartilage of the trochlea
(the part in front of the epicondyles).

**Fix:**
```
python -m pfj fix-pfcartilage "<patient folder path>"
python -m pfj sculpt "<patient folder path>" --new-sculpt-inputs
python -m pfj build  "<patient folder path>"
python -m pfj run    "<patient folder path>"
```
Smooths the articular side of the patellar cartilage STL (`…_PAT-C.stl`) and of the
trochlear part of the femoral cartilage STL (`…_FEM-C.stl`), the same way as problem 1. The
originals go to `troubleshoot_backup\`.

Options:
* `--patella-only`: leave the femur as it is.
* `--iterations 30`: smooth more.

---

## Problem 3 – patella already inside the femur at the start

**Why.** The patella and femur are placed exactly where they were in the MRI. If the
segmented patellar cartilage and femoral cartilage overlap there, the model starts with the
two bodies inside each other. The contact initialization (interference fit) can absorb a
small overlap. For reference, a validation model that runs fine starts with 0.26 mm of overlap. A larger
overlap makes Abaqus push the patella out violently at the start, and elements distort or the
patella flies off.

**Check:**
```
python -m pfj fix-penetration "<patient folder path>" --check-only
```
Prints how many patellar articular nodes are inside the femoral cartilage, the deepest
penetration (mm) and where.

**Fix:**
```
python -m pfj fix-penetration "<patient folder path>"
python -m pfj run "<patient folder path>"
```
Moves the patella (bone + cartilage, as one piece) along the femur's anterior axis (y) in
0.05 mm steps until no patellar node is inside the femoral cartilage, plus a 0.1 mm gap
(`--clearance 0.2` for more). The shift is saved in `"<patient folder path>"\pfj_case.yaml` as
```
patella:
  translate: [x, y, z]
```
Then the job is rebuilt. `build_report.txt` shows it ("patella translated"). No remeshing is
needed. The tendon and VI stay where they are and are still pinned to the patella. To undo:
delete those two lines from `pfj_case.yaml` and `build` again.

Running `fix-penetration` again starts from the saved shift, and adds to it only if there is
still some overlap.

---

## Good to know
* The fixes change the model slightly: the geometry by fractions of a mm, or the patella
  position by the printed shift. Note it for that patient (it is written in
  `build_report.txt` and in `pfj_case.yaml` / `troubleshoot_backup\`).
* If a fix needs very large changes (e.g. the patella has to move > 1–2 mm, or many
  elements are still below 0.1 after smoothing), the segmentation itself should be corrected
  in Slicer/Geomagic.
* The fixes can be combined (e.g. `fix-penetration` after `fix-pfcartilage` + sculpt + build).
