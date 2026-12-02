# CSV files written by `python -m pfj post`

Folder: `<patient folder>\pfj_out\<variant>\OUT\` (or `pfj_out\extracted\<odb name>\OUT\`
with `--odb`). Every file starts with the column `patient` (the patient ID, `P-<name>`).
Units: mm, mm², MPa, N, degrees.

Frames are the output frames of the squat step (101 by default). The flexion angle comes from
the rotation of the femur reference point, set to start at 0°.

Facet pressure = mean nodal contact pressure (CPRESS) of the facet's corner nodes. A facet is
in contact if its pressure is > 0.

| File | Columns | Content |
|---|---|---|
| `patella_contact_raw.csv` | patient, flex_angle, frame, facet, pressure, pmax_node, area | every patellar articular facet in every frame (`pmax_node` = highest nodal pressure of the facet) |
| `femur_contact_raw.csv` | patient, flex_angle, frame, facet, pressure, area, dist_patella_mm | every femoral articular facet in contact; `dist_patella_mm` = distance to the patellar contact patch of that frame (contact far from the patella, e.g. with the tibial plane, has a large distance) |
| `femur_geom_xyz.csv` | patient, facet, cx, cy, cz, area | centre (scan coordinates) and area of every femoral articular facet |
| `grid_geometry.csv` | patient, region, facet, pd_norm, ml_norm, pd_mm, ml_mm, row, col, area, oop_mm, ever_cpress | patellar facets in the patella's own frame (PCA of the articular surface): proximo-distal and medio-lateral position (mm and 0–1), 3 × 3 grid cell (row 0 distal → 2 proximal, col 0 medial → 2 lateral), out-of-plane distance, contact at any frame |
| `grid_pressure_<ID>.csv` | patient, region, flex_angle, frame, row, col, mean_press, mean_press_contact, contact_area, peak_press, force | patella 3 × 3 grid per frame: mean pressure over the whole cell and over its contacting facets, contact area, peak nodal pressure, force (Σ p·A) |
| `peak_track.csv` | patient, region, flex_angle, frame, peak_pd_norm, peak_ml_norm, peak_value | per frame: flexion angle, position (0–1) and value of the patella's peak pressure |

These files are generic: any contact metric can be computed from them. The grid analyses
(patella and trochlea grids, 15° bands, figures, model comparisons) are in the companion
repository [PFJ-FEA-GridPostProcessing](https://github.com/carolinahaboba/PFJ-FEA-GridPostProcessing).
