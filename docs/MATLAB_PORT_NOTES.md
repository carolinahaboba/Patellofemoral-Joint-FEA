# ST.m → pfj/soft_tissue.py

Validated on a validation case: tendon and VI nodes equal the MATLAB `soft_tissue_####.inp`
within 0.0001 mm (= MATLAB's printing precision), plane points identical.

Kept exactly as ST.m (so new models are comparable with old ones); each can be changed in
`pfj_case.yaml -> soft_tissue`:

1. **VI from RF points**: `VI = RF + 10 mm AP + 10 mm up` (`vi_source: RF`, `vi_ap_shift: 10`).
2. **Muscle end of the VI covers 95 % of the picked width**: ST.m makes 21 points along the
   picked RF/VI line but uses the first 20, so the last 5 % is never used.
   `muscle_line_full_width: true` uses the full line.
3. **Patella end of the VI** is 30–70 % of the fitted width (`width_scale: 0.7`).
4. **Tibial plane points**: lowest point of one half of the cartilage + the two lowest of the
   other half. Those two are usually neighbours (about 1 mm apart), so the plane tilt
   depends on two almost identical points.
5. The stray node 401 at (0,0,0) that ended up in the VI part is not written.

Not ported (only used for RF/VM/VL, which the model does not use): the anterior 40 % SUPPAT
split for RF, VM/VL patella regions, all RF/VM/VL parts. The Insall-Salvati estimate is
printed in the build report.

## `soft_tissue: geometry: points` (not in ST.m)
With the default `geometry: stm` the points only steer the structures, as in ST.m:
* **tendon:** PCA direction of INFPAT+TIBTUB, width 0.7 × their spread, from the
  patella-hull entry to the mean TIBTUB height;
* **VI:** patella end fitted on the patella vertices near SUPPAT, proximal end = RF + 10 mm
  up + 10 mm back.

With `geometry: points` (set by the point picker, and used by the AutoPoints variant) every
row is the straight line through its points:
* tendon strand i runs from the INFPAT row to the TIBTUB row;
* VI strand i runs from the SUPPAT row to the RF row.

There is no width scaling and no extra shift. The hand-built cohort and the validations used
`geometry: stm`.

