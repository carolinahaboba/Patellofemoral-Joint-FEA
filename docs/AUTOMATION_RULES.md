# How each manual Abaqus/CAE action became a rule

All rules were checked against a hand-built model of a validation case.

| SOP action | Rule in the code | Check on the validation case |
|---|---|---|
| Check block 1 = bone, sidesets 1/2/3 | larger-volume hex block = bone. Articular surface = cartilage boundary faces not shared with bone. Bone skin (S4R) = all boundary faces of the bone block, normals outward | `CartilageArt` identical to Cubit's, element by element; skin identical to Cubit's `skin block`, all normals outward |
| Query mass properties → RP at COM, mass, 9 inertias | integrated over bone solid + cartilage + 1 mm bone shell (what CAE queries before the solid is deleted) | femur and patella COM, mass and inertia identical to the typed values |
| Tibia RP at centroid | area centroid of the tibia STL shell | identical |
| Delete bone solid elements | not written (unused interior nodes dropped too) | – |
| Knee side | asked at the start of the first run (or `--side`), saved in `pfj_case.yaml`; VM/VL points only used for a warning if they disagree | – |
| Femur CSYS (click epicondyles, midpoint, centre of patella) | epicondyles = femur bone-surface **mesh nodes** furthest apart along their own axis; x always from the patient's left to the patient's right (same for L and R knees); y from the epicondyle midpoint through the patella centre; z = x × y (up) | x within 5° of the clicked axis, y within 7.5° |
| Plane: datum through 3 MATLAB points, analytical rigid, Face-to-Face, tune clearance | plane through the same 3 points, moved along its normal until it touches the lowest femoral-cartilage node (`plane: gap`, default 0 mm) | same normal; manual model had a 0.24 mm gap |
| Femur pin wires (20 clicks) | connector from node 19 to node 20 of each VI strand; node 20 set = `femur pin` | identical |
| `all patella nodes`, `tibtub` sets | node 1 of every VI and tendon strand / node 20 of every tendon strand | identical |
| MPFL: 3 parallel wires medial epicondyle → medial patella | always on the medial side (from the knee side): femur = 3 bone-surface **mesh nodes** at the medial epicondyle, 1.75 mm apart along femur z; patella = 3 bone-surface **mesh nodes** on the most medial border within ±3 mm of the patella centre height | within ~6 mm (femur) and ~3 mm (patella) of the hand-picked nodes; exact node ids can be forced with `mpfl: femur_nodes / patella_nodes` |
| TTO model | tibial tubercle points moved 10 mm anteriorly before the tendon is built (`--variants NoTTO,TTO`) | tendon insertion moves 10.1 mm anteriorly |
| I/E sign left/right | −1 left, +1 right (side from VM vs VL points) | – |
| Contact, steps, BCs, loads, outputs | written exactly as in the hand-built job | keyword-by-keyword identical |

Differences from the hand-built model (intentional):
* Femur rotary inertia: the manual model has I11 = 0.0299 (typed; the query gives 0.0229) and
  global-axis values tagged with `orientation=femurCSYS`. The code writes the computed global
  values without orientation. No effect on results: the femur is velocity-driven in every DOF.
* No PlanePoints part, no unused sets / orientation.

All wire / connector end points and all pinned sets are existing mesh nodes (VI and tendon
nodes, bone-surface nodes of femur and patella). The femur CSYS is written as two direction
vectors (`*Transform`), which Abaqus does not need to attach to nodes; its epicondyles are
nevertheless mesh nodes.
