# -*- coding: utf-8 -*-
"""
extract_grid_pressure.py  --  STEP 1, patella cartilage, body-fixed 3x3 grid

    abq2024 python extract_grid_pressure.py      (settings in pfj_config.py)

What it does
  1. Reads the patella articular cartilage facets in the REFERENCE configuration.
  2. Builds a patella-local frame by area-weighted PCA: normal = smallest-variance
     axis; the in-plane axis closest to PD_GLOBAL becomes proximal(+), the other
     is signed toward ML_GLOBAL (lateral +).
  3. Normalises PD and ML to [0,1] and paints a GRID x GRID grid on the cartilage
     (row 0 = distal ... row 2 = proximal; col 0 = medial ... col 2 = lateral).
  4. For every frame: per-cell pressure, contact area, peak and force, plus the
     location of the patella's peak nodal pressure.

Outputs (in OUT_DIR)
  grid_geometry.csv        patient,region,facet,pd_norm,ml_norm,pd_mm,ml_mm,row,col,area,oop_mm,ever_cpress
  grid_pressure_<ID>.csv   patient,region,flex_angle,frame,row,col,mean_press,mean_press_contact,contact_area,peak_press,force
  peak_track.csv           patient,region,flex_angle,frame,peak_pd_norm,peak_ml_norm,peak_value

Definitions
  facet pressure      = mean nodal CPRESS of the facet's corner nodes
  in contact          = facet pressure > CPRESS_EPS
  mean_press          = sum(p*A)/sum(A) over ALL facets of the cell
  mean_press_contact  = sum(p*A)/sum(A) over contacting facets of the cell
  contact_area        = sum(A) of contacting facets (mm2)
  peak_press          = max nodal CPRESS in the cell (MPa)
  force               = sum(p*A) of contacting facets (N)
"""
from __future__ import print_function, division
import numpy as np
from odbAccess import openOdb
import pfj_config as C
from pfj_common import (find_instance, find_surface, get_facets, node_coords, frame_list,
                        detect_cpress_key, nodal_scalar, flexion_angles, check_paths,
                        out_path, _unit)

REGION = "patella"


def main():
    check_paths(C)
    print("Patella extraction: patient %s, knee %s, odb %s" % (C.PATIENT_ID, C.KNEE_SIDE, C.ODB_PATH))
    odb = openOdb(path=C.ODB_PATH, readOnly=True)
    inst = find_instance(odb, C.PATELLA_INSTANCE)
    surf = find_surface(odb, inst, C.PATELLA_SURFACE)
    ncoord = node_coords(inst)
    facets = get_facets(surf, ncoord)

    # ---------------- patella-local frame (reference config) ----------------
    cen = np.array([f["cen"] for f in facets])
    A = np.array([f["area"] for f in facets])
    c0 = (cen * A[:, None]).sum(0) / A.sum()
    X = cen - c0
    cov = np.dot((X * A[:, None]).T, X) / A.sum()
    w, V = np.linalg.eigh(cov)                      # ascending
    inplane = [V[:, 1], V[:, 2]]
    pd_g, ml_g = _unit(C.PD_GLOBAL), _unit(C.ML_GLOBAL)
    dots = [abs(np.dot(v, pd_g)) for v in inplane]
    i = int(np.argmax(dots))
    pd_ax = inplane[i] * np.sign(np.dot(inplane[i], pd_g))
    ml_ax = inplane[1 - i]
    s = np.dot(ml_ax, ml_g)
    if abs(s) < 0.3:
        print("    WARNING: ML axis is nearly perpendicular to ML_GLOBAL (|cos|=%.2f); "
              "check ML_GLOBAL" % abs(s))
    ml_ax = ml_ax * (1.0 if s >= 0 else -1.0)
    nrm = np.cross(ml_ax, pd_ax)
    print("    PD axis (proximal+) = [%.2f %.2f %.2f], alignment with PD_GLOBAL %.2f"
          % (tuple(pd_ax) + (max(dots),)))
    print("    ML axis (lateral+)  = [%.2f %.2f %.2f], alignment with ML_GLOBAL %.2f"
          % (tuple(ml_ax) + (abs(s),)))

    pd_mm = np.dot(X, pd_ax)
    ml_mm = np.dot(X, ml_ax)
    oop = np.dot(X, nrm)
    pd_lo, pd_hi = pd_mm.min(), pd_mm.max()
    ml_lo, ml_hi = ml_mm.min(), ml_mm.max()
    pd_n = (pd_mm - pd_lo) / (pd_hi - pd_lo)
    ml_n = (ml_mm - ml_lo) / (ml_hi - ml_lo)
    G = int(C.GRID)
    row = np.minimum((pd_n * G).astype(int), G - 1)
    col = np.minimum((ml_n * G).astype(int), G - 1)
    cell = row * G + col
    print("    extent: PD %.1f mm x ML %.1f mm, %d facets, area %.0f mm2"
          % (pd_hi - pd_lo, ml_hi - ml_lo, len(facets), A.sum()))

    # node -> normalised position (for the peak tracker)
    surf_nodes = sorted(set(l for f in facets for l in f["nodes"]))
    def node_norm(lab):
        x = ncoord[lab] - c0
        return ((np.dot(x, pd_ax) - pd_lo) / (pd_hi - pd_lo),
                (np.dot(x, ml_ax) - ml_lo) / (ml_hi - ml_lo))

    # ---------------- frames ----------------
    frames = frame_list(odb, C.STEPS)
    key = detect_cpress_key(frames, C.CPRESS_KEY)
    flex = flexion_angles(odb, frames, C)

    ever = np.zeros(len(facets), dtype=int)
    fn_press = out_path(C, "grid_pressure_%s.csv" % C.PATIENT_ID)
    fn_peak = out_path(C, "peak_track.csv")
    fp = open(fn_press, "w")
    fk = open(fn_peak, "w")
    fp.write("patient,region,flex_angle,frame,row,col,mean_press,mean_press_contact,"
             "contact_area,peak_press,force\n")
    fk.write("patient,region,flex_angle,frame,peak_pd_norm,peak_ml_norm,peak_value\n")

    NC = G * G
    for fi, (sn, fr) in enumerate(frames):
        cp = nodal_scalar(fr, key, inst)
        nodal = [[cp.get(l, 0.0) for l in f["nodes"]] for f in facets]
        p = np.array([sum(v) / len(v) for v in nodal])
        pmax = np.array([max(v) for v in nodal])
        inc = p > C.CPRESS_EPS
        ever |= inc.astype(int)

        sA = np.bincount(cell, weights=A, minlength=NC)
        sPA = np.bincount(cell, weights=p * A, minlength=NC)
        cA = np.bincount(cell, weights=A * inc, minlength=NC)
        cPA = np.bincount(cell, weights=p * A * inc, minlength=NC)
        pk = np.zeros(NC)
        np.maximum.at(pk, cell, pmax)
        for k in range(NC):
            mp = sPA[k] / sA[k] if sA[k] > 0 else 0.0
            mpc = cPA[k] / cA[k] if cA[k] > 0 else 0.0
            fp.write("%s,%s,%.4f,%d,%d,%d,%.6g,%.6g,%.6g,%.6g,%.6g\n"
                     % (C.PATIENT_ID, REGION, flex[fi], fi, k // G, k % G,
                        mp, mpc, cA[k], pk[k], cPA[k]))

        best_lab, best_v = None, 0.0
        for l in surf_nodes:
            v = cp.get(l, 0.0)
            if v > best_v:
                best_lab, best_v = l, v
        if best_lab is None:
            fk.write("%s,%s,%.4f,%d,nan,nan,0\n" % (C.PATIENT_ID, REGION, flex[fi], fi))
        else:
            a, b = node_norm(best_lab)
            fk.write("%s,%s,%.4f,%d,%.4f,%.4f,%.6g\n"
                     % (C.PATIENT_ID, REGION, flex[fi], fi, a, b, best_v))
        if fi % 10 == 0 or fi == len(frames) - 1:
            print("    frame %3d  flex %6.1f  contact %6.1f mm2  force %7.1f N  peak %.2f MPa"
                  % (fi, flex[fi], cA.sum(), cPA.sum(), best_v))
    fp.close()
    fk.close()

    fn_geo = out_path(C, "grid_geometry.csv")
    with open(fn_geo, "w") as fg:
        fg.write("patient,region,facet,pd_norm,ml_norm,pd_mm,ml_mm,row,col,area,oop_mm,ever_cpress\n")
        for j in range(len(facets)):
            fg.write("%s,%s,%d,%.5f,%.5f,%.4f,%.4f,%d,%d,%.6g,%.4f,%d\n"
                     % (C.PATIENT_ID, REGION, j, pd_n[j], ml_n[j], pd_mm[j], ml_mm[j],
                        row[j], col[j], A[j], oop[j], ever[j]))
    odb.close()
    print("wrote %s, %s, %s" % (fn_geo, fn_press, fn_peak))
    print("done: %d frames, flexion %.1f -> %.1f deg" % (len(frames), flex[0], flex[-1]))


if __name__ == "__main__":
    main()
