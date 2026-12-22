# -*- coding: utf-8 -*-
"""step 4 (optional): raw patella facet contact per frame, for p95/p98 peaks.
facet ids = grid_geometry.csv.  abq2024 python dump_pf_patella.py
"""
from __future__ import print_function, division
import numpy as np
from odbAccess import openOdb
import pfj_config as C
from pfj_common import (find_instance, find_surface, get_facets, node_coords, frame_list,
                        detect_cpress_key, nodal_scalar, flexion_angles, check_paths, out_path)


def main():
    check_paths(C)
    print("Patella raw dump: patient %s, odb %s" % (C.PATIENT_ID, C.ODB_PATH))
    odb = openOdb(path=C.ODB_PATH, readOnly=True)
    inst = find_instance(odb, C.PATELLA_INSTANCE)
    surf = find_surface(odb, inst, C.PATELLA_SURFACE)
    facets = get_facets(surf, node_coords(inst))
    A = np.array([f["area"] for f in facets])
    print("    %d patella facets, area %.0f mm2" % (len(facets), A.sum()))

    frames = frame_list(odb, C.STEPS)
    key = detect_cpress_key(frames, C.CPRESS_KEY)
    flex = flexion_angles(odb, frames, C)

    fn = out_path(C, "patella_contact_raw.csv")
    fo = open(fn, "w")
    fo.write("patient,flex_angle,frame,facet,pressure,pmax_node,area\n")
    nrows = 0
    for fi, (sn, fr) in enumerate(frames):
        cp = nodal_scalar(fr, key, inst)
        nodal = [[cp.get(l, 0.0) for l in f["nodes"]] for f in facets]
        p = np.array([sum(v) / len(v) for v in nodal])
        pm = np.array([max(v) for v in nodal])
        idx = np.where(p > C.CPRESS_EPS)[0]
        for j in idx:
            fo.write("%s,%.4f,%d,%d,%.6g,%.6g,%.6g\n" % (C.PATIENT_ID, flex[fi], fi, j, p[j], pm[j], A[j]))
        nrows += len(idx)
        if fi % 10 == 0 or fi == len(frames) - 1:
            print("    frame %3d  flex %6.1f  contact facets %5d  max facet p %.2f MPa"
                  % (fi, flex[fi], len(idx), p.max() if len(p) else 0.0))
    fo.close()
    odb.close()
    print("wrote %s (%d rows); done: %d frames, flexion %.1f -> %.1f deg"
          % (fn, nrows, len(frames), flex[0], flex[-1]))


if __name__ == "__main__":
    main()
