# -*- coding: utf-8 -*-
"""step 2: femur facets in contact + distance to the patella patch (cutoff picked later
from the histogram).  abq2024 python dump_pf_femur.py
"""
from __future__ import print_function, division
import numpy as np
from odbAccess import openOdb
import pfj_config as C
from pfj_common import (find_instance, find_surface, get_facets, node_coords, frame_list,
                        detect_cpress_key, nodal_scalar, nodal_vector, flexion_angles,
                        check_paths, out_path)

NO_PATCH = 999.0   # distance written when the patella has no contact in that frame


def facet_pressure(facets, cp):
    return np.array([sum(cp.get(l, 0.0) for l in f["nodes"]) / len(f["nodes"]) for f in facets])


def deformed_centroids(facets, ncoord, U, idx):
    z = np.zeros(3)
    return np.array([np.mean([ncoord[l] + U.get(l, z) for l in facets[j]["nodes"]], axis=0)
                     for j in idx]).reshape(-1, 3)


def min_dist(P, Q, chunk=2000):
    out = np.empty(len(P))
    for s in range(0, len(P), chunk):
        d2 = ((P[s:s + chunk, None, :] - Q[None, :, :]) ** 2).sum(-1)
        out[s:s + chunk] = np.sqrt(d2.min(1))
    return out


def main():
    check_paths(C)
    print("Femur extraction: patient %s, odb %s" % (C.PATIENT_ID, C.ODB_PATH))
    odb = openOdb(path=C.ODB_PATH, readOnly=True)
    finst = find_instance(odb, C.FEMUR_INSTANCE)
    pinst = find_instance(odb, C.PATELLA_INSTANCE)
    if finst.name == pinst.name:
        raise ValueError("FEMUR_INSTANCE and PATELLA_INSTANCE resolve to the same instance")
    print("  femur:")
    fsurf = find_surface(odb, finst, C.FEMUR_SURFACE)
    fco = node_coords(finst)
    ffac = get_facets(fsurf, fco)
    print("  patella:")
    psurf = find_surface(odb, pinst, C.PATELLA_SURFACE)
    pco = node_coords(pinst)
    pfac = get_facets(psurf, pco)
    fA = np.array([f["area"] for f in ffac])

    fn_geo = out_path(C, "femur_geom_xyz.csv")
    with open(fn_geo, "w") as fg:
        fg.write("patient,facet,cx,cy,cz,area\n")
        for j, f in enumerate(ffac):
            fg.write("%s,%d,%.5f,%.5f,%.5f,%.6g\n" % ((C.PATIENT_ID, j) + tuple(f["cen"]) + (f["area"],)))
    c = np.array([f["cen"] for f in ffac])
    print("    femur cartilage extent x %.1f, y %.1f, z %.1f mm"
          % tuple(c.max(0) - c.min(0)))

    frames = frame_list(odb, C.STEPS)
    key = detect_cpress_key(frames, C.CPRESS_KEY)
    flex = flexion_angles(odb, frames, C)

    fn_raw = out_path(C, "femur_contact_raw.csv")
    fr_out = open(fn_raw, "w")
    fr_out.write("patient,flex_angle,frame,facet,pressure,area,dist_patella_mm\n")
    nrows = 0
    for fi, (sn, fr) in enumerate(frames):
        fp = facet_pressure(ffac, nodal_scalar(fr, key, finst))
        pp = facet_pressure(pfac, nodal_scalar(fr, key, pinst))
        fidx = np.where(fp > C.CPRESS_EPS)[0]
        pidx = np.where(pp > C.CPRESS_EPS)[0]
        if len(fidx) == 0:
            continue
        if len(pidx):
            Uf = nodal_vector(fr, "U", finst)
            Up = nodal_vector(fr, "U", pinst)
            d = min_dist(deformed_centroids(ffac, fco, Uf, fidx),
                         deformed_centroids(pfac, pco, Up, pidx))
        else:
            d = np.full(len(fidx), NO_PATCH)
        for j, dj in zip(fidx, d):
            fr_out.write("%s,%.4f,%d,%d,%.6g,%.6g,%.4f\n"
                         % (C.PATIENT_ID, flex[fi], fi, j, fp[j], fA[j], dj))
        nrows += len(fidx)
        if fi % 10 == 0 or fi == len(frames) - 1:
            near = int((d < 3.0).sum())
            print("    frame %3d  flex %6.1f  femur contact facets %5d  (%d within 3 mm of patella patch)"
                  % (fi, flex[fi], len(fidx), near))
    fr_out.close()
    odb.close()
    print("wrote %s (%d facets), %s (%d rows)" % (fn_geo, len(ffac), fn_raw, nrows))
    print("done: %d frames, flexion %.1f -> %.1f deg" % (len(frames), flex[0], flex[-1]))


if __name__ == "__main__":
    main()
