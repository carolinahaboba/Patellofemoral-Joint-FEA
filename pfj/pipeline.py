"""Case -> model: runs every automatic step and writes the job, QC report and plots."""
import json
import os

import numpy as np

from . import assemble, config, io, landmarks, mesh, soft_tissue
from .geometry import mass_properties, shell_moments


def log(msg):
    print(msg, flush=True)


def read_points(cfg):
    if cfg.get("points_source") == "proposal":           # e.g. variant AutoPoints
        from . import picker
        pts = picker.auto_points(picker.load_bones(cfg), cfg)
        log("  landmark points: automatic proposals on the segmentations (no Slicer, no editing)")
        return pts
    config.check_points(cfg)
    return {k: io.read_points_folder(d) for k, d in cfg["point_dirs"].items() if d}


def resolve_side(cfg, points):
    side = str(cfg["side"]).upper()
    if side not in ("L", "R"):
        raise ValueError("Knee side not set: run with --side L/R or set side: in pfj_case.yaml")
    auto = landmarks.detect_side(points)
    if auto and auto != side:
        log("  WARNING: side is %s but the VM/VL points look like a %s knee - check!" % (side, auto))
    return side


def build_soft_tissue(cfg, points):
    f = cfg["files"]
    pat = io.stl_points(f["patella_bone_stl"])
    tib = io.stl_points(f["tibia_stl"])
    fem_c = io.stl_points(f["femur_cart_stl"])
    soft = soft_tissue.build(points, pat, tib, fem_c, cfg["soft_tissue"])
    src = cfg["soft_tissue"].get("from_inp")
    if src:                                   # tendon/VI of an existing Abaqus job
        from .inp_parts import soft_tissue_from_inp
        nT, nN, _ = soft["tendon"].shape
        hand = soft_tissue_from_inp(src, nT, nN)
        soft["tendon"], soft["vi"] = hand["tendon"], hand["vi"]
        log("  tendon + quadriceps membrane node positions taken from the job %s" % src)
        sh = cfg["soft_tissue"].get("from_inp_shift")
        if sh:
            soft["tendon"] = soft["tendon"] + np.asarray(sh, float)
            soft["vi"] = soft["vi"] + np.asarray(sh, float)
            log("  ... shifted by %s mm (the femur of that job was moved)" % list(sh))
    t = cfg["soft_tissue"].get("vi_translate")
    if t:
        soft["vi"] = soft["vi"] + np.asarray(t, float)
        log("  quadriceps membrane translated by %s mm" % list(t))
    return soft


def build_model(cfg):
    f = cfg["files"]
    m = cfg["materials"]
    log("Patient %s, variant %s  (%s)" % (cfg["id"], cfg.get("variant", ""), cfg["case_dir"]))
    points = read_points(cfg)
    for k, v in points.items():
        log("  points %-7s %d" % (k, len(v)))
    side = resolve_side(cfg, points)
    log("  knee side: %s" % side)
    if cfg["soft_tissue"].get("tto_anterior_mm"):
        log("  TTO: tendon insertion moved %.1f mm anterior" % cfg["soft_tissue"]["tto_anterior_mm"])

    log("Soft tissue (%s: patellar tendon + quadriceps membrane from %s points)"
        % ("exactly between the point rows" if cfg["soft_tissue"].get("geometry") == "points"
           else "ST.m port", cfg["soft_tissue"]["vi_source"]))
    soft = build_soft_tissue(cfg, points)
    log("  Insall-Salvati ratio (ST.m estimate): %.2f" % soft["insall_salvati"])

    log("Meshes")
    if cfg.get("mesh", {}).get("repair_articular"):
        log("  articular surface repair ON (troubleshooting, see docs/TROUBLESHOOTING.md)")
    fem, pat = mesh.load_parts(cfg)
    if cfg.get("mesh", {}).get("from_inp"):
        log("  femur and patella meshes of the job %s (cartilage hexes + bone shells as in that "
            "job; bone volume for the mass = inside the shells)" % cfg["mesh"]["from_inp"])
    log("  " + fem.summary())
    log("  " + pat.summary())
    pt = (cfg.get("patella") or {}).get("translate")
    if pt:
        pat.xyz = pat.xyz + np.asarray(pt, float)
        log("  patella translated by %s mm (troubleshooting fix-penetration)" % list(pt))

    fem_mass = mass_properties(fem.mass_moments(m["rho_bone"], m["rho_cart"],
                                                m["bone_shell_thickness"]))
    pat_mass = mass_properties(pat.mass_moments(m["rho_bone"], m["rho_cart"],
                                                m["bone_shell_thickness"]))
    for key, name in (("femur", "femur"), ("patella", "patella")):
        r = (cfg.get("rigid") or {}).get(key)
        if r:
            I6 = [float(x) for x in r["inertia"]]
            I = np.array([[I6[0], I6[3], I6[4]], [I6[3], I6[1], I6[5]], [I6[4], I6[5], I6[2]]])
            mp = (float(r["mass"]), np.asarray(r["rp"], float), I)
            if key == "femur":
                fem_mass = mp
            else:
                pat_mass = mp
            log("  %s: reference point, mass and rotary inertia as given in pfj_case.yaml "
                "(rigid: %s:)" % (name, key))
    log("  femur   mass %.4g t, COM %s" % (fem_mass[0], np.round(fem_mass[1], 2)))
    log("  patella mass %.4g t, COM %s" % (pat_mass[0], np.round(pat_mass[1], 2)))

    tib_nodes, tib_tris = io.stl_mesh(f["tibia_stl"])
    a, m1, _ = shell_moments(tib_nodes[tib_tris])
    tib_com = m1 / a
    log("  tibia: %d nodes, %d S3, centroid %s" % (len(tib_nodes), len(tib_tris), np.round(tib_com, 2)))

    fem_skin_ids = np.unique(fem.skin[:, 1:])
    fem_skin_xyz = fem.coords(fem_skin_ids)
    fem_cart_ids = np.unique(fem.cart[:, 1:])
    fem_cart_xyz = fem.coords(fem_cart_ids)
    pat_skin_ids = np.unique(pat.skin[:, 1:])
    pat_skin_xyz = pat.coords(pat_skin_ids)

    log("Femur coordinate system")
    csys = landmarks.femur_csys(fem_skin_xyz, fem_cart_xyz, pat_mass[1], side, cfg["femur_csys"])
    log("  x (patient right) %s\n  y (anterior)      %s\n  z (proximal)      %s"
        % (np.round(csys["x"], 4), np.round(csys["y"], 4), np.round(csys["z"], 4)))

    mo = cfg["mpfl"]
    if mo.get("femur_nodes") and mo.get("patella_nodes"):
        mpfl = list(zip(mo["patella_nodes"], mo["femur_nodes"]))
        f_anchor = fem.coords(mo["femur_nodes"]).mean(0)
        p_anchor = pat.coords(mo["patella_nodes"]).mean(0)
    else:
        mpfl, f_anchor, p_anchor = landmarks.mpfl_nodes(fem_skin_ids, fem_skin_xyz, pat_skin_ids,
                                                        pat_skin_xyz, csys, pat_mass[1], side, mo)
    log("  MPFL wires (patella node -> femur node): %s" % mpfl)

    plane = landmarks.place_plane(soft["plane_points"], fem_cart_xyz, csys, cfg["plane"]["gap"],
                                  point=cfg["plane"].get("point"), normal=cfg["plane"].get("normal"),
                                  method=cfg["plane"].get("method", "condyles"))
    log("Tibial plane (%s): normal %s, frontal tilt %.1f deg, gap to cartilage %.3f mm"
        % (cfg["plane"].get("method", "condyles") if cfg["plane"].get("point") is None
           else "hand-built", np.round(plane["normal"], 4), plane["frontal_tilt_deg"],
           plane["min_gap"]))
    plane["warnings"] = []
    if abs(plane["frontal_tilt_deg"]) > 10:
        plane["warnings"].append(
            "tibial plane tilted %.1f deg side-to-side (usually 0-8): the two condyles are at "
            "very different heights - check the segmentation and whether the leg was tilted in "
            "the scanner (see qc_model.png)" % plane["frontal_tilt_deg"])
    for w in plane["warnings"]:
        log("  WARNING: " + w)

    rt = (cfg.get("rigid") or {}).get("tibia")
    if rt and rt.get("rp") is not None:
        tib_com = np.asarray(rt["rp"], float)
        log("  tibia: reference point as given in pfj_case.yaml (rigid: tibia:)")

    return {
        "side": side, "points": points, "soft": soft, "femur": fem, "patella": pat,
        "femur_mass": fem_mass, "patella_mass": pat_mass,
        "tibia_nodes": tib_nodes, "tibia_tris": tib_tris, "tibia_com": tib_com,
        "csys": csys, "mpfl": mpfl, "mpfl_anchors": (f_anchor, p_anchor),
        "plane": plane, "plane_axis_angle": landmarks.axis_angle(plane["R"]),
        "fem_cart_xyz": fem_cart_xyz, "pat_skin_xyz": pat_skin_xyz,
    }


def patient_label(cfg):
    return cfg["results"].get("patient_label") or "P-%s" % cfg["id"]


def write_post_config(cfg, model, path, odb=None, out_dir="OUT"):
    """pfj_config.py for the extraction scripts. odb / out_dir: other paths (e.g. a
    hand-built model, for `compare`)."""
    lateral = -landmarks.medial_dir(model["side"])
    txt = '''# -*- coding: utf-8 -*-
"""pfj_config.py -- written automatically by PFJ-FEA for case %(id)s. Edit if needed."""
PATIENT_ID = "%(pid)s"
ODB_PATH   = %(odb)r
KNEE_SIDE  = "%(side)s"
PATELLA_INSTANCE = "PATELLA_1"
PATELLA_SURFACE  = "CARTILAGEART"
FEMUR_INSTANCE   = "FEMUR_1"
FEMUR_SURFACE    = "CARTILAGEART"
RP_INSTANCE       = "FEMUR_1"
RP_SET            = "RP-FEMUR"
FLEX_UR_COMPONENT = 1
PD_GLOBAL = (0.0, 0.0, 1.0)
ML_GLOBAL = (%(mlx).1f, %(mly).1f, %(mlz).1f)   # lateral, for this knee
STEPS      = ["squat"]
CPRESS_KEY = None
CPRESS_EPS = 0.0
GRID       = 3
OUT_DIR    = %(out)r
''' % {"id": cfg["id"], "pid": patient_label(cfg),
       "odb": (odb or cfg["job"] + ".odb").replace("\\", "/"), "out": out_dir.replace("\\", "/"),
       "side": model["side"], "mlx": lateral[0], "mly": lateral[1],
       "mlz": lateral[2]}
    with open(path, "w") as f:
        f.write(txt)


def write_report(cfg, model, path):
    fm, pm = model["femur_mass"], model["patella_mass"]
    cs = model["csys"]
    pl = model["plane"]
    L = ["PFJ-FEA build report - patient %s" % cfg["id"], "=" * 50,
         "knee side                 : %s" % model["side"],
         ("tendon / quadriceps       : exactly between the point rows (geometry: points)"
          if cfg["soft_tissue"].get("geometry") == "points" else
          "quadriceps membrane from : %s points (AP shift %.1f mm, raise %.1f mm)"
          % (cfg["soft_tissue"]["vi_source"], cfg["soft_tissue"]["vi_ap_shift"],
             cfg["soft_tissue"]["raise_muscle_new"])),
         "quadriceps translated     : %s" % (cfg["soft_tissue"].get("vi_translate") or "no"),
         "tendon + quadriceps from  : %s" % (cfg["soft_tissue"].get("from_inp") or "ST.m port"),
         "landmark points           : %s" % ("automatic proposals" if cfg.get("points_source")
                                             == "proposal" else (cfg["point_dirs"].get("RF")
                                                                 or cfg["point_dirs"].get("VI"))),
         "patella translated        : %s" % ((cfg.get("patella") or {}).get("translate") or "no"),
         "articular surface repair  : %s" % ("; ".join(
             "%s removed %d faces" % (k, sum(model[k].surface_fixes.values()))
             for k in ("femur", "patella")) if cfg.get("mesh", {}).get("repair_articular")
             else "off"),
         "Insall-Salvati (ST.m)     : %.3f" % model["soft"]["insall_salvati"],
         "",
         "Femur   mass %.6g t   COM %s" % (fm[0], np.round(fm[1], 3)),
         "        inertia (global) I11 I22 I33 I12 I13 I23 = %s"
         % np.array2string(np.array([fm[2][0, 0], fm[2][1, 1], fm[2][2, 2], fm[2][0, 1],
                                     fm[2][0, 2], fm[2][1, 2]]), precision=6),
         "Patella mass %.6g t   COM %s" % (pm[0], np.round(pm[1], 3)),
         "        inertia (global) I11 I22 I33 I12 I13 I23 = %s"
         % np.array2string(np.array([pm[2][0, 0], pm[2][1, 1], pm[2][2, 2], pm[2][0, 1],
                                     pm[2][0, 2], pm[2][1, 2]]), precision=6),
         "Tibia   centroid %s" % np.round(model["tibia_com"], 3),
         "",
         "Femur CSYS (mode %s)" % cfg["femur_csys"]["x_axis"],
         "  medial epicondyle  %s" % np.round(cs["medial_epicondyle"], 3),
         "  lateral epicondyle %s" % np.round(cs["lateral_epicondyle"], 3),
         "  anterior point     %s" % np.round(cs["anterior_point"], 3),
         "  x %s  y %s  z %s" % (np.round(cs["x"], 5), np.round(cs["y"], 5), np.round(cs["z"], 5)),
         "",
         "MPFL wires (patella node, femur node): %s" % model["mpfl"],
         "",
         "Tibial plane (%s)" % (cfg["plane"].get("method", "condyles")
                                if cfg["plane"].get("point") is None else "hand-built"),
         "  normal %s, frontal tilt %.1f deg, min gap to femoral cartilage %.3f mm"
         % (np.round(pl["normal"], 5), pl["frontal_tilt_deg"], pl["min_gap"]),
         ]
    for w in pl.get("warnings", []):
        L.append("  WARNING: " + w)
    if pl.get("condyle_lows") is not None:
        L.append("  lowest cartilage point, medial-x half %s, other half %s"
                 % (np.round(pl["condyle_lows"][0], 2).tolist(),
                    np.round(pl["condyle_lows"][1], 2).tolist()))
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")


def qc_plot(cfg, model, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fem_c = model["fem_cart_xyz"][::7]
    pat_s = model["pat_skin_xyz"][::3]
    tib = model["tibia_nodes"][::5]
    tendon, vi = model["soft"]["tendon"], model["soft"]["vi"]
    cs = model["csys"]
    pl = model["plane"]
    views = [("Sagittal (from %s)" % ("medial" if model["side"] == "L" else "lateral"), (1, 2)),
             ("Frontal (from anterior)", (0, 2)), ("Axial (from above)", (0, 1))]
    fig, axs = plt.subplots(1, 3, figsize=(18, 7))
    for ax, (title, (i, j)) in zip(axs, views):
        ax.scatter(tib[:, i], tib[:, j], s=0.3, c="0.75", label="tibia")
        ax.scatter(fem_c[:, i], fem_c[:, j], s=0.3, c="tab:blue", label="femoral cartilage")
        ax.scatter(pat_s[:, i], pat_s[:, j], s=0.3, c="tab:orange", label="patella bone")
        for k in range(tendon.shape[0]):
            ax.plot(tendon[k, :, i], tendon[k, :, j], c="tab:green", lw=0.6)
            ax.plot(vi[k, :, i], vi[k, :, j], c="tab:red", lw=0.6)
        ax.plot(vi[:, -1, i], vi[:, -1, j], "k.", ms=3, label="femur pin (quadriceps end)")
        for pn, fn in model["mpfl"]:
            p = model["patella"].coords([pn])[0]
            q = model["femur"].coords([fn])[0]
            ax.plot([p[i], q[i]], [p[j], q[j]], c="purple", lw=1.2)
        o = cs["origin"]
        for v, c, lab in ((cs["x"], "r", "x"), (cs["y"], "g", "y"), (cs["z"], "b", "z")):
            ax.annotate("", xy=(o[i] + 25 * v[i], o[j] + 25 * v[j]), xytext=(o[i], o[j]),
                        arrowprops=dict(arrowstyle="->", color=c, lw=2))
            ax.text(o[i] + 28 * v[i], o[j] + 28 * v[j], lab, color=c, fontsize=12)
        for e in (cs["medial_epicondyle"], cs["lateral_epicondyle"]):
            ax.plot(e[i], e[j], "m*", ms=12)
        if pl.get("condyle_lows") is not None:          # where the plane touches the condyles
            for q in pl["condyle_lows"]:
                ax.plot(q[i], q[j], "kv", ms=8)
        # plane outline (square, 60 mm) under the femur
        R, org = pl["R"], pl["origin"]
        sq = np.array([[-40, 0, -45], [40, 0, -45], [40, 0, 45], [-40, 0, 45], [-40, 0, -45]])
        g = org + sq @ R.T
        ax.plot(g[:, i], g[:, j], c="k", lw=1, ls="--", label="tibial plane")
        ax.set_aspect("equal")
        ax.set_title(title)
        ax.set_xlabel("xyz"[i] + " (LPS, mm)")
        ax.set_ylabel("xyz"[j] + " (LPS, mm)")
        if j == 1:
            ax.invert_yaxis()
    axs[0].legend(loc="upper left", fontsize=7, markerscale=10)
    fig.suptitle("Patient %s (%s knee): green = patellar tendon, red = quadriceps membrane, purple = MPFL, "
                 "stars = epicondyles, triangles = plane contact on the condyles, arrows = femur CSYS" % (cfg["id"], model["side"]))
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def build(cfg):
    os.makedirs(cfg["out_dir"], exist_ok=True)
    model = build_model(cfg)
    cid = cfg["id"]
    out = cfg["out_dir"]
    soft_tissue.write_legacy_inp(model["soft"], os.path.join(out, "soft_tissue_%s.inp" % cid),
                                 os.path.join(out, "plane_%s.inp" % cid))
    job = assemble.write_job(os.path.join(out, "%s.inp" % cfg["job"]), cfg, model)
    cs = model["csys"]
    with open(os.path.join(out, "pfj_meta.json"), "w") as f:
        json.dump({"id": cid, "variant": cfg.get("variant"), "side": model["side"],
                   "job": cfg["job"], "femur_axes": {k: [float(v) for v in cs[k]] for k in "xyz"},
                   "femur_origin": [float(v) for v in cs["origin"]],
                   "mpfl": [[int(a), int(b)] for a, b in model["mpfl"]]}, f, indent=1)
    log("Wrote %s" % job)
    write_report(cfg, model, os.path.join(out, "build_report.txt"))
    write_post_config(cfg, model, os.path.join(out, "pfj_config.py"))
    try:
        qc_plot(cfg, model, os.path.join(out, "qc_model.png"))
        log("Wrote QC figure %s" % os.path.join(out, "qc_model.png"))
    except Exception as exc:                      # plotting must never block the build
        log("  (QC plot skipped: %s)" % exc)
    return model
