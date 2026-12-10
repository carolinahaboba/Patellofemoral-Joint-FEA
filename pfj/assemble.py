"""Write the complete, run-ready Abaqus/Explicit job (Job-####.inp).

This reproduces everything the SOP does by hand in Abaqus/CAE (parts, renaming, copy
objects, sections, deleting the solid bone, reference points + inertia, femur CSYS, plane,
wires, sets, rigid bodies, general contact, steps, BCs, loads, outputs) as text, in the
same form Abaqus/CAE writes it for a hand-built job.
"""
import datetime
import re

import numpy as np

from . import __version__
from .io import fmt_ids

F = lambda x: repr(round(float(x), 9))


def _vec(v):
    return ", ".join(F(x) for x in v)


def _nodes(lines, ids, xyz):
    lines.append("*Node")
    for i, p in zip(ids, xyz):
        lines.append("%7d, %s, %s, %s" % (i, F(p[0]), F(p[1]), F(p[2])))


def _elements(lines, etype, conn, elset=None):
    lines.append("*Element, type=%s%s" % (etype, (", elset=" + elset) if elset else ""))
    for row in conn:
        lines.append(", ".join(str(int(x)) for x in row))


def _elset(lines, name, ids, internal=False):
    ids = np.sort(np.asarray(ids, dtype=int))
    tag = ", internal" if internal else ""
    if len(ids) and np.all(np.diff(ids) == 1):
        lines.append("*Elset, elset=%s%s, generate" % (name, tag))
        lines.append("%d, %d, 1" % (ids[0], ids[-1]))
    else:
        lines.append("*Elset, elset=%s%s" % (name, tag))
        lines.append(fmt_ids(ids))


def bone_part(lines, part, name, rp_label, mass, com, inertia):
    """Femur / Patella part: cartilage hexes + bone shell skin (solid bone deleted)."""
    used = np.unique(np.concatenate([part.cart[:, 1:].ravel(), part.skin[:, 1:].ravel()]))
    lines.append("*Part, name=%s" % name)
    _nodes(lines, used, part.coords(used))
    _elements(lines, "C3D8R", part.cart)
    _elements(lines, "S4R", part.skin)
    rp = int(part.node_ids.max()) + 1
    _nodes(lines, [rp], [com])
    lines.append("*Nset, nset=%s" % rp_label)
    lines.append(" %d," % rp)
    _elset(lines, "CARTILAGE", part.cart[:, 0])
    _elset(lines, "BONE_SURF", part.skin[:, 0])
    surf = []
    for fno, ids in part.cart_art.items():
        if len(ids):
            _elset(lines, "_CARTILAGEART_S%d" % fno, ids, internal=True)
            surf.append("_CARTILAGEART_S%d, S%d" % (fno, fno))
    lines.append("*Surface, type=ELEMENT, name=CARTILAGEART")
    lines += surf
    _elset(lines, "_BONE_SURF_SPOS", part.skin[:, 0], internal=True)
    lines += ["*Surface, type=ELEMENT, name=ALL_BONE", "_BONE_SURF_SPOS, SPOS",
              "*Surface, type=ELEMENT, name=BONE_SURF_FEM", "_BONE_SURF_SPOS, SPOS",
              "** Section: Section-2-CARTILAGE",
              "*Solid Section, elset=CARTILAGE, material=CARTILAGE", ",",
              "** Section: Section-3-BONE_SURF",
              "*Shell Section, elset=BONE_SURF, material=BONE_DENS", "1., 5"]
    eid = int(max(part.cart[:, 0].max(), part.skin[:, 0].max())) + 1
    tag = "%s_Inertia-%s" % (rp_label, name.lower())
    I = inertia
    lines += ["*Element, type=MASS, elset=%s_MASS_" % tag, "%d, %d" % (eid, rp),
              "*Mass, elset=%s_MASS_" % tag, "%s," % F(mass),
              "*Element, type=ROTARYI, elset=%s_ROTI_" % tag, "%d, %d" % (eid + 1, rp),
              "*Rotary Inertia, elset=%s_ROTI_" % tag,
              ", ".join(F(x) for x in (I[0, 0], I[1, 1], I[2, 2], I[0, 1], I[0, 2], I[1, 2])),
              "*End Part", "**"]


def tibia_part(lines, nodes, tris, com):
    lines.append("*Part, name=Tibia")
    ids = np.arange(1, len(nodes) + 1)
    _nodes(lines, ids, nodes)
    conn = np.column_stack([np.arange(1, len(tris) + 1), tris + 1])
    _elements(lines, "S3", conn)
    rp = len(nodes) + 1
    _nodes(lines, [rp], [com])
    lines += ["*Nset, nset=RP-Tibia", " %d," % rp]
    _elset(lines, "TibiaALL", conn[:, 0])
    lines += ["** Section: Section-3-BONE_SURF",
              "*Shell Section, elset=TibiaALL, material=BONE_DENS", "1., 5", "*End Part", "**"]


def membrane_part(lines, name, pts, n_len_elems, material, thickness):
    """MATLAB layout: node i+(y-1)*nN, strand y, node 1 at the patella."""
    nT, nN, _ = pts.shape
    lines.append("*Part, name=%s" % name)
    _nodes(lines, np.arange(1, nT * nN + 1), pts.reshape(-1, 3))
    conn = []
    for y in range(nT - 1):
        for i in range(1, n_len_elems + 1):
            a = i + y * nN
            conn.append((a, a, i + (y + 1) * nN, i + 1 + (y + 1) * nN, i + 1 + y * nN))
    conn = np.array(conn)
    _elements(lines, "M3D4R", conn)
    lines += ["*Nset, nset=NTENDONSET1, generate", "1, %d, 1" % (nT * nN)]
    _elset(lines, "ELTENDONSET1", conn[:, 0])
    _elset(lines, "_SURF-1_", conn[:, 0], internal=True)
    lines += ["*Surface, type=ELEMENT, name=SURF-1", "_SURF-1_,",
              "*Membrane Section, elset=ELTENDONSET1, material=%s" % material,
              "%s," % F(thickness), "*End Part", "**"]


def _template_body(path):
    """Everything after *End Assembly in the template: amplitudes, materials, contact props."""
    with open(path, encoding="latin-1") as f:
        txt = f.read().splitlines()
    for i, l in enumerate(txt):
        if l.strip().upper().startswith("*END ASSEMBLY"):
            return [x for x in txt[i + 1:] if x.strip()]
    raise ValueError("template %s has no *End Assembly line" % path)


def _set_friction(body, friction):
    """Template lines with the *Friction value of the named interaction properties replaced
    (validation: friction as in a hand-built job)."""
    if not friction:
        return body
    want = {str(k).upper(): v for k, v in friction.items()}
    out, cur, seen = list(body), None, set()
    for i, l in enumerate(out):
        u = l.strip().upper()
        if u.startswith("*SURFACE INTERACTION"):
            m = re.search(r"NAME\s*=\s*\"?([^\",]+)", l, re.I)
            cur = m.group(1).strip().upper() if m else None
        elif u.startswith("*FRICTION") and cur in want and i + 1 < len(out):
            out[i + 1] = "%s," % F(want[cur])
            seen.add(cur)
        elif u.startswith("*") and not u.startswith(("*FRICTION", "*SURFACE BEHAVIOR")):
            cur = None
    missing = set(want) - seen
    if missing:
        raise ValueError("friction: no *Friction for %s in the template" % ", ".join(missing))
    return out


def write_job(path, cfg, model):
    """model: dict produced by pipeline.build_model()."""
    cid = cfg["id"]
    side = model["side"]
    L = ["*Heading",
         "** Job name: %s Model name: Model-%s" % (cfg["job"], cid),
         "** Generated by: PFJ-FEA %s on %s (side %s, variant %s)"
         % (__version__, datetime.date.today(), side, cfg.get("variant", "")),
         "*Preprint, echo=NO, model=NO, history=NO, contact=NO",
         "**", "** PARTS", "**"]
    fem, pat = model["femur"], model["patella"]
    bone_part(L, fem, "Femur", "RP-Femur", *model["femur_mass"])
    bone_part(L, pat, "Patella", "RP-Patella", *model["patella_mass"])
    L += ["*Part, name=Plane", "*End Part", "**"]
    st = cfg["soft_tissue"]
    tendon, vi = model["soft"]["tendon"], model["soft"]["vi"]
    nT, nN, _ = tendon.shape
    membrane_part(L, "TENDON", tendon, nN - 1, "PAT_TENDON_HYPER", st["tendon_thickness"])
    tibia_part(L, model["tibia_nodes"], model["tibia_tris"], model["tibia_com"])
    membrane_part(L, "VI", vi, nN - 2, "QUAD_TENDON_HYPER", st["quad_thickness"])

    # ------------------------------------------------------------------ assembly
    pl = model["plane"]
    ax, ang = model["plane_axis_angle"]
    o = pl["origin"]
    h0, h1 = cfg["plane"]["half_length"]
    L += ["**", "** ASSEMBLY", "**", "*Assembly, name=Assembly", "**"]
    for inst, part in (("Femur_1", "Femur"), ("Patella_1", "Patella"), ("TENDON-1", "TENDON"),
                       ("VI-1", "VI"), ("Tibia_1", "Tibia")):
        L += ["*Instance, name=%s, part=%s" % (inst, part), "*End Instance", "**"]
    L += ["*Instance, name=Plane-1, part=Plane",
          _vec(o),
          "%s, %s, %s" % (_vec(o), _vec(o + ax), F(ang)),
          "*Surface, type=CYLINDER, name=PlaneSurf",
          "START, %s, 0." % F(-h0),
          " LINE, %s, 0." % F(h1),
          "*End Instance", "**"]
    # wire 1: femur pin (quad connector), nodes nN-1 -> nN of each VI strand
    L.append("*Element, type=CONN3D2")
    eid = 0
    for y in reversed(range(nT)):
        eid += 1
        L.append("%d, VI-1.%d, VI-1.%d" % (eid, y * nN + nN - 1, y * nN + nN))
    n_w1 = eid
    L += ["*Connector Section, elset=Wire-1-Set-1, behavior=ConnProp-1_QUAD", "Axial,"]
    L.append("*Element, type=CONN3D2")
    for p_node, f_node in model["mpfl"]:
        eid += 1
        L.append("%d, Patella_1.%d, Femur_1.%d" % (eid, p_node, f_node))
    L += ["*Connector Section, elset=Wire-2-Set-1, behavior=ConnProp-2_MPFL", "Axial,",
          "*Elset, elset=Wire-1-Set-1, generate", "1, %d, 1" % n_w1,
          "*Elset, elset=Wire-2-Set-1, generate", "%d, %d, 1" % (n_w1 + 1, eid),
          '*Nset, nset="all patella nodes", instance=VI-1, generate',
          "1, %d, %d" % ((nT - 1) * nN + 1, nN),
          '*Nset, nset="all patella nodes", instance=TENDON-1, generate',
          "1, %d, %d" % ((nT - 1) * nN + 1, nN),
          '*Nset, nset="femur pin", instance=VI-1, generate',
          "%d, %d, %d" % (nN, nT * nN, nN),
          "*Nset, nset=tibtub, instance=TENDON-1, generate",
          "%d, %d, %d" % (nN, nT * nN, nN),
          "*Nset, nset=_T-Femur_1-femurCSYS, internal",
          "Femur_1.RP-Femur,", "Patella_1.RP-Patella,", "Tibia_1.RP-Tibia,",
          "*Transform, nset=_T-Femur_1-femurCSYS",
          "%s, %s" % (_vec(model["csys"]["x"]), _vec(model["csys"]["y"])),
          "** Constraint: Constraint-femur",
          '*Rigid Body, ref node=Femur_1.RP-Femur, elset=Femur_1.BONE_SURF, pin nset="femur pin"',
          "** Constraint: Constraint-patella",
          '*Rigid Body, ref node=Patella_1.RP-Patella, elset=Patella_1.BONE_SURF, '
          'pin nset="all patella nodes"',
          "** Constraint: Constraint-tibia",
          "*Rigid Body, ref node=Tibia_1.RP-Tibia, elset=Tibia_1.TibiaALL, pin nset=tibtub, "
          "analytical surface=Plane-1.PlaneSurf",
          "*End Assembly"]
    ld = cfg["loads"]
    L += ["*Connector Behavior, name=ConnProp-1_QUAD", "*Connector Elasticity, component=1",
          "%s," % F(ld["connector_stiffness_quad"]),
          "*Connector Behavior, name=ConnProp-2_MPFL", "*Connector Elasticity, component=1",
          "%s," % F(ld["connector_stiffness_mpfl"])]
    L += _set_friction(_template_body(cfg["files"]["template"]), cfg.get("friction"))
    for amp in (cfg.get("amplitudes_extra") or {}).values():     # validation: as in a job
        opt = (", " + amp["options"]) if amp.get("options") else ""
        L.append('*Amplitude, name="%s"%s' % (amp["name"], opt))
        v = [F(x) for x in amp["values"]]
        L += [", ".join(v[i:i + 8]) for i in range(0, len(v), 8)]

    # ------------------------------------------------------------------ initial state
    rps = (("fixed femur", "Femur_1.RP-Femur"), ("fixed patella", "Patella_1.RP-Patella"),
           ("fixed tibia", "Tibia_1.RP-Tibia"))

    L += ["**", "** CONTACT INITIALIZATION DATA", "**",
          "*Contact Initialization Data, name=CInit-1, INTERFERENCE FIT",
          "**", "** BOUNDARY CONDITIONS", "**"]
    for name, node in rps:
        L += ["** Name: %s Type: Velocity/Angular velocity" % name, "*Boundary, type=VELOCITY"]
        L += ["%s, %d, %d" % (node, d, d) for d in range(1, 7)]
    L += ["**", "** INTERACTIONS", "**", "** Interaction: Int-1", "*Contact, op=NEW",
          "*Contact Inclusions",
          "Femur_1.CARTILAGEART , Patella_1.CARTILAGEART",
          "Femur_1.CARTILAGEART , Plane-1.PlaneSurf",
          "Femur_1.BONE_SURF_FEM , VI-1.SURF-1",
          "Femur_1.BONE_SURF_FEM , Patella_1.CARTILAGEART",
          "*Contact Property Assignment",
          " ,  , INTPROP-1",
          "Femur_1.CARTILAGEART , Patella_1.CARTILAGEART , INTPROP-1",
          "Femur_1.CARTILAGEART , Plane-1.PlaneSurf , INTPROP-1",
          "*Contact Initialization Assignment",
          "Femur_1.CARTILAGEART , Patella_1.CARTILAGEART , CInit-1",
          "Femur_1.CARTILAGEART , Plane-1.PlaneSurf , CInit-1"]

    sp = cfg["steps"]
    kin = cfg["kinematics"]
    ie_sign = kin["ie_sign"] if kin["ie_sign"] is not None else (-1.0 if side == "L" else 1.0)

    dts = sp.get("mass_scaling_dt_steps") or [sp["mass_scaling_dt"]] * 3

    def step_head(name, time, k):
        q = '"%s"' % name if " " in name else name
        return ["** ----------------------------------------------------------------", "**",
                "** STEP: %s" % name, "**",
                "*Step, name=%s, nlgeom=YES" % q, "*Dynamic, Explicit", ", %s" % F(time),
                "*Bulk Viscosity", "0.06, 1.2",
                "** Mass Scaling: Semi-Automatic", "**               Whole Model",
                "*Fixed Mass Scaling, dt=%s, type=below min" % F(dts[k]),
                "**", "** BOUNDARY CONDITIONS", "**"]

    def vbc(name, node, dofs, amp=None, values=None):
        a = ", amplitude=%s" % amp if amp else ""
        out = ["** Name: %s Type: Velocity/Angular velocity" % name,
               "*Boundary, op=NEW%s, type=VELOCITY" % a]
        for k, d in enumerate(dofs):
            v = "" if values is None else ", %s" % F(values[k])
            out.append("%s, %d, %d%s" % (node, d, d, v))
        return out

    std_out = ["**", "** OUTPUT REQUESTS", "**",
               "*Restart, write, number interval=1, time marks=NO", "**",
               "** FIELD OUTPUT: F-Output-1", "**", "*Output, field, variable=PRESELECT", "**",
               "** HISTORY OUTPUT: H-Output-1", "**", "*Output, history, variable=PRESELECT",
               "*End Step"]
    # step 1: tibia translation (tibia pushed up into the femur by the 50 N load)
    tib_load = ["**", "** LOADS", "**", "** Name: Load-Tibia   Type: Concentrated force",
                "*Cload", "Tibia_1.RP-Tibia, 3, %s" % F(ld["tibia_force"])]
    tstep = int(ld.get("tibia_force_step") or 1)
    L += step_head("tibia transl", sp["tibia_transl_time"], 0)
    L += vbc("fixed femur", rps[0][1], range(1, 7))
    L += vbc("fixed patella", rps[1][1], range(1, 7))
    L += vbc("fixed tibia", rps[2][1], (1, 2, 4, 6))
    L += tib_load if tstep == 1 else []
    L += std_out
    # step 2: free patella
    L += step_head("free pat", sp["free_pat_time"], 1)
    L += vbc("fixed femur", rps[0][1], range(1, 7))
    L += ["** Name: fixed patella Type: Velocity/Angular velocity", "*Boundary, op=NEW"]
    L += vbc("fixed tibia", rps[2][1], (1, 2, 4, 6))
    L += tib_load if tstep == 2 else []
    L += std_out
    # step 3: squat
    L += step_head("squat", sp["squat_time"], 2)
    L += vbc("fixed femur", rps[0][1], (1, 2, 3, 5, 6))
    L += vbc("fixed tibia", rps[2][1], (1, 4))
    L += vbc("flex femur", rps[0][1], (4,), kin["flex_amplitude"], (kin["flex_sign"],))
    L += vbc("ie rot tib", rps[2][1], (6,), kin["ie_amplitude"], (ie_sign,))
    L += vbc("transl tib", rps[2][1], (2,), kin["translation_amplitude"],
             (kin["translation_sign"],))
    def amp(k):
        return ', amplitude="%s"' % ld[k] if ld.get(k) else ""
    L += (tib_load if tstep == 3 else ["**", "** LOADS", "**"])
    L += ["** Name: Load-MPFL   Type: Connector force",
          "*Connector Load%s" % amp("mpfl_connector_amplitude"),
          "Wire-2-Set-1, 1, %s" % F(ld["mpfl_connector_force"]),
          "** Name: Load-RF   Type: Connector force",
          "*Connector Load%s" % amp("quad_connector_amplitude"),
          "Wire-1-Set-1, 1, %s" % F(ld["quad_connector_force"]),
          "**", "** OUTPUT REQUESTS", "**",
          "*Restart, write, number interval=1, time marks=NO", "**",
          "** FIELD OUTPUT: F-Output-2", "**",
          "*Output, field, number interval=%d" % sp["wire_field_intervals"],
          "*Element Output, elset=Wire-1-Set-1, directions=YES", "CTF, ", "**",
          "** FIELD OUTPUT: F-Output-1", "**",
          "*Output, field, variable=PRESELECT, number interval=%d" % sp["field_intervals"], "**",
          "** HISTORY OUTPUT: H-Output-2", "**",
          "*Output, history, time interval=%s" % F(sp["history_time_interval"]),
          "*Contact Output, surface=Femur_1.CARTILAGEART", "CAREA, CFTM, XT1, XT2, XT3", "**",
          "** HISTORY OUTPUT: H-Output-3", "**",
          "*Contact Output, surface=Patella_1.CARTILAGEART", "CAREA, CFTM, XT1, XT2, XT3", "**",
          "** HISTORY OUTPUT: H-Output-1", "**",
          "*Output, history, variable=PRESELECT, time interval=%s" % F(sp["history_time_interval"]),
          "*End Step"]
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")
    return path
