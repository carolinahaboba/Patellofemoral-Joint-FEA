# -*- coding: utf-8 -*-
"""step 0, read-only: dump instance/surface/set names, steps, CPRESS, UR for pfj_config.py

    abq2024 python inspect_contacts.py [Job-3.odb]
"""
from __future__ import print_function
import sys
import math
from odbAccess import openOdb


def vdata(v):
    if "DOUBLE" in str(getattr(v, "precision", "")).upper():
        d = v.dataDouble
        return d() if callable(d) else d
    try:
        return v.data
    except:
        d = v.dataDouble
        return d() if callable(d) else d

try:
    import pfj_config as C
    ODB = C.ODB_PATH
except Exception:
    C = None
    ODB = "Job-1.odb"
if len(sys.argv) > 1 and sys.argv[-1].lower().endswith(".odb"):
    ODB = sys.argv[-1]

print("ODB:", ODB)
odb = openOdb(path=ODB, readOnly=True)
ra = odb.rootAssembly

print("\n=== 1. instances: surfaces and node sets ===")
for iname in sorted(ra.instances.keys()):
    inst = ra.instances[iname]
    print("  instance %-20s  nodes=%d" % (iname, len(inst.nodes)))
    for s in sorted(inst.surfaces.keys()):
        print("      surface  ", s)
    for s in sorted(inst.nodeSets.keys()):
        print("      node set ", s)
print("  assembly surfaces :", sorted(ra.surfaces.keys()))
print("  assembly node sets:", sorted(ra.nodeSets.keys()))

print("\n=== 2. element types per instance surface ===")
for iname in sorted(ra.instances.keys()):
    inst = ra.instances[iname]
    for s in sorted(inst.surfaces.keys()):
        try:
            els = inst.surfaces[s].elements
            types = set()
            for e in els:
                if hasattr(e, "type"):
                    types.add(str(e.type))
                else:
                    for e2 in e:
                        types.add(str(e2.type))
            print("  %s.%s : %d elements, types %s" % (iname, s, len(els), sorted(types)))
        except Exception:
            pass

print("\n=== 3. steps ===")
for sn, st in odb.steps.items():
    print("  step %-20s frames=%d   last frame value=%s"
          % (sn, len(st.frames), st.frames[-1].frameValue))

step = list(odb.steps.values())[-1]
fr = step.frames[len(step.frames) // 2]
print("\n=== 4. contact outputs (last step, middle frame) ===")
cpress_keys = []
for k in fr.fieldOutputs.keys():
    ku = k.upper()
    if any(t in ku for t in ("CPRESS", "CSHEAR", "CSTATUS", "CNORMF", "CAREA")):
        insts = set(v.instance.name if v.instance is not None else "None"
                    for v in fr.fieldOutputs[k].values)
        print("  key=%r  instances=%s" % (k, sorted(insts)))
        if ku.startswith("CPRESS"):
            cpress_keys.append(k)
for k in cpress_keys:
    cnt = {}
    for v in fr.fieldOutputs[k].values:
        if vdata(v) > 0.0:
            n = v.instance.name if v.instance is not None else "None"
            cnt[n] = cnt.get(n, 0) + 1
    print("  CPRESS>0 nodes per instance for %r: %s" % (k, cnt))
if not cpress_keys:
    print("  !! no CPRESS output: request CSTRESS in the field output")

print("\n=== 5. candidate flexion RPs (node sets with UR output) ===")
first, last = step.frames[0], step.frames[-1]
if "UR" in last.fieldOutputs.keys():
    cands = [(None, n, ra.nodeSets[n]) for n in ra.nodeSets.keys()]
    for iname in ra.instances.keys():
        for n in ra.instances[iname].nodeSets.keys():
            cands.append((iname, n, ra.instances[iname].nodeSets[n]))
    for iname, n, ns in cands:
        try:
            v1 = last.fieldOutputs["UR"].getSubset(region=ns).values
            if len(v1) == 0 or len(v1) > 5:
                continue
            v0 = first.fieldOutputs["UR"].getSubset(region=ns).values
            d = [math.degrees(vdata(v1[0])[i] - vdata(v0[0])[i]) for i in range(3)]
            print("  %-12s %-25s  rotation UR1/UR2/UR3 = %7.1f %7.1f %7.1f deg"
                  % (iname or "(assembly)", n, d[0], d[1], d[2]))
        except Exception:
            pass
    print("  -> the flexion RP is the set rotating ~90-100 deg; the big component is FLEX_UR_COMPONENT")
else:
    print("  no UR field output (scripts will fall back to a rigid-body fit of the femur)")

odb.close()
print("\ndone. Copy the names into pfj_config.py.")
