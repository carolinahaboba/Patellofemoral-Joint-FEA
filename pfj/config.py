"""Case file (pfj_case.yaml) handling: defaults, auto-discovery of the input files."""
import copy
import glob
import os
import re

DEFAULTS = {
    "id": None,                 # default: STL name before _FEM-B / _FEMB (123456_FEMB_L.stl -> 123456)
    "side": None,               # "L" or "R". Asked at the start of the first run and saved here
    "files": {                  # relative to the patient folder; null = auto-detect
        "femur_bone_stl": None, "femur_cart_stl": None, "patella_bone_stl": None,
        "patella_cart_stl": None, "tibia_stl": None,
        "femur_mesh": None,     # femur_####.inp (Cubit export) or .e (Sculpt/epu)
        "patella_mesh": None,
        "template": None,       # null = pfj/data/template.inp (materials, amplitudes, contact props)
    },
    "points": {                 # Slicer point folders (relative to the patient folder)
        "RF": "RF", "VI": "VI", "INFPAT": "INFPAT", "SUPPAT": "SUPPAT", "TIBTUB": "TIBTUB",
        "VM": "VM", "VL": "VL",
    },
    "soft_tissue": {            # ST.m parameters (defaults = ST.m)
        "geometry": "stm",      # "stm": as ST.m (points steer the structures);
                                # "points": tendon/VI start and end exactly on the point rows
        "vi_source": "auto",    # "RF" (VI = RF shifted), "VI" (own VI folder), "auto"
        "vi_ap_shift": None,    # null -> 10 mm if VI is built from RF points, 0 if from VI points
        "transl_pat": 0.0, "transl_pat_ap": 0.0,
        "raise_muscle": 10.0, "raise_muscle_new": 10.0,
        "tibial_tub_ap": 0.0, "tibial_tub_ml": 0.0,   # raw ST.m shifts (+y = posterior!)
        "tto_anterior_mm": 0.0,  # tibial tubercle osteotomy: tendon insertion moved anteriorly
        "width_scale": 0.7, "num_tendons": 20, "num_nodes_old": 20,
        "ant_perct": 0.4, "med_lat_extension": 15.0, "scale_vi": 0.5,
        "flip_vi": False,
        "muscle_line_full_width": False,   # True = fix ST.m quirk (see MATLAB_PORT_NOTES)
        "tendon_thickness": 3.0, "quad_thickness": 3.0,
        "vi_translate": None,    # [x, y, z] mm (scan axes): move the whole VI, like translating
                                 # the VI instance in Abaqus/CAE
        "from_inp": None,        # validation: take tendon + VI nodes from a hand-built job .inp
        "from_inp_shift": None,  # [x, y, z] mm added to the from_inp nodes (the hand-built femur
                                 #   was moved in CAE: shift back into the femur's frame)
    },
    "femur_csys": {
        "x_axis": "epicondyles",       # "epicondyles" (3D) or "axial" (projected on scan axial plane)
        "medial_epicondyle": None,     # [x,y,z] to override the automatic landmark
        "lateral_epicondyle": None,
        "anterior_point": None,        # default: patella centre (COM)
        "epicondyle_min_cart_dist": 3.0,   # epicondyles only on bone >= this far from cartilage
        "axes": None,                  # {x: [..], y: [..]} use these axes directly (e.g. the
                                       # *Transform line of a hand-built model); z = x cross y
    },
    "picking": {},                     # overrides of the point proposals (see pfj/picker.py)
    "points_source": "folders",        # "folders" (Slicer / picked) or "proposal" (automatic)
    "mesh": {
        "repair_articular": False,     # troubleshooting: set by  python -m pfj fixsurface
        "from_inp": None,              # validation: femur + patella meshes of a hand-built job
                                       #   .inp instead of the Sculpt meshes
    },
    "patella": {
        "translate": None,             # troubleshooting: [x, y, z] mm, set by fix-penetration
    },
    "plane": {
        "method": "condyles",          # tangent to both condyles (lowest cartilage points);
                                       # "stm" = through the 3 ST.m points (older models)
        "gap": 0.0,                    # mm between plane and lowest femoral cartilage node
        "half_length": [80.0, 82.5],   # profile extent (mm) behind / in front of the cartilage centre
        "point": None, "normal": None,  # exact plane (e.g. from a hand-built job)
    },
    "mpfl": {
        "n_wires": 3, "spacing": 1.75, "patella_band": 3.0,
        "femur_point": None, "patella_point": None,   # [x,y,z] overrides
        "femur_nodes": None, "patella_nodes": None,   # explicit node ids (lists) override all
    },
    "loads": {
        "quad_connector_force": -3.0,   # Load RF (wire 1, femur pin), squat step
        "mpfl_connector_force": -3.0,   # Load MPFL (wire 2), squat step
        "tibia_force": 50.0,            # Load Tibia, femur-CSYS 3 direction, tibia transl step
        "tibia_force_step": 1,          # step in which the tibia load starts (1 tibia transl,
                                        #   2 free pat, 3 squat)
        "quad_connector_amplitude": None,   # amplitude name for Load RF (null = none)
        "mpfl_connector_amplitude": None,   # amplitude name for Load MPFL
        "connector_stiffness_quad": 0.1,
        "connector_stiffness_mpfl": 0.1,
    },
    "kinematics": {
        "flex_amplitude": "FE_AMP_TO_90",
        "ie_amplitude": "IE_AMP_TO_90",
        "translation_amplitude": "TRANSLATION_TO_90",
        "flex_sign": 1.0,               # VR1 of the femur (same for L and R)
        "ie_sign": None,                # null -> -1 left, +1 right
        "translation_sign": -1.0,       # V2 of the tibia
    },
    "steps": {
        "tibia_transl_time": 1.0, "free_pat_time": 0.1, "squat_time": 0.5,
        "mass_scaling_dt": 5e-05,
        "mass_scaling_dt_steps": None,  # [dt step 1, dt step 2, dt step 3] (null = mass_scaling_dt)
        "field_intervals": 100, "wire_field_intervals": 20, "history_time_interval": 0.005,
    },
    "materials": {"rho_bone": 2.7e-10, "rho_cart": 1.1e-09, "bone_shell_thickness": 1.0},
    # validation: rigid-body reference point, mass and rotary inertia as in a hand-built job
    # (null = computed from the mesh: reference point at the centre of mass)
    #   femur: {rp: [x, y, z], mass: m, inertia: [I11, I22, I33, I12, I13, I23]}
    #   tibia: {rp: [x, y, z]}   (its mass comes from the tibia shells)
    "rigid": {"femur": None, "patella": None, "tibia": None},
    # validation: amplitudes of a hand-built job that the template does not have
    #   <any key>: {name: "...", options: "time=TOTAL TIME", values: [t1, a1, t2, a2, ...]}
    "amplitudes_extra": None,
    # validation: friction coefficient per interaction property as in a hand-built job
    #   {IntProp-1: 0.0001, IntProp-2: 0.001}   (null = the template's values)
    "friction": None,
    "abaqus": {
        "command": "abq2024",
        "cpus": 18,
        # ---------------------------------------------------------------------------------
        # PRECISION OF THE ABAQUS/EXPLICIT RUN  (see README.md, section 3.5)
        #   True  = double precision (abq2024 ... double=both), the PFJ-FEA default: rounding
        #           errors do not add up over the many time increments, and a knee close to
        #           an instability does not fail on rounding alone; about 20-50 % slower
        #   False = single precision (the Abaqus/Explicit default): faster, smaller .odb
        # Change it per patient in its pfj_case.yaml (see README.md):
        #   abaqus:
        #     double_precision: false
        # The line below is only the default for patients that do not set it.
        # ---------------------------------------------------------------------------------
        "double_precision": True,
    },
    # model variants: which ones to build/run/analyse, and what each one changes
    "variants": ["NoTTO"],
    "variant_defs": {
        "NoTTO": {},
        "TTO": {"soft_tissue": {"tto_anterior_mm": 10.0}},
        "AutoPoints": {"points_source": "proposal",    # landmark points = picker proposals,
                       "soft_tissue": {"geometry": "points"}},   # structures exactly on them
    },
    "results": {"patient_label": None},   # patient ID written in the CSVs (default P-<id>)
    "sculpt": {"sculpt": "sculpt", "epu": "epu", "processors": 14, "cell_size": 0.8,
               "mpiexec": r"C:\Program Files\Microsoft MPI\bin\mpiexec.exe"},
}

STL_SUFFIX = {
    "femur_bone_stl": "FEM-B", "femur_cart_stl": "FEM-C", "patella_bone_stl": "PAT-B",
    "patella_cart_stl": "PAT-C", "tibia_stl": "TIB-B",
}


def _merge(base, over):
    out = copy.deepcopy(base)
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


def _scalar(v):
    v = v.strip()
    if v == "" or v.lower() in ("null", "none", "~"):
        return None
    if v.lower() in ("true", "yes"):
        return True
    if v.lower() in ("false", "no"):
        return False
    if v.startswith("[") and v.endswith("]"):
        return [_scalar(x) for x in v[1:-1].split(",") if x.strip()]
    if len(v) > 1 and v[0] == v[-1] and v[0] in "'\"":
        return v[1:-1]
    try:
        return int(v)
    except ValueError:
        try:
            return float(v)
        except ValueError:
            return v


def simple_yaml(text):
    """Small subset of YAML (nested 'key: value' maps, inline [lists], # comments),
    used when PyYAML is not installed."""
    root = {}
    stack = [(-1, root)]
    for raw in text.splitlines():
        line = raw.split(" #")[0].rstrip() if not raw.lstrip().startswith("#") else ""
        if not line.strip():
            continue
        ind = len(line) - len(line.lstrip())
        key, _, val = line.strip().partition(":")
        while stack[-1][0] >= ind:
            stack.pop()
        parent = stack[-1][1]
        if val.strip() == "":
            parent[key.strip()] = {}
            stack.append((ind, parent[key.strip()]))
        else:
            parent[key.strip()] = _scalar(val)
    return root


class _SimpleYaml:
    @staticmethod
    def safe_load(f):
        return simple_yaml(f.read())


def _yaml():
    try:
        import yaml
        return yaml
    except ImportError:
        return _SimpleYaml


CASE_FILE = "pfj_case.yaml"


def load_case(case_dir):
    case_dir = os.path.abspath(case_dir)
    path = os.path.join(case_dir, CASE_FILE)
    user = {}
    if os.path.exists(path):
        with open(path) as f:
            user = _yaml().safe_load(f) or {}
    cfg = _merge(DEFAULTS, user)
    cfg["case_dir"] = case_dir
    resolve(cfg)
    return cfg


def _find_one(case_dir, patterns, what, required=True):
    hits = []
    for pat in patterns:
        hits += glob.glob(os.path.join(case_dir, pat))
    hits = sorted(set(hits))
    if len(hits) == 1:
        return hits[0]
    if not hits and not required:
        return None
    if not hits:
        raise FileNotFoundError("No %s found in %s (looked for %s). Set it in %s."
                                % (what, case_dir, patterns, CASE_FILE))
    raise FileNotFoundError("Several candidates for %s: %s. Set it in %s."
                            % (what, [os.path.basename(h) for h in hits], CASE_FILE))


def _stl_re(suf):
    """'FEM-B' -> regex for the STL names that are accepted: 123_FEM-B.stl, 123_FEMB.stl,
    123_FEM_B.stl, and the same with the knee side at the end (123_FEMB_L.stl)."""
    part, letter = suf.split("-")
    return re.compile(r"(^|[_\-\s])%s[-_\s]?%s([_\-\s]?([LR]))?\.stl$" % (part, letter), re.I)


def find_stl(case_dir, key, required=True):
    """The STL of `key` (e.g. femur_bone_stl) in case_dir, or None (required=False)."""
    rx = _stl_re(STL_SUFFIX[key])
    hits = sorted(os.path.join(case_dir, x) for x in os.listdir(case_dir)
                  if rx.search(x) and os.path.isfile(os.path.join(case_dir, x)))
    if len(hits) == 1:
        return hits[0]
    if not hits and not required:
        return None
    suf = STL_SUFFIX[key]
    if not hits:
        raise FileNotFoundError("No %s found in %s (looked for *_%s.stl or *_%s.stl, optionally "
                                "with _L/_R). Set it in %s." % (key, case_dir, suf,
                                                                suf.replace("-", ""), CASE_FILE))
    raise FileNotFoundError("Several candidates for %s: %s. Set it in %s."
                            % (key, [os.path.basename(h) for h in hits], CASE_FILE))


def resolve(cfg):
    d = cfg["case_dir"]
    f = cfg["files"]
    for key in STL_SUFFIX:
        if f[key]:
            f[key] = os.path.join(d, f[key])
        else:
            f[key] = find_stl(d, key)
    # knee side written at the end of the STL names (123_FEMB_L.stl), if all of them agree
    sides = set()
    for key, suf in STL_SUFFIX.items():
        m = _stl_re(suf).search(os.path.basename(f[key]))
        sides.add(m.group(3).upper() if m and m.group(3) else None)
    cfg["stl_side"] = sides.pop() if len(sides) == 1 else None
    if not cfg["id"]:
        # patient name = what comes before _FEM-B / _FEMB (_L/_R) in the femur bone STL name
        stem = os.path.basename(f["femur_bone_stl"])
        stem = _stl_re(STL_SUFFIX["femur_bone_stl"]).sub("", stem)
        stem = re.sub(r"[^A-Za-z0-9_\-]+", "_", stem).strip("_-")
        if not stem:
            m = re.search(r"\d+", os.path.basename(d.rstrip("/\\")))
            stem = m.group(0) if m else "case"
        cfg["id"] = stem
    cid = str(cfg["id"])
    cfg["id"] = cid
    for key, stem in (("femur_mesh", "femur"), ("patella_mesh", "patella")):
        if f[key]:
            f[key] = os.path.join(d, f[key])
        else:
            f[key] = None                    # first match wins: Sculpt .e, then Cubit .inp
            for pat in ("%s_%s.e" % (stem, cid), "%s_%s.inp" % (stem, cid), "%s_*.e" % stem,
                        "%s_*.inp" % stem):
                hits = sorted(glob.glob(os.path.join(d, pat)))
                if len(hits) == 1:
                    f[key] = hits[0]
                    break
    if f["template"]:
        f["template"] = os.path.join(d, f["template"])
    else:
        f["template"] = os.path.join(os.path.dirname(__file__), "data", "template.inp")
    pts = {}
    norm = lambda s: re.sub(r"[\s_\-]", "", s).upper()
    subdirs = {norm(x): os.path.join(d, x) for x in os.listdir(d)
               if os.path.isdir(os.path.join(d, x))}
    for key, folder in cfg["points"].items():
        if folder and ("/" in folder or "\\" in folder):          # e.g. picked_points/RF
            p = os.path.join(d, *re.split(r"[\\/]", folder))
            p = p if os.path.isdir(p) else None
        else:
            p = subdirs.get(norm(folder)) if folder else None
        has = p and (glob.glob(os.path.join(p, "*.fcsv")) or glob.glob(os.path.join(p, "*.json")))
        pts[key] = p if has else None
    cfg["point_dirs"] = pts
    st = cfg["soft_tissue"]
    if st["vi_source"] == "auto":
        st["vi_source"] = "VI" if pts["VI"] else "RF"
    if st["vi_ap_shift"] is None:
        st["vi_ap_shift"] = 10.0 if st["vi_source"] == "RF" else 0.0
    cfg["out_root"] = os.path.join(d, "pfj_out")
    return cfg


def check_points(cfg):
    """Raise a clear error if a point folder needed for the soft tissue is missing."""
    d = cfg["case_dir"]
    need = ["INFPAT", "SUPPAT", "TIBTUB", cfg["soft_tissue"]["vi_source"]]
    missing = [k for k in need if not cfg["point_dirs"].get(k)]
    if missing:
        found = [x for x in os.listdir(d) if os.path.isdir(os.path.join(d, x))]
        raise FileNotFoundError(
            "Point folder(s) %s with .fcsv (or .mrk.json) files not found in\n  %s\n"
            "Sub-folders found there: %s\nRename them, or map them in pfj_case.yaml, e.g.\n"
            "points:\n  INFPAT: 'my folder name'" % (missing, d, found))


def variant_cfg(cfg, name):
    """Case config for one model variant: own output folder and job name."""
    if name not in cfg["variant_defs"]:
        raise KeyError("Unknown variant %r. Defined: %s" % (name, list(cfg["variant_defs"])))
    v = _merge(cfg, cfg["variant_defs"][name])
    v["variant"] = name
    v["out_dir"] = os.path.join(cfg["out_root"], name)
    v["job"] = "Job-%s" % cfg["id"] if name == "NoTTO" else "Job-%s_%s" % (cfg["id"], name)
    return v


def set_case_value(case_dir, section, key, value):
    """Set `section: key: value` (top level) in pfj_case.yaml, keeping everything else."""
    path = os.path.join(case_dir, CASE_FILE)
    lines = open(path).read().splitlines() if os.path.exists(path) else []
    top = [i for i, l in enumerate(lines) if re.match(r"^%s:\s*(#.*)?$" % re.escape(section), l)]
    new = "  %s: %s" % (key, value)
    if not top:
        lines += ["%s:" % section, new]
    else:
        i = top[0] + 1
        while i < len(lines) and (lines[i].startswith(" ") or not lines[i].strip()):
            if re.match(r"^  %s:" % re.escape(key), lines[i]):
                lines[i] = new
                break
            i += 1
        else:
            lines.insert(top[0] + 1, new)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return path


def save_side(case_dir, side):
    """Write/replace 'side:' in pfj_case.yaml (keeps everything else as it is)."""
    path = os.path.join(case_dir, CASE_FILE)
    txt = open(path).read() if os.path.exists(path) else ""
    line = "side: %s          # L or R" % side
    if re.search(r"^side:.*$", txt, flags=re.M):
        txt = re.sub(r"^side:.*$", line, txt, flags=re.M)
    else:
        txt = line + "\n" + txt
    with open(path, "w") as f:
        f.write(txt)
    return path


def write_case_template(case_dir, cfg):
    """Write a commented pfj_case.yaml showing what was auto-detected."""
    d = cfg["case_dir"]
    rel = lambda p: os.path.relpath(p, d) if p else None
    lines = [
        "# PFJ-FEA case file. Everything here was auto-detected; edit and re-run if needed.",
        "# Full list of options and defaults: docs/CASE_FILE.md",
        "id: \"%s\"" % cfg["id"],
        "side: %s          # L or R" % (cfg["side"] or "null"),
        "files:",
    ]
    for k in list(STL_SUFFIX) + ["femur_mesh", "patella_mesh"]:
        v = rel(cfg["files"][k])
        lines.append("  %s: %s" % (k, ("\"%s\"" % v) if v else "null"))
    lines += [
        "soft_tissue:",
        "  vi_source: %s      # RF = VI built from the RF points shifted (current practice)" % cfg["soft_tissue"]["vi_source"],
        "femur_csys:",
        "  x_axis: %s" % cfg["femur_csys"]["x_axis"],
        "plane:",
        "  gap: %s" % cfg["plane"]["gap"],
        "abaqus:",
        "  command: %s     # e.g. abq2024" % cfg["abaqus"]["command"],
        "  cpus: %d" % cfg["abaqus"]["cpus"],
    ]
    path = os.path.join(case_dir, CASE_FILE)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return path
