"""Command line:  python -m pfj <command> "<patient folder path>" [more patient folders] [options]

Main workflow
  pick     (optional) pick / edit the landmark points on the segmentations (3D window)
  sculpt   write the Sculpt inputs from the STLs and run Sculpt + epu (hexahedral meshes)
  build    run-ready Abaqus job(s) (+ qc_model.png, build_report.txt)
  run      run the Abaqus job(s)
  post     extract the contact results from the .odb into CSV files (pfj_out/<variant>/OUT)
  all      build + run + post

Other
  softtissue   only the soft tissue (patellar tendon + VI), as the old MATLAB output files
  cae          Job-####.inp -> model-####.cae, to look at the model in Abaqus/CAE
  fixsurface, fix-condyles, fix-pfcartilage, fix-penetration
               troubleshooting, see docs/TROUBLESHOOTING.md

Options
  --side L|R            knee side (asked at the start if not given and not in pfj_case.yaml)
  --variants NoTTO,TTO  model variants (default: the patient's pfj_case.yaml, normally NoTTO)
  --cpus 18             Abaqus CPUs (otherwise asked when run / all starts; Enter = 18)
  --odb <file.odb>      post: extract any other .odb (e.g. a model built by hand)

Grids, tables, GIFs, 15-degree figures and model comparisons are in the separate repository
PFJ-FEA-GridPostProcessing, which reads the CSV files written by `post`.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys

from . import config, pipeline

HERE = os.path.dirname(os.path.abspath(__file__))
ABQ_DIR = os.path.join(os.path.dirname(HERE), "abaqus")
POST_SCRIPTS = ["extract_grid_pressure.py", "dump_pf_femur.py", "dump_pf_patella.py"]


# --------------------------------------------------------------------------- helpers
def _abaqus(cfg, args, cwd):
    cmd = [cfg["abaqus"]["command"]] + args
    print(">>", " ".join(cmd), "   (in %s)" % cwd, flush=True)
    if os.name == "nt":                          # abaqus/abq2024 are .bat files on Windows
        r = subprocess.run(" ".join('"%s"' % c if " " in c else c for c in cmd), cwd=cwd,
                           shell=True)
    else:
        r = subprocess.run(cmd, cwd=cwd)
    if r.returncode != 0:
        raise SystemExit("Abaqus command failed (exit %d)" % r.returncode)


def ask_side(case, cli_side):
    """Knee side first, before anything else runs."""
    cfg = config.load_case(case)
    if cli_side:
        side = cli_side.upper()
    elif str(cfg["side"]).upper() in ("L", "R"):
        side = str(cfg["side"]).upper()
        print("Patient %s: knee side %s (from pfj_case.yaml)" % (cfg["id"], side))
        return side
    else:
        hint = ""
        try:
            hint = pipeline.landmarks.detect_side(pipeline.read_points(cfg)) or ""
        except Exception:
            pass
        hints = (["VM/VL points suggest %s" % hint] if hint else []) + (
            ["STL names say %s" % cfg["stl_side"]] if cfg.get("stl_side") else [])
        while True:
            a = input("Patient %s (%s): is this a LEFT or RIGHT knee? [L/R]%s: "
                      % (cfg["id"], os.path.basename(cfg["case_dir"]),
                         ("  (%s)" % "; ".join(hints)) if hints else "")).strip().upper()
            if a in ("L", "R", "LEFT", "RIGHT"):
                side = a[0]
                break
    if side not in ("L", "R"):
        raise SystemExit("side must be L or R")
    path = config.save_side(cfg["case_dir"], side)
    print("Patient %s: knee side %s (saved in %s)" % (cfg["id"], side, path))
    return side


def variants_of(cfg, cli):
    v = cli.split(",") if cli else cfg["variants"]
    return [x.strip() for x in v if x.strip()]


def each_variant(case, a):
    cfg = config.load_case(case)
    for name in variants_of(cfg, a.variants):
        yield config.variant_cfg(cfg, name)


# --------------------------------------------------------------------------- commands
def cmd_build(case, a):
    for v in each_variant(case, a):
        pipeline.build(v)


def cmd_softtissue(case, a):
    from .soft_tissue import write_legacy_inp
    for v in each_variant(case, a):
        os.makedirs(v["out_dir"], exist_ok=True)
        st = pipeline.build_soft_tissue(v, pipeline.read_points(v))
        p1 = os.path.join(v["out_dir"], "soft_tissue_%s.inp" % v["id"])
        p2 = os.path.join(v["out_dir"], "plane_%s.inp" % v["id"])
        write_legacy_inp(st, p1, p2)
        print("Wrote", p1, "and", p2)


def ask_cpus(a):
    """Number of CPUs for Abaqus, asked once at the start of run / all."""
    if a.cpus:
        return a.cpus
    default = int(config.DEFAULTS["abaqus"]["cpus"])
    while True:
        ans = input("Number of CPUs for Abaqus [press Enter for %d]: " % default).strip()
        if not ans:
            return default
        if ans.isdigit() and int(ans) > 0:
            return int(ans)
        print("  please type a whole number, e.g. 18")


def cmd_run(case, a):
    for v in each_variant(case, a):
        cpus = a.cpus or int(v["abaqus"]["cpus"])
        args = ["job=%s" % v["job"], "cpus=%d" % cpus, "interactive",
                "ask_delete=OFF"]
        # single or double precision: set in pfj/config.py ("double_precision") or in the
        # patient's pfj_case.yaml - see README.md, section 3.5
        if v["abaqus"].get("double_precision"):
            args.append("double=both")
        _abaqus(v, args, v["out_dir"])


def _extract(cfg, work_dir):
    """Copy the extraction scripts into work_dir (which has pfj_config.py) and run them."""
    for s in ["pfj_common.py", "inspect_contacts.py"] + POST_SCRIPTS:
        shutil.copy(os.path.join(ABQ_DIR, "post", s), os.path.join(work_dir, s))
    for s in POST_SCRIPTS:
        _abaqus(cfg, ["python", s], work_dir)


def _has_csvs(folder):
    import glob
    return bool(glob.glob(os.path.join(folder, "peak_track*.csv")))


def cmd_post(case, a):
    """Contact results -> CSV files. Default: every variant's job; --odb: any .odb."""
    if a.odb:
        cfg = config.load_case(case)
        v = config.variant_cfg(cfg, variants_of(cfg, a.variants)[0])
        odb = os.path.abspath(a.odb)
        if not os.path.exists(odb):
            raise SystemExit("ODB not found: %s" % odb)
        name = os.path.splitext(os.path.basename(odb))[0]
        work = os.path.join(v["out_root"], "extracted", name)
        out = os.path.join(work, "OUT")
        os.makedirs(work, exist_ok=True)
        meta_p = os.path.join(v["out_dir"], "pfj_meta.json")
        side = json.load(open(meta_p))["side"] if os.path.exists(meta_p) else (
            str(cfg["side"]).upper() if str(cfg["side"]).upper() in ("L", "R") else None)
        if side is None:
            raise SystemExit("Knee side unknown: build the patient first or add --side L/R")
        print("Extracting %s (the .odb is only read)" % odb)
        pipeline.write_post_config(v, {"side": side}, os.path.join(work, "pfj_config.py"),
                                   odb=odb, out_dir=out)
        _extract(v, work)
        _list_csvs(out)
        return
    for v in each_variant(case, a):
        if not a.skip_extract:
            _extract(v, v["out_dir"])
        _list_csvs(os.path.join(v["out_dir"], "OUT"))


def _list_csvs(folder):
    import glob
    files = sorted(glob.glob(os.path.join(folder, "*.csv")))
    print("\nCSV files in %s:" % folder)
    for f in files:
        with open(f) as fh:
            n = sum(1 for _ in fh) - 1
        print("  %-38s %8d rows" % (os.path.basename(f), n))
    if not files:
        print("  (none - check the messages above)")


SCULPT_I = """$ Input file written by PFJ-FEA (same settings as the Cubit Sculpt panel of the SOP)

BEGIN SCULPT

  align = true
  cell_size = %(cell)f
  gen_sidesets = variable
  pillow_surfaces = true
  exodus_file = %(name)s
  diatom_file = %(name)s.diatom

END SCULPT
"""

SCULPT_DIATOM = """  diatoms
    package 'Volume_1'
      material 1
      insert stl
        FILE = '%s'
      endinsert
    endp
    package 'Volume_2'
      material 2
      insert stl
        FILE = '%s'
      endinsert
    endp
  enddia
"""


def write_sculpt_inputs(cfg, stem, overwrite=False):
    """femur_####.i + .diatom + ASCII copies of the bone/cartilage STLs (Sculpt cannot read
    binary STL; Cubit used to write these copies as <name>_Volume_1/2.stl). No Cubit needed.
    An .i file made by Cubit is kept unless overwrite=True."""
    from .io import write_ascii_stl
    name = "%s_%s" % (stem, cfg["id"])
    d = cfg["case_dir"]
    i_path = os.path.join(d, name + ".i")
    if os.path.exists(i_path) and not overwrite:
        if "PFJ-FEA" not in open(i_path).read():
            print("  using existing (Cubit) %s" % os.path.basename(i_path))
            return
    f = cfg["files"]
    bone, cart = ((f["femur_bone_stl"], f["femur_cart_stl"]) if stem == "femur"
                  else (f["patella_bone_stl"], f["patella_cart_stl"]))
    vols = []
    for k, src in enumerate((bone, cart), start=1):
        dst = "%s_Volume_%d.stl" % (name, k)
        write_ascii_stl(src, os.path.join(d, dst), solid=dst[:-4])
        vols.append(dst)
    with open(i_path, "w") as fh:
        fh.write(SCULPT_I % {"cell": float(cfg["sculpt"]["cell_size"]), "name": name})
    with open(os.path.join(d, name + ".diatom"), "w") as fh:
        fh.write(SCULPT_DIATOM % tuple(vols))
    print("  wrote %s.i, %s.diatom, %s (bone) and %s (cartilage, ASCII STL)"
          % (name, name, vols[0], vols[1]))


def _n_contact_rows(folder):
    import glob
    f = sorted(glob.glob(os.path.join(folder, "patella_contact_raw*.csv")))
    if not f:
        return 0
    with open(f[0]) as fh:
        return max(0, sum(1 for line in fh if line.strip()) - 1)


def _inspect(cfg, work_dir):
    """inspect_contacts.py (read-only): instances, surfaces, which ones carry CPRESS > 0."""
    shutil.copy(os.path.join(ABQ_DIR, "post", "inspect_contacts.py"), work_dir)
    out = os.path.join(work_dir, "inspect_contacts.txt")
    print("Running inspect_contacts.py on that model (read-only) ...", flush=True)
    cmd = '"%s" python inspect_contacts.py' % cfg["abaqus"]["command"]
    with open(out, "w") as fh:
        subprocess.run(cmd if os.name == "nt" else cmd.replace('"', "").split(), cwd=work_dir,
                       shell=(os.name == "nt"), stdout=fh, stderr=subprocess.STDOUT)
    print(open(out).read())
    print("-> saved in", out)


def _pick_odb(path):
    import glob
    if os.path.isfile(path):
        return path
    odbs = sorted(glob.glob(os.path.join(path, "*.odb")))
    if not odbs:
        return None
    if len(odbs) == 1:
        return odbs[0]
    print("Several .odb files in %s:" % path)
    for i, o in enumerate(odbs, 1):
        print("  %d  %s" % (i, os.path.basename(o)))
    while True:
        k = input("Which one is the hand-built model? [1-%d]: " % len(odbs)).strip()
        if k.isdigit() and 1 <= int(k) <= len(odbs):
            return odbs[int(k) - 1]


def cmd_fixsurface(case, a):
    """Troubleshooting for the Abaqus error
      ***ERROR: Surface ASSEMBLY_FEMUR_1_CARTILAGEART specified under *CONTACT CLEARANCE
      ASSIGNMENT or *CONTACT INITIALIZATION ASSIGNMENT ... contains complex intersections
      and/or discontinuous normals.
    Rebuilds the job with the cartilage articular surfaces cleaned (non-manifold edges and
    vertices and sharp folds at the cartilage rim are left out of CARTILAGEART) and saves
    the setting in pfj_case.yaml so later builds keep it. See docs/TROUBLESHOOTING.md."""
    path = config.set_case_value(case, "mesh", "repair_articular", "true")
    print("Articular surface repair switched on for this patient (saved in %s)" % path)
    for v in each_variant(case, a):
        pipeline.build(v)
    print('\nNow run the job again:  python -m pfj run "<patient folder path>"   '
          '(same --variants if you used them)')


def _ts_cfg(case, a):
    cfg = config.load_case(case)
    return config.variant_cfg(cfg, variants_of(cfg, a.variants)[0])


def cmd_fix_condyles(case, a):
    """Problem 1: distorted femoral cartilage elements at the condyles (tibial plane)."""
    from . import troubleshoot
    troubleshoot.fix_condyles(_ts_cfg(case, a), depth=a.depth, iterations=a.iterations,
                              check_only=a.check_only)


def cmd_fix_pfcartilage(case, a):
    """Problem 2: distorted elements between patellar and femoral cartilage."""
    from . import troubleshoot
    troubleshoot.fix_pfcartilage(_ts_cfg(case, a), iterations=a.iterations,
                                 femur_region="none" if a.patella_only else "trochlea",
                                 check_only=a.check_only)


def cmd_fix_penetration(case, a):
    """Problem 3: patellar cartilage inside the femoral cartilage at the start."""
    from . import troubleshoot
    t = troubleshoot.fix_penetration(_ts_cfg(case, a), clearance=a.clearance,
                                     check_only=a.check_only)
    if t is None:
        return
    path = config.set_case_value(case, "patella", "translate", "[%s]" % ", ".join(map(str, t)))
    print("Saved in %s; rebuilding ..." % path)
    for v in each_variant(case, a):
        pipeline.build(v)
    print("\nCheck qc_model.png, then:  python -m pfj run \"%s\"" % case)


def ask_start(saved, mri, cli):
    """Where the landmark rows start from: automatic proposal, MRI points or last save."""
    opts = [("auto", "automatic proposal on the segmentations")]
    if mri:
        opts.append(("mri", "MRI points (3D Slicer folders RF, INFPAT, SUPPAT, TIBTUB)"))
    if saved:
        opts.append(("saved", "the points saved last time (picked_points)"))
    keys = [k for k, _ in opts]
    if cli:
        if cli not in keys:
            raise SystemExit("--start %s is not available for this patient (available: %s)"
                             % (cli, ", ".join(keys)))
        return cli
    if len(opts) == 1:
        return "auto"
    default = "saved" if saved else "mri"
    print("Start the landmark rows from:")
    for i, (k, text) in enumerate(opts, 1):
        print("  %d  %s%s" % (i, text, "   [Enter]" if k == default else ""))
    while True:
        ans = input("Choose [1-%d]: " % len(opts)).strip()
        if not ans:
            return default
        if ans.isdigit() and 1 <= int(ans) <= len(opts):
            return keys[int(ans) - 1]


def cmd_pick(case, a):
    """Pick / check / edit the landmark rows on the segmentations (3D window), starting from
    the automatic proposal, the MRI (Slicer) points or the points saved last time."""
    from . import picker
    try:
        import pyvista  # noqa: F401
    except ImportError:
        raise SystemExit("The point picker needs pyvista. Install it once with:\n"
                         "  python -m pip install pyvista")
    cfg = config.load_case(case)
    bones = picker.load_bones(cfg)
    saved = picker.saved_points(cfg["case_dir"])
    mri = picker.slicer_points(cfg["case_dir"])
    mri = mri if all(k in mri for k in picker.SETS) else {}
    choice = ask_start(saved, mri, a.start)
    if choice == "saved":
        start, label = saved, "the points saved last time"
    elif choice == "mri":
        start, label = picker.mri_rows(mri, bones, cfg), "the MRI points"
    else:
        start, label = picker.proposals_rows(bones, cfg), "the automatic proposal"
    print("Starting from %s" % label)
    if mri:
        print("Dark dots = the MRI (Slicer) points")
    if a.image:
        d = os.path.join(cfg["out_root"])
        os.makedirs(d, exist_ok=True)
        path = picker.image(cfg, start, os.path.join(d, "points_preview.png"), mri or None)
        print("Image saved: %s" % path)
        return
    picker.interactive(cfg, start, mri or None, start_label=label)


def cmd_sculpt(case, a):
    cfg = config.load_case(case)
    sc = cfg["sculpt"]
    for stem in ("femur", "patella"):
        i_file = "%s_%s.i" % (stem, cfg["id"])
        write_sculpt_inputs(cfg, stem, overwrite=a.new_sculpt_inputs)
        n = int(sc["processors"])
        for c in ([sc["sculpt"], "-j", str(n), sc["mpiexec"], "-i", i_file],
                  [sc["epu"], "-auto", "%s_%s.e.%d.0" % (stem, cfg["id"], n)]):
            print(">>", " ".join(c), flush=True)
            r = subprocess.run(c, cwd=cfg["case_dir"])
            if r.returncode != 0:
                raise SystemExit("%s failed (exit %d)" % (c[0], r.returncode))
    print("Done: femur_%s.e and patella_%s.e - `build` reads them directly" % (cfg["id"], cfg["id"]))


def cmd_cae(case, a):
    """Job-####.inp -> model-####.cae (model + a ready job, same CPUs and precision as run)."""
    for v in each_variant(case, a):
        cpus = a.cpus or int(v["abaqus"]["cpus"])
        prec = "double" if v["abaqus"].get("double_precision") else "single"
        _abaqus(v, ["cae", "noGUI=%s" % os.path.join(ABQ_DIR, "inp_to_cae.py"), "--",
                    v["job"] + ".inp", v["job"].replace("Job-", "model-") + ".cae",
                    str(cpus), prec], v["out_dir"])
        logf = os.path.join(v["out_dir"], "inp_to_cae.log")
        if os.path.exists(logf):
            print("".join(open(logf).readlines()[-6:]))
        print("Open %s in Abaqus/CAE (File > Open); the model is %s in the Model Tree." % (
            os.path.join(v["out_dir"], v["job"].replace("Job-", "model-") + ".cae"),
            v["job"].replace("Job-", "Model-")))


COMMANDS = {"build": cmd_build, "run": cmd_run, "post": cmd_post, "sculpt": cmd_sculpt,
            "softtissue": cmd_softtissue, "cae": cmd_cae,
            "fixsurface": cmd_fixsurface, "fix-condyles": cmd_fix_condyles,
            "fix-pfcartilage": cmd_fix_pfcartilage, "fix-penetration": cmd_fix_penetration,
            "pick": cmd_pick}
NEEDS_SIDE = {"build", "softtissue", "all", "fixsurface", "fix-penetration"}


def _fix_variants(a, pos_name):
    """--variants takes one or more words: "NoTTO,HandMatch", "NoTTO, HandMatch" and
    "NoTTO HandMatch" all work. Words that look like paths go back to the positional list."""
    if not a.variants:
        return
    names, paths = [], []
    for w in a.variants:
        (paths if ("\\" in w or "/" in w or ":" in w) else names).append(w)
    getattr(a, pos_name).extend(paths)
    a.variants = ",".join(x.strip() for w in names for x in w.split(",") if x.strip()) or None


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m pfj", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=list(COMMANDS) + ["all"])
    ap.add_argument("cases", nargs="*", metavar="patient_folder_path",
                    help="path of the patient folder(s), in quotes")
    ap.add_argument("--side", choices=["L", "R", "l", "r"])
    ap.add_argument("--variants", nargs="+", help="e.g. NoTTO,TTO (spaces after the commas are fine)")
    ap.add_argument("--cpus", type=int, help="run/all: Abaqus CPUs (otherwise asked)")
    ap.add_argument("--new-sculpt-inputs", action="store_true",
                    help="sculpt: rewrite femur/patella .i + .diatom even if they exist")
    ap.add_argument("--skip-extract", action="store_true",
                    help="post: only list the CSV files already extracted")
    ap.add_argument("--check-only", action="store_true",
                    help="fix-*: only report (mesh quality / penetration), change nothing")
    ap.add_argument("--iterations", type=int, default=10,
                    help="fix-condyles / fix-pfcartilage: smoothing iterations (default 10)")
    ap.add_argument("--depth", type=float, default=8.0,
                    help="fix-condyles: mm of distal femoral cartilage smoothed (default 8)")
    ap.add_argument("--patella-only", action="store_true",
                    help="fix-pfcartilage: smooth only the patellar cartilage")
    ap.add_argument("--clearance", type=float, default=0.1,
                    help="fix-penetration: gap left after moving the patella (mm, default 0.1)")
    ap.add_argument("--start", choices=["auto", "mri", "saved"],
                    help="pick: start from the automatic proposal, the MRI points or the last "
                         "save (otherwise asked)")
    ap.add_argument("--image", action="store_true",
                    help="pick: only save an image of the points (no window)")
    ap.add_argument("--odb", help="post: extract this .odb instead of the patient's jobs")
    a = ap.parse_args(argv)
    _fix_variants(a, "cases")
    if not getattr(a, "cases"):
        ap.error("give the patient folder path (in quotes)")
    if a.side and len(a.cases) > 1:
        raise SystemExit("--side applies to one patient folder at a time")
    # the knee side is settled first, for every case, before any long step starts
    if a.command in NEEDS_SIDE:
        for case in a.cases:
            ask_side(case, a.side)
    if a.command in ("run", "all"):                 # asked once, before anything runs
        a.cpus = ask_cpus(a)
        print("Abaqus will use %d CPUs" % a.cpus)
    for case in a.cases:
        for s in (["build", "run", "post"] if a.command == "all" else [a.command]):
            COMMANDS[s](case, a)


if __name__ == "__main__":
    sys.exit(main())
