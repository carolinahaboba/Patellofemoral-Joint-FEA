"""End to end: build a complete Abaqus job from a synthetic knee and check what is in it."""
import os
import re
import subprocess
import sys

import numpy as np

from pfj import config, pipeline
from pfj.inp_parts import parse

from synthetic import make_case

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_build_writes_a_complete_job(tmp_path):
    case = make_case(str(tmp_path / "patient"))
    v = config.variant_cfg(config.load_case(case), "NoTTO")
    pipeline.build(v)
    out = os.path.join(case, "pfj_out", "NoTTO")
    job = os.path.join(out, "Job-TEST01.inp")
    for f in ("Job-TEST01.inp", "qc_model.png", "build_report.txt", "pfj_meta.json",
              "pfj_config.py"):
        assert os.path.exists(os.path.join(out, f)), f
    d = parse(job)
    assert {"FEMUR", "PATELLA", "TENDON", "VI", "TIBIA", "PLANE"} <= set(d["parts"])
    assert len(d["parts"]["TENDON"]) == 400 and len(d["parts"]["VI"]) == 400
    x, y = d["transform"][:3], d["transform"][3:6]
    assert abs(np.linalg.norm(x) - 1) < 1e-6 and abs(x @ y) < 1e-6
    txt = open(job).read()
    assert txt.count("*Rigid Body") == 3
    for step in ('"tibia transl"', '"free pat"', "squat"):
        assert re.search(r"\*Step, name=%s" % step, txt)
    assert "*End Assembly" in txt
    # landmark rows were used exactly (geometry: points)
    tendon = np.array([d["parts"]["TENDON"][i] for i in sorted(d["parts"]["TENDON"])])
    assert np.isclose(tendon[:, 2].max(), 21.0, atol=1e-3)
    assert np.isclose(tendon[:, 2].min(), -30.0, atol=1e-3)


def test_tto_variant_moves_the_insertion(tmp_path):
    case = make_case(str(tmp_path / "patient"))
    cfg = config.load_case(case)
    ends = {}
    for name in ("NoTTO", "TTO"):
        v = config.variant_cfg(cfg, name)
        soft = pipeline.build_soft_tissue(v, pipeline.read_points(v))
        ends[name] = soft["tendon"][:, -1].mean(0)
    assert np.isclose(ends["NoTTO"][1] - ends["TTO"][1], 10.0, atol=1e-6)   # 10 mm anterior


def test_command_line_help():
    r = subprocess.run([sys.executable, "-m", "pfj", "--help"], cwd=REPO,
                       capture_output=True, text=True)
    assert r.returncode == 0 and "patient_folder_path" in r.stdout


def test_meshes_from_a_hand_built_job_give_the_same_model(tmp_path):
    """mesh: from_inp (validation): the femur and patella of an existing job (cartilage hexes +
    bone shells only, no bone hexes) give the same surfaces, nodes and masses as the original
    meshes."""
    from pfj import mesh
    case = make_case(str(tmp_path / "patient"))
    v = config.variant_cfg(config.load_case(case), "NoTTO")
    pipeline.build(v)
    job = os.path.join(case, "pfj_out", "NoTTO", "Job-TEST01.inp")
    m = v["materials"]
    for name in ("femur", "patella"):
        orig = mesh.load_part(v["files"][name + "_mesh"], name)
        hb = mesh.from_job_inp(job, name)
        assert hb.bone is None and len(hb.cart) == len(orig.cart)
        for fno in mesh.HEX_FACES:
            assert np.array_equal(hb.cart_art[fno], orig.cart_art[fno])
        a = pipeline.mass_properties(orig.mass_moments(m["rho_bone"], m["rho_cart"], 1.0))
        b = pipeline.mass_properties(hb.mass_moments(m["rho_bone"], m["rho_cart"], 1.0))
        assert np.isclose(a[0], b[0], rtol=1e-9) and np.allclose(a[1], b[1], atol=1e-9)
        assert np.allclose(a[2], b[2], rtol=1e-6, atol=1e-12)
    # a whole build with  mesh: from_inp  writes the same femur/patella parts
    config.set_case_value(case, "mesh", "from_inp", job.replace("\\", "/"))
    v2 = config.variant_cfg(config.load_case(case), "NoTTO")
    v2["out_dir"] = os.path.join(case, "pfj_out", "FromJob")
    v2["job"] = "Job-FROMJOB"
    pipeline.build(v2)
    d1, d2 = parse(job), parse(os.path.join(v2["out_dir"], "Job-FROMJOB.inp"))
    for part in ("FEMUR", "PATELLA"):
        assert sorted(d1["parts"][part]) == sorted(d2["parts"][part])
        assert all(np.allclose(d1["parts"][part][i], d2["parts"][part][i])
                   for i in d1["parts"][part])
