"""Case file reader: the built-in YAML subset and the per-patient settings."""
from pfj import config


def test_simple_yaml_nested_lists_and_booleans():
    d = config.simple_yaml(
        "side: R          # L or R\n"
        "abaqus:\n  cpus: 18\n  double_precision: true\n"
        "variant_defs:\n  Double:\n    abaqus:\n      double_precision: true\n"
        "soft_tissue:\n  vi_translate: [6, 0, 3]\n")
    assert d["side"] == "R"
    assert d["abaqus"] == {"cpus": 18, "double_precision": True}
    assert d["variant_defs"]["Double"]["abaqus"]["double_precision"] is True
    assert d["soft_tissue"]["vi_translate"] == [6, 0, 3]


def test_set_case_value_adds_and_replaces(tmp_path):
    (tmp_path / "pfj_case.yaml").write_text("side: L\n")
    config.set_case_value(str(tmp_path), "abaqus", "double_precision", "true")
    config.set_case_value(str(tmp_path), "abaqus", "double_precision", "false")
    d = config.simple_yaml((tmp_path / "pfj_case.yaml").read_text())
    assert d == {"side": "L", "abaqus": {"double_precision": False}}


def test_variant_merges_over_patient_settings():
    cfg = config._merge(config.DEFAULTS, {"side": "L", "out_root": "x", "id": "T"})
    v = config.variant_cfg(cfg, "TTO")
    assert v["soft_tissue"]["tto_anterior_mm"] == 10.0
    assert v["job"] == "Job-T_TTO"
