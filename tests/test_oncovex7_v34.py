"""
Verification tests for ONCOVEX-7 v3.4 Virtual Chemistry, Excipients & Physics Docs.
"""

import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import oncovex7_v34_chem_formulation as chem  # noqa: E402


def test_v34_01_lipinski_and_veber_pass():
    d = chem.build_chemistry_dossier()
    for m in d["small_molecules"]:
        assert m["lipinski"]["pass_ro5"] is True, m["name"]
        assert m["veber"]["pass_veber"] is True, m["name"]


def test_v34_02_oral_tablet_and_iv_vial_mass_balance_100pct():
    d = chem.build_chemistry_dossier()
    for key, chk in d["formulation_mass_closure"].items():
        assert chk["exact_100pct"] is True, f"{key}: {chk['total_pct_ww']}%"


def test_v34_03_conceptual_safety_disclaimer_enforced():
    d = chem.build_chemistry_dossier()
    assert d["status"] == "CONCEPTUAL_IN_SILICO_DESIGN_NOT_A_LAB_RECIPE"
    x2a = next(x for x in d["small_molecules"] if "ONCOVEX-X2a" in x["name"])
    assert "NOT_A_REAL_MOLECULE" in x2a["status"]


def test_v34_04_mixing_animation_svg_valid_xml():
    svg_path = ROOT / "docs" / "virtual_drug_mixing_animation.svg"
    assert svg_path.exists()
    ET.parse(svg_path)


def test_v34_05_physics_math_and_chem_docs_exist():
    assert (ROOT / "docs" / "PHYSICS_AND_MATH_SPEC.md").exists()
    assert (ROOT / "docs" / "VIRTUAL_CHEM_AND_INGREDIENTS.md").exists()
    assert (ROOT / "docs" / "system_v33_overview.svg").exists()


def test_v34_06_chemistry_json_sha256_integrity():
    path = ROOT / "results" / "oncovex7_v34_chemistry.json"
    assert path.exists()
    data = json.loads(path.read_text(encoding="utf-8"))
    saved = data.pop("results_hash")
    import hashlib
    recomputed = hashlib.sha256(
        json.dumps(data, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    assert recomputed == saved
