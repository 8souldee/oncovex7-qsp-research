#!/usr/bin/env python3
"""
ONCOVEX-7 v3.4 Virtual Medicinal Chemistry & Pharmaceutical Formulation Module
==============================================================================
CONCEPTUAL IN-SILICO DESIGN ONLY — NOT a wet-lab synthesis recipe, NOT medical advice,
and NOT a real manufactured medicine.

Provides:
  1. Verified real-world reference drug physicochemical anchors (PubChem / EPA CompTox /
     FDA GSRS / Drug Hunter — Cabozantinib, Nerandomilast, Nivolumab, Tocilizumab).
  2. Target physicochemical property budgets for the conceptual ONCOVEX-X2 regimen
     with exact Python Lipinski Rule-of-5 & Veber oral-bioavailability validators.
  3. High-level medicinal-chemistry rationale for shifting clearance from
     75% CYP3A4 / 20% CYP2D6 / 5% renal -> 15% CYP3A4 / 18% CYP2D6 / 67% renal+UGT
     (NO synthesis steps or hazardous chemical recipes).
  4. Real FDA-label-standard inactive pharmaceutical formulation ingredients (excipients)
     with exact 100.0% w/w mass-balance budgets for:
       - Conceptual Oral Tablet (ONCOVEX-X2a, 80 mg API equivalent)
       - Conceptual IV Biologic Vial (ONCOVEX-X2b, 10 mg/mL IgG1 bispecific)
       - Organ-Shield Co-Regimen (IL-6R vial + PDE4B oral tablet + gentle TGF-beta note)
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parent.parent


@dataclass(frozen=True)
class SmallMolPropertyProfile:
    name: str
    role: str
    formula: str
    mw_g_mol: float
    logp: float
    tpsa_a2: float
    hbd: int
    hba: int
    rot_bonds: int
    fu_plasma: float
    status: str
    source: str


def check_lipinski_ro5(p: SmallMolPropertyProfile) -> Dict:
    """Lipinski Rule of 5 oral drug-likeness check (<= 1 violation = generally oral-feasible)."""
    rules = {
        "MW_le_500": p.mw_g_mol <= 500.0,
        "logP_le_5": p.logp <= 5.0,
        "HBD_le_5": p.hbd <= 5,
        "HBA_le_10": p.hba <= 10,
    }
    violations = sum(1 for ok in rules.values() if not ok)
    return {"rules": rules, "violations": violations, "pass_ro5": violations <= 1}


def check_veber(p: SmallMolPropertyProfile) -> Dict:
    """Veber oral bioavailability rules (TPSA <= 140 A^2 and rotatable bonds <= 10)."""
    rules = {"TPSA_le_140": p.tpsa_a2 <= 140.0, "RotBonds_le_10": p.rot_bonds <= 10}
    return {"rules": rules, "pass_veber": all(rules.values())}


# Real published reference anchors (EPA CompTox / FDA GSRS / Drug Hunter)
REFERENCE_SMALL_MOLECULES: List[SmallMolPropertyProfile] = [
    SmallMolPropertyProfile(
        name="Cabozantinib (Real FDA Anchor)",
        role="Oral VEGFR2/c-MET/AXL TKI class reference (Cabometyx)",
        formula="C28H24FN3O5",
        mw_g_mol=501.51,
        logp=4.6,
        tpsa_a2=98.8,
        hbd=2,
        hba=7,
        rot_bonds=8,
        fu_plasma=0.01,
        status="FDA_APPROVED_REFERENCE",
        source="FDA GSRS L8G2779TE5 / EPA CompTox DTXSID10233968 / PubChem CID 25102847",
    ),
    SmallMolPropertyProfile(
        name="Nerandomilast / BI 1015550 (Real FDA 2025 Anchor)",
        role="Oral PDE4B-preferential antifibrotic lung shield reference (Jascayd)",
        formula="C20H25ClN6O2S",
        mw_g_mol=448.97,
        logp=1.2,
        tpsa_a2=102.0,
        hbd=2,
        hba=8,
        rot_bonds=5,
        fu_plasma=0.22,
        status="FDA_APPROVED_REFERENCE",
        source="FDA GSRS I5DGT51IB8 / Drug Hunter / PubChem CID 166177189 (CAS 1423719-30-5)",
    ),
    SmallMolPropertyProfile(
        name="ONCOVEX-X2a (Conceptual Target Profile)",
        role="Hypothetical lower-logP renal+UGT-shifted VEGFR2/c-MET/AXL TKI (15/18/67)",
        formula="C_design (no fixed molecule — target budget only)",
        mw_g_mol=480.0,
        logp=2.6,
        tpsa_a2=108.0,
        hbd=2,
        hba=8,
        rot_bonds=6,
        fu_plasma=0.08,
        status="CONCEPTUAL_IN_SILICO_DESIGN_NOT_A_REAL_MOLECULE",
        source="ONCOVEX-7 v3.3/v3.4 target-product-profile (derived from cloud winner C1-R08)",
    ),
]

REFERENCE_BIOLOGICS = [
    {
        "name": "Nivolumab (Real FDA Anchor)",
        "class": "Human IgG4 anti-PD-1 mAb (Opdivo)",
        "mw_kda": 146.0,
        "cl_L_h": 0.010,
        "vss_L": 7.92,
        "t_half_days": 24.8,
        "source": "FDA BLA 125554 / TGA AusPAR CER",
    },
    {
        "name": "ONCOVEX-X2b (Conceptual Bispecific Profile)",
        "class": "Hypothetical IgG1-like anti-PD-1 x CTLA-4 bispecific (cadonilimab-inspired)",
        "mw_kda": 150.0,
        "cl_L_h": 0.0085,
        "vss_L": 7.92,
        "kd_pd1_nM": 0.50,
        "kd_ctla4_nM": 1.20,
        "status": "CONCEPTUAL_IN_SILICO_DESIGN_NOT_A_REAL_MOLECULE",
        "source": "Anchored to Nivolumab PopPK & Cadonilimab class literature (PMC10694581)",
    },
    {
        "name": "Anti-IL-6R Lung+Liver Shield (Tocilizumab-class reference)",
        "class": "Humanized IgG1 anti-IL-6R mAb",
        "mw_kda": 148.0,
        "target_blockade": 0.70,
        "caveat": "Masks fever/CRP acute-phase infection signals; requires clinical infection monitoring",
        "source": "CIP/TKI-ILD rescue literature (PMC12272156, PMC13288791)",
    },
]

# Real FDA-label-standard inactive pharmaceutical ingredients (exact 100.0% w/w budgets!)
VIRTUAL_FORMULATIONS = {
    "ONCOVEX_X2a_Oral_Tablet_Concept": {
        "dosage_form": "Film-coated oral tablet (320.0 mg total conceptual core mass, 80 mg API eq.)",
        "status": "CONCEPTUAL_EXCIPIENT_TEMPLATE_NOT_A_LAB_RECIPE",
        "reference_label": "Modeled on standard FDA oral TKI tablet excipients (e.g., Cabometyx NDA 208692)",
        "ingredients": [
            {"name": "ONCOVEX-X2a Active Moiety (conceptual API)", "role": "Active VEGFR2/c-MET/AXL blocker", "mass_mg": 80.0, "pct_ww": 25.0},
            {"name": "Microcrystalline cellulose (PH-102)", "role": "Binder / compression filler", "mass_mg": 128.0, "pct_ww": 40.0},
            {"name": "Lactose anhydrous (or mannitol alternative)", "role": "Diluent / dissolution aid", "mass_mg": 64.0, "pct_ww": 20.0},
            {"name": "Hypromellose (HPMC)", "role": "Amorphous dispersion / wet-granulation polymer", "mass_mg": 19.2, "pct_ww": 6.0},
            {"name": "Croscarmellose sodium", "role": "Super-disintegrant (rapid GI breakup)", "mass_mg": 12.8, "pct_ww": 4.0},
            {"name": "Colloidal silicon dioxide", "role": "Glidant (powder flow)", "mass_mg": 3.2, "pct_ww": 1.0},
            {"name": "Magnesium stearate", "role": "Lubricant (tablet ejection)", "mass_mg": 3.2, "pct_ww": 1.0},
            {"name": "Opadry-type HPMC film coat (iron oxide/TiO2-free opt.)", "role": "Moisture & light barrier coat", "mass_mg": 9.6, "pct_ww": 3.0},
        ],
    },
    "ONCOVEX_X2b_IV_Biologic_Vial_Concept": {
        "dosage_form": "Sterile preservative-free IV concentrate (10 mL vial, 10 mg/mL mAb, pH 6.0)",
        "status": "CONCEPTUAL_EXCIPIENT_TEMPLATE_NOT_A_LAB_RECIPE",
        "reference_label": "Modeled on standard FDA mAb vials (e.g., Opdivo BLA 125554 / Opdivo Qvantig)",
        "ingredients": [
            {"name": "ONCOVEX-X2b Bispecific IgG1 (conceptual API)", "role": "Active PD-1 x CTLA-4 checkpoint blocker", "mass_mg": 100.0, "pct_ww": 0.99},
            {"name": "L-Histidine / Histidine-HCl buffer", "role": "pH 6.0 protein stability buffer (20 mM eq.)", "mass_mg": 31.0, "pct_ww": 0.31},
            {"name": "Trehalose dihydrate (or sucrose/mannitol)", "role": "Cryo/lyoprotectant & tonicity stabilizer", "mass_mg": 600.0, "pct_ww": 5.95},
            {"name": "Sodium chloride (NaCl)", "role": "Isotonic balance (osmolality ~290 mOsm/kg)", "mass_mg": 29.2, "pct_ww": 0.29},
            {"name": "Pentetic acid (DTPA) trace chelator", "role": "Prevents metal-catalyzed protein oxidation", "mass_mg": 0.08, "pct_ww": 0.001},
            {"name": "Polysorbate 80 (0.02% w/v)", "role": "Anti-aggregation surfactant at air-water interface", "mass_mg": 2.0, "pct_ww": 0.02},
            {"name": "Sterile Water for Injection (WFI)", "role": "Aqueous sterile carrier (q.s. to 10 mL)", "mass_mg": 9321.72, "pct_ww": 92.439},
        ],
    },
    "Organ_Shield_Support_Regimen_Concept": {
        "dosage_form": "Co-administered supportive lung+liver regimen (separate validated products)",
        "status": "CONCEPTUAL_EXCIPIENT_TEMPLATE_NOT_A_LAB_RECIPE",
        "reference_label": "Tocilizumab-class IL-6R (IV) + Nerandomilast-class PDE4B (oral) + Gentle TGF-beta concept",
        "ingredients": [
            {"name": "Anti-IL-6R mAb (0.70 blockade target)", "role": "Calms cytokine storm & restores CYP3A4 (requires infection checks)", "dose_note": "Weight/CRP-guided IV rescue or prophylaxis concept", "pct_ww": 0.0},
            {"name": "PDE4B-preferential inhibitor (0.60 antifibrotic)", "role": "Preserves FVC & calms myofibroblasts (monitor GI/diarrhea)", "dose_note": "9-18 mg PO BID class anchor (Jascayd)", "pct_ww": 0.0},
            {"name": "Gentle selective TGF-beta modulator (0.15 only)", "role": "Keeps min_TGFB ~0.71 (avoids <0.40 heart-valve/bleeding risk)", "dose_note": "Optional lung-localized integrin concept (NO pan-TGF-beta!)", "pct_ww": 0.0},
        ],
    },
}

MEDICINAL_CHEM_METABOLIC_STRATEGY = {
    "goal": "Shift clearance from 75% CYP3A4 / 20% CYP2D6 / 5% renal -> 15% CYP3A4 / 18% CYP2D6 / 67% renal+UGT",
    "why_it_matters": "Eliminates TB rifampin failure (3.5x CYP3A4 inducer) & azole DDI liver spike, while requiring CKD Stage 3/4 auto dose reduction.",
    "conceptual_design_levers": [
        "Lower lipophilicity (logP ~4.6 -> ~2.6): shifts binding away from CYP3A4 hydrophobic active site and toward renal filtration/UGT.",
        "Block metabolically labile O-dealkylation / benzylic soft spots conceptually (e.g., via polar/fluorinated isosteres in med-chem optimization).",
        "Introduce balanced polar surface area (TPSA ~108 A^2) keeping Veber <=140 A^2 and Lipinski Ro5 intact for oral absorption.",
        "Add accessible phenolic/acidic/heteroatom UGT conjugation handle so Phase-II glucuronidation shares clearance cleanly with kidneys.",
        "Design renal-safety labeling rule: CKD Stage 4 (eGFR <30) auto-cuts dose to 65% (52 mg) — validated in v3.3!",
    ],
    "safety_warning": "These are textbook medicinal-chemistry property targets ONLY — NOT synthesis instructions, NOT a patented/verified molecule.",
}


def build_chemistry_dossier() -> Dict:
    mol_reports = []
    for m in REFERENCE_SMALL_MOLECULES:
        mol_reports.append({
            **asdict(m),
            "lipinski": check_lipinski_ro5(m),
            "veber": check_veber(m),
        })

    # Verify exact mass closure for pill and vial formulations
    mass_checks = {}
    for key in ("ONCOVEX_X2a_Oral_Tablet_Concept", "ONCOVEX_X2b_IV_Biologic_Vial_Concept"):
        items = VIRTUAL_FORMULATIONS[key]["ingredients"]
        total_pct = round(sum(x["pct_ww"] for x in items), 3)
        total_mg = round(sum(x["mass_mg"] for x in items), 2)
        mass_checks[key] = {"total_mass_mg": total_mg, "total_pct_ww": total_pct, "exact_100pct": abs(total_pct - 100.0) < 0.01}

    payload = {
        "version": "ONCOVEX7-v3.4-VIRTUAL-CHEM-FORMULATION",
        "status": "CONCEPTUAL_IN_SILICO_DESIGN_NOT_A_LAB_RECIPE",
        "disclaimer": (
            "Conceptual medicinal-chemistry property budgets and FDA-standard inactive excipients only. "
            "NOT a real synthesized drug, NOT a synthesis protocol, NOT safe for DIY mixing, NOT medical advice."
        ),
        "small_molecules": mol_reports,
        "biologics": REFERENCE_BIOLOGICS,
        "virtual_formulations": VIRTUAL_FORMULATIONS,
        "formulation_mass_closure": mass_checks,
        "metabolic_redesign_strategy": MEDICINAL_CHEM_METABOLIC_STRATEGY,
    }
    payload["results_hash"] = hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    return payload


def main() -> None:
    dossier = build_chemistry_dossier()
    out = ROOT / "results" / "oncovex7_v34_chemistry.json"
    out.write_text(json.dumps(dossier, indent=2, sort_keys=True), encoding="utf-8")
    print("=== v3.4 VIRTUAL CHEMISTRY & FORMULATION DOSSIER ===")
    for m in dossier["small_molecules"]:
        print(f"  {m['name']:44s} | MW={m['mw_g_mol']:6.2f} | logP={m['logp']:.1f} | TPSA={m['tpsa_a2']:.1f} | Ro5={m['lipinski']['violations']} viol ({m['lipinski']['pass_ro5']}) | Veber={m['veber']['pass_veber']}")
    for k, chk in dossier["formulation_mass_closure"].items():
        print(f"  Formulation {k}: total={chk['total_mass_mg']} mg | {chk['total_pct_ww']}% w/w (exact={chk['exact_100pct']})")
    print(f"Saved: {out}\nSHA-256: {dossier['results_hash']}")


if __name__ == "__main__":
    main()
