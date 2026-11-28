#!/usr/bin/env python3
"""Bet #2 (L-HE-002) Aggregator & Mechanistic Analyzer: Dual-State 9WTY/9WTX Docking + 16-System Explicit-Solvent OpenMM MD.

Unpacks md_shard{1..4}.tar.gz from bet2_dynamics/,
merges all completed explicit-solvent OpenMM MD trajectories (AMBER ff14SB + OpenFF Sage 2.2.0
+ AmberTools AM1-BCC + TIP3P 0.15 M NaCl), cross-links with Part 1 dual-state 9WTY vs 9WTX
docking, computes positive-vs-negative dynamic separation, mutant latch/hydration deltas,
and exports:
  - bet2_dynamics/openmm_md_all16.{json,csv}
  - bet2_dynamics/bet2_dynamics_summary.json
  - bet2_dynamics/final_pdbs/*.pdb (un-rotated back to cryo-EM 9WTX/9WTY frame for Mol*!)
"""
from __future__ import annotations

import csv
import json
import tarfile
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

BASE = Path(__file__).resolve().parent.parent
BET2_DIR = BASE / "bet2_dynamics"
FINAL_PDB_DIR = BET2_DIR / "final_pdbs"


def extract_shards() -> List[Dict[str, Any]]:
    FINAL_PDB_DIR.mkdir(parents=True, exist_ok=True)
    by_job: Dict[str, Dict[str, Any]] = {}
    shard_tars = sorted(BET2_DIR.glob("md_shard*.tar.gz"))
    if not shard_tars:
        raise FileNotFoundError(f"No md_shard*.tar.gz found in {BET2_DIR}")

    for tpath in shard_tars:
        with tarfile.open(tpath, "r:gz") as tf:
            for member in tf.getmembers():
                if member.name == "openmm_md_summary.json":
                    f = tf.extractfile(member)
                    assert f is not None
                    data = json.loads(f.read().decode("utf-8"))
                    for rec in data.get("results", []):
                        by_job[rec["job_id"]] = rec
                elif member.name.startswith("final_pdbs/") and member.name.endswith(".pdb"):
                    f = tf.extractfile(member)
                    assert f is not None
                    out_p = FINAL_PDB_DIR / Path(member.name).name
                    out_p.write_bytes(f.read())

    # Canonical ordering from manifest.json
    manifest = json.loads((BET2_DIR / "openmm_bundle/manifest.json").read_text(encoding="utf-8"))
    ordered: List[Dict[str, Any]] = []
    for j in manifest["jobs"]:
        jid = j["job_id"]
        if jid in by_job:
            ordered.append(by_job[jid])
    return ordered


def classify_ligand_retention(r: Dict[str, Any]) -> str:
    rmsd_eq = r["lig_rmsd_vs_eq_A"]["mean_last50pct"]
    com_d = r["lig_com_drift_A"]["mean_last50pct"]
    r469_pct = r.get("r469_saltbridge_le35A_pct") or 0.0
    contacts = r.get("pocket_contact_le4A_pct", {})
    n_high_contacts = sum(1 for v in contacts.values() if v >= 50.0)
    if rmsd_eq is None or com_d is None:
        return "Apo_System"
    if com_d <= 3.5 and rmsd_eq <= 2.5 and n_high_contacts >= 4:
        return "Strongly_Retained_In_Pocket"
    if com_d <= 5.0 and rmsd_eq <= 3.5 and n_high_contacts >= 3:
        return "Retained_Relaxed_Subpocket"
    if com_d <= 7.0 and n_high_contacts >= 2:
        return "Weakly_Bound_or_Mobile"
    return "Unstable_or_Ejected"


def main() -> int:
    dual = json.loads((BET2_DIR / "dual_state_9wty_vs_9wtx.json").read_text(encoding="utf-8"))
    dual_by_id = {c["compound_id"]: c for c in dual["compounds"]}

    records = extract_shards()
    by_id = {r["job_id"]: r for r in records}

    # Build clean flat CSV + rich JSON
    flat_rows: List[Dict[str, Any]] = []
    for r in records:
        lid = r.get("ligand_id")
        dock_key = "ERGOTHIONEINE" if lid == "ERGOTHIONEINE_CRYO" else ("ERGOTHIONEINE_CATION_PLUS1" if lid == "ERGOTHIONEINE_CATION" else lid)
        dc = dual_by_id.get(dock_key, {}) if dock_key else {}
        verdict = classify_ligand_retention(r)
        r["dynamic_verdict"] = verdict
        r["dual_state_score_9wtx"] = dc.get("score_9wtx_inward")
        r["dual_state_score_9wty"] = dc.get("score_9wty_outward")
        r["dual_state_ddE"] = dc.get("ddE_inward_minus_outward")

        c_pct = r.get("pocket_contact_le4A_pct", {})
        top_contacts = sorted([(k, v) for k, v in c_pct.items() if v >= 50.0], key=lambda x: -x[1])
        flat_rows.append({
            "job_id": r["job_id"],
            "panel": r["panel"],
            "state_pdb": r.get("state_pdb", "9WTX"),
            "receptor_id": r["receptor_id"],
            "ligand_id": lid or "APO",
            "role": r["role"],
            "charge_model": r["charge_model"],
            "total_atoms": r["total_atoms"],
            "prod_ns": r["prod_ns"],
            "speed_ns_day": r["prod_speed_ns_per_day"],
            "dock_9wtx": dc.get("score_9wtx_inward"),
            "dock_9wty": dc.get("score_9wty_outward"),
            "lig_rmsd_start_last50_A": r["lig_rmsd_vs_start_A"]["mean_last50pct"],
            "lig_rmsd_eq_last50_A": r["lig_rmsd_vs_eq_A"]["mean_last50pct"],
            "lig_com_drift_last50_A": r["lig_com_drift_A"]["mean_last50pct"],
            "d_R469_min_last50_A": r["d_R469_min_A"]["mean_last50pct"],
            "r469_sb_le35A_pct": r.get("r469_saltbridge_le35A_pct"),
            "d_catpi_min_last50_A": r["d_catpi_min_A"]["mean_last50pct"],
            "pocket_waters_le4A": r["pocket_waters_le4A"]["mean_last50pct"],
            "latch_D165_R169_A": r["latch_D165_R169_min_A"]["mean_last50pct"],
            "latch_D165_R169_pct": r["latch_D165_R169_le35A_pct"],
            "latch_D165_457_A": r["latch_D165_R457_min_A"]["mean_last50pct"],
            "latch_D165_457_pct": r["latch_D165_R457_le35A_pct"],
            "latch_CA_169_457_A": r["latch_R169_R457_CA_A"]["mean_last50pct"],
            "mut_local_ca_rmsd_A": r["mut_local_ca_rmsd_A"]["mean_last50pct"],
            "mut_waters_le5A": r["mut_waters_le5A"]["mean_last50pct"],
            "d_503_356_CA_A": r["d_TM12_503_TM7_356_CA_A"]["mean_last50pct"],
            "persistent_contacts_ge50pct": ";".join(f"{k}:{v:.0f}%" for k, v in top_contacts),
            "dynamic_verdict": verdict,
        })

    # Key panel comparisons
    wt_et = by_id.get("WT__ERGOTHIONEINE_CRYO")
    wt_mbz = by_id.get("WT__MEBENDAZOLE")
    wt_fur = by_id.get("WT__FUROSEMIDE")
    wt_cat = by_id.get("WT__ERGOTHIONEINE_CATION")
    wt_9wty = by_id.get("WT_9WTY__APO_LATCH")
    r457s_9wty = by_id.get("R457S_9WTY__APO_LATCH")

    # Paired mutant deltas vs WT__ERGOTHIONEINE_CRYO
    mutant_deltas: List[Dict[str, Any]] = []
    if wt_et:
        for mid, resn in [("I306T", 306), ("L503F", 503), ("Q207R", 207), ("M344K", 344)]:
            mrec = by_id.get(f"{mid}__ERGOTHIONEINE_CRYO")
            if not mrec:
                continue
            wt_w = wt_et["tracked_site_waters_le5A"][f"R{resn}"]["mean_last50pct"]
            mt_w = mrec["tracked_site_waters_le5A"][f"R{resn}"]["mean_last50pct"]
            mutant_deltas.append({
                "mutant": mid,
                "resnum": resn,
                "role": mrec["role"],
                "et_rmsd_eq_A": mrec["lig_rmsd_vs_eq_A"]["mean_last50pct"],
                "et_rmsd_eq_delta_vs_WT": round(mrec["lig_rmsd_vs_eq_A"]["mean_last50pct"] - wt_et["lig_rmsd_vs_eq_A"]["mean_last50pct"], 3),
                "et_com_drift_A": mrec["lig_com_drift_A"]["mean_last50pct"],
                "et_com_drift_delta_vs_WT": round(mrec["lig_com_drift_A"]["mean_last50pct"] - wt_et["lig_com_drift_A"]["mean_last50pct"], 3),
                "r469_sb_pct": mrec["r469_saltbridge_le35A_pct"],
                "wt_site_waters_le5A": wt_w,
                "mut_site_waters_le5A": mt_w,
                "delta_site_waters_le5A": round(mt_w - wt_w, 2),
                "mut_local_ca_rmsd_A": mrec["mut_local_ca_rmsd_A"]["mean_last50pct"],
                "d_503_356_CA_A": mrec["d_TM12_503_TM7_356_CA_A"]["mean_last50pct"],
                "d_503_356_delta_vs_WT": round(mrec["d_TM12_503_TM7_356_CA_A"]["mean_last50pct"] - wt_et["d_TM12_503_TM7_356_CA_A"]["mean_last50pct"], 3),
            })

    latch_comparison = None
    if wt_9wty and r457s_9wty:
        latch_comparison = {
            "wt_D165_R457_min_A": wt_9wty["latch_D165_R457_min_A"]["mean_last50pct"],
            "wt_D165_R457_pct": wt_9wty["latch_D165_R457_le35A_pct"],
            "r457s_D165_S457_min_A": r457s_9wty["latch_D165_R457_min_A"]["mean_last50pct"],
            "r457s_D165_S457_pct": r457s_9wty["latch_D165_R457_le35A_pct"],
            "delta_D165_457_A": round(r457s_9wty["latch_D165_R457_min_A"]["mean_last50pct"] - wt_9wty["latch_D165_R457_min_A"]["mean_last50pct"], 3),
            "wt_CA_169_457_A": wt_9wty["latch_R169_R457_CA_A"]["mean_last50pct"],
            "r457s_CA_169_457_A": r457s_9wty["latch_R169_R457_CA_A"]["mean_last50pct"],
            "delta_CA_169_457_A": round(r457s_9wty["latch_R169_R457_CA_A"]["mean_last50pct"] - wt_9wty["latch_R169_R457_CA_A"]["mean_last50pct"], 3),
            "wt_D165_R169_pct": wt_9wty["latch_D165_R169_le35A_pct"],
            "r457s_D165_R169_pct": r457s_9wty["latch_D165_R169_le35A_pct"],
            "wt_latch_ca_rmsd_A": wt_9wty["latch_local_ca_rmsd_A"]["mean_last50pct"],
            "r457s_latch_ca_rmsd_A": r457s_9wty["latch_local_ca_rmsd_A"]["mean_last50pct"],
        }

    # Positive-vs-Negative Ligand MD Separator summary
    lig_jobs = [r for r in records if r["panel"] == "Ligand_Stability"]
    pos_ctrls = [r for r in lig_jobs if r["role"].startswith("Positive_")]
    neg_ctrls = [r for r in lig_jobs if r["role"].startswith("Negative_")]
    prosp_jobs = [r for r in lig_jobs if r["role"].startswith("Prospective_")]

    summary = {
        "campaign_id": "hoctn1-atlas",
        "target": "hoctn1-ergothioneine",
        "bet_id": "L-HE-002",
        "part1_dual_state_docking": dual["summary"],
        "part2_openmm_md": {
            "total_jobs_completed": len(records),
            "total_production_ns": round(sum(float(r["prod_ns"]) for r in records), 2),
            "all_cuda_verified": all(r["platform"] == "CUDA" for r in records),
            "all_holo_am1bcc": all(r["charge_model"] == "am1bcc_ambertools" for r in records if r.get("ligand_id")),
            "mean_speed_ns_per_day": round(float(np.mean([r["prod_speed_ns_per_day"] for r in records])), 1),
            "positive_controls_summary": [
                {
                    "job_id": r["job_id"],
                    "rmsd_eq_A": r["lig_rmsd_vs_eq_A"]["mean_last50pct"],
                    "com_drift_A": r["lig_com_drift_A"]["mean_last50pct"],
                    "r469_sb_pct": r["r469_saltbridge_le35A_pct"],
                    "verdict": r["dynamic_verdict"],
                }
                for r in pos_ctrls
            ],
            "negative_controls_summary": [
                {
                    "job_id": r["job_id"],
                    "rmsd_eq_A": r["lig_rmsd_vs_eq_A"]["mean_last50pct"],
                    "com_drift_A": r["lig_com_drift_A"]["mean_last50pct"],
                    "r469_sb_pct": r["r469_saltbridge_le35A_pct"],
                    "verdict": r["dynamic_verdict"],
                }
                for r in neg_ctrls
            ],
            "prospective_candidates_summary": [
                {
                    "job_id": r["job_id"],
                    "dock_9wtx": r["dual_state_score_9wtx"],
                    "dock_9wty": r["dual_state_score_9wty"],
                    "rmsd_start_A": r["lig_rmsd_vs_start_A"]["mean_last50pct"],
                    "rmsd_eq_A": r["lig_rmsd_vs_eq_A"]["mean_last50pct"],
                    "com_drift_A": r["lig_com_drift_A"]["mean_last50pct"],
                    "r469_sb_pct": r["r469_saltbridge_le35A_pct"],
                    "pocket_waters": r["pocket_waters_le4A"]["mean_last50pct"],
                    "verdict": r["dynamic_verdict"],
                }
                for r in sorted(prosp_jobs, key=lambda x: x["lig_rmsd_vs_eq_A"]["mean_last50pct"] or 99.0)
            ],
            "mutant_holo_deltas_vs_WT": mutant_deltas,
            "outward_9wty_latch_WT_vs_R457S": latch_comparison,
        },
    }

    (BET2_DIR / "openmm_md_all16.json").write_text(json.dumps({"jobs": records}, indent=2) + "\n", encoding="utf-8")
    with open(BET2_DIR / "openmm_md_all16.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(flat_rows[0].keys()))
        w.writeheader()
        w.writerows(flat_rows)
    (BET2_DIR / "bet2_dynamics_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print("=== BET #2 OPENMM MD ALL-SYSTEMS TABLE ===")
    for r in flat_rows:
        print(
            f"{r['job_id']:32s} | {r['prod_ns']:4.1f}ns | rmsd_eq={str(r['lig_rmsd_eq_last50_A']):>5s} | "
            f"COM={str(r['lig_com_drift_last50_A']):>5s} | R469={str(r['r469_sb_le35A_pct']):>5s}% | "
            f"D165-457={str(r['latch_D165_457_A']):>5s}A ({str(r['latch_D165_457_pct']):>5s}%) | {r['dynamic_verdict']}"
        )
    if latch_comparison:
        print("\n=== OUTWARD-OPEN 9WTY LATCH (WT vs R457S) ===")
        print(json.dumps(latch_comparison, indent=2))
    if mutant_deltas:
        print("\n=== MUTANT HOLO DELTAS VS WT ===")
        print(json.dumps(mutant_deltas, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
