#!/usr/bin/env python3
"""Bet #3 (L-HE-003) n=3 Replicate Aggregator & Statistical Analyzer.

Combines Bet #2 rep1 (seed=42, from bet2_dynamics/openmm_md_all16.json) with
Bet #3 rep2 (seed=102, bet3_rep2.tar.gz) and rep3 (seed=103, bet3_rep3.tar.gz)
for the 4 prioritized mechanistic systems:
  1) WT__ERGOTHIONEINE_CRYO  (PDB 9WTX inward-open + cryo ET zwitterion)
  2) R457S_9WTY__APO_LATCH   (PDB 9WTY outward-open apo, ClinVar VUS latch mutant)
  3) Q207R__ERGOTHIONEINE_CRYO (PDB 9WTX direct pocket gnomAD mutant + cryo ET)
  4) M344K__ERGOTHIONEINE_CRYO (PDB 9WTX SAS-enriched TM7 core mutant + cryo ET)

Also includes WT_9WTY__APO_LATCH (n=1 reference from Bet #2, explicitly labeled n=1)
for side-by-side outward-open latch comparison against R457S_9WTY (n=3).

Exports:
  - bet3_replicates/bet3_replicates_n3.json   (all 12 individual replicate records + n=3 summary)
  - bet3_replicates/bet3_replicates_n3.csv    (per-replicate flat table)
  - bet3_replicates/bet3_replicates_summary.json (n=3 mean +/- SD [ddof=1] + range + mechanistic checks)
  - bet3_replicates/final_pdbs/*.pdb          (un-rotated final solute PDBs for rep2 & rep3)
"""
from __future__ import annotations

import csv
import json
import math
import tarfile
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

BASE = Path(__file__).resolve().parent.parent
BET2_DIR = BASE / "bet2_dynamics"
BET3_DIR = BASE / "bet3_replicates"
FINAL_PDB_DIR = BET3_DIR / "final_pdbs"

TARGET_SYSTEMS = [
    "WT__ERGOTHIONEINE_CRYO",
    "R457S_9WTY__APO_LATCH",
    "Q207R__ERGOTHIONEINE_CRYO",
    "M344K__ERGOTHIONEINE_CRYO",
]


def load_rep1_from_bet2() -> Dict[str, Dict[str, Any]]:
    d = json.loads((BET2_DIR / "openmm_md_all16.json").read_text(encoding="utf-8"))
    out: Dict[str, Dict[str, Any]] = {}
    for j in d["jobs"]:
        jid = j["job_id"]
        if jid in TARGET_SYSTEMS or jid == "WT_9WTY__APO_LATCH":
            rec = dict(j)
            rec["base_job_id"] = jid
            rec["replicate"] = 1
            rec["seed"] = 42
            rec["source_bet"] = "L-HE-002"
            rec["final_pdb_rel"] = f"../bet2_dynamics/{j['final_pdb']}"
            out[jid] = rec
    return out


def extract_bet3_tarballs() -> List[Dict[str, Any]]:
    FINAL_PDB_DIR.mkdir(parents=True, exist_ok=True)
    recs: List[Dict[str, Any]] = []
    for rep_name in ("bet3_rep2.tar.gz", "bet3_rep3.tar.gz"):
        tpath = BET3_DIR / rep_name
        if not tpath.exists():
            # Fallback to checkpoint pull if final tarball absent
            alt = BET3_DIR / rep_name.replace(".tar.gz", "_ckpt.tar.gz")
            if alt.exists():
                tpath = alt
            else:
                raise FileNotFoundError(f"Missing {tpath}")
        with tarfile.open(tpath, "r:gz") as tf:
            for member in tf.getmembers():
                if member.name == "openmm_md_summary.json":
                    f = tf.extractfile(member)
                    assert f is not None
                    data = json.loads(f.read().decode("utf-8"))
                    for r in data.get("results", []):
                        r["source_bet"] = "L-HE-003"
                        r["final_pdb_rel"] = r.get("final_pdb")
                        recs.append(r)
                elif member.name.startswith("final_pdbs/") and member.name.endswith(".pdb"):
                    f = tf.extractfile(member)
                    assert f is not None
                    out_p = FINAL_PDB_DIR / Path(member.name).name
                    out_p.write_bytes(f.read())
    return recs


def agg_stats(vals: List[Optional[float]]) -> Dict[str, Any]:
    clean = [float(v) for v in vals if v is not None and math.isfinite(float(v))]
    if not clean:
        return {"n": 0, "mean": None, "sd": None, "min": None, "max": None, "values": []}
    arr = np.array(clean, dtype=float)
    sd = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
    return {
        "n": len(clean),
        "mean": round(float(np.mean(arr)), 3),
        "sd": round(sd, 3),
        "min": round(float(np.min(arr)), 3),
        "max": round(float(np.max(arr)), 3),
        "values": [round(float(x), 3) for x in clean],
    }


def main() -> int:
    rep1_map = load_rep1_from_bet2()
    bet3_recs = extract_bet3_tarballs()

    by_sys: Dict[str, List[Dict[str, Any]]] = {s: [] for s in TARGET_SYSTEMS}
    for s in TARGET_SYSTEMS:
        by_sys[s].append(rep1_map[s])
    for r in bet3_recs:
        bs = r["base_job_id"]
        if bs in by_sys:
            by_sys[bs].append(r)

    for s in TARGET_SYSTEMS:
        by_sys[s].sort(key=lambda x: int(x["replicate"]))

    # Flat per-replicate table
    flat_rows: List[Dict[str, Any]] = []
    all_records: List[Dict[str, Any]] = []
    for s in TARGET_SYSTEMS:
        for r in by_sys[s]:
            all_records.append(r)
            flat_rows.append({
                "base_job_id": s,
                "replicate": r["replicate"],
                "seed": r["seed"],
                "source_bet": r["source_bet"],
                "state_pdb": r.get("state_pdb", "9WTX"),
                "platform": r["platform"],
                "charge_model": r["charge_model"],
                "total_atoms": r["total_atoms"],
                "prod_ns": r["prod_ns"],
                "speed_ns_day": r["prod_speed_ns_per_day"],
                "wall_time_s": r["wall_time_s"],
                "lig_rmsd_start_last50_A": r["lig_rmsd_vs_start_A"]["mean_last50pct"],
                "lig_rmsd_eq_last50_A": r["lig_rmsd_vs_eq_A"]["mean_last50pct"],
                "lig_com_drift_last50_A": r["lig_com_drift_A"]["mean_last50pct"],
                "d_R469_neg_last50_A": r["d_R469_neg_saltbridge_A"]["mean_last50pct"],
                "r469_sb_le35A_pct": r.get("r469_saltbridge_le35A_pct"),
                "pocket_waters_le4A": r["pocket_waters_le4A"]["mean_last50pct"],
                "latch_D165_R169_A": r["latch_D165_R169_min_A"]["mean_last50pct"],
                "latch_D165_R169_pct": r["latch_D165_R169_le35A_pct"],
                "latch_D165_457_A": r["latch_D165_R457_min_A"]["mean_last50pct"],
                "latch_D165_457_pct": r["latch_D165_R457_le35A_pct"],
                "latch_CA_169_457_A": r["latch_R169_R457_CA_A"]["mean_last50pct"],
                "site_R344_waters_le5A": r["tracked_site_waters_le5A"]["R344"]["mean_last50pct"],
                "site_R207_waters_le5A": r["tracked_site_waters_le5A"]["R207"]["mean_last50pct"],
                "d_503_356_CA_A": r["d_TM12_503_TM7_356_CA_A"]["mean_last50pct"],
            })

    # Per-system n=3 summary
    system_summaries: Dict[str, Any] = {}
    for s in TARGET_SYSTEMS:
        reps = by_sys[s]
        is_apo = reps[0].get("ligand_id") is None
        sys_sum: Dict[str, Any] = {
            "base_job_id": s,
            "state_pdb": reps[0].get("state_pdb", "9WTX"),
            "n_replicates": len(reps),
            "seeds": [int(r["seed"]) for r in reps],
            "total_ns": round(sum(float(r["prod_ns"]) for r in reps), 2),
            "all_cuda": all(r["platform"] == "CUDA" for r in reps),
            "all_am1bcc_if_holo": all(r["charge_model"] == "am1bcc_ambertools" for r in reps if r.get("ligand_id")),
            "mean_speed_ns_day": round(float(np.mean([r["prod_speed_ns_per_day"] for r in reps])), 1),
        }
        if not is_apo:
            sys_sum.update({
                "lig_rmsd_start_last50_A": agg_stats([r["lig_rmsd_vs_start_A"]["mean_last50pct"] for r in reps]),
                "lig_rmsd_eq_last50_A": agg_stats([r["lig_rmsd_vs_eq_A"]["mean_last50pct"] for r in reps]),
                "lig_com_drift_last50_A": agg_stats([r["lig_com_drift_A"]["mean_last50pct"] for r in reps]),
                "d_R469_neg_last50_A": agg_stats([r["d_R469_neg_saltbridge_A"]["mean_last50pct"] for r in reps]),
                "r469_sb_le35A_pct": agg_stats([r.get("r469_saltbridge_le35A_pct") for r in reps]),
                "pocket_waters_le4A": agg_stats([r["pocket_waters_le4A"]["mean_last50pct"] for r in reps]),
                "site_R344_waters_le5A": agg_stats([r["tracked_site_waters_le5A"]["R344"]["mean_last50pct"] for r in reps]),
                "site_R207_waters_le5A": agg_stats([r["tracked_site_waters_le5A"]["R207"]["mean_last50pct"] for r in reps]),
            })
        else:
            sys_sum.update({
                "latch_D165_457_min_A": agg_stats([r["latch_D165_R457_min_A"]["mean_last50pct"] for r in reps]),
                "latch_D165_457_le35A_pct": agg_stats([r["latch_D165_R457_le35A_pct"] for r in reps]),
                "latch_D165_R169_min_A": agg_stats([r["latch_D165_R169_min_A"]["mean_last50pct"] for r in reps]),
                "latch_D165_R169_le35A_pct": agg_stats([r["latch_D165_R169_le35A_pct"] for r in reps]),
                "latch_CA_169_457_A": agg_stats([r["latch_R169_R457_CA_A"]["mean_last50pct"] for r in reps]),
                "latch_local_ca_rmsd_A": agg_stats([r["latch_local_ca_rmsd_A"]["mean_last50pct"] for r in reps]),
                "site_R344_waters_le5A": agg_stats([r["tracked_site_waters_le5A"]["R344"]["mean_last50pct"] for r in reps]),
            })
        system_summaries[s] = sys_sum

    wt_9wty = rep1_map["WT_9WTY__APO_LATCH"]
    wt_et_sum = system_summaries["WT__ERGOTHIONEINE_CRYO"]
    r457s_sum = system_summaries["R457S_9WTY__APO_LATCH"]
    q207r_sum = system_summaries["Q207R__ERGOTHIONEINE_CRYO"]
    m344k_sum = system_summaries["M344K__ERGOTHIONEINE_CRYO"]

    # Explicit mechanistic reproducibility summary
    m344k_ratio = (
        round(m344k_sum["site_R344_waters_le5A"]["mean"] / wt_et_sum["site_R344_waters_le5A"]["mean"], 2)
        if wt_et_sum["site_R344_waters_le5A"]["mean"]
        else None
    )
    r457s_gate_delta = round(
        r457s_sum["latch_CA_169_457_A"]["mean"] - wt_9wty["latch_R169_R457_CA_A"]["mean_last50pct"], 3
    )
    r457s_latch_delta = round(
        r457s_sum["latch_D165_457_min_A"]["mean"] - wt_9wty["latch_D165_R457_min_A"]["mean_last50pct"], 3
    )

    bet3_only_jobs = [r for r in all_records if r["source_bet"] == "L-HE-003"]
    summary = {
        "campaign_id": "hoctn1-atlas",
        "target": "hoctn1-ergothioneine",
        "bet_id": "L-HE-003",
        "protocol_note": "Exact Bet #2 protocol (AMBER ff14SB + OpenFF Sage 2.2.0 + AmberTools AM1-BCC + explicit TIP3P 0.15 M NaCl, PCA orthorhombic box ~57k atoms, soft outer-TM scaffold CA restraints; NOT a full POPC lipid bilayer). Independent random seeds: rep1=42 (Bet #2), rep2=102, rep3=103.",
        "new_bet3_trajectories_completed": len(bet3_only_jobs),
        "new_bet3_production_ns": round(sum(float(r["prod_ns"]) for r in bet3_only_jobs), 2),
        "total_campaign_md_trajectories": 16 + len(bet3_only_jobs),
        "total_campaign_md_ns": round(160.0 + sum(float(r["prod_ns"]) for r in bet3_only_jobs), 2),
        "all_new_cuda_verified": all(r["platform"] == "CUDA" for r in bet3_only_jobs),
        "all_new_holo_am1bcc": all(r["charge_model"] == "am1bcc_ambertools" for r in bet3_only_jobs if r.get("ligand_id")),
        "wt_9wty_n1_reference": {
            "note": "Single 10 ns outward-open WT_9WTY reference trajectory from Bet #2 (n=1, seed=42)",
            "D165_R457_min_A": wt_9wty["latch_D165_R457_min_A"]["mean_last50pct"],
            "D165_R457_le35A_pct": wt_9wty["latch_D165_R457_le35A_pct"],
            "D165_R169_le35A_pct": wt_9wty["latch_D165_R169_le35A_pct"],
            "CA_169_457_A": wt_9wty["latch_R169_R457_CA_A"]["mean_last50pct"],
        },
        "systems_n3": system_summaries,
        "mechanistic_reproducibility_checks": {
            "wt_et_n3_rmsd_start_mean_sd": [wt_et_sum["lig_rmsd_start_last50_A"]["mean"], wt_et_sum["lig_rmsd_start_last50_A"]["sd"]],
            "wt_et_n3_com_drift_mean_sd": [wt_et_sum["lig_com_drift_last50_A"]["mean"], wt_et_sum["lig_com_drift_last50_A"]["sd"]],
            "wt_et_n3_r469_sb_pct_mean_sd": [wt_et_sum["r469_sb_le35A_pct"]["mean"], wt_et_sum["r469_sb_le35A_pct"]["sd"]],
            "r457s_9wty_n3_D165_457_pct_mean_sd": [r457s_sum["latch_D165_457_le35A_pct"]["mean"], r457s_sum["latch_D165_457_le35A_pct"]["sd"]],
            "r457s_9wty_n3_D165_457_dist_mean_sd": [r457s_sum["latch_D165_457_min_A"]["mean"], r457s_sum["latch_D165_457_min_A"]["sd"]],
            "r457s_9wty_delta_D165_457_vs_WT_n1_A": r457s_latch_delta,
            "r457s_9wty_n3_CA_169_457_mean_sd": [r457s_sum["latch_CA_169_457_A"]["mean"], r457s_sum["latch_CA_169_457_A"]["sd"]],
            "r457s_9wty_delta_CA_169_457_vs_WT_n1_A": r457s_gate_delta,
            "q207r_n3_r469_sb_pct_mean_sd": [q207r_sum["r469_sb_le35A_pct"]["mean"], q207r_sum["r469_sb_le35A_pct"]["sd"]],
            "q207r_n3_rmsd_start_mean_sd": [q207r_sum["lig_rmsd_start_last50_A"]["mean"], q207r_sum["lig_rmsd_start_last50_A"]["sd"]],
            "m344k_n3_R344_waters_mean_sd": [m344k_sum["site_R344_waters_le5A"]["mean"], m344k_sum["site_R344_waters_le5A"]["sd"]],
            "wt_et_n3_R344_waters_mean_sd": [wt_et_sum["site_R344_waters_le5A"]["mean"], wt_et_sum["site_R344_waters_le5A"]["sd"]],
            "m344k_over_wt_R344_water_fold": m344k_ratio,
            "pass_r457s_latch_le10pct": r457s_sum["latch_D165_457_le35A_pct"]["mean"] <= 10.0,
            "pass_r457s_gate_ge11_2A": r457s_sum["latch_CA_169_457_A"]["mean"] >= 11.2,
            "pass_q207r_r469_le25pct": q207r_sum["r469_sb_le35A_pct"]["mean"] <= 25.0,
            "pass_m344k_waters_ge8_5": m344k_sum["site_R344_waters_le5A"]["mean"] >= 8.5,
        },
    }

    (BET3_DIR / "bet3_replicates_n3.json").write_text(
        json.dumps({"summary": summary, "replicates": all_records}, indent=2) + "\n", encoding="utf-8"
    )
    with open(BET3_DIR / "bet3_replicates_n3.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(flat_rows[0].keys()))
        w.writeheader()
        w.writerows(flat_rows)
    (BET3_DIR / "bet3_replicates_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print("=== BET #3 n=3 REPLICATES SUMMARY (mean +/- SD, ddof=1) ===")
    print(json.dumps(summary["mechanistic_reproducibility_checks"], indent=2))
    print("\n=== PER-REPLICATE TABLE ===")
    for r in flat_rows:
        print(
            f"{r['base_job_id']:26s} rep{r['replicate']} (s{r['seed']:3d}) | "
            f"RMSD_s={str(r['lig_rmsd_start_last50_A']):>5s} | COM={str(r['lig_com_drift_last50_A']):>5s} | "
            f"R469={str(r['r469_sb_le35A_pct']):>5s}% | D165-457={str(r['latch_D165_457_A']):>5s}A({str(r['latch_D165_457_pct']):>5s}%) | "
            f"CA169-457={str(r['latch_CA_169_457_A']):>5s}A | R344_H2O={str(r['site_R344_waters_le5A']):>5s}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
