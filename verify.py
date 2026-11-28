#!/usr/bin/env python3
"""Standalone offline verification oracle for the hOCTN1 (SLC22A4) Ergothioneine Atlas.

Checks pinned SHA-256 cryptographic integrity of raw cryo-EM/omics snapshots,
validates positive-vs-negative calibration separation across Tracks 1-4,
and audits prospective Atlas v1, dual-state 9WTY/9WTX docking, 16x10ns MD,
and full n=3x10ns OpenMM MD replicates (means and ddof=1 SDs recomputed from raw records).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Tuple

BASE = Path(__file__).resolve().parent

EXPECTED_SNAPSHOT_SHA256: Dict[str, str] = {
    "raw_snapshots/pdb/pdb_00009wtx.cif": "a76f2ff320967925f1a5ac07bd0d59d8352f34ca78492dad2b0442243527f9cf",
    "raw_snapshots/pdb/pdb_00009wty.cif": "cea270af3a39d7084aed6e92d80f975f5030a30efad1fe3c91372100a9ad40e2",
    "raw_snapshots/uniprot/Q9H015.json": "4ac02c094fd2993068503a18fb12de56d7ce2ee625ceeab006f0a48e765d662d",
    "raw_snapshots/gnomad/SLC22A4_variants_r4.json": "778e349d11b24afb13bfe3dd4a430601d18840d09286ae50c0a35dbdb183391f",
    "raw_snapshots/gnomad/slc22a4_intron1_region.json": "ee7fa47d40af36c05a98d966255aad5f4361960c0d51d5cc714395941ea09852",
    "raw_snapshots/gnomad/slc22a4_intron3_region.json": "e8e7dd56149662091c349892fdd5e38b005eeb1c6f8c5de752f1317f8fba45e2",
    "raw_snapshots/gtex/slc22a4_all_eqtls.json": "552caa3026ec48c317ef069aefbdc76cbd2533e3cf4532aa8d1ee58f3d3690fc",
    "raw_snapshots/chembl/chembl37_es_activities.json": "7e57be7271ff1090f361c380865ecea60ecb7b7e3a7b0ffffe8880575d382970",
    "raw_snapshots/clinvar/SLC22A4_clinvar_summaries.json": "da8aea7dcba56b07a955f2fe7833bedecbf161bc996ae54b369c64837bf8cc2f",
    "data/track4_cohort.json": "15c2c0da0ab3501a2223831d342530e94703c24fde4e5f77aee5b8b4ee02bd28",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_snapshots(corrupt: bool) -> Tuple[List[str], Dict[str, str]]:
    errs: List[str] = []
    hashes: Dict[str, str] = {}
    for rel, expected in EXPECTED_SNAPSHOT_SHA256.items():
        p = BASE / rel
        if not p.exists() or p.stat().st_size == 0:
            errs.append(f"missing/empty snapshot: {rel}")
            continue
        actual = sha256_file(p)
        if corrupt and rel == "raw_snapshots/pdb/pdb_00009wtx.cif":
            # In-memory mutation simulating a tampered cryo-EM snapshot digest
            actual = ("0" if actual[0] != "0" else "f") + actual[1:]
        if actual != expected:
            errs.append(
                f"snapshot SHA-256 mismatch on {rel}: got {actual[:12]} expected {expected[:12]}"
            )
        hashes[p.name] = actual[:12]
    return errs, hashes


def verify_track1(corrupt: bool) -> List[str]:
    errs: List[str] = []
    t1_path = BASE / "data/track1_controls.json"
    if not t1_path.exists():
        return [f"missing {t1_path}"]
    d = json.loads(t1_path.read_text(encoding="utf-8"))
    by_id = {r["control_id"]: r for r in d.get("controls", [])}
    if corrupt and "ergothioneine_zwit_redock" in by_id:
        by_id["ergothioneine_zwit_redock"]["heavy_rmsd_A"] = (
            float(by_id["ergothioneine_zwit_redock"].get("heavy_rmsd_A", 0.0)) + 5.0
        )

    ergo = by_id.get("ergothioneine_zwit_redock", {})
    mbz = by_id.get("mebendazole_pos", {})
    offsite = by_id.get("ergo_zwit_offsite", {})
    cation = by_id.get("ergo_cation_plus1", {})
    peng = by_id.get("decoy_penicillin_G", {})
    dodecane = by_id.get("decoy_dodecane_chain", {})

    rmsd = float(ergo.get("heavy_rmsd_A", 99.0))
    if rmsd > 2.0:
        errs.append(f"Track1 redock RMSD {rmsd:.3f} > 2.0 A")
    if not ergo.get("posebusters_pb_valid", False):
        errs.append("Track1 PoseBusters redock PB-valid failed")
    if not (ergo.get("actual_net_charge") == 0 and cation.get("actual_net_charge") == 1):
        errs.append("Track1 zwitterion (+0) vs wrong-ionization (+1) control charges mismatch")

    pos_worst = max(float(ergo.get("total_score_kcal_mol", 0)), float(mbz.get("total_score_kcal_mol", 0)))
    neg_best = min(
        float(offsite.get("total_score_kcal_mol", -99)),
        float(cation.get("total_score_kcal_mol", -99)),
        float(peng.get("total_score_kcal_mol", -99)),
        float(dodecane.get("total_score_kcal_mol", -99)),
    )
    if pos_worst >= neg_best:
        errs.append(f"Track1 score separation failed: worst_pos={pos_worst:.3f} >= best_neg={neg_best:.3f}")
    return errs


def verify_track2(corrupt: bool) -> List[str]:
    errs: List[str] = []
    t2_path = BASE / "data/track2_calibration.json"
    if not t2_path.exists():
        return [f"missing {t2_path}"]
    d = json.loads(t2_path.read_text(encoding="utf-8"))
    if corrupt and "track2B_extended_with_human_snps_n26" in d:
        d["track2B_extended_with_human_snps_n26"]["auroc_calibrated_two_state"] = 0.45

    t2a = d.get("track2A_ncomm2026_et_n18", {})
    t2b = d.get("track2B_extended_with_human_snps_n26", {})
    auc_a = float(t2a.get("auroc_impaired_lt50_calibrated", 0.0))
    auc_b = float(t2b.get("auroc_calibrated_two_state", 0.0))
    if auc_a < 0.75 or auc_b < 0.75:
        errs.append(f"Track2 AUROC below 0.75 gate: 2A={auc_a:.3f}, 2B={auc_b:.3f}")
    if float(t2b.get("negative_control_perm_p_one_sided", 1.0)) >= 0.05:
        errs.append("Track2 permutation p >= 0.05")
    if float(t2b.get("note_L503F_impaired_score", 0.0)) <= float(t2b.get("note_I306T_preserved_score", 99.0)):
        errs.append("Track2 L503F must score higher impairment than neutral I306T")
    return errs


def verify_track3(corrupt: bool) -> List[str]:
    errs: List[str] = []
    t3_path = BASE / "data/track3_calibration.json"
    if not t3_path.exists():
        return [f"missing {t3_path}"]
    d = json.loads(t3_path.read_text(encoding="utf-8"))
    if corrupt and "metrics" in d and "all_cohorts" in d["metrics"]:
        d["metrics"]["all_cohorts"]["calibrated_roc_auc"] = 0.42

    m = d.get("metrics", {})
    all_c = m.get("all_cohorts", {})
    auc = float(all_c.get("calibrated_roc_auc", 0.0))
    if auc < 0.70:
        errs.append(f"Track3 ROC-AUC {auc:.3f} < 0.70")
    if float(all_c.get("perm_null_p_one_sided", 1.0)) >= 0.05:
        errs.append("Track3 permutation p >= 0.05")
    return errs


def verify_track4(corrupt: bool, allow_pending: bool = False) -> List[str]:
    errs: List[str] = []
    t4_path = BASE / "data/track4_calibration.json"
    if not t4_path.exists():
        if allow_pending and not corrupt:
            return []
        return [f"missing {t4_path} (AlphaGenome + GTEx Track 4 not yet calibrated)"]
    d = json.loads(t4_path.read_text(encoding="utf-8"))
    if corrupt:
        d.setdefault("track4B_canonical_splice_vs_deep_intronic_neg", {}).setdefault("avi_phred", {})["auroc"] = 0.41
        d.setdefault("track4_combined_functional_vs_deep_intronic_neg", {})["auroc"] = 0.41

    spl = d.get("track4B_canonical_splice_vs_deep_intronic_neg", {}).get("avi_phred", {})
    comb = d.get("track4_combined_functional_vs_deep_intronic_neg", {})
    spl_auc = float(spl.get("auroc", 0.0))
    comb_auc = float(comb.get("auroc", 0.0))
    spl_p = float(spl.get("perm_null_p_one_sided", 1.0))
    comb_p = float(comb.get("perm_null_p_one_sided", 1.0))
    if spl_auc < 0.90 or spl_p >= 0.01:
        errs.append(f"Track4B canonical splice AUROC={spl_auc:.3f} (p={spl_p:.4f}) failed >=0.90 gate")
    if comb_auc < 0.60 or comb_p >= 0.05:
        errs.append(f"Track4 combined functional AUROC={comb_auc:.3f} (p={comb_p:.4f}) failed >=0.60 gate")
    return errs


def verify_atlas_v1(corrupt: bool) -> List[str]:
    errs: List[str] = []
    atlas_dir = BASE / "atlas_v1"
    req_atlas = [
        atlas_dir / "pharmacogenetics_gnomad_clinvar.json",
        atlas_dir / "regulatory_alphagenome_atlas.json",
        atlas_dir / "drug_competition_screen.json",
        atlas_dir / "atlas_v1_summary.json",
    ]
    for p in req_atlas:
        if not p.exists() or p.stat().st_size == 0:
            errs.append(f"missing/empty atlas_v1 file: {p.name}")
    if errs:
        return errs

    mod_a = json.loads((atlas_dir / "pharmacogenetics_gnomad_clinvar.json").read_text(encoding="utf-8"))
    mod_b = json.loads((atlas_dir / "regulatory_alphagenome_atlas.json").read_text(encoding="utf-8"))
    mod_c = json.loads((atlas_dir / "drug_competition_screen.json").read_text(encoding="utf-8"))
    if corrupt:
        mod_c["summary"]["counts"]["pb_valid_candidates_le_neg7_5"] = 0

    ac = mod_a["summary"]["counts"]
    bc = mod_b["summary"]["counts"]
    cc = mod_c["summary"]["counts"]

    n_mod_a_hi = int(ac.get("uncharacterized_high_impact_core_excl_ctail_fringe", 0))
    n_mod_b_hi = int(bc.get("prioritized_above_neg_ceiling_strictly_novel", 0))
    n_mod_c_pb = int(cc.get("pb_valid_candidates_le_neg7_5", 0))

    if int(ac.get("gnomad_missense_parsed", 0)) < 727:
        errs.append(f"AtlasV1 ModA parsed {ac.get('gnomad_missense_parsed')} < 727 gnomAD missense")
    if n_mod_a_hi < 10:
        errs.append(f"AtlasV1 ModA core unchar high-impact {n_mod_a_hi} < 10")
    if int(bc.get("gnomad_heldout_rare_noncoding_input", 0)) < 34:
        errs.append("AtlasV1 ModB held-out rare non-coding < 34")
    if n_mod_b_hi < 5:
        errs.append(f"AtlasV1 ModB prioritized novel non-coding hits {n_mod_b_hi} < 5")
    for r in mod_b["summary"].get("top_prioritized_prospective_hits", [])[:5]:
        if not str(r.get("atlas_url", "")).startswith("https://deepmind.google.com/science/alphagenome/atlas"):
            errs.append(f"AtlasV1 ModB missing Atlas URL on {r.get('variant')}")
    if int(cc.get("successfully_docked_rescored", 0)) < 60:
        errs.append(f"AtlasV1 ModC docked count {cc.get('successfully_docked_rescored')} < 60")
    if int(cc.get("overlap_with_track3_calibration", 99)) != 0:
        errs.append("AtlasV1 ModC nonzero overlap with Track 3 calibration set")
    if n_mod_c_pb < 10:
        errs.append(f"AtlasV1 ModC PB-valid hits <= -7.5 kcal/mol {n_mod_c_pb} < 10")
    return errs


def verify_bet2_dynamics(corrupt: bool) -> List[str]:
    errs: List[str] = []
    b2_dir = BASE / "bet2_dynamics"
    req_b2 = [
        b2_dir / "dual_state_9wty_vs_9wtx.json",
        b2_dir / "openmm_md_all16.json",
        b2_dir / "bet2_dynamics_summary.json",
    ]
    for p in req_b2:
        if not p.exists() or p.stat().st_size == 0:
            errs.append(f"missing/empty bet2_dynamics file: {p.name}")
    if errs:
        return errs

    dual = json.loads((b2_dir / "dual_state_9wty_vs_9wtx.json").read_text(encoding="utf-8"))
    md = json.loads((b2_dir / "openmm_md_all16.json").read_text(encoding="utf-8"))
    summ = json.loads((b2_dir / "bet2_dynamics_summary.json").read_text(encoding="utf-8"))

    ds = dual["summary"]
    n_panel = int(ds.get("panel_count", 0))
    n_compounds = len(dual.get("compounds", []))
    n_anions_rej = int(ds.get("anions_rejected_gt_neg4_5_on_9wty", 0))
    rho = float(ds.get("spearman_9wtx_vs_9wty_all", 0.0))
    if n_panel < 22 or n_compounds != n_panel:
        errs.append(f"Phase2 Part1 panel_count mismatch/short: summary={n_panel}, raw={n_compounds}")
    if n_anions_rej < 4:
        errs.append(f"Phase2 Part1 anions_rejected_on_9wty {n_anions_rej} < 4")
    if rho < 0.80:
        errs.append(f"Phase2 Part1 cross-state Spearman rho {rho:.3f} < 0.80")

    jobs = md.get("jobs", [])
    by_id = {j["job_id"]: j for j in jobs}
    if corrupt and "WT_9WTY__APO_LATCH" in by_id:
        # Corrupt loaded raw MD record in-memory so both raw-vs-summary & latch invariant catch it
        by_id["WT_9WTY__APO_LATCH"]["latch_D165_R457_le35A_pct"] = 0.0

    n_jobs = len(jobs)
    tot_ns = sum(float(j.get("prod_ns", 0.0)) for j in jobs)
    if n_jobs < 16 or tot_ns < 160.0:
        errs.append(f"Phase2 Part2 MD incomplete: jobs={n_jobs}/16, ns={tot_ns:.1f}/160.0")
    for j in jobs:
        if j.get("platform") != "CUDA":
            errs.append(f"Phase2 MD {j['job_id']} platform={j.get('platform')} != CUDA")
        if j.get("ligand_id") and j.get("charge_model") != "am1bcc_ambertools":
            errs.append(f"Phase2 MD {j['job_id']} charge_model={j.get('charge_model')} != am1bcc_ambertools")
        fpdb = b2_dir / str(j.get("final_pdb", ""))
        if not fpdb.exists() or fpdb.stat().st_size == 0:
            errs.append(f"Phase2 MD missing final PDB: {fpdb.name}")

    # Cross-check Phase 2 outward 9WTY latch summary directly against raw openmm_md_all16.json records
    latch = summ.get("part2_openmm_md", {}).get("outward_9wty_latch_WT_vs_R457S", {})
    wt_9wty = by_id.get("WT_9WTY__APO_LATCH")
    r457s_9wty = by_id.get("R457S_9WTY__APO_LATCH")
    if wt_9wty is None or r457s_9wty is None:
        errs.append("Phase2 MD missing raw WT_9WTY__APO_LATCH or R457S_9WTY__APO_LATCH records")
    else:
        raw_wt_pct = float(wt_9wty["latch_D165_R457_le35A_pct"])
        raw_wt_min = float(wt_9wty["latch_D165_R457_min_A"]["mean_last50pct"])
        raw_wt_ca = float(wt_9wty["latch_R169_R457_CA_A"]["mean_last50pct"])
        raw_mut_pct = float(r457s_9wty["latch_D165_R457_le35A_pct"])
        raw_mut_min = float(r457s_9wty["latch_D165_R457_min_A"]["mean_last50pct"])
        raw_mut_ca = float(r457s_9wty["latch_R169_R457_CA_A"]["mean_last50pct"])
        pairs = [
            ("wt_D165_R457_pct", raw_wt_pct),
            ("wt_D165_R457_min_A", raw_wt_min),
            ("wt_CA_169_457_A", raw_wt_ca),
            ("r457s_D165_S457_pct", raw_mut_pct),
            ("r457s_D165_S457_min_A", raw_mut_min),
            ("r457s_CA_169_457_A", raw_mut_ca),
        ]
        for k, raw_val in pairs:
            if abs(float(latch.get(k, -999.0)) - raw_val) > 0.01:
                errs.append(f"Phase2 latch summary mismatch on {k}: summary={latch.get(k)} vs raw={raw_val}")
        if not (raw_wt_pct >= 90.0 and raw_mut_pct <= 10.0):
            errs.append(f"Phase2 R457S outward latch rupture invariant failed: wt={raw_wt_pct}%, r457s={raw_mut_pct}%")

    if "WT__METFORMIN" in by_id and float(by_id["WT__METFORMIN"]["lig_com_drift_A"]["mean_last50pct"]) < 5.0:
        errs.append("Phase2 Metformin explicit-water ejection invariant failed")
    if "WT__FEXOFENADINE" in by_id and float(by_id["WT__FEXOFENADINE"]["r469_saltbridge_le35A_pct"]) < 90.0:
        errs.append("Phase2 Fexofenadine R469 retention invariant failed")
    if "WT__TRIGONELLINE" in by_id and float(by_id["WT__TRIGONELLINE"]["r469_saltbridge_le35A_pct"]) < 90.0:
        errs.append("Phase2 Trigonelline R469 retention invariant failed")
    if "Q207R__ERGOTHIONEINE_CRYO" in by_id and float(by_id["Q207R__ERGOTHIONEINE_CRYO"]["r469_saltbridge_le35A_pct"]) > 15.0:
        errs.append("Phase2 Q207R R469 collapse invariant failed")
    return errs


def verify_bet3_replicates(corrupt: bool) -> List[str]:
    errs: List[str] = []
    b3_dir = BASE / "bet3_replicates"
    req_b3 = [
        b3_dir / "bet3_replicates_n3.json",
        b3_dir / "bet3_replicates_n3.csv",
        b3_dir / "bet3_replicates_summary.json",
    ]
    for p in req_b3:
        if not p.exists() or p.stat().st_size == 0:
            errs.append(f"missing/empty bet3_replicates file: {p.name}")
    if errs:
        return errs

    n3_data = json.loads((b3_dir / "bet3_replicates_n3.json").read_text(encoding="utf-8"))
    summ = json.loads((b3_dir / "bet3_replicates_summary.json").read_text(encoding="utf-8"))
    reps = n3_data.get("replicates", [])

    expected_sys = [
        "WT__ERGOTHIONEINE_CRYO",
        "R457S_9WTY__APO_LATCH",
        "Q207R__ERGOTHIONEINE_CRYO",
        "M344K__ERGOTHIONEINE_CRYO",
    ]
    by_sys: Dict[str, List[Dict[str, Any]]] = {s: [] for s in expected_sys}
    new_bet3_count = 0
    new_bet3_ns = 0.0
    for r in reps:
        bs = r.get("base_job_id")
        if bs in by_sys:
            by_sys[bs].append(r)
        if r.get("source_bet") == "L-HE-003":
            new_bet3_count += 1
            new_bet3_ns += float(r.get("prod_ns", 0.0))
            if r.get("platform") != "CUDA":
                errs.append(f"Phase3 {r.get('job_id')} platform={r.get('platform')} != CUDA")
            if r.get("ligand_id") and r.get("charge_model") != "am1bcc_ambertools":
                errs.append(f"Phase3 {r.get('job_id')} charge_model={r.get('charge_model')} != am1bcc_ambertools")
            fpdb = b3_dir / str(r.get("final_pdb", ""))
            if not fpdb.exists() or fpdb.stat().st_size == 0:
                errs.append(f"Phase3 missing final PDB: {fpdb.name}")

    if new_bet3_count != 8 or new_bet3_ns < 80.0:
        errs.append(f"Phase3 incomplete new trajectories: {new_bet3_count}/8 ({new_bet3_ns:.1f}/80.0 ns)")

    for s in expected_sys:
        s_reps = by_sys[s]
        seeds = sorted(int(r.get("seed", -1)) for r in s_reps)
        if len(s_reps) != 3 or seeds != [42, 102, 103]:
            errs.append(f"Phase3 {s} replicate seeds invalid: n={len(s_reps)}, seeds={seeds}")

    if errs:
        return errs

    if corrupt:
        # Mutate raw replicate records AFTER structural count/seed gates so the full n=3
        # mean & ddof=1 SD recomputation block actually executes and catches the tampering
        by_sys["R457S_9WTY__APO_LATCH"][0]["latch_R169_R457_CA_A"]["mean_last50pct"] = 9.500
        by_sys["M344K__ERGOTHIONEINE_CRYO"][0]["tracked_site_waters_le5A"]["R344"]["mean_last50pct"] = 3.000

    def mean_sd(vals: List[float]) -> Tuple[float, float]:
        m = sum(vals) / len(vals)
        var = sum((x - m) ** 2 for x in vals) / (len(vals) - 1)
        return m, math.sqrt(var)

    chk = summ.get("mechanistic_reproducibility_checks", {})
    sys_s = summ.get("systems_n3", {})

    def assert_pair(label: str, raw_vals: List[float], chk_key: str | None, sys_id: str, sys_metric: str) -> Tuple[float, float]:
        m, sd = mean_sd(raw_vals)
        if chk_key is not None:
            pair = chk.get(chk_key, [None, None])
            if len(pair) != 2 or pair[0] is None or pair[1] is None:
                errs.append(f"Phase3 summary missing mechanistic check pair {chk_key}")
            else:
                if abs(float(pair[0]) - m) > 0.01 or abs(float(pair[1]) - sd) > 0.01:
                    errs.append(
                        f"Phase3 summary {label} ({chk_key}) mismatch: summary={pair} vs raw=({m:.3f}, {sd:.3f})"
                    )
        blk = sys_s.get(sys_id, {}).get(sys_metric, {})
        if "mean" not in blk or "sd" not in blk:
            errs.append(f"Phase3 systems_n3 missing {sys_id}.{sys_metric}")
        else:
            if abs(float(blk["mean"]) - m) > 0.01 or abs(float(blk["sd"]) - sd) > 0.01:
                errs.append(
                    f"Phase3 systems_n3 {sys_id}.{sys_metric} mismatch: summary=({blk['mean']}, {blk['sd']}) vs raw=({m:.3f}, {sd:.3f})"
                )
        return m, sd

    # Independent recomputation of ALL n=3 means AND ddof=1 SDs for all 4 systems
    assert_pair(
        "WT+ET RMSD_start",
        [float(r["lig_rmsd_vs_start_A"]["mean_last50pct"]) for r in by_sys["WT__ERGOTHIONEINE_CRYO"]],
        "wt_et_n3_rmsd_start_mean_sd",
        "WT__ERGOTHIONEINE_CRYO",
        "lig_rmsd_start_last50_A",
    )
    assert_pair(
        "WT+ET COM drift",
        [float(r["lig_com_drift_A"]["mean_last50pct"]) for r in by_sys["WT__ERGOTHIONEINE_CRYO"]],
        "wt_et_n3_com_drift_mean_sd",
        "WT__ERGOTHIONEINE_CRYO",
        "lig_com_drift_last50_A",
    )
    assert_pair(
        "WT+ET R469 SB%",
        [float(r["r469_saltbridge_le35A_pct"]) for r in by_sys["WT__ERGOTHIONEINE_CRYO"]],
        "wt_et_n3_r469_sb_pct_mean_sd",
        "WT__ERGOTHIONEINE_CRYO",
        "r469_sb_le35A_pct",
    )
    wt_h2o_m, _ = assert_pair(
        "WT+ET TM7 R344 waters",
        [float(r["tracked_site_waters_le5A"]["R344"]["mean_last50pct"]) for r in by_sys["WT__ERGOTHIONEINE_CRYO"]],
        "wt_et_n3_R344_waters_mean_sd",
        "WT__ERGOTHIONEINE_CRYO",
        "site_R344_waters_le5A",
    )

    r457s_latch_pct_m, _ = assert_pair(
        "R457S D165-457 <=3.5A%",
        [float(r["latch_D165_R457_le35A_pct"]) for r in by_sys["R457S_9WTY__APO_LATCH"]],
        "r457s_9wty_n3_D165_457_pct_mean_sd",
        "R457S_9WTY__APO_LATCH",
        "latch_D165_457_le35A_pct",
    )
    assert_pair(
        "R457S D165-457 min dist",
        [float(r["latch_D165_R457_min_A"]["mean_last50pct"]) for r in by_sys["R457S_9WTY__APO_LATCH"]],
        "r457s_9wty_n3_D165_457_dist_mean_sd",
        "R457S_9WTY__APO_LATCH",
        "latch_D165_457_min_A",
    )
    r457s_gate_m, _ = assert_pair(
        "R457S CA(169-457) gate",
        [float(r["latch_R169_R457_CA_A"]["mean_last50pct"]) for r in by_sys["R457S_9WTY__APO_LATCH"]],
        "r457s_9wty_n3_CA_169_457_mean_sd",
        "R457S_9WTY__APO_LATCH",
        "latch_CA_169_457_A",
    )

    q207r_r469_m, _ = assert_pair(
        "Q207R R469 SB%",
        [float(r["r469_saltbridge_le35A_pct"]) for r in by_sys["Q207R__ERGOTHIONEINE_CRYO"]],
        "q207r_n3_r469_sb_pct_mean_sd",
        "Q207R__ERGOTHIONEINE_CRYO",
        "r469_sb_le35A_pct",
    )
    q207r_rmsd_m, _ = assert_pair(
        "Q207R RMSD_start",
        [float(r["lig_rmsd_vs_start_A"]["mean_last50pct"]) for r in by_sys["Q207R__ERGOTHIONEINE_CRYO"]],
        "q207r_n3_rmsd_start_mean_sd",
        "Q207R__ERGOTHIONEINE_CRYO",
        "lig_rmsd_start_last50_A",
    )

    m344k_h2o_m, _ = assert_pair(
        "M344K TM7 R344 waters",
        [float(r["tracked_site_waters_le5A"]["R344"]["mean_last50pct"]) for r in by_sys["M344K__ERGOTHIONEINE_CRYO"]],
        "m344k_n3_R344_waters_mean_sd",
        "M344K__ERGOTHIONEINE_CRYO",
        "site_R344_waters_le5A",
    )
    assert_pair(
        "M344K R469 SB%",
        [float(r["r469_saltbridge_le35A_pct"]) for r in by_sys["M344K__ERGOTHIONEINE_CRYO"]],
        None,
        "M344K__ERGOTHIONEINE_CRYO",
        "r469_sb_le35A_pct",
    )
    assert_pair(
        "M344K RMSD_start",
        [float(r["lig_rmsd_vs_start_A"]["mean_last50pct"]) for r in by_sys["M344K__ERGOTHIONEINE_CRYO"]],
        None,
        "M344K__ERGOTHIONEINE_CRYO",
        "lig_rmsd_start_last50_A",
    )

    fold_raw = m344k_h2o_m / wt_h2o_m if wt_h2o_m > 0 else 0.0
    if abs(float(chk.get("m344k_over_wt_R344_water_fold", 0.0)) - fold_raw) > 0.02:
        errs.append(f"Phase3 summary M344K/WT water fold mismatch: summary={chk.get('m344k_over_wt_R344_water_fold')} vs raw={fold_raw:.3f}")

    if r457s_latch_pct_m > 10.0:
        errs.append(f"Phase3 R457S n=3 latch rupture failed: {r457s_latch_pct_m:.2f}% > 10%")
    if r457s_gate_m < 11.2:
        errs.append(f"Phase3 R457S n=3 gate expansion failed: {r457s_gate_m:.3f} A < 11.2 A")
    if q207r_r469_m > 25.0 or q207r_rmsd_m < 3.8:
        errs.append(f"Phase3 Q207R n=3 disruption failed: R469={q207r_r469_m:.1f}%, RMSD={q207r_rmsd_m:.2f} A")
    if m344k_h2o_m < 8.5 or m344k_h2o_m <= wt_h2o_m + 3.0:
        errs.append(f"Phase3 M344K n=3 TM7 hydration failed: M344K={m344k_h2o_m:.2f} vs WT={wt_h2o_m:.2f}")
    return errs


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify hOCTN1 Stage 0 / Atlas / MD calibration invariants.")
    ap.add_argument("--corrupt", action="store_true", help="Inject synthetic raw-record violation (must exit 1).")
    ap.add_argument("--allow-pending-track4", action="store_true", help="Verify Tracks 1-3 prior to Track 4 API run.")
    ap.add_argument("--atlas-v1", action="store_true", help="Also verify Phase 1 prospective Atlas v1 outputs.")
    ap.add_argument("--bet2-dynamics", action="store_true", help="Also verify Phase 2 dual-state 9WTY docking + 16x10ns OpenMM MD outputs.")
    ap.add_argument("--bet3-replicates", action="store_true", help="Also verify Phase 3 n=3x10ns independent OpenMM MD replicates.")
    args = ap.parse_args()

    errors, hashes = verify_snapshots(args.corrupt)
    errors.extend(verify_track1(args.corrupt))
    errors.extend(verify_track2(args.corrupt))
    errors.extend(verify_track3(args.corrupt))
    errors.extend(verify_track4(args.corrupt, allow_pending=args.allow_pending_track4))
    if args.atlas_v1:
        errors.extend(verify_atlas_v1(args.corrupt))
    if args.bet2_dynamics:
        errors.extend(verify_bet2_dynamics(args.corrupt))
    if args.bet3_replicates:
        errors.extend(verify_bet3_replicates(args.corrupt))

    if errors:
        print("VERIFY FAIL:", "; ".join(errors))
        return 1
    print("VERIFY PASS:", json.dumps({"snapshots": hashes, "track4_pending_allowed": args.allow_pending_track4}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
