#!/usr/bin/env python3
"""Publication-Grade Monochrome Dual-Theme Figure Generator for the hOCTN1 (SLC22A4) Atlas.

Generates crisp, anti-baroque, pure-monochrome Light (#ffffff) and Dark (#0d1117) SVG + 2400px PNG
figures directly from offline verified JSON/PDB snapshots (zero em-dashes, zero internal codes):
  - Fig 1: Stage-0 4-Track Positive-vs-Negative Calibration & Evaluator-Cliff Rescue
  - Fig 2: Two-State Structural Pharmacogenetics & n=3x10ns Mutant OpenMM MD Mechanics
  - Fig 3: 5q31 AlphaGenome + GTEx Cis-Regulatory Fine-Mapping & Non-Coding Splicing Atlas
  - Fig 4: Dual-State 9WTY/9WTX Drug-Competition Screen & 160ns Explicit-Solvent MD Validation
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
from sklearn.metrics import roc_curve, auc

BASE = Path(__file__).resolve().parent.parent
FIG_DIR = BASE / "figures"
DOSSIER_ASSET_DIR = BASE / "figures"

THEMES = {
    "light": {
        "bg": "#ffffff",
        "panel_bg": "#ffffff",
        "ink": "#18181b",
        "mid": "#52525b",
        "muted": "#71717a",
        "grid": "#e4e4e7",
        "fill_hi": "#18181b",
        "fill_mid": "#71717a",
        "fill_lo": "#d4d4d8",
        "fill_vlo": "#f4f4f5",
        "inv_ink": "#ffffff",
        "shade": "#f4f4f5",
    },
    "dark": {
        "bg": "#0d1117",
        "panel_bg": "#0d1117",
        "ink": "#f4f4f5",
        "mid": "#cbd5e1",
        "muted": "#8b949e",
        "grid": "#262c36",
        "fill_hi": "#f4f4f5",
        "fill_mid": "#9ca3af",
        "fill_lo": "#484f58",
        "fill_vlo": "#161b22",
        "inv_ink": "#0d1117",
        "shade": "#161b22",
    },
}


def apply_theme(theme_name: str) -> Dict[str, str]:
    t = THEMES[theme_name]
    plt.rcParams.update({
        "figure.facecolor": t["bg"],
        "axes.facecolor": t["panel_bg"],
        "axes.edgecolor": t["mid"],
        "axes.linewidth": 0.75,
        "axes.labelcolor": t["ink"],
        "axes.titlecolor": t["ink"],
        "xtick.color": t["mid"],
        "ytick.color": t["mid"],
        "text.color": t["ink"],
        "font.family": "DejaVu Sans",
        "font.size": 8.0,
        "axes.titlesize": 9.2,
        "axes.labelsize": 8.0,
        "xtick.labelsize": 7.2,
        "ytick.labelsize": 7.2,
        "legend.fontsize": 7.0,
        "legend.frameon": False,
        "savefig.facecolor": t["bg"],
        "savefig.edgecolor": t["bg"],
        "svg.fonttype": "path",
    })
    return t


def style_axes(ax: plt.Axes, t: Dict[str, str], grid_axis: str = "y") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(t["mid"])
    ax.spines["bottom"].set_color(t["mid"])
    ax.tick_params(length=3.0, width=0.65, colors=t["mid"])
    if grid_axis in ("x", "y", "both"):
        ax.grid(axis=grid_axis, color=t["grid"], linewidth=0.5, linestyle="-", zorder=0)
        ax.set_axisbelow(True)


def save_dual(fig: plt.Figure, stem: str, theme_name: str, sync_dossier: bool = True) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    svg_p = FIG_DIR / f"{stem}_{theme_name}.svg"
    png_p = FIG_DIR / f"{stem}_{theme_name}.png"
    fig.savefig(svg_p, format="svg", bbox_inches="tight", pad_inches=0.14)
    fig.savefig(png_p, format="png", dpi=300, bbox_inches="tight", pad_inches=0.14)
    # Also verify 0 em-dashes in SVG
    svg_txt = svg_p.read_text(encoding="utf-8")
    assert "\u2014" not in svg_txt, f"Em-dash leaked in {svg_p}!"
    if sync_dossier:
        DOSSIER_ASSET_DIR.mkdir(parents=True, exist_ok=True)
        shutil.copy2(svg_p, DOSSIER_ASSET_DIR / svg_p.name)
        shutil.copy2(png_p, DOSSIER_ASSET_DIR / png_p.name)
    plt.close(fig)


def parse_pdb_ca_and_lig(pdb_path: Path) -> Tuple[Dict[int, np.ndarray], np.ndarray]:
    ca: Dict[int, np.ndarray] = {}
    lig: List[List[float]] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        rec = line[:6].strip()
        if rec == "ATOM" and line[12:16].strip() == "CA":
            try:
                rn = int(line[22:26].strip())
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                ca[rn] = np.array([x, y, z], dtype=float)
            except Exception:
                pass
        elif rec in ("HETATM", "ATOM") and line[17:20].strip() in ("LW8", "LIG"):
            elem = line[76:78].strip() if len(line) >= 78 else ""
            if elem != "H" and not line[12:16].strip().startswith("H"):
                try:
                    lig.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                except Exception:
                    pass
    return ca, np.array(lig, dtype=float) if lig else np.zeros((0, 3))


# =============================================================================
# FIGURE 1: Stage-0 4-Track Calibration & Evaluator-Cliff Rescue
# =============================================================================
def build_fig1(theme_name: str, sync_dossier: bool = True) -> None:
    t = apply_theme(theme_name)
    t1 = json.loads((BASE / "data/track1_controls.json").read_text(encoding="utf-8"))
    t2 = json.loads((BASE / "data/track2_calibration.json").read_text(encoding="utf-8"))
    t3 = json.loads((BASE / "data/track3_calibration.json").read_text(encoding="utf-8"))
    t4 = json.loads((BASE / "data/track4_calibration.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(8.2, 6.4))
    fig.subplots_adjust(wspace=0.30, hspace=0.38, top=0.90, bottom=0.09, left=0.10, right=0.97)
    fig.suptitle(
        "Stage 0 Four-Track Positive-vs-Negative Calibration Controls",
        fontsize=11.0, fontweight="bold", fontfamily="DejaVu Serif", y=0.965, color=t["ink"],
    )

    # --- Panel A: Track 1 Redocking & Negative Controls ---
    ax = axes[0, 0]
    style_axes(ax, t, grid_axis="x")
    ctrls = t1["controls"]
    order_ids = [
        ("mebendazole_pos", "Mebendazole (Pos, 2.5 nM)", True),
        ("ergothioneine_zwit_redock", "Ergothioneine (Pos, 0.53 A)", True),
        ("decoy_dodecane_chain", "Dodecane (Neg decoy)", False),
        ("decoy_penicillin_G", "Penicillin G (Neg anion)", False),
        ("ergo_cation_plus1", "ET +1 cation (Neg ioniz.)", False),
        ("ergo_zwit_offsite", "ET +25 A off-site (Neg)", False),
    ]
    by_id = {c["control_id"]: c for c in ctrls}
    y_pos = np.arange(len(order_ids))
    scores = [by_id[cid]["total_score_kcal_mol"] for cid, _, _ in order_ids]
    labels = [lbl for _, lbl, _ in order_ids]
    is_pos = [p for _, _, p in order_ids]

    for yi, sc, pos in zip(y_pos, scores, is_pos):
        ax.barh(
            yi, sc, height=0.58,
            color=t["fill_hi"] if pos else t["fill_vlo"],
            edgecolor=t["ink"] if pos else t["mid"],
            linewidth=0.9 if pos else 0.75,
            hatch="" if pos else "///",
            zorder=3,
        )
        ax.text(sc - 0.14, yi, f"{sc:.2f}", va="center", ha="right", fontsize=7.0,
                fontfamily="DejaVu Sans Mono", color=t["ink"], fontweight="bold" if pos else "normal")

    ax.axvline(-4.78, color=t["muted"], linestyle=":", linewidth=0.9, zorder=2)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=7.0)
    ax.set_ylim(6.05, -0.65)
    ax.set_xlim(-8.3, 0.0)
    ax.set_xlabel("Calibrated score on PDB 9WTX (kcal/mol)")
    ax.set_title("A. Track 1: Cryo-EM Redock & Controls", loc="left", fontweight="bold")
    ax.text(
        -4.15, 5.76, "Redock RMSD = 0.532 A | PB-valid 28/28 | d(R469) = 2.70 A",
        ha="center", va="center", fontsize=6.4, fontfamily="DejaVu Sans Mono", color=t["mid"],
    )

    # --- Panel B: Track 2 Mutagenesis ROC (n=26) ---
    ax = axes[0, 1]
    style_axes(ax, t, grid_axis="both")
    v_ext = t2["variants_extended"]
    y_true = [v["label_impaired"] for v in v_ext]
    s_naive = [v["naive_pocket_only"] for v in v_ext]
    s_cal = [v["calibrated_two_state"] for v in v_ext]
    fpr_n, tpr_n, _ = roc_curve(y_true, s_naive)
    fpr_c, tpr_c, _ = roc_curve(y_true, s_cal)
    ax.plot([0, 1], [0, 1], color=t["grid"], linestyle=":", linewidth=0.9, zorder=1)
    ax.plot(fpr_n, tpr_n, color=t["muted"], linestyle="--", linewidth=1.25,
            label=f"1D holo pocket dist (AUC = {auc(fpr_n, tpr_n):.3f})", zorder=2)
    ax.plot(fpr_c, tpr_c, color=t["ink"], linestyle="-", linewidth=1.8,
            label=f"Two-state 9WTX+9WTY (AUC = {auc(fpr_c, tpr_c):.4f})", zorder=3)
    ax.fill_between(fpr_c, tpr_c, fpr_c, color=t["fill_lo"], alpha=0.22, zorder=1)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.04)
    ax.set_xlabel("False positive rate")
    ax.set_ylabel("True positive rate")
    ax.set_title("B. Track 2: Mutagenesis Calibration (n = 26)", loc="left", fontweight="bold")
    ax.legend(loc="lower right", frameon=True, facecolor=t["bg"], edgecolor="none", framealpha=0.92)
    ax.text(
        0.34, 0.25, "p_perm < 0.0001\nL503F = 1.48 vs I306T = 0.87\nD165G latch = 5.95",
        fontsize=6.4, fontfamily="DejaVu Sans Mono", color=t["mid"], zorder=5,
        bbox=dict(facecolor=t["bg"], edgecolor="none", alpha=0.88, pad=2.0),
    )

    # --- Panel C: Track 3 ChEMBL Ligand vs Decoy ROC (n=41) ---
    ax = axes[1, 0]
    style_axes(ax, t, grid_axis="both")
    cmps = t3["compounds"]
    y3 = [c["label"] for c in cmps]
    s3_raw = [-c["vinardo_raw_kcal_mol"] for c in cmps]
    s3_cal = [-c["calibrated_score_kcal_mol"] for c in cmps]
    fpr3_r, tpr3_r, _ = roc_curve(y3, s3_raw)
    fpr3_c, tpr3_c, _ = roc_curve(y3, s3_cal)
    ax.plot([0, 1], [0, 1], color=t["grid"], linestyle=":", linewidth=0.9, zorder=1)
    ax.plot(fpr3_r, tpr3_r, color=t["muted"], linestyle="--", linewidth=1.25,
            label=f"Raw Vinardo (AUC = {auc(fpr3_r, tpr3_r):.3f})", zorder=2)
    ax.plot(fpr3_c, tpr3_c, color=t["ink"], linestyle="-", linewidth=1.8,
            label=f"Cat-pi+Coulomb+Born (AUC = {auc(fpr3_c, tpr3_c):.4f})", zorder=3)
    ax.fill_between(fpr3_c, tpr3_c, fpr3_c, color=t["fill_lo"], alpha=0.22, zorder=1)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.04)
    ax.set_xlabel("False positive rate")
    ax.set_ylabel("True positive rate")
    ax.set_title("C. Track 3: ChEMBL Actives vs Decoys (n = 41)", loc="left", fontweight="bold")
    ax.legend(loc="lower right", frameon=True, facecolor=t["bg"], edgecolor="none", framealpha=0.92)
    ax.text(
        0.34, 0.26, "EF10% = 3.42 | PR-AUC = 0.841\nExp-only (n=22): AUC = 0.908\np_perm < 0.0001",
        fontsize=6.4, fontfamily="DejaVu Sans Mono", color=t["mid"], zorder=5,
        bbox=dict(facecolor=t["bg"], edgecolor="none", alpha=0.88, pad=2.0),
    )

    # --- Panel D: Track 4 AlphaGenome AVI Phred Distributions ---
    ax = axes[1, 1]
    style_axes(ax, t, grid_axis="y")
    spl_v = [v["avi_phred"] for v in t4["canonical_splice_variants"]]
    eq_v = [v["avi_phred"] for v in t4["gtex_eqtl_variants"]]
    neg_v = [v["avi_phred"] for v in t4["deep_intronic_neg_variants"]]
    groups = [
        ("Canonical\nSplice\n(n=10)", spl_v, True),
        ("GTEx 5q31\nAll eQTLs\n(n=20)", eq_v, False),
        ("Deep-Intronic\nMAF>=1% Neg\n(n=25)", neg_v, False),
    ]
    rng = np.random.default_rng(7)
    for gi, (lbl, vals, is_hi) in enumerate(groups):
        arr = np.array(vals, dtype=float)
        jit = rng.uniform(-0.15, 0.15, size=len(arr))
        ax.scatter(
            gi + jit, arr, s=22,
            facecolor=t["ink"] if is_hi else (t["fill_lo"] if gi == 1 else t["bg"]),
            edgecolor=t["ink"], linewidth=0.75, zorder=3,
        )
        med = float(np.median(arr))
        ax.plot([gi - 0.24, gi + 0.24], [med, med], color=t["ink"], linewidth=1.8, zorder=4)

    neg_ceil = max(neg_v)
    ax.axhline(neg_ceil, color=t["mid"], linestyle="--", linewidth=0.95, zorder=2)
    ax.text(2.48, neg_ceil + 1.15, f"Neg ceiling = {neg_ceil:.2f}", ha="right", va="bottom", fontsize=6.5,
            fontfamily="DejaVu Sans Mono", color=t["mid"])
    ax.annotate("rs162887 (13.5)", xy=(1.0, 13.50), xytext=(1.22, 18.8),
                fontsize=6.4, fontfamily="DejaVu Sans Mono", color=t["ink"],
                arrowprops=dict(arrowstyle="-", color=t["mid"], lw=0.6))
    ax.annotate("Splice AUC = 1.000\n(p < 0.0001)", xy=(0.0, 29.0), xytext=(0.45, 29.5),
                fontsize=6.5, fontfamily="DejaVu Sans Mono", color=t["ink"])
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels([g[0] for g in groups], fontsize=7.0)
    ax.set_ylabel("AlphaGenome AVI Phred")
    ax.set_ylim(-1.0, 37.0)
    ax.set_xlim(-0.5, 2.55)
    ax.set_title("D. Track 4: AlphaGenome + GTEx Calibration", loc="left", fontweight="bold")

    save_dual(fig, "fig1_stage0_calibration", theme_name, sync_dossier=sync_dossier)


# =============================================================================
# FIGURE 2: Two-State Structural Pharmacogenetics & n=3x10ns Mutant MD
# =============================================================================
def build_fig2(theme_name: str, sync_dossier: bool = True) -> None:
    t = apply_theme(theme_name)
    b3_path = BASE / "bet3_replicates/bet3_replicates_n3.json"
    if not b3_path.exists():
        print("[fig2] Skipping Fig 2: bet3_replicates_n3.json not yet generated.")
        return

    b3 = json.loads(b3_path.read_text(encoding="utf-8"))
    b2 = json.loads((BASE / "bet2_dynamics/openmm_md_all16.json").read_text(encoding="utf-8"))
    b2_by_id = {j["job_id"]: j for j in b2["jobs"]}
    b3_sum = b3["summary"]
    reps_by_sys: Dict[str, List[Dict[str, Any]]] = {}
    for r in b3["replicates"]:
        reps_by_sys.setdefault(r["base_job_id"], []).append(r)
    for k in reps_by_sys:
        reps_by_sys[k].sort(key=lambda x: int(x["replicate"]))

    # Load exact cryo-EM CA coordinates (9WTX inward-open + cryo ET)
    ca_9wtx, _ = parse_pdb_ca_and_lig(BASE / "bet2_dynamics/openmm_bundle/receptors/WT_9wtx_split.pdb")
    ca_9wty, _ = parse_pdb_ca_and_lig(BASE / "bet2_dynamics/openmm_bundle/receptors/WT_9WTY_9wtx_split.pdb")
    # Load cryo ET centroid from manifest
    man = json.loads((BASE / "bet2_dynamics/openmm_bundle/manifest.json").read_text(encoding="utf-8"))
    et_ctr = np.array(man["cryo_anchor_centroid_A"], dtype=float)

    fig, axes = plt.subplots(2, 2, figsize=(8.4, 6.7))
    fig.subplots_adjust(wspace=0.32, hspace=0.40, top=0.90, bottom=0.09, left=0.09, right=0.97)
    fig.suptitle(
        "Structural Pharmacogenetics, Ancestry Burden & n = 3 Explicit-Solvent Mutant MD",
        fontsize=10.8, fontweight="bold", fontfamily="DejaVu Serif", y=0.965, color=t["ink"],
    )

    # --- Panel A: Cryo-EM 9WTX Structural Projection (exact PCA membrane-axis view) ---
    ax = axes[0, 0]
    style_axes(ax, t, grid_axis="none")
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])

    # Compute PCA of TM helices (residues 15..520 excl ECD 45..140) for crisp membrane vertical axis
    res_sorted = sorted(ca_9wtx.keys())
    pts = np.array([ca_9wtx[r] for r in res_sorted])
    ctr = pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts - ctr, full_matrices=False)
    # Use PC1 as vertical (ECD -> cytoplasm) and PC2 as horizontal (NTD <-> CTD)
    proj = (pts - ctr) @ vt[:2].T
    # Flip vertical so ECD (res 88) is at top (+y) and cytoplasmic latch (res 457) is at bottom (-y)
    idx_88 = res_sorted.index(88)
    idx_457 = res_sorted.index(457)
    if proj[idx_88, 0] < proj[idx_457, 0]:
        proj[:, 0] *= -1.0
    # Swap so x = PC2 (NTD-CTD), y = PC1 (Cytoplasm -> ECD)
    xy = np.column_stack([proj[:, 1], proj[:, 0]])
    # Put NTD (res 165) on left, CTD (res 457) on right
    if xy[res_sorted.index(165), 0] > xy[res_sorted.index(457), 0]:
        xy[:, 0] *= -1.0
        sign_x = -1.0
    else:
        sign_x = 1.0
    sign_y = -1.0 if ((ca_9wtx[88] - ctr) @ vt[0]) < ((ca_9wtx[457] - ctr) @ vt[0]) else 1.0

    def proj_pt(p3: np.ndarray) -> Tuple[float, float]:
        d = p3 - ctr
        return float(sign_x * (d @ vt[1])), float(sign_y * (d @ vt[0]))

    # Draw chain A (NTD 1..314) and chain B (CTD 335..520) backbone ribbons (subtle hairlines)
    ntd_xy = np.array([proj_pt(ca_9wtx[r]) for r in res_sorted if r <= 314])
    ctd_xy = np.array([proj_pt(ca_9wtx[r]) for r in res_sorted if r >= 335])
    ax.plot(ntd_xy[:, 0], ntd_xy[:, 1], color=t["fill_lo"], linewidth=0.95, alpha=0.75, zorder=1)
    ax.plot(ctd_xy[:, 0], ctd_xy[:, 1], color=t["mid"], linewidth=0.95, alpha=0.75, zorder=1)

    # Subtle membrane slab lines
    ax.axhline(10.5, color=t["grid"], linestyle=":", linewidth=0.8, zorder=0)
    ax.axhline(-17.5, color=t["grid"], linestyle=":", linewidth=0.8, zorder=0)
    ax.text(-33.5, 11.8, "Extracellular", fontsize=5.8, color=t["muted"])
    ax.text(-33.5, -16.4, "Cytoplasmic", fontsize=5.8, color=t["muted"])

    # Ergothioneine pocket center
    ex, ey = proj_pt(et_ctr)
    ax.scatter([ex], [ey], s=68, marker="D", facecolor=t["ink"], edgecolor=t["inv_ink"], linewidth=0.9, zorder=5)

    # Annotate key structural loci cleanly OUTSIDE the helix bundle
    sites = [
        (503, "L503F (TM12, NFE)", (22.5, 16.5)),
        (469, "R469 (ET anchor)", (22.5, 5.5)),
        (344, "M344K (TM7, SAS)", (22.5, -6.5)),
        (457, "R457S (latch VUS)", (22.5, -24.5)),
        (207, "Q207R (pocket)", (-33.5, 3.0)),
        (165, "D165-R169 latch", (-33.5, -25.5)),
    ]
    for rn, lbl, (tx, ty) in sites:
        sx, sy = proj_pt(ca_9wtx[rn])
        is_mut = rn in (207, 344, 457, 503)
        ax.scatter(
            [sx], [sy], s=40 if is_mut else 24,
            facecolor=t["bg"] if is_mut else t["mid"],
            edgecolor=t["ink"], linewidth=1.25 if is_mut else 0.7, zorder=6,
        )
        ax.annotate(
            lbl, xy=(sx, sy), xytext=(tx, ty),
            fontsize=6.1, fontfamily="DejaVu Sans Mono", color=t["ink"],
            fontweight="bold" if is_mut else "normal",
            bbox=dict(facecolor=t["bg"], edgecolor="none", alpha=0.86, pad=1.1),
            arrowprops=dict(arrowstyle="-", color=t["mid"], lw=0.65),
            zorder=7,
        )
    ax.set_xlim(-35, 48)
    ax.set_ylim(-31, 32)
    ax.set_title("A. Cryo-EM PDB 9WTX Topology & Mutant Loci", loc="left", fontweight="bold")

    # --- Panel B: Ancestry-Complementary Hypomorphic Allele Architecture ---
    ax = axes[0, 1]
    style_axes(ax, t, grid_axis="y")
    anc_labels = ["NFE", "FIN", "AMR", "SAS", "AFR", "EAS"]
    # Exact gnomAD v4 AF (%) from our parsed snapshots
    af_l503f = [42.99, 31.19, 24.27, 12.58, 7.17, 0.12]
    af_rs2304081 = [7.37, 7.61, 3.34, 5.23, 2.38, 28.93]
    af_other_hi = [0.22, 1.54, 0.38, 2.22, 0.30, 0.29]  # cumulative excl L503F from atlas_v1_summary

    x = np.arange(len(anc_labels))
    w = 0.27
    ax.bar(x - w, af_l503f, width=w, color=t["fill_hi"], edgecolor=t["ink"], linewidth=0.7, label="L503F coding (TM12)", zorder=3)
    ax.bar(x, af_rs2304081, width=w, color=t["fill_lo"], edgecolor=t["ink"], linewidth=0.7, hatch="///", label="rs2304081 splice (+5G>A)", zorder=3)
    ax.bar(x + w, af_other_hi, width=w, color=t["bg"], edgecolor=t["ink"], linewidth=0.9, label="Other high-impact coding", zorder=3)

    ax.text(5.0, 30.2, "EAS\n28.9%", ha="center", va="bottom", fontsize=6.5, fontfamily="DejaVu Sans Mono", fontweight="bold", color=t["ink"])
    ax.text(0.0 - w, 44.0, "43.0%", ha="center", va="bottom", fontsize=6.4, fontfamily="DejaVu Sans Mono", color=t["ink"])
    ax.annotate("SAS non-L503F: 2.22%\n(M487T+M344K = 1.74%)", xy=(3 + w, 2.5), xytext=(2.25, 16.5),
                fontsize=5.9, fontfamily="DejaVu Sans Mono", color=t["mid"],
                bbox=dict(facecolor=t["bg"], edgecolor="none", alpha=0.88, pad=1.2),
                arrowprops=dict(arrowstyle="-", color=t["mid"], lw=0.6))
    ax.set_xticks(x)
    ax.set_xticklabels(anc_labels)
    ax.set_ylabel("gnomAD v4 allele frequency (%)")
    ax.set_ylim(0, 51)
    ax.set_title("B. Ancestry-Complementary SLC22A4 Alleles", loc="left", fontweight="bold")
    ax.legend(loc="upper center", fontsize=6.4)

    # --- Panel C: Outward-Open 9WTY Cytoplasmic Latch (n=3 R457S vs WT_9WTY n=1) ---
    ax = axes[1, 0]
    style_axes(ax, t, grid_axis="y")
    wt_9wty = b2_by_id["WT_9WTY__APO_LATCH"]
    t_ns = np.linspace(0.05, 10.0, len(wt_9wty["latch_D165_R457_trace_A"]))
    ax.plot(t_ns, wt_9wty["latch_D165_R457_trace_A"], color=t["ink"], linewidth=1.6, linestyle="-",
            label="WT 9WTY (n=1, 100% closed)", zorder=4)

    r457s_reps = reps_by_sys["R457S_9WTY__APO_LATCH"]
    r_traces = np.array([r["latch_D165_R457_trace_A"] for r in r457s_reps], dtype=float)
    r_mean = r_traces.mean(axis=0)
    r_sd = r_traces.std(axis=0, ddof=1)
    for idx_r, tr in enumerate(r_traces):
        ax.plot(t_ns, tr, color=t["muted"], linewidth=0.65, alpha=0.65, zorder=2)
    ax.fill_between(t_ns, r_mean - r_sd, r_mean + r_sd, color=t["fill_lo"], alpha=0.35, zorder=2)
    ax.plot(t_ns, r_mean, color=t["ink"], linewidth=1.5, linestyle="--",
            label="R457S 9WTY (n=3 mean +/- SD)", zorder=3)

    ax.axhline(3.5, color=t["mid"], linestyle=":", linewidth=0.9, zorder=1)
    ax.text(9.85, 3.62, "Salt-bridge cutoff (3.5 A)", ha="right", va="bottom", fontsize=6.2,
            fontfamily="DejaVu Sans Mono", color=t["mid"])

    rs_sum = b3_sum["systems_n3"]["R457S_9WTY__APO_LATCH"]
    gate_m = rs_sum["latch_CA_169_457_A"]["mean"]
    gate_sd = rs_sum["latch_CA_169_457_A"]["sd"]
    wt_gate = wt_9wty["latch_R169_R457_CA_A"]["mean_last50pct"]
    latch_pct_m = rs_sum["latch_D165_457_le35A_pct"]["mean"]
    ax.text(
        0.25, 10.15,
        f"D165-457 <=3.5A: {latch_pct_m:.1f}% (n=3) vs 100% WT\n"
        f"CA(169-457) gate: {gate_m:.2f}+/-{gate_sd:.2f} A vs {wt_gate:.2f} A WT",
        fontsize=6.2, fontfamily="DejaVu Sans Mono", color=t["ink"], va="top",
        bbox=dict(facecolor=t["bg"], edgecolor="none", alpha=0.88, pad=1.8),
        zorder=6,
    )
    ax.set_xlabel("Production time (ns)")
    ax.set_ylabel("Min D165 to Res457 polar dist (A)")
    ax.set_xlim(0, 10.1)
    ax.set_ylim(2.0, 10.55)
    ax.set_title("C. Outward 9WTY Latch Rupture (R457S, n = 3)", loc="left", fontweight="bold")
    ax.legend(loc=(0.02, 0.25), fontsize=6.2, frameon=True, facecolor=t["bg"], edgecolor="none", framealpha=0.92)

    # --- Panel D: Inward-Open 9WTX n=3 Replicate Validation (R469 & TM7 R344 Waters) ---
    ax = axes[1, 1]
    style_axes(ax, t, grid_axis="y")
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.spines["left"].set_visible(False)
    ax2.spines["right"].set_color(t["mid"])
    ax2.tick_params(length=3.0, width=0.65, colors=t["mid"])

    sys_keys = ["WT__ERGOTHIONEINE_CRYO", "Q207R__ERGOTHIONEINE_CRYO", "M344K__ERGOTHIONEINE_CRYO"]
    sys_lbls = ["WT + ET\n(n=3)", "Q207R + ET\n(n=3)", "M344K + ET\n(n=3)"]
    x_s = np.arange(len(sys_keys))

    r469_means = [b3_sum["systems_n3"][k]["r469_sb_le35A_pct"]["mean"] for k in sys_keys]
    r469_sds = [b3_sum["systems_n3"][k]["r469_sb_le35A_pct"]["sd"] for k in sys_keys]
    r469_vals = [b3_sum["systems_n3"][k]["r469_sb_le35A_pct"]["values"] for k in sys_keys]

    wat_means = [b3_sum["systems_n3"][k]["site_R344_waters_le5A"]["mean"] for k in sys_keys]
    wat_sds = [b3_sum["systems_n3"][k]["site_R344_waters_le5A"]["sd"] for k in sys_keys]
    wat_vals = [b3_sum["systems_n3"][k]["site_R344_waters_le5A"]["values"] for k in sys_keys]

    bw = 0.32
    ax.bar(x_s - bw / 2, r469_means, width=bw, color=t["fill_hi"], edgecolor=t["ink"], linewidth=0.8,
           yerr=r469_sds, capsize=3, error_kw=dict(ecolor=t["mid"], lw=0.9), label="R469 salt bridge (%)", zorder=3)
    ax2.bar(x_s + bw / 2, wat_means, width=bw, color=t["bg"], edgecolor=t["ink"], linewidth=0.9, hatch="///",
            yerr=wat_sds, capsize=3, error_kw=dict(ecolor=t["mid"], lw=0.9), label="TM7 R344 waters (<=5 A)", zorder=3)

    # Overlay individual replicate dots (n=3)
    for i in range(len(sys_keys)):
        offs = np.array([-0.06, 0.0, 0.06])
        ax.scatter(np.full(len(r469_vals[i]), x_s[i] - bw / 2) + offs[:len(r469_vals[i])],
                   r469_vals[i], s=18, facecolor=t["inv_ink"], edgecolor=t["ink"], linewidth=0.8, zorder=5)
        ax2.scatter(np.full(len(wat_vals[i]), x_s[i] + bw / 2) + offs[:len(wat_vals[i])],
                    wat_vals[i], s=18, facecolor=t["ink"], edgecolor=t["inv_ink"], linewidth=0.6, zorder=5)

    ax.set_xticks(x_s)
    ax.set_xticklabels(sys_lbls, fontsize=7.2)
    ax.set_ylabel("R469 COO- salt bridge occupancy (%)")
    ax2.set_ylabel("TM7 Res344 water count (<= 5 A)", color=t["mid"])
    ax.set_ylim(0, 122)
    ax2.set_ylim(0, 16.5)
    ax.set_title("D. Inward 9WTX Mutant Replicates (n = 3)", loc="left", fontweight="bold")

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=6.3)

    save_dual(fig, "fig2_pharmacogenetics_n3_md", theme_name, sync_dossier=sync_dossier)


# =============================================================================
# FIGURE 3: 5q31 AlphaGenome + GTEx Fine-Mapping & Non-Coding Splicing Atlas
# =============================================================================
def build_fig3(theme_name: str, sync_dossier: bool = True) -> None:
    t = apply_theme(theme_name)
    atlas = json.loads((BASE / "atlas_v1/atlas_v1_summary.json").read_text(encoding="utf-8"))
    modb = atlas["module_b_regulatory_alphagenome"]
    b1 = modb["part_b1_key_finemapping"]
    b2_hits = modb["top12_prospective_noncoding_hits"]

    exons = [
        (132294393, 132295009), (132312160, 132312264), (132313613, 132313768),
        (132322183, 132322355), (132327276, 132327403), (132331755, 132331850),
        (132334717, 132334932), (132335817, 132336000), (132340564, 132340700),
        (132343759, 132344190),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.4, 4.1), gridspec_kw={"width_ratios": [1.05, 1.15]})
    fig.subplots_adjust(wspace=0.38, top=0.84, bottom=0.16, left=0.08, right=0.97)
    fig.suptitle(
        "5q31 SLC22A4 Cis-Regulatory Fine-Mapping & Non-Coding Splicing Atlas (AlphaGenome + GTEx)",
        fontsize=10.2, fontweight="bold", fontfamily="DejaVu Serif", y=0.955, color=t["ink"],
    )

    # --- Panel A: Genomic Fine-Mapping Map (chr5:132.288 - 132.378 Mb) ---
    style_axes(ax1, t, grid_axis="y")
    # Draw SLC22A4 gene track at y = -0.18
    ax1.plot([132.2944, 132.3442], [-0.15, -0.15], color=t["ink"], linewidth=1.2, zorder=2)
    for es, ee in exons:
        rect = patches.Rectangle((es / 1e6, -0.21), max((ee - es) / 1e6, 0.0007), 0.12,
                                 facecolor=t["ink"], edgecolor=t["ink"], linewidth=0.4, zorder=3)
        ax1.add_patch(rect)
    ax1.text(132.319, -0.28, "SLC22A4 (10 exons, +)", ha="center", fontsize=6.5, fontfamily="DejaVu Sans Mono", color=t["ink"])
    # Neighbor SLC22A5 TSS
    ax1.plot([132.369, 132.377], [-0.15, -0.15], color=t["muted"], linewidth=1.2, linestyle="--", zorder=2)
    ax1.text(132.373, -0.28, "SLC22A5", ha="center", fontsize=6.3, fontfamily="DejaVu Sans Mono", color=t["muted"])

    for row in b1:
        pos_mb = int(row["variant"].split(":")[1]) / 1e6
        dnase = float(row["ag_dnase_max"])
        rs = row["rsid"]
        is_slc22a4_anchor = rs in ("rs162887", "rs270601")
        is_slc22a5 = rs == "rs2631363"
        if is_slc22a4_anchor:
            mk, fc, sz = "o", t["ink"], 52
        elif is_slc22a5:
            mk, fc, sz = "s", t["fill_lo"], 46
        else:
            mk, fc, sz = "o", t["bg"], 28
        ax1.vlines(pos_mb, 0.0, dnase, color=t["ink"] if is_slc22a4_anchor else t["grid"], linewidth=1.0 if is_slc22a4_anchor else 0.7, zorder=2)
        ax1.scatter([pos_mb], [dnase], marker=mk, s=sz, facecolor=fc, edgecolor=t["ink"], linewidth=0.9, zorder=4)

    annots = [
        (132.293472, 0.361, "rs162887\n(-922bp, SLC22A4)", (132.291, 0.78)),
        (132.321304, 1.226, "rs270601\n(Intron-3, SLC22A4)", (132.307, 1.30)),
        (132.371403, 1.109, "rs2631363\n(-> SLC22A5)", (132.350, 1.16)),
        (132.340627, 0.413, "L503F\n(LD null)", (132.340, 0.62)),
        (132.304843, 0.145, "rs6860806\n(LD null)", (132.304, 0.33)),
    ]
    for px, py, lbl, (tx, ty) in annots:
        ax1.annotate(lbl, xy=(px, py), xytext=(tx, ty), fontsize=6.1, fontfamily="DejaVu Sans Mono",
                     color=t["ink"] if "SLC22A4" in lbl else t["muted"],
                     fontweight="bold" if "SLC22A4" in lbl else "normal",
                     arrowprops=dict(arrowstyle="-", color=t["mid"], lw=0.55))

    ax1.axhline(0.0, color=t["mid"], linewidth=0.6)
    ax1.set_xlim(132.288, 132.378)
    ax1.set_xticks([132.29, 132.31, 132.33, 132.35, 132.37])
    ax1.set_ylim(-0.34, 1.48)
    ax1.set_xlabel("chr5 position (Mb, GRCh38 / GENCODE v46)")
    ax1.set_ylabel("AlphaGenome max |DNase| score")
    ax1.set_title("A. 5q31 Locus Fine-Mapping Specificity", loc="left", fontweight="bold")

    # --- Panel B: Top Prioritized Novel Non-Coding & Splicing Hits ---
    style_axes(ax2, t, grid_axis="x")
    top_show = b2_hits[:9]
    y_i = np.arange(len(top_show))
    phreds = [float(r["avi_phred"]) for r in top_show]
    lbls = []
    for r in top_show:
        tag = " [EAS 28.9%]" if r.get("rsid") == "rs2304081" else (" [VUS]" if "Uncertain" in str(r.get("clinvar_significance")) else "")
        lbls.append(f"{r['hgvsc']}{tag}")
    for yi, r, ph in zip(y_i, top_show, phreds):
        is_confirmed = "Splicing_Disruption" in str(r.get("api_interpretation"))
        is_eas = r.get("rsid") == "rs2304081"
        ax2.barh(
            yi, ph, height=0.58,
            color=t["fill_hi"] if is_eas else (t["fill_lo"] if is_confirmed else t["bg"]),
            edgecolor=t["ink"], linewidth=1.0 if is_eas else 0.75,
            hatch="" if is_confirmed else "///", zorder=3,
        )
        rna_s = float(r.get("api_slc22a4_rna_signed_raw", 0.0))
        spl_j = float(r.get("api_slc22a4_splice_junctions_max", 0.0))
        ax2.text(ph + 0.6, yi, f"{ph:.1f} | RNA {rna_s:+.2f}, SJ {spl_j:.1f}", va="center", ha="left",
                 fontsize=6.1, fontfamily="DejaVu Sans Mono", color=t["ink"], fontweight="bold" if is_eas else "normal")

    ax2.axvline(10.47, color=t["mid"], linestyle="--", linewidth=0.95, zorder=2)
    ax2.text(11.1, 9.02, "Neg ceiling (10.47)", va="center", fontsize=6.1, fontfamily="DejaVu Sans Mono", color=t["mid"])
    ax2.set_yticks(y_i)
    ax2.set_yticklabels(lbls, fontsize=6.7)
    ax2.set_ylim(9.45, -0.65)
    ax2.set_xlim(0, 53.5)
    ax2.set_xlabel("AlphaGenome AVI Phred (with SLC22A4 RNA / SplJ delta)")
    ax2.set_title("B. Novel Non-Coding & Splicing Hits", loc="left", fontweight="bold")

    save_dual(fig, "fig3_5q31_alphagenome_regulatory", theme_name, sync_dossier=sync_dossier)


# =============================================================================
# FIGURE 4: Dual-State 9WTY/9WTX Docking & 160ns Explicit-Solvent MD Validation
# =============================================================================
def build_fig4(theme_name: str, sync_dossier: bool = True) -> None:
    t = apply_theme(theme_name)
    dual = json.loads((BASE / "bet2_dynamics/dual_state_9wty_vs_9wtx.json").read_text(encoding="utf-8"))
    md = json.loads((BASE / "bet2_dynamics/openmm_md_all16.json").read_text(encoding="utf-8"))
    md_by_id = {j["job_id"]: j for j in md["jobs"]}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 4.6), gridspec_kw={"width_ratios": [1.02, 1.05]})
    fig.subplots_adjust(wspace=0.60, top=0.84, bottom=0.19, left=0.08, right=0.98)
    fig.suptitle(
        "Dual-State Outward/Inward Drug Competition & Explicit-Solvent MD Validation",
        fontsize=10.6, fontweight="bold", fontfamily="DejaVu Serif", y=0.955, color=t["ink"],
    )

    # --- Panel A: Dual-State 9WTY vs 9WTX Scatter (n=26) ---
    style_axes(ax1, t, grid_axis="both")
    ax1.axvspan(-4.5, 0.0, color=t["shade"], alpha=0.85, zorder=0)
    ax1.axhspan(-4.5, 0.0, color=t["shade"], alpha=0.85, zorder=0)
    ax1.axvline(-4.5, color=t["mid"], linestyle=":", linewidth=0.85, zorder=1)
    ax1.axhline(-4.5, color=t["mid"], linestyle=":", linewidth=0.85, zorder=1)
    ax1.plot([-13.0, -0.5], [-13.0, -0.5], color=t["grid"], linestyle="--", linewidth=0.9, zorder=1)

    for c in dual["compounds"]:
        sx, sy = c["score_9wtx_inward"], c["score_9wty_outward"]
        rg = c["role_group"]
        if "Anion" in rg:
            mk, fc, sz = "x", t["mid"], 38
        elif "Dietary" in rg:
            mk, fc, sz = "D", t["fill_lo"], 34
        elif "Benchmark" in rg:
            mk, fc, sz = "s", t["ink"], 36
        else:
            mk, fc, sz = "o", t["ink"], 34
        if mk == "x":
            ax1.scatter([sx], [sy], marker=mk, s=sz, color=t["mid"], linewidth=1.3, zorder=4)
        else:
            ax1.scatter([sx], [sy], marker=mk, s=sz, facecolor=fc, edgecolor=t["ink"], linewidth=0.8, zorder=4)

    callouts = [
        ("FEXOFENADINE", "Fexofenadine", (-12.5, -11.95)),
        ("CIPROFLOXACIN", "Ciprofloxacin", (-8.8, -11.4)),
        ("CETIRIZINE", "Cetirizine", (-12.6, -9.2)),
        ("FLUOXETINE", "Fluoxetine", (-12.6, -6.3)),
        ("TRIGONELLINE", "Trigonelline", (-10.8, -5.2)),
        ("ERGOTHIONEINE", "Ergothioneine", (-7.4, -5.15)),
        ("MEBENDAZOLE", "MBZ / Flub.", (-5.9, -8.1)),
        ("FUROSEMIDE", "4/4 anions\nrejected", (-4.35, -2.5)),
    ]
    by_cid = {c["compound_id"]: c for c in dual["compounds"]}
    for cid, lbl, (tx, ty) in callouts:
        if cid in by_cid:
            c = by_cid[cid]
            ax1.annotate(lbl, xy=(c["score_9wtx_inward"], c["score_9wty_outward"]), xytext=(tx, ty),
                         fontsize=6.1, fontfamily="DejaVu Sans Mono", color=t["ink"],
                         arrowprops=dict(arrowstyle="-", color=t["mid"], lw=0.55))

    ax1.text(-12.7, -1.25, "Spearman rho = 0.9126 (n = 26)\n4/4 external anions > -4.5 on 9WTY",
             fontsize=6.2, fontfamily="DejaVu Sans Mono", color=t["mid"], va="top")
    ax1.set_xlim(-13.0, -0.5)
    ax1.set_ylim(-12.5, -0.8)
    ax1.set_xlabel("Inward-open PDB 9WTX score (kcal/mol)")
    ax1.set_ylabel("Outward-open PDB 9WTY score (kcal/mol)")
    ax1.set_title("A. Dual-State Conformational Binding", loc="left", fontweight="bold")

    # --- Panel B: 10 ns Explicit-Solvent MD Ligand COM Drift & Pocket Anchoring ---
    style_axes(ax2, t, grid_axis="x")
    md_order = [
        ("WT__FEXOFENADINE", "Fexofenadine (11/11 res, 4.2 H2O)"),
        ("WT__DONEPEZIL", "Donepezil (cat-pi 3.3 A)"),
        ("WT__MEBENDAZOLE", "Mebendazole (Pos, R469 67%)"),
        ("WT__ERGOTHIONEINE_CRYO", "Ergothioneine (Cryo Pos)"),
        ("WT__TRIGONELLINE", "Trigonelline (Coffee, R469 100%)"),
        ("WT__FLUOXETINE", "Fluoxetine (E381 100%, 2.7 A)"),
        ("WT__ERGOTHIONEINE_CATION", "ET +1 cation (Neg, R469 0%)"),
        ("WT__FLUBENDAZOLE", "Flubendazole (Mobile, 13.9 H2O)"),
        ("WT__FUROSEMIDE", "Furosemide* (R469 trap caveat)"),
        ("WT__METFORMIN", "Metformin (Water-ejected)"),
    ]
    y_m = np.arange(len(md_order))
    coms = [md_by_id[jid]["lig_com_drift_A"]["mean_last50pct"] for jid, _ in md_order]
    lbls_m = [lbl for _, lbl in md_order]

    for yi, (jid, _), com in zip(y_m, md_order, coms):
        is_eject = jid == "WT__METFORMIN"
        is_caveat = jid in ("WT__FUROSEMIDE", "WT__ERGOTHIONEINE_CATION")
        ax2.barh(
            yi, com, height=0.58,
            color=t["bg"] if (is_eject or is_caveat) else t["fill_hi"],
            edgecolor=t["ink"], linewidth=0.9,
            hatch="xxx" if is_eject else ("///" if is_caveat else ""),
            zorder=3,
        )
        ax2.text(com + 0.14, yi, f"{com:.2f} A", va="center", ha="left",
                 fontsize=6.4, fontfamily="DejaVu Sans Mono", color=t["ink"],
                 fontweight="bold" if jid in ("WT__FEXOFENADINE", "WT__TRIGONELLINE", "WT__FLUOXETINE", "WT__METFORMIN") else "normal")

    ax2.axvline(3.5, color=t["mid"], linestyle="--", linewidth=0.9, zorder=2)
    ax2.text(3.65, 0.12, "Retained <=3.5 A", fontsize=6.0, fontfamily="DejaVu Sans Mono", color=t["mid"])
    ax2.set_yticks(y_m)
    ax2.set_yticklabels(lbls_m, fontsize=6.5)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 8.9)
    ax2.set_xlabel("Ligand COM drift vs start, 5-10 ns (A)")
    ax2.set_title("B. 10 ns Explicit-Solvent MD Retention", loc="left", fontweight="bold")
    fig.text(
        0.54, 0.025,
        "*Short equilibrium MD kinetically traps pre-placed anions on R469+; calibrated Born scoring governs entry selectivity.",
        fontsize=6.1, color=t["muted"], ha="left",
    )

    save_dual(fig, "fig4_dualstate_drug_competition_md", theme_name, sync_dossier=sync_dossier)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pre-bet3", action="store_true", help="Build Figs 1, 3, 4 now without waiting for Bet #3.")
    ap.add_argument("--no-sync-dossier", action="store_true", help="Write only to figures/ without syncing dossier assets.")
    args = ap.parse_args()
    sync = not args.no_sync_dossier

    for theme in ("light", "dark"):
        build_fig1(theme, sync_dossier=sync)
        if not args.pre_bet3:
            build_fig2(theme, sync_dossier=sync)
        build_fig3(theme, sync_dossier=sync)
        build_fig4(theme, sync_dossier=sync)

    print("FIGURES BUILT SUCCESSFULLY ->", FIG_DIR)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
