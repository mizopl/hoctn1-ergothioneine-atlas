#!/usr/bin/env python3
"""Colab GPU Explicit-Solvent OpenMM MD Replicate Worker for the hOCTN1 (SLC22A4) Atlas.

Exact protocol parity with Bet #2 (bet2_dynamics/colab_openmm_worker.py, rep1 seed=42),
parameterized by independent random seed (rep2 seed=102, rep3 seed=103) across
MonteCarloBarostat, LangevinMiddleIntegrator, and setVelocitiesToTemperature.

Physics protocol:
  - Protein FF:   AMBER ff14SB (amber14-all.xml)
  - Ligand FF:    OpenFF Sage 2.2.0 (SMIRNOFFTemplateGenerator) + AmberTools AM1-BCC
  - Solvent:      Explicit TIP3P + 0.15 M NaCl in PCA-aligned orthorhombic box (pad=0.85 nm, ~57k atoms)
  - Restraints:   Soft harmonic CA restraints ONLY on outer-TM scaffold (>12 A from ligand,
                  >10 A from mutant, outside latch 160-174/222-234/452-465) + loop-break stubs
                  (312-315, 329-337). ALL side chains and ALL ligand atoms 100% free in production.
  - Equilibration: Minimize (1500) -> 100 ps NVT (2 fs, k_eq=5.0 kcal/mol/A^2) -> 100 ps NPT (2 fs, k_eq=0)
  - Production:   10.0 ns NPT (300 K, 1 bar, 4 fs HMR=3.0 amu, constraints=HBonds, 50 ps sampling = 200 frames).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import tarfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple


def kabsch_rmsd(P: "np.ndarray", Q: "np.ndarray") -> Tuple[float, "np.ndarray", "np.ndarray", "np.ndarray"]:
    import numpy as np
    pm = P.mean(axis=0)
    qm = Q.mean(axis=0)
    Pc = P - pm
    Qc = Q - qm
    U, S, Vt = np.linalg.svd(Pc.T @ Qc)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1.0
        R = Vt.T @ U.T
    diff = Pc @ R.T - Qc
    rmsd = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
    return rmsd, R, pm, qm


def run_single_md_job(
    job: Dict[str, Any],
    bundle_dir: Path,
    out_dir: Path,
    prod_ns: float,
    replicate: int,
    seed: int,
    charge_mode: str = "am1bcc",
) -> Dict[str, Any]:
    import numpy as np
    import openmm
    import openmm.app as app
    import openmm.unit as omm_unit
    from openff.toolkit.topology import Molecule as OffMolecule
    from openff.units import unit as off_unit
    from openmmforcefields.generators import SMIRNOFFTemplateGenerator
    from rdkit import Chem
    from rdkit.Chem import AllChem

    base_job_id = job["job_id"]
    job_id = f"{base_job_id}__rep{replicate}_s{seed}"
    state_pdb = job.get("state_pdb", "9WTX")
    rec_pdb = bundle_dir / "receptors" / f"{job['receptor_id']}_9wtx_split.pdb"
    lig_id = job.get("ligand_id")
    is_apo = lig_id is None
    mut_resnum = job.get("mut_resnum")

    t_start = time.time()
    print(
        f"\n========== [{job_id}] Starting ({prod_ns:.2f} ns, rep={replicate}, seed={seed}, state={state_pdb}, apo={is_apo}) ==========",
        flush=True,
    )

    pdb = app.PDBFile(str(rec_pdb))
    modeller = app.Modeller(pdb.topology, pdb.positions)

    rd_lig = None
    off_mol = None
    actual_charge_model = "apo_protein_only"
    ff = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")

    if not is_apo:
        lig_sdf = bundle_dir / "ligands" / f"{lig_id}.sdf"
        sup = Chem.SDMolSupplier(str(lig_sdf), removeHs=False, sanitize=True)
        rd_lig = sup[0]
        assert rd_lig is not None, f"Failed to load {lig_sdf}"
        off_mol = OffMolecule.from_rdkit(rd_lig, allow_undefined_stereo=True)
        off_mol.name = "LIG"

        actual_charge_model = "am1bcc_ambertools"
        if charge_mode == "am1bcc":
            try:
                off_mol.assign_partial_charges(partial_charge_method="am1bcc")
            except Exception as exc:
                print(f"[{job_id}] WARNING: AM1-BCC failed ({exc}); falling back to MMFF94!", flush=True)
                actual_charge_model = "mmff94_fallback"
                mmff = AllChem.MMFFGetMoleculeProperties(rd_lig)
                if mmff is not None:
                    qs = [mmff.GetMMFFPartialCharge(i) for i in range(rd_lig.GetNumAtoms())]
                else:
                    AllChem.ComputeGasteigerCharges(rd_lig)
                    qs = [float(a.GetProp("_GasteigerCharge")) for a in rd_lig.GetAtoms()]
                    qs = [0.0 if math.isnan(q) else q for q in qs]
                net_q = sum(a.GetFormalCharge() for a in rd_lig.GetAtoms())
                shift = (net_q - sum(qs)) / len(qs)
                qs = [q + shift for q in qs]
                off_mol.partial_charges = np.array(qs) * off_unit.elementary_charge
        else:
            actual_charge_model = "mmff94_explicit"
            mmff = AllChem.MMFFGetMoleculeProperties(rd_lig)
            qs = [mmff.GetMMFFPartialCharge(i) for i in range(rd_lig.GetNumAtoms())]
            net_q = sum(a.GetFormalCharge() for a in rd_lig.GetAtoms())
            shift = (net_q - sum(qs)) / len(qs)
            qs = [q + shift for q in qs]
            off_mol.partial_charges = np.array(qs) * off_unit.elementary_charge

        lig_top = off_mol.to_topology().to_openmm()
        for res in lig_top.residues():
            res.name = "LIG"
        conf = rd_lig.GetConformer()
        lig_pos = [
            openmm.Vec3(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z)
            for i in range(rd_lig.GetNumAtoms())
        ] * omm_unit.angstrom
        modeller.add(lig_top, lig_pos)

        installed_ffs = getattr(SMIRNOFFTemplateGenerator, "INSTALLED_FORCEFIELDS", [])
        chosen_off = "openff-2.2.0"
        if installed_ffs and chosen_off not in installed_ffs:
            sage_cands = [f for f in installed_ffs if f.startswith("openff-2.2") or f.startswith("openff-2.1") or f.startswith("openff-2.0")]
            if sage_cands:
                chosen_off = sorted(sage_cands)[-1]
        smirnoff = SMIRNOFFTemplateGenerator(molecules=[off_mol], forcefield=chosen_off)
        ff.registerTemplateGenerator(smirnoff.generator)

    # Exact Bet #2 PCA principal-axis alignment -> orthorhombic box (~57k atoms)
    solute_nm = np.array([[p.x, p.y, p.z] for p in modeller.positions.value_in_unit(omm_unit.nanometer)], dtype=float)
    pca_mean_nm = solute_nm.mean(axis=0)
    centered_nm = solute_nm - pca_mean_nm
    _, _, vt_pca = np.linalg.svd(centered_nm, full_matrices=False)
    R_pca = vt_pca
    if np.linalg.det(R_pca) < 0:
        R_pca[-1, :] *= -1.0
    rot_nm = centered_nm @ R_pca.T
    pad_nm = 0.85
    box_dims_nm = (rot_nm.max(axis=0) - rot_nm.min(axis=0)) + 2.0 * pad_nm
    pca_shift_nm = -rot_nm.min(axis=0) + pad_nm
    rot_nm = rot_nm + pca_shift_nm
    modeller.positions = [openmm.Vec3(float(x), float(y), float(z)) for x, y, z in rot_nm] * omm_unit.nanometer

    modeller.addSolvent(
        ff,
        model="tip3p",
        boxSize=openmm.Vec3(float(box_dims_nm[0]), float(box_dims_nm[1]), float(box_dims_nm[2])) * omm_unit.nanometer,
        ionicStrength=0.15 * omm_unit.molar,
        neutralize=True,
    )
    total_atoms = modeller.topology.getNumAtoms()
    print(f"[{job_id}] Solvated: {total_atoms} atoms (box={[round(float(x),2) for x in box_dims_nm]} nm, charge={actual_charge_model}, seed={seed})", flush=True)

    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=0.9 * omm_unit.nanometer,
        constraints=app.HBonds,
        hydrogenMass=3.0 * omm_unit.amu,
    )
    barostat = openmm.MonteCarloBarostat(1.0 * omm_unit.bar, 300.0 * omm_unit.kelvin, 10_000_000)
    barostat.setRandomNumberSeed(int(seed))
    system.addForce(barostat)

    pos_A = np.array([[p.x, p.y, p.z] for p in modeller.positions.value_in_unit(omm_unit.angstrom)], dtype=float)
    lig_heavy_idx: List[int] = []
    lig_pos_charge_idx: List[int] = []
    lig_neg_charge_idx: List[int] = []
    protein_heavy_idx: List[int] = []
    protein_ca_by_res: Dict[int, int] = {}
    res_heavy_idx: Dict[int, List[int]] = {}
    res_atoms_by_name: Dict[Tuple[int, str], int] = {}
    water_o_idx: List[int] = []
    arom_ring_indices: Dict[str, List[int]] = {}

    lig_atom_formal = [a.GetFormalCharge() for a in rd_lig.GetAtoms()] if rd_lig is not None else []
    lig_coo_o: Set[int] = set()
    if rd_lig is not None:
        for a in rd_lig.GetAtoms():
            if a.GetAtomicNum() == 6:
                o_nbs = [nb for nb in a.GetNeighbors() if nb.GetAtomicNum() == 8]
                if len(o_nbs) == 2 and any(nb.GetFormalCharge() == -1 for nb in o_nbs):
                    for nb in o_nbs:
                        lig_coo_o.add(nb.GetIdx())

    lig_local_i = 0
    for atom in modeller.topology.atoms():
        rname = atom.residue.name.strip()
        if rname == "LIG":
            if atom.element is not None and atom.element.atomic_number > 1:
                lig_heavy_idx.append(atom.index)
            if lig_local_i < len(lig_atom_formal):
                if lig_atom_formal[lig_local_i] > 0:
                    lig_pos_charge_idx.append(atom.index)
                if lig_atom_formal[lig_local_i] < 0 or lig_local_i in lig_coo_o:
                    lig_neg_charge_idx.append(atom.index)
            lig_local_i += 1
        elif rname in ("HOH", "WAT"):
            if atom.name == "O":
                water_o_idx.append(atom.index)
        elif rname not in ("NA", "CL", "Na+", "Cl-", "K", "K+", "MG", "ZN") and str(atom.residue.id).lstrip("-").isdigit():
            rn = int(atom.residue.id)
            if atom.name == "CA":
                protein_ca_by_res[rn] = atom.index
            if atom.element is not None and atom.element.atomic_number > 1:
                protein_heavy_idx.append(atom.index)
                res_heavy_idx.setdefault(rn, []).append(atom.index)
            res_atoms_by_name[(rn, atom.name)] = atom.index

    for rn, rtype in [(211, "TYR"), (239, "PHE"), (349, "TRP"), (356, "TYR"), (357, "PHE"), (441, "PHE"), (445, "TYR")]:
        anames = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ") if rtype in ("PHE", "TYR") else ("CD2", "CE2", "CE3", "CZ3", "CH2", "CZ2")
        idxs = [res_atoms_by_name[(rn, a)] for a in anames if (rn, a) in res_atoms_by_name]
        if len(idxs) == 6:
            arom_ring_indices[f"{rtype}{rn}"] = idxs

    lig_pts0 = pos_A[lig_heavy_idx] if lig_heavy_idx else None
    mut_pts0 = pos_A[res_heavy_idx[mut_resnum]] if (mut_resnum is not None and mut_resnum in res_heavy_idx) else None

    latch_free_res = set(range(160, 175)) | set(range(222, 235)) | set(range(452, 466))
    stub_res = {312, 313, 314, 315, 329, 330, 331, 335, 336, 337}
    pocket_key_res = [32, 207, 211, 239, 349, 356, 357, 381, 441, 445, 469]

    restraint_scaffold = openmm.CustomExternalForce("0.5*k_rest*periodicdistance(x, y, z, x0, y0, z0)^2")
    restraint_scaffold.addPerParticleParameter("k_rest")
    restraint_scaffold.addPerParticleParameter("x0")
    restraint_scaffold.addPerParticleParameter("y0")
    restraint_scaffold.addPerParticleParameter("z0")

    n_outer_rest = 0
    n_free_ca = 0
    pocket_align_ca_idx: List[int] = []
    mut_local_ca_idx: List[int] = []
    latch_ca_idx: List[int] = []
    for rn, ca_i in sorted(protein_ca_by_res.items()):
        ca_pt = pos_A[ca_i]
        d_lig = float(np.min(np.linalg.norm(lig_pts0 - ca_pt, axis=1))) if lig_pts0 is not None else 999.0
        d_mut = float(np.min(np.linalg.norm(mut_pts0 - ca_pt, axis=1))) if mut_pts0 is not None else 999.0
        if (lig_pts0 is not None and d_lig <= 14.0) or (lig_pts0 is None and rn in pocket_key_res):
            pocket_align_ca_idx.append(ca_i)
        if mut_pts0 is not None and d_mut <= 8.0:
            mut_local_ca_idx.append(ca_i)
        if rn in latch_free_res:
            latch_ca_idx.append(ca_i)

        if rn in stub_res:
            restraint_scaffold.addParticle(ca_i, [836.8, pos_A[ca_i, 0] / 10.0, pos_A[ca_i, 1] / 10.0, pos_A[ca_i, 2] / 10.0])
            n_outer_rest += 1
        elif d_lig > 12.0 and d_mut > 10.0 and rn not in latch_free_res:
            restraint_scaffold.addParticle(ca_i, [418.4, pos_A[ca_i, 0] / 10.0, pos_A[ca_i, 1] / 10.0, pos_A[ca_i, 2] / 10.0])
            n_outer_rest += 1
        else:
            n_free_ca += 1
    system.addForce(restraint_scaffold)

    restraint_eq = openmm.CustomExternalForce("0.5*k_eq*periodicdistance(x, y, z, x0, y0, z0)^2")
    restraint_eq.addGlobalParameter("k_eq", 2092.0)
    restraint_eq.addPerParticleParameter("x0")
    restraint_eq.addPerParticleParameter("y0")
    restraint_eq.addPerParticleParameter("z0")
    for idx in protein_heavy_idx + lig_heavy_idx:
        restraint_eq.addParticle(idx, [pos_A[idx, 0] / 10.0, pos_A[idx, 1] / 10.0, pos_A[idx, 2] / 10.0])
    system.addForce(restraint_eq)

    print(f"[{job_id}] Restraints: {n_outer_rest} outer-TM/stub CA, {n_free_ca} free CA + ALL sidechains/ligand FREE.", flush=True)

    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * omm_unit.kelvin,
        1.0 / omm_unit.picosecond,
        2.0 * omm_unit.femtoseconds,
    )
    integrator.setRandomNumberSeed(int(seed))

    try:
        platform = openmm.Platform.getPlatformByName("CUDA")
        sim = app.Simulation(modeller.topology, system, integrator, platform, {"Precision": "mixed"})
    except Exception:
        platform = openmm.Platform.getPlatformByName("CPU")
        sim = app.Simulation(modeller.topology, system, integrator, platform)
    print(f"[{job_id}] OpenMM Platform: {sim.context.getPlatform().getName()}", flush=True)

    sim.context.setPositions(modeller.positions)
    pe_init = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(omm_unit.kilojoules_per_mole)
    sim.minimizeEnergy(maxIterations=1500)
    pe_min = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(omm_unit.kilojoules_per_mole)
    sim.context.setVelocitiesToTemperature(300.0 * omm_unit.kelvin, int(seed))

    # Stage 2: 100 ps NVT solvent relaxation
    sim.step(50000)

    # Stage 3: 100 ps NPT equilibration
    sim.context.setParameter("k_eq", 0.0)
    barostat.setFrequency(25)
    sim.context.reinitialize(preserveState=True)
    sim.context.setParameter("k_eq", 0.0)
    sim.step(50000)

    st_eq = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
    xyz_eq = st_eq.getPositions(asNumpy=True).value_in_unit(omm_unit.angstrom)
    ref_start_ca = pos_A[pocket_align_ca_idx]
    ref_start_lig = pos_A[lig_heavy_idx] if lig_heavy_idx else None
    ref_start_mut_ca = pos_A[mut_local_ca_idx] if mut_local_ca_idx else None
    ref_start_latch_ca = pos_A[latch_ca_idx] if latch_ca_idx else None

    ref_eq_lig = None
    if lig_heavy_idx:
        eq_ca = xyz_eq[pocket_align_ca_idx]
        eq_lig = xyz_eq[lig_heavy_idx]
        _, R_eq, pm_eq, qm_eq = kabsch_rmsd(eq_ca, ref_start_ca)
        ref_eq_lig = (eq_lig - pm_eq) @ R_eq.T + qm_eq

    integrator.setStepSize(4.0 * omm_unit.femtoseconds)

    r469_polar = [res_atoms_by_name[(469, a)] for a in ("NH1", "NH2", "NE") if (469, a) in res_atoms_by_name]
    e381_polar = [res_atoms_by_name[(381, a)] for a in ("OE1", "OE2") if (381, a) in res_atoms_by_name]
    d165_polar = [res_atoms_by_name[(165, a)] for a in ("OD1", "OD2") if (165, a) in res_atoms_by_name]
    r169_polar = [res_atoms_by_name[(169, a)] for a in ("NH1", "NH2", "NE") if (169, a) in res_atoms_by_name]
    r457_polar = [res_atoms_by_name[(457, a)] for a in ("NH1", "NH2", "NE", "OG") if (457, a) in res_atoms_by_name]
    mut_heavy_idx = res_heavy_idx.get(mut_resnum, []) if mut_resnum is not None else []
    water_o_arr = np.array(water_o_idx, dtype=int)

    sample_interval_ps = 20.0 if prod_ns < 1.0 else 50.0
    steps_per_frame = int(round((sample_interval_ps * 1000.0) / 4.0))
    n_frames = max(4, int(round((prod_ns * 1000.0) / sample_interval_ps)))

    lig_rmsd_start_series: List[float] = []
    lig_rmsd_eq_series: List[float] = []
    lig_rmsd_internal_series: List[float] = []
    lig_com_drift_series: List[float] = []
    d_r469_min_series: List[float] = []
    d_r469_neg_series: List[float] = []
    d_e381_pos_series: List[float] = []
    catpi_min_series: List[float] = []
    pocket_water_count_series: List[int] = []
    contact_counts: Dict[str, int] = {f"R{r}": 0 for r in pocket_key_res}
    d_d165_r169_series: List[float] = []
    d_d165_r457_series: List[float] = []
    d_r457_e381_series: List[float] = []
    d_r169_r457_ca_series: List[float] = []
    d_d165_r457_ca_series: List[float] = []
    latch_ca_rmsd_series: List[float] = []
    mut_local_rmsd_series: List[float] = []
    mut_water_5A_series: List[int] = []
    tracked_sites = [207, 306, 344, 457, 503]
    site_waters_5A_series: Dict[str, List[int]] = {f"R{s}": [] for s in tracked_sites}
    d_503_356_ca_series: List[float] = []
    pe_series: List[float] = []

    t_prod0 = time.time()
    for f_i in range(n_frames):
        sim.step(steps_per_frame)
        st = sim.context.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=True)
        pe = st.getPotentialEnergy().value_in_unit(omm_unit.kilojoules_per_mole)
        ke = st.getKineticEnergy().value_in_unit(omm_unit.kilojoules_per_mole)
        assert math.isfinite(pe) and math.isfinite(ke), f"{job_id}: NaN energy at frame {f_i}!"
        pe_series.append(float(pe))

        xyz = st.getPositions(asNumpy=True).value_in_unit(omm_unit.angstrom)
        box_vecs = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(omm_unit.angstrom)
        w_pts = xyz[water_o_arr]

        def min_pair_dist(idx_a: List[int], idx_b: List[int], coords_a: Optional[np.ndarray] = None) -> float:
            if not idx_a or not idx_b:
                return 99.9
            A = coords_a if coords_a is not None else xyz[idx_a]
            B = xyz[idx_b]
            return float(np.min(np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)))

        if lig_heavy_idx and ref_start_lig is not None:
            cur_ca = xyz[pocket_align_ca_idx]
            cur_lig = xyz[lig_heavy_idx]
            pock_ctr = cur_ca.mean(axis=0)
            lig_ctr = cur_lig.mean(axis=0)
            if np.linalg.norm(lig_ctr - pock_ctr) > 25.0:
                inv_box = np.linalg.inv(box_vecs.T)
                frac = inv_box @ (lig_ctr - pock_ctr)
                cur_lig = cur_lig - (box_vecs.T @ np.round(frac))

            _, R, pm, qm = kabsch_rmsd(cur_ca, ref_start_ca)
            lig_in_ref = (cur_lig - pm) @ R.T + qm
            rmsd_start = float(np.sqrt(np.mean(np.sum((lig_in_ref - ref_start_lig) ** 2, axis=1))))
            rmsd_eq = float(np.sqrt(np.mean(np.sum((lig_in_ref - ref_eq_lig) ** 2, axis=1))))
            rmsd_int, _, _, _ = kabsch_rmsd(cur_lig, ref_start_lig)
            com_drift = float(np.linalg.norm(lig_in_ref.mean(axis=0) - ref_start_lig.mean(axis=0)))

            lig_rmsd_start_series.append(round(rmsd_start, 3))
            lig_rmsd_eq_series.append(round(rmsd_eq, 3))
            lig_rmsd_internal_series.append(round(rmsd_int, 3))
            lig_com_drift_series.append(round(com_drift, 3))

            d_r469_min_series.append(round(min_pair_dist(lig_heavy_idx, r469_polar, cur_lig), 2))
            shift_lig = cur_lig[0] - xyz[lig_heavy_idx[0]]
            if lig_neg_charge_idx:
                d_r469_neg_series.append(round(min_pair_dist(lig_neg_charge_idx, r469_polar, xyz[lig_neg_charge_idx] + shift_lig), 2))
            if lig_pos_charge_idx:
                pos_coords = xyz[lig_pos_charge_idx] + shift_lig
                d_e381_pos_series.append(round(min_pair_dist(lig_pos_charge_idx, e381_polar, pos_coords), 2))
                ring_ds = [float(np.min(np.linalg.norm(pos_coords - xyz[ridxs].mean(axis=0), axis=1))) for ridxs in arom_ring_indices.values()]
                if ring_ds:
                    catpi_min_series.append(round(min(ring_ds), 2))

            for kr in pocket_key_res:
                if kr in res_heavy_idx and min_pair_dist(lig_heavy_idx, res_heavy_idx[kr], cur_lig) <= 4.0:
                    contact_counts[f"R{kr}"] += 1

            l_min, l_max = cur_lig.min(axis=0) - 4.2, cur_lig.max(axis=0) + 4.2
            mask_w = np.all((w_pts >= l_min) & (w_pts <= l_max), axis=1)
            if np.any(mask_w):
                dw = np.min(np.linalg.norm(w_pts[mask_w][:, None, :] - cur_lig[None, :, :], axis=2), axis=1)
                pocket_water_count_series.append(int(np.sum(dw <= 4.0)))
            else:
                pocket_water_count_series.append(0)

        d_d165_r169_series.append(round(min_pair_dist(d165_polar, r169_polar), 2))
        d_d165_r457_series.append(round(min_pair_dist(d165_polar, r457_polar), 2))
        d_r457_e381_series.append(round(min_pair_dist(r457_polar, e381_polar), 2))
        if 169 in protein_ca_by_res and 457 in protein_ca_by_res:
            d_r169_r457_ca_series.append(round(float(np.linalg.norm(xyz[protein_ca_by_res[169]] - xyz[protein_ca_by_res[457]])), 2))
        if 165 in protein_ca_by_res and 457 in protein_ca_by_res:
            d_d165_r457_ca_series.append(round(float(np.linalg.norm(xyz[protein_ca_by_res[165]] - xyz[protein_ca_by_res[457]])), 2))
        if ref_start_latch_ca is not None and latch_ca_idx:
            l_rmsd, _, _, _ = kabsch_rmsd(xyz[latch_ca_idx], ref_start_latch_ca)
            latch_ca_rmsd_series.append(round(l_rmsd, 3))

        for s_rn in tracked_sites:
            s_idx = res_heavy_idx.get(s_rn, [])
            if s_idx:
                s_pts = xyz[s_idx]
                s_min, s_max = s_pts.min(axis=0) - 5.2, s_pts.max(axis=0) + 5.2
                mask_sw = np.all((w_pts >= s_min) & (w_pts <= s_max), axis=1)
                if np.any(mask_sw):
                    dsw = np.min(np.linalg.norm(w_pts[mask_sw][:, None, :] - s_pts[None, :, :], axis=2), axis=1)
                    site_waters_5A_series[f"R{s_rn}"].append(int(np.sum(dsw <= 5.0)))
                else:
                    site_waters_5A_series[f"R{s_rn}"].append(0)
        if 503 in protein_ca_by_res and 356 in protein_ca_by_res:
            d_503_356_ca_series.append(round(float(np.linalg.norm(xyz[protein_ca_by_res[503]] - xyz[protein_ca_by_res[356]])), 2))

        if ref_start_mut_ca is not None and mut_local_ca_idx:
            m_rmsd, _, _, _ = kabsch_rmsd(xyz[mut_local_ca_idx], ref_start_mut_ca)
            mut_local_rmsd_series.append(round(m_rmsd, 3))
        if mut_heavy_idx:
            m_pts = xyz[mut_heavy_idx]
            m_min, m_max = m_pts.min(axis=0) - 5.2, m_pts.max(axis=0) + 5.2
            mask_mw = np.all((w_pts >= m_min) & (w_pts <= m_max), axis=1)
            if np.any(mask_mw):
                dmw = np.min(np.linalg.norm(w_pts[mask_mw][:, None, :] - m_pts[None, :, :], axis=2), axis=1)
                mut_water_5A_series.append(int(np.sum(dmw <= 5.0)))
            else:
                mut_water_5A_series.append(0)

    dt_prod = time.time() - t_prod0
    ns_per_day = (prod_ns / max(dt_prod, 0.1)) * 86400.0

    final_dir = out_dir / "final_pdbs"
    final_dir.mkdir(parents=True, exist_ok=True)
    st_fin = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
    mod_fin = app.Modeller(modeller.topology, st_fin.getPositions())
    mod_fin.deleteWater()
    ions_to_del = [r for r in mod_fin.topology.residues() if r.name.strip() in ("NA", "CL", "Na+", "Cl-", "K", "K+")]
    if ions_to_del:
        mod_fin.delete(ions_to_del)
    fin_nm = np.array([[p.x, p.y, p.z] for p in mod_fin.positions.value_in_unit(omm_unit.nanometer)], dtype=float)
    fin_orig_nm = (fin_nm - pca_shift_nm) @ R_pca + pca_mean_nm
    fin_orig_pos = [openmm.Vec3(float(x), float(y), float(z)) for x, y, z in fin_orig_nm] * omm_unit.nanometer
    final_pdb_path = final_dir / f"{job_id}_final.pdb"
    with open(final_pdb_path, "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(mod_fin.topology, fin_orig_pos, fh, keepIds=True)

    half = n_frames // 2

    def stat_half(arr: List[float]) -> Dict[str, Any]:
        if not arr:
            return {"mean_all": None, "mean_last50pct": None, "std_last50pct": None, "max": None}
        a = np.array(arr, dtype=float)
        h = a[half:]
        return {
            "mean_all": round(float(a.mean()), 3),
            "mean_last50pct": round(float(h.mean()), 3),
            "std_last50pct": round(float(h.std()), 3),
            "max": round(float(a.max()), 3),
        }

    contact_pct = {k: round(100.0 * v / n_frames, 1) for k, v in contact_counts.items()} if not is_apo else {}
    r469_sb_pct = round(100.0 * sum(1 for d in (d_r469_neg_series or d_r469_min_series) if d <= 3.5) / n_frames, 1) if not is_apo else None
    latch_165_169_pct = round(100.0 * sum(1 for d in d_d165_r169_series if d <= 3.5) / n_frames, 1)
    latch_165_457_pct = round(100.0 * sum(1 for d in d_d165_r457_series if d <= 3.5) / n_frames, 1)

    res = {
        "job_id": job_id,
        "base_job_id": base_job_id,
        "replicate": int(replicate),
        "seed": int(seed),
        "panel": job["panel"],
        "state_pdb": state_pdb,
        "receptor_id": job["receptor_id"],
        "ligand_id": lig_id,
        "role": job["role"],
        "mut_resnum": mut_resnum,
        "charge_model": actual_charge_model,
        "platform": sim.context.getPlatform().getName(),
        "total_atoms": total_atoms,
        "prod_ns": prod_ns,
        "n_frames": n_frames,
        "wall_time_s": round(time.time() - t_start, 1),
        "prod_speed_ns_per_day": round(ns_per_day, 1),
        "pe_init_kj_mol": round(float(pe_init), 1),
        "pe_min_kj_mol": round(float(pe_min), 1),
        "pe_prod_mean_kj_mol": round(float(np.mean(pe_series)), 1),
        "lig_rmsd_vs_start_A": stat_half(lig_rmsd_start_series),
        "lig_rmsd_vs_eq_A": stat_half(lig_rmsd_eq_series),
        "lig_rmsd_internal_A": stat_half(lig_rmsd_internal_series),
        "lig_com_drift_A": stat_half(lig_com_drift_series),
        "d_R469_min_A": stat_half(d_r469_min_series),
        "d_R469_neg_saltbridge_A": stat_half(d_r469_neg_series),
        "r469_saltbridge_le35A_pct": r469_sb_pct,
        "d_E381_pos_A": stat_half(d_e381_pos_series),
        "d_catpi_min_A": stat_half(catpi_min_series),
        "pocket_waters_le4A": stat_half([float(x) for x in pocket_water_count_series]),
        "pocket_contact_le4A_pct": contact_pct,
        "latch_D165_R169_min_A": stat_half(d_d165_r169_series),
        "latch_D165_R169_le35A_pct": latch_165_169_pct,
        "latch_D165_R457_min_A": stat_half(d_d165_r457_series),
        "latch_D165_R457_le35A_pct": latch_165_457_pct,
        "dist_R457_E381_min_A": stat_half(d_r457_e381_series),
        "latch_R169_R457_CA_A": stat_half(d_r169_r457_ca_series),
        "latch_D165_R457_CA_A": stat_half(d_d165_r457_ca_series),
        "latch_local_ca_rmsd_A": stat_half(latch_ca_rmsd_series),
        "mut_local_ca_rmsd_A": stat_half(mut_local_rmsd_series),
        "mut_waters_le5A": stat_half([float(x) for x in mut_water_5A_series]),
        "tracked_site_waters_le5A": {k: stat_half([float(x) for x in v]) for k, v in site_waters_5A_series.items()},
        "d_TM12_503_TM7_356_CA_A": stat_half(d_503_356_ca_series),
        "rmsd_vs_start_trace_A": lig_rmsd_start_series,
        "rmsd_vs_eq_trace_A": lig_rmsd_eq_series,
        "d_R469_neg_trace_A": d_r469_neg_series,
        "latch_D165_R457_trace_A": d_d165_r457_series,
        "latch_CA_169_457_trace_A": d_r169_r457_ca_series,
        "site_R344_waters_trace": site_waters_5A_series["R344"],
        "final_pdb": f"final_pdbs/{final_pdb_path.name}",
    }
    if is_apo:
        print(
            f"[{job_id}] DONE in {res['wall_time_s']}s ({ns_per_day:.0f} ns/day) | "
            f"D165-R169={res['latch_D165_R169_min_A']['mean_last50pct']:.2f}A ({latch_165_169_pct:.0f}%) | "
            f"D165-457={res['latch_D165_R457_min_A']['mean_last50pct']:.2f}A ({latch_165_457_pct:.0f}%) | "
            f"CA(169-457)={res['latch_R169_R457_CA_A']['mean_last50pct']:.2f}A",
            flush=True,
        )
    else:
        print(
            f"[{job_id}] DONE in {res['wall_time_s']}s ({ns_per_day:.0f} ns/day) | "
            f"RMSD_start={res['lig_rmsd_vs_start_A']['mean_last50pct']:.2f}A | "
            f"RMSD_eq={res['lig_rmsd_vs_eq_A']['mean_last50pct']:.2f}A | "
            f"COMdrift={res['lig_com_drift_A']['mean_last50pct']:.2f}A | R469_sb={r469_sb_pct:.0f}% | "
            f"R344_H2O={res['tracked_site_waters_le5A']['R344']['mean_last50pct']:.2f}",
            flush=True,
        )
    return res


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True, help="Path to openmm_bundle.tar.gz")
    ap.add_argument("--out-dir", required=True, help="Output directory (tarball written to <out-dir>.tar.gz)")
    ap.add_argument("--ns", type=float, default=10.0, help="Production ns per trajectory")
    ap.add_argument("--replicate", type=int, required=True, help="Replicate number (e.g. 2 or 3)")
    ap.add_argument("--seed", type=int, required=True, help="Random seed (e.g. 102 or 103)")
    ap.add_argument("--only-jobs", required=True, help="Comma-separated base job_ids from manifest.json")
    ap.add_argument("--charge-mode", default="am1bcc", choices=["am1bcc", "mmff94"])
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    work_extract = out_dir / "_extracted"
    if work_extract.exists():
        shutil.rmtree(work_extract)
    with tarfile.open(args.bundle, "r:gz") as tf:
        tf.extractall(work_extract)
    bundle_dir = work_extract / "openmm_bundle"
    manifest = json.loads((bundle_dir / "manifest.json").read_text(encoding="utf-8"))

    keep = [x.strip() for x in args.only_jobs.split(",") if x.strip()]
    by_id = {j["job_id"]: j for j in manifest["jobs"]}
    jobs = [by_id[jid] for jid in keep]

    results: List[Dict[str, Any]] = []
    prog_path = out_dir / "md_progress.jsonl"
    done_ids: Set[str] = set()
    if prog_path.exists():
        for line in prog_path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                rec = json.loads(line)
                results.append(rec)
                done_ids.add(rec["job_id"])

    tar_out = Path(str(out_dir) + ".tar.gz")
    tar_tmp = Path(str(out_dir) + ".tar.gz.tmp")
    t_all = time.time()

    for j in jobs:
        target_id = f"{j['job_id']}__rep{args.replicate}_s{args.seed}"
        if target_id in done_ids:
            print(f"[{target_id}] Already in md_progress.jsonl; skipping.", flush=True)
            continue
        r = run_single_md_job(
            j,
            bundle_dir,
            out_dir,
            prod_ns=args.ns,
            replicate=args.replicate,
            seed=args.seed,
            charge_mode=args.charge_mode,
        )
        results.append(r)
        with open(prog_path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(r) + "\n")

        summary = {
            "campaign": manifest["campaign"],
            "bet_id": "L-HE-003",
            "mode": "production_replicates",
            "replicate": int(args.replicate),
            "seed": int(args.seed),
            "prod_ns_per_job": args.ns,
            "jobs_completed": len(results),
            "jobs_expected": len(jobs),
            "total_wall_time_s": round(time.time() - t_all, 1),
            "results": results,
        }
        (out_dir / "openmm_md_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        # Atomic tarball replacement so --checkpoint-pull never reads a partial archive
        with tarfile.open(tar_tmp, "w:gz") as tf:
            tf.add(out_dir / "openmm_md_summary.json", arcname="openmm_md_summary.json")
            tf.add(prog_path, arcname="md_progress.jsonl")
            if (out_dir / "final_pdbs").exists():
                tf.add(out_dir / "final_pdbs", arcname="final_pdbs")
        os.replace(tar_tmp, tar_out)
        print(f"[checkpoint] Atomically updated {tar_out} ({len(results)}/{len(jobs)} jobs)", flush=True)

    print(f"\nALL {len(results)}/{len(jobs)} BET #3 REPLICATE JOBS FINISHED in {time.time() - t_all:.1f}s -> {tar_out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
