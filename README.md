# hOCTN1 (`SLC22A4`) Structural Pharmacogenetics, Non-Coding Regulation & Drug-Competition Atlas

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24634032.svg)](https://doi.org/10.5281/zenodo.24634032)

## Limitations First

This computational atlas combines the `2026-09-23` cryo-EM structures of human `hOCTN1` (`SLC22A4`, `UniProt Q9H015`: inward-open holo `PDB 9WTX`, outward-open apo `PDB 9WTY`; *Nature Communications* 2026, `DOI 10.1038/s41467-026-77727-2`, `PMID 42875455`) with `gnomAD v4`, `ClinVar`, `GTEx v10`, `AlphaGenome` (`GENCODE v46`), `ChEMBL 37` docking, and `24 x 10 ns` explicit-solvent `OpenMM` MD. Seven boundaries govern every result:

1. **Bench hypotheses only, not clinical advice:** All scores, splicing calls, and drug hits are for experimental testing (`[3H]`/LC-MS ergothioneine uptake, minigene RT-PCR, genotyping), never medical or dosing advice.
2. **In-sample heuristics on Tracks 2-3 (no held-out split):** Track 2 (`AUROC = 0.9714`, `n = 26` mutants) uses `17` hand-chosen weights tuned on those `26` variants; Track 3 (`AUROC = 0.9052`, `n = 41` ChEMBL compounds, `12` positives) uses `8` electrostatic/Born constants tuned on that same cohort. Neither track was cross-validated or evaluated on a held-out split.
3. **Water box with scaffold restraints, no `POPC` bilayer, short `24 x 10 ns` MD:** Trajectories (`AMBER ff14SB`, `OpenFF Sage 2.2.0`, `AM1-BCC`, `TIP3P + 0.15 M NaCl`) apply `1.0 kcal/mol/A^2` C-alpha restraints to outer TM scaffold residues rather than an explicit `POPC` bilayer, omit co-transported `Na+`, and cannot sample millisecond alternating access. `M344K` TM7 hydration requires explicit-membrane confirmation.
4. **Bimodal `n = 3` WT mobility & `n = 1` outward WT reference:** Across three seeds (`42, 102, 103`), WT `9WTX` + ergothioneine (`EC50 ~ 40 uM` release state) gives `RMSD_start = 3.024 +/- 1.254 A`, `COM = 2.492 +/- 1.386 A`, and `R469` salt bridge `45.8 +/- 42.8%` (`36.5%, 92.5%, 8.5%`), overlapping `Q207R` (`23.0 +/- 18.7%`). Outward `R457S` (`n = 3`) is compared against `n = 1` WT `9WTY` (`100.0%`, `2.788 A`).
5. **Short equilibrium MD cannot measure anion entry barriers:** Pre-placed anionic `Furosemide` (`-1`) stayed kinetically trapped on `R469+` (`COM = 1.006 A`, `90.0%`, `11.8` waters). Anion rejection relies on the in-sample Born/electrostatic score (`4/4` external anions `> -4.5 kcal/mol` on `9WTY`); quantitative affinities require `PMF`/`FEP`.
6. **Unresolved regions & modest continuous ceilings:** `51/551` residues (loop `315-334`, C-tail `521-551`) are unresolved in `9WTX` (`52` missense unscored; `7` C-tail fringe variants `pos >= 515` flagged). Continuous uptake (`rho = 0.390`, `n = 17`) and rigid `Mebendazole` `ddG` (`rho = -0.055`, `n = 10`) correlations are modest.
7. **Static `AlphaGenome` reference & LD limits:** `AlphaGenome` evaluates static biosamples without inducible TFs (`RUNX1`/`NF-kB`), mRNA decay, or ER trafficking. Un-finemapped marginal `5q31/IBD5` `GTEx` eQTLs give null separation (`AUROC = 0.462`) from LD.

---

## Overview & Stored Data Verification

`hOCTN1` (`SLC22A4`, `5q31`) concentrates dietary ergothioneine in red blood cells, bone marrow, kidney, and brain. Pairing outward `PDB 9WTY` and inward `PDB 9WTX` with `AlphaGenome` splicing, cation-pi/Born docking, and `24 x 10 ns` water-box MD yields three testable bench hypotheses: ancestry-complementary loss-of-function candidates (`L503F` in Europeans vs. `rs2304081` in East Asians and `M344K`/`M487T` in South Asians), three distinct `n = 3` mutant perturbations, and drug/dietary pocket retention (`Fexofenadine`, `Fluoxetine`, `Donepezil`, `Trigonelline`) vs. `Metformin` water ejection.

[`verify.py`](./verify.py) checks internal consistency between stored CSV/JSON tables and frozen snapshots (`< 1 s`, offline); it **does not re-run OpenMM MD, AutoDock Vina, or AlphaGenome**, and data consistency checks do not establish biological validity:

```bash
python3 verify.py --atlas-v1 --bet2-dynamics --bet3-replicates
```

Directories: [`data/`](./data/), [`atlas_v1/`](./atlas_v1/), [`bet2_dynamics/`](./bet2_dynamics/), [`bet3_replicates/`](./bet3_replicates/).

---

## 1. In-Sample Calibration

Four in-sample cohorts were checked against `10,000`-shuffle nulls (full table & MD setup in [`docs/METHODS_AND_LINKS.md`](./docs/METHODS_AND_LINKS.md); [Figure 1 Light](./figures/fig1_stage0_calibration_light.svg) | [Dark](./figures/fig1_stage0_calibration_dark.svg)):

- **Track 1 (Redock):** `9WTX` ergothioneine `0.532 A` heavy RMSD (`PoseBusters 28/28`, `d(R469) = 2.70 A`, vs. raw Vinardo `6.84 A`); `4/4` negatives worse (`-4.588` to `-3.190` vs. `-4.985` / `-6.716 kcal/mol`).
- **Track 2 (Mutagenesis, in-sample):** Two-state heuristic `AUROC = 0.9714` (`n = 26`, `p_perm < 0.0001`; `0.9643`, `n = 18`) vs. `0.538` 1D distance; continuous `rho = 0.390` (`n = 17`).
- **Track 3 (ChEMBL 37, in-sample):** Cation-pi/Coulomb/Born `AUROC = 0.9052` (`n = 41`, `12` positives; `0.9083` exp-only `n = 22`) vs. `0.454` raw Vinardo.
- **Track 4 (Regulation):** `AlphaGenome` canonical splice `AUROC = 1.0000` (mean `Phred 28.86`) vs. `25` deep-intronic non-eQTLs (ceiling `10.47`); marginal LD eQTLs null (`0.462`).

---

## 2. Pharmacogenetics & Triplicate MD Replicates

Two-state scoring across `741` human missense variants (`727` `gnomAD v4` + `14` `ClinVar`-only; `689` resolved, `52` disordered unscored) flagged `327` uncharacterized high-impact alleles (`score >= 1.48`, `L503F` cutoff), including `76` recurring (`AC >= 5`), `45` `ClinVar VUS`, and South Asian `ClinVar Benign` alleles `M344K` (`0.66%`) and `M487T` (`1.08%`). Four lead systems were simulated in triplicate (`n = 3 x 10 ns`, seeds `42, 102, 103`):

| System (PDB) | `n` | `RMSD_start` (A) | `COM` (A) | `R469` (`<=3.5 A`) | `D165-457` (`<=3.5 A` / A) | `CA(169-457)` (A) | `TM7 R344` H2O | Replicated Mechanism |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`WT + ET`** (`9WTX`) | `3` | `3.024 +/- 1.254` | `2.492 +/- 1.386` | `45.8 +/- 42.8%` | `0.0%` | `21.94 +/- 0.57` | `5.67 +/- 1.04` | Bimodal `40 uM` release mobility; tight TM7 baseline |
| **`WT_9WTY`** (`9WTY`) | `1` | N/A | N/A | N/A | `100.0%` / `2.788 A` | `10.450 A` | `8.02` | Intact outward cytoplasmic latch (`n = 1` ref) |
| **`R457S`** (`9WTY`) | `3` | N/A | N/A | N/A | `0.0%` / `6.379 +/- 0.387 A` | `11.993 +/- 0.097 A` | `6.87 +/- 0.90` | `3/3` outward latch rupture (`+3.59 A`) & gate opening |
| **`Q207R + ET`** (`9WTX`) | `3` | `4.579 +/- 0.064` | `2.279 +/- 0.077` | `23.0 +/- 18.7%` | `0.0%` | `22.83 +/- 0.20` | `6.08 +/- 0.57` | `3/3` pose disruption (`+1.56 A`); `R469` overlaps WT |
| **`M344K + ET`** (`9WTX`) | `3` | `2.929 +/- 0.202` | `2.397 +/- 0.135` | `82.3 +/- 19.1%` | `0.0%` | `22.51 +/- 0.45` | `11.45 +/- 1.75` | Intact ET pose; `2.02x` TM7 water entry (needs `POPC`) |

![Structural Pharmacogenetics and n=3 Mutant MD](./figures/fig2_pharmacogenetics_n3_md_light.svg)

*Figure 2: Structural pharmacogenetics & `n = 3` mutant MD ([Light](./figures/fig2_pharmacogenetics_n3_md_light.svg) | [Dark](./figures/fig2_pharmacogenetics_n3_md_dark.svg)).*

---

## 3. Non-Coding Regulation & Dual-State Dynamics

**`5q31` Splicing & Fine-Mapping** (`55` non-coding SNVs; [Figure 3 Light](./figures/fig3_5q31_alphagenome_regulatory_light.svg) | [Dark](./figures/fig3_5q31_alphagenome_regulatory_dark.svg); direct AlphaGenome Atlas & Track Predictions links in [`docs/METHODS_AND_LINKS.md`](./docs/METHODS_AND_LINKS.md)):
- `rs270601` (intron-3 enhancer, `DNase = 1.226`, sign-concordant with `GTEx` muscle `-0.217` and blood `-0.068`) and `rs162887` (`-922 bp` promoter, `Phred = 13.50`) map directly to `SLC22A4`; `rs2631363` maps to `SLC22A5`, and `L503F` (`rs1050152`) is `AlphaGenome`-null (`|raw| < 0.02`, LD passenger).
- Intron-6 donor candidate **`rs2304081`** (`c.1046+5G>A`, `AVI Phred = 24.66`, `SplJ = 2.67`, `RNA = -0.203`) reaches `28.93%` AF in East Asians (`5,927` homozygotes), where European `L503F` (`43.0%` NFE) is `0.12%`. Rare hits above the `10.47` null ceiling include VUS `c.393+1G>A` (`Phred 33.36`), synonymous `c.393G>A` (`Phred 30.90`), and cryptic-acceptor VUS `c.1445-11G>A` (`Phred 22.52`, `SplJ = 7.72`).

**Dual-State `9WTY/9WTX` Drug Competition & `10 ns` MD** ([Figure 4 Light](./figures/fig4_dualstate_drug_competition_md_light.svg) | [Dark](./figures/fig4_dualstate_drug_competition_md_dark.svg)):
- Screening `70` FDA drugs and dietary metabolites on `9WTX` (`0` overlap with Track 3) gave `27` `PoseBusters`-valid (`22/22`) hits `<= -7.5 kcal/mol`. Cross-docking the top `26` onto `9WTY` (`pH 7.4`) rejected `4/4` external anions `> -4.5 kcal/mol` (`Methotrexate`, `Furosemide`, `Penicillin G`, `Atorvastatin`) with cross-state `Spearman rho = 0.9126`.
- Across ten `10 ns` WT water-box runs, zwitterions `Fexofenadine` (`-12.36/-10.37`, `11/11` pocket contacts, `COM 2.05 A`) and coffee `Trigonelline` (`-9.10/-7.56`, `COM 1.95 A`) locked `R469` (`100%`), while cations `Fluoxetine` (`-11.58/-7.99`, `E381 100%`) and `Donepezil` (`-9.55/-8.74`, `COM 1.82 A`) occupied the aromatic cage. Hydrophilic `Metformin` (`-7.79/-7.31`) was ejected into bulk water (`COM 7.31 A`), whereas pre-placed `Furosemide` remained kinetically trapped on `R469+` (Limitation #5).

---

## 4. Top-5 Experimental Bench Summary

Top five falsifiable priorities across coding, splicing, and drug competition (complete 19-entry P1-P7, S1-S5, D1-D7 panel in [`docs/WET_LAB_PANEL.md`](./docs/WET_LAB_PANEL.md)):

| Rank | Target | Context | Key Signal | Primary Bench Assay |
| :---: | :--- | :--- | :--- | :--- |
| **1** | **`R457S`** (`ClinVar VUS`) | TM10 cytoplasmic latch | Score `8.45`; `9WTY` `n = 3` latch `0.0%` (`6.38 A`), gate `+1.54 A` | `HEK293-hOCTN1` `[3H]`-ET `Vmax` + biotinylation |
| **2** | **`Q207R`** (`rs1470613805`) | TM4 direct pocket (`3.36 A`) | Score `3.25`; `9WTX` `n = 3` `RMSD 4.58 +/- 0.06 A` | `[3H]`-ET `Km` / uptake (`< 30%` WT) |
| **3** | **`M344K`** (`rs567645504`) | TM7 (`SAS AF = 0.66%`, `9` hom) | Score `5.90`; `2.02x` TM7 water entry (`11.45` vs. `5.67`) | Surface trafficking + turnover assay |
| **4** | **`rs2304081`** (`c.1046+5G>A`) | Intron-6 (`EAS AF = 28.93%`) | `AlphaGenome Phred 24.66`, `SplJ 2.67`, `RNA -0.203` | Exon-6 minigene RT-PCR + `NCT07451496` genotyping |
| **5** | **`Fexofenadine` / `Trigonelline` vs. `Metformin`** | Drugs / dietary + control | `R469 100%` (`COM ~2.0 A`) vs. `Metformin` ejected (`7.31 A`) | Competitive `[3H]`-ET `IC50` (`1-100 uM`) |

---

## Primary Sources & Software

`PDB 9WTX`/`9WTY` (`DOI 10.1038/s41467-026-77727-2`, `PMID 42875455`), `gnomAD v4`, `ClinVar`, `GTEx v10`, `GENCODE v46`, `AlphaGenome`, `ChEMBL 37` (`CHEMBL2073668`), `PubChem`, `NCT07451496`, `NCT04257201`; `AutoDock Vina 1.2.5`, `RDKit`, `Meeko`, `PoseBusters`, `OpenMM 8.1+`, `OpenFF Sage 2.2.0`, `AmberTools`.

Independent computational hypothesis atlas: **we\*** (`@mizopl` + Gemini), https://github.com/mizopl/we-star
