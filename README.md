# hOCTN1 (`SLC22A4`) Structural Pharmacogenetics, Non-Coding Regulation & Drug-Competition Atlas

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24634032.svg)](https://doi.org/10.5281/zenodo.24634032)

**Limitations First: Scope, Methodological Boundaries, and Non-Clinical Notice**

This open-science computational atlas integrates the `2026-09-23` cryo-EM structures of the human ergothioneine transporter `hOCTN1` (`SLC22A4`, `UniProt Q9H015`: inward-open holo `PDB 9WTX` and outward-open apo `PDB 9WTY`; *Nature Communications* 2026, `DOI 10.1038/s41467-026-77727-2`, `PMID 42875455`) with population genetics (`gnomAD v4`, `ClinVar`), cis-regulatory and splicing modeling (`GTEx v10`, Google DeepMind `AlphaGenome` / `GENCODE v46`), dual-state competitive docking (`ChEMBL 37` + FDA drugs and dietary metabolites), and `24 x 10 ns = 240 ns` explicit-solvent `OpenMM` molecular dynamics (including `n = 3` independent random-velocity replicates on four lead mechanistic systems). Six explicit boundaries apply to every claim in this repository:

1. **Strictly falsifiable wet-lab hypotheses, never clinical or dosing advice:** Every variant score, splicing prediction, and drug-competition candidate is a mechanistic hypothesis designed for experimental testing (`[3H]`/LC-MS ergothioneine uptake, minigene splicing, or cohort genotyping). Nothing in this repository constitutes medical, diagnostic, prescribing, or supplement-dosing advice.
2. **Explicit-solvent water box with outer-TM scaffold restraints, not a full lipid bilayer:** All `24 x 10 ns` `OpenMM` trajectories (`AMBER ff14SB`, `OpenFF Sage 2.2.0`, `AmberTools AM1-BCC`, `TIP3P + 0.15 M NaCl`) employ soft harmonic C-alpha restraints (`1.0 kcal/mol/A^2`) on outer transmembrane scaffold residues (`>12 A` from ligand, `>10 A` from mutant, outside cytoplasmic latch zones `160-174`, `222-234`, `452-465`) rather than an explicit `POPC` membrane bilayer, and do not model co-transported `Na+` ions or millisecond alternating-access transitions.
3. **Bimodal inward-open wild-type substrate mobility (`n = 3`):** Across three independent `10 ns` seeds (`42, 102, 103`), wild-type `9WTX` + ergothioneine (`EC50 ~ 40 uM` endogenous substrate in its cytoplasmic-release conformation) shows `RMSD_start = 3.024 +/- 1.254 A` (`2.556, 2.071, 4.444 A`), `COM drift = 2.492 +/- 1.386 A`, and `R469` salt-bridge occupancy `45.8 +/- 42.8%` (`36.5%, 92.5%, 8.5%`). For `R457S` outward-open latch simulations (`9WTY`), mutant replicates are `n = 3` compared against a single `n = 1` wild-type `9WTY` reference (`100.0%` closed, `2.788 A`).
4. **Short equilibrium MD cannot estimate anion entry barriers:** Pre-placed anionic `Furosemide` (`-1`) remained kinetically trapped on `R469+` over `10 ns` (`COM = 1.006 A`, `R469 = 90.0%`, `11.8` pocket waters), demonstrating that short equilibrium MD tests local pose retention rather than entry desolvation free energy. Anion rejection relies on the calibrated Born/electrostatic scoring function (`4/4` external anions rejected `> -4.5 kcal/mol` on `9WTY`, `Stage 0` `AUROC = 0.9052`), and rigorous binding free energies require enhanced sampling (`PMF`/`FEP`).
5. **Structural coverage and continuous kinetic ceilings:** `51/551` residues (central intracellular loop `315-334` and C-terminal tail `521-551`) are unresolved in `PDB 9WTX` and remain unscored (`52` missense variants excluded); `7` C-terminal boundary-fringe variants (`pos >= 515`) are flagged separately. Two-state structural physics separates binary impaired vs. preserved mutants (`AUROC = 0.9714`, `n = 26`), whereas continuous uptake rank correlation (`Spearman rho = 0.390`, `n = 17`) and rigid `Mebendazole` `ddG` correlation (`rho = -0.055`, `n = 10`) are modest.
6. **Static regulatory reference and LD limits:** `AlphaGenome` predicts DNA-to-RNA/splicing/chromatin effects on static reference biosamples and does not model stimulus-inducible transcription factors (for example inflammatory `RUNX1`/`NF-kB`), post-transcriptional mRNA decay, or ER trafficking. Un-finemapped marginal `5q31/IBD5` `GTEx` eQTLs yield null separation (`AUROC = 0.462`) because linkage disequilibrium tags neutral passengers.

---

## One-Command Cold Verification

**Central File:** [`verify.py`](./verify.py) (standalone offline verification oracle, zero network calls, `< 1 s` runtime, `Tier B` local reproducible certificate suite).

```bash
# Verify all offline snapshots, 4-track Stage 0 calibration controls, prospective Atlas v1,
# dual-state 9WTY/9WTX docking, 16x10ns Phase 2 MD, and 8x10ns n=3 replicate MD:
python3 verify.py --atlas-v1 --bet2-dynamics --bet3-replicates

# Confirm adversarial mutation gate rejects corrupted invariants (must exit 1):
python3 verify.py --atlas-v1 --bet2-dynamics --bet3-replicates --corrupt
```

Key verified JSON manifests and SHA-256 prefixes:
- [`data/track1_controls.json`](./data/track1_controls.json) & [`data/track2_calibration.json`](./data/track2_calibration.json) & [`data/track3_calibration.json`](./data/track3_calibration.json) & [`data/track4_calibration.json`](./data/track4_calibration.json): 4-track Stage 0 calibration controls.
- [`atlas_v1/atlas_v1_summary.json`](./atlas_v1/atlas_v1_summary.json) (`sha256: c7daf574b8c7...`): `741` missense variants, `55` non-coding `AlphaGenome` variants, `70` FDA/dietary competitive-inhibition candidates.
- [`bet2_dynamics/bet2_dynamics_summary.json`](./bet2_dynamics/bet2_dynamics_summary.json) (`sha256: 598a9c3696c3...`): dual-state `9WTY/9WTX` docking (`n = 26`, `rho = 0.9126`) + `16 x 10 ns = 160 ns` `OpenMM` MD.
- [`bet3_replicates/bet3_replicates_summary.json`](./bet3_replicates/bet3_replicates_summary.json) (`sha256: 3071169be161...`): `n = 3 x 10 ns` (`+80 ns`, `240 ns` cumulative) independent random-velocity replicates (`seeds 42, 102, 103`).

---

## In Plain Language

Ergothioneine is a diet-derived thiol antioxidant obtained mainly from mushrooms and accumulated inside human red blood cells, bone marrow, kidney, and brain via a single dedicated membrane pump: `hOCTN1` (encoded by `SLC22A4` on chromosome `5q31`). In September 2026, cryogenic electron microscopy resolved `hOCTN1` in both its outward-open resting state (`PDB 9WTY`) and its inward-open ergothioneine-bound release state (`PDB 9WTX`). That structural pair makes it possible to inspect how human genetic variants jam the transporter's rocking mechanism and how widely prescribed medications compete for the same pocket.

This atlas opens with [`verify.py`](./verify.py), which checks four positive-vs-negative calibration controls before prioritizing any uncharacterized variant or drug. Combining two-state cryo-EM geometry, `AlphaGenome` deep-learning splicing attribution, calibrated cation-pi/electrostatic docking, and `240 ns` of explicit-solvent molecular dynamics produces three main mechanistic predictions: (1) distinct human ancestries carry complementary common loss-of-function candidates (`L503F` coding at `43.0%` in non-Finnish Europeans versus intron-6 splice-donor variant `rs2304081` at `28.9%` in East Asians and TM7/TM11 variants `M344K`/`M487T` in South Asians); (2) three atomic mutation mechanisms reproduce across `n = 3` independent simulations (`R457S` outward cytoplasmic latch rupture, `Q207R` direct pocket pose disruption, and `M344K` two-fold transmembrane core water flooding); and (3) common zwitterionic and cationic drugs (`Fexofenadine`, `Ciprofloxacin`, `Cetirizine`, `Fluoxetine`, `Donepezil`) plus coffee `Trigonelline` occupy the ergothioneine pocket across inward and outward conformations, whereas hydrophilic `Metformin` is ejected by explicit water.

---

## 1. Stage 0 Calibration Across Four Experimental Tracks

Before scoring uncharacterized human variants or prospective drugs, every model was gated against independent experimental controls and permutation nulls (`10,000` shuffles):

| Track | Calibration Anchor & Dataset | Naive Baseline | Calibrated Model (0 Trained Weights) | Negative / Null Control |
| :--- | :--- | :--- | :--- | :--- |
| **Track 1: Structure & Redock** | Cryo-EM `PDB 9WTX` (`LW8` ET) + `Mebendazole` (`KD = 2.48 nM`) | Raw Vinardo Mode 1 (`6.84 A`, wrong orientation) | **`0.532 A` heavy RMSD**, `PoseBusters 28/28`, `d(R469) = 2.70 A`, `-4.985` / `-6.716 kcal/mol` | `4/4` negatives strictly worse (`-4.588` to `-3.190`: off-site `+25 A`, `+1` ET cation, Penicillin G, dodecane) |
| **Track 2: Mutagenesis** | *Nature Comm.* 2026 (`n = 18`) + human SNPs (`n = 26`, incl. `L503F`, `D165G`, `I306T`) | 1D holo pocket distance (`AUROC = 0.538`) | Two-state `9WTX + 9WTY` H-bond/latch + CTD rocker: **`AUROC = 0.9714`** (`n = 26`), **`0.9643`** (`n = 18`) | `p_perm < 0.0001`; `L503F (1.482) > I306T (0.871)`; continuous `rho = 0.390` (modest) |
| **Track 3: Drug & Decoy Enrichment** | `ChEMBL 37` (`CHEMBL2073668`) actives (`n = 12`) vs. exp inactives (`n = 10`) + decoys (`n = 19`) | Raw Vinardo (`AUROC = 0.454`, inactive anion Oxaprozin at `-7.295`) | 3D Cation-Pi + Formal Screened Coulomb + Born Desolvation: **`AUROC = 0.9052`** (`EF10% = 3.417`, `PR-AUC = 0.841`) | Exp-only `n = 22` **`AUROC = 0.9083`**, `p_perm < 0.0001`; Oxaprozin penalized to `-5.681` |
| **Track 4: Regulatory & Splicing** | `AlphaGenome` AVI vs. `GTEx v10` `SLC22A4` eQTLs (`n = 20`) + canonical splice (`n = 10`) | Exome-bait `+/-50 bp` controls (`AUROC = 0.275` splicing confounder) | Canonical splice **`AUROC = 1.0000`** (mean `Phred 28.86`); combined functional **`0.6413`** (`p = 0.0368`) | `25` deep-intronic `MAF >= 1%` (`>=300 bp`) non-eQTLs (mean `4.21`, ceiling `10.47`); marginal LD eQTLs null (`0.462`) |

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./figures/fig1_stage0_calibration_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="./figures/fig1_stage0_calibration_light.svg">
    <img alt="Stage 0 Four-Track Calibration Controls" src="./figures/fig1_stage0_calibration_light.svg" width="840">
  </picture>
  <br>
  <em><b>Figure 1: Stage 0 Four-Track Calibration</b> (adaptive: <a href="./figures/fig1_stage0_calibration_dark.svg">Dark</a> · <a href="./figures/fig1_stage0_calibration_light.svg">Light</a>). Positive-vs-negative controls across redocking, two-state mutagenesis, cation-pi/Born drug enrichment, and AlphaGenome splicing calibration.</em>
</p>

---

## 2. Structural Pharmacogenetics & `n = 3 x 10 ns` Mutant Dynamics

Two-state scoring across `741` unique human missense variants (`727` `gnomAD v4` + `14` `ClinVar`-only; `689` resolved, `52` disordered loop/C-tail unscored, `7` C-tail boundary-fringe variants flagged) identified `327` core uncharacterized high-impact alleles (`score >= 1.48`, `L503F` threshold), including `76` recurring alleles (`AC >= 5`), `45` `ClinVar VUS`, and `4` ancestry-enriched alleles currently labeled `Benign` in `ClinVar` (`M344K`, `M487T` in South Asians).

To test atomic mechanism beyond static structures, four lead systems were simulated in triplicate (`n = 3 x 10.0 ns = 30 ns` per system; independent random seeds `42, 102, 103`, `AMBER ff14SB + OpenFF Sage 2.2.0 + AM1-BCC + TIP3P 0.15 M NaCl`, `~57,400` atoms, `342-380 ns/day` on NVIDIA `L4` CUDA):

| System (PDB State) | `n` (Seeds) | `RMSD_start` (5-10 ns, A) | `COM Drift` (A) | `R469` Salt Bridge (`<=3.5 A`, %) | `D165-457` Latch (`<=3.5 A`, % / A) | `CA(R169-R457)` Gate (A) | `TM7 R344` Waters (`<=5 A`) | Replicated Atomic Mechanism |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`WT + ET`** (`9WTX`) | `3` (`42,102,103`) | `3.024 +/- 1.254` (`2.56, 2.07, 4.44`) | `2.492 +/- 1.386` | `45.8 +/- 42.8%` (`36.5, 92.5, 8.5`) | `0.0%` (inward-open) | `21.94 +/- 0.57` | **`5.67 +/- 1.04`** (`4.47, 6.26, 6.29`) | Bimodal inward-open `40 uM` release-state substrate mobility; tight TM7 hydration baseline |
| **`WT_9WTY` apo** (`9WTY`) | `1` (`42`, ref) | N/A (apo) | N/A | N/A | **`100.0%`** / **`2.788 A`** | **`10.450 A`** | `8.02` | Intact outward-open cytoplasmic salt-bridge latch (`D165-R457` & `D165-R169`) |
| **`R457S` apo** (`9WTY`, VUS) | `3` (`42,102,103`) | N/A (apo) | N/A | N/A | **`0.0 +/- 0.0%`** / **`6.379 +/- 0.387 A`** (`+3.59 A`) | **`11.993 +/- 0.097 A`** (`+1.54 A`) | `6.87 +/- 0.90` | Complete `3/3` outward-open cytoplasmic latch rupture & reproducible gate expansion |
| **`Q207R + ET`** (`9WTX`) | `3` (`42,102,103`) | **`4.579 +/- 0.064`** (`4.54, 4.55, 4.65`) | `2.279 +/- 0.077` | **`23.0 +/- 18.7%`** (`6.0, 43.0, 20.0`) | `0.0%` | `22.83 +/- 0.20` | `6.08 +/- 0.57` | Universal `3/3` cryo-pose disruption (`+1.56 A` vs WT); mean `R469` halves though replicate ranges overlap (`Q207R 43.0%` vs `WT 36.5%, 8.5%`) |
| **`M344K + ET`** (`9WTX`, SAS) | `3` (`42,102,103`) | `2.929 +/- 0.202` (`3.12, 2.96, 2.71`) | `2.397 +/- 0.135` | `82.3 +/- 19.1%` (`100, 62, 85`) | `0.0%` | `22.51 +/- 0.45` | **`11.45 +/- 1.75`** (`11.27, 13.28, 9.80`) | Intact static inward ET binding, paired with reproducible **`2.02x`** TM7 core water flooding (`+5.78 H2O`, non-overlapping ranges) |

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./figures/fig2_pharmacogenetics_n3_md_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="./figures/fig2_pharmacogenetics_n3_md_light.svg">
    <img alt="Structural Pharmacogenetics, Ancestry Burden and n=3 Mutant MD" src="./figures/fig2_pharmacogenetics_n3_md_light.svg" width="840">
  </picture>
  <br>
  <em><b>Figure 2: Structural Pharmacogenetics & n = 3 Mutant MD</b> (adaptive: <a href="./figures/fig2_pharmacogenetics_n3_md_dark.svg">Dark</a> · <a href="./figures/fig2_pharmacogenetics_n3_md_light.svg">Light</a>). Cryo-EM PDB 9WTX locus projection, ancestry-complementary allele frequencies, outward 9WTY R457S latch rupture (n = 3), and inward 9WTX R469 / TM7 water-flooding replicates (n = 3).</em>
</p>

---

## 3. `5q31` Regulatory Fine-Mapping & Non-Coding Splicing (`AlphaGenome` + `GTEx`)

Using Google DeepMind's **AlphaGenome** (`GENCODE v46` / `GRCh38`, [SLC22A4 Locus Atlas View](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:132244394-132394190&m=locus&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:K562)), we separated direct `SLC22A4` cis-regulatory drivers from `5q31/IBD5` linkage disequilibrium passengers and scored `55` rare/clinical non-coding `gnomAD` and `ClinVar` SNVs:

- **Locus fine-mapping specificity:** `rs270601` (`chr5:132321304:T>C`, intron-3 enhancer, `DNase = 1.226`, `TopGene = SLC22A4`, double-tissue sign-concordant with `GTEx` skeletal muscle `NES = -0.217` and whole blood `-0.068`, [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:132321304:T%3EC&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:K562)) and `rs162887` (`chr5:132293472:A>G`, `-922 bp` promoter, `Phred = 13.50`, `TopGene = SLC22A4`, [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:132293472:A%3EG&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:K562)) map directly to `SLC22A4`. By contrast, `rs2631363` maps cleanly to neighboring carnitine transporter `SLC22A5`, while `L503F` (`rs1050152`), `rs6860806`, `rs273917`, and `rs3792876` are `AlphaGenome`-null (`|raw| < 0.02`, confirming `L503F`'s `GTEx` eQTL signal reflects LD with upstream cis-regulatory alleles rather than a direct coding-exon transcriptional effect).
- **Ancestry-complementary East Asian splice candidate (`rs2304081`):** Among `16` prioritized non-coding variants exceeding the `10.47` deep-intronic negative ceiling (`11` confirmed via `score_variant`), **`rs2304081` (`chr5:132331855:G>A`, `c.1046+5G>A`)** carries `AVI Phred = 24.66`, `SPLICE_JUNCTIONS = 2.67`, and signed `SLC22A4 RNA_SEQ = -0.203` ([Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:132331855:G%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:DNASE,section:CHIP_TF&f=BIOSAMPLE_NAME:K562) · [Track Predictions](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr5:132331855:G%3EA&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ,section:DNASE,section:CHIP_TF&scores=chr5:132331855:G%3EA:SPLICE_JUNCTIONS:junction_UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000197208.6:132331850:132334717,chr5:132331855:G%3EA:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000197208.6:0:0,chr5:132331855:G%3EA:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000072682.20:0:0,chr5:132331855:G%3EA:CHIP_TF:CL:0000062%20TF%20ChIP-seq%20CTCF:Unstranded:None:None:None&i=chr5:132294393-132344190)). Though labeled `Benign` in `ClinVar` due to high frequency, `rs2304081` reaches **`28.93%` allele frequency (`5,927` homozygotes globally)** in East Asians, precisely where European `L503F` is nearly absent (`0.12%`).
- **Rare clinical VUS and synonymous splice hits:** Exon-1 donor VUS `c.393+1G>A` (`Phred 33.36`, `RNA -1.34`, [Track Predictions](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr5:132295010:G%3EA&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ,section:DNASE,section:CHIP_TF&scores=chr5:132295010:G%3EA:SPLICE_JUNCTIONS:junction_UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000197208.6:132295009:132312160,chr5:132295010:G%3EA:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000197208.6:0:0,chr5:132295010:G%3EA:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000072682.20:0:0,chr5:132295010:G%3EA:CHIP_TF:CL:0000062%20TF%20ChIP-seq%20CTCF:Unstranded:None:None:None&i=chr5:132294393-132344190)), unannotated synonymous exon-1 terminal `c.393G>A` (`Phred 30.90`, `RNA -1.15`, [Track Predictions](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr5:132295009:G%3EA&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ,section:DNASE,section:CHIP_TF&scores=chr5:132295009:G%3EA:SPLICE_JUNCTIONS:junction_UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000197208.6:132295009:132312160,chr5:132295009:G%3EA:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000197208.6:0:0,chr5:132295009:G%3EA:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000072682.20:0:0,chr5:132295009:G%3EA:CHIP_TF:CL:0000062%20TF%20ChIP-seq%20CTCF:Unstranded:None:None:None&i=chr5:132294393-132344190)), and cryptic-acceptor-activating VUS `c.1445-11G>A` (`Phred 22.52`, `SplJ = 7.72`, [Track Predictions](https://deepmind.google.com/science/alphagenome/atlas/track-predictions?q=chr5:132340554:G%3EA&m=variant&lItems=avi,section:SPLICE_JUNCTIONS,section:RNA_SEQ,section:DNASE,section:CHIP_TF&scores=chr5:132340554:G%3EA:SPLICE_JUNCTIONS:junction_UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000197208.6:132336000:132340564,chr5:132340554:G%3EA:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000197208.6:0:0,chr5:132340554:G%3EA:RNA_SEQ:UBERON:0013756%20gtex%20Whole_Blood%20polyA%20plus%20RNA-seq:Unstranded:ENSG00000072682.20:0:0,chr5:132340554:G%3EA:CHIP_TF:CL:0000062%20TF%20ChIP-seq%20CTCF:Unstranded:None:None:None&i=chr5:132294393-132344190)).

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./figures/fig3_5q31_alphagenome_regulatory_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="./figures/fig3_5q31_alphagenome_regulatory_light.svg">
    <img alt="5q31 SLC22A4 AlphaGenome Regulatory Fine-Mapping and Splicing Atlas" src="./figures/fig3_5q31_alphagenome_regulatory_light.svg" width="840">
  </picture>
  <br>
  <em><b>Figure 3: 5q31 Cis-Regulatory Fine-Mapping & Non-Coding Splicing Atlas</b> (adaptive: <a href="./figures/fig3_5q31_alphagenome_regulatory_dark.svg">Dark</a> · <a href="./figures/fig3_5q31_alphagenome_regulatory_light.svg">Light</a>). Separation of direct SLC22A4 regulatory anchors from SLC22A5 and LD passengers, alongside novel splicing hits above the 10.47 negative ceiling.</em>
</p>

---

## 4. Dual-State `9WTY/9WTX` Drug Competition & Explicit-Solvent MD

Screening `70` FDA-approved drugs and dietary metabolites on `9WTX` (`0` overlap with the `41` Track 3 calibration compounds) yielded `27` `PoseBusters`-valid (`22/22`) candidates `<= -7.5 kcal/mol` (`3` strained poses filtered out). Extending the top `26`-compound panel to outward-open `PDB 9WTY` (`pH 7.4`, `R469-E381` tightened from `14.46 A` to `12.82 A`) rejected **`4/4` external anions `> -4.5 kcal/mol`** (`Methotrexate -1.76`, `Furosemide -3.56`, `Penicillin G -3.69`, `Atorvastatin -4.02`) and gave cross-state `Spearman rho = 0.9126`.

Ten `WT` ligand complexes (`10 ns` each, `AM1-BCC`, explicit `TIP3P`) resolved three distinct binding mechanisms plus one explicit-water false-positive rejection:
- **Bipolar zwitterionic pocket plugs (`R469 = 100%`):** `Fexofenadine` (`#1` on both `9WTX -12.36` and `9WTY -10.37`, `ddE = -1.99`, `Inward_9WTX_Preferred`) locked all `11/11` cryo-EM pocket residues (`62-100%` occupancy, `COM = 2.05 A`) and desolvated the pocket to `4.15` waters. Coffee-derived `Trigonelline` (`-9.10/-7.56`) locked `R469` in `100%` of frames (`COM = 1.95 A`, `F239 96.0%`, `Y211 94.5%`).
- **Cationic `E381`/aromatic-cage blockers (`R469 = 0%`):** `Fluoxetine` (`-11.58/-7.99`, inward-selective) formed a `100%` salt bridge to `E381` (`2.70 A`) inside the `F239/F441/Y445/Y356` cage (`COM = 2.30 A`). `Donepezil` (`-9.55/-8.74`) maintained `3.33 A` cation-pi stacking (`COM = 1.82 A`).
- **Explicit-water stress test & caveat:** Hydrophilic `Metformin` (`-7.79/-7.31` rigid docking) was cleanly **ejected by explicit `TIP3P` water** (`COM = 7.31 A`, `RMSD_eq = 7.50 A`). Conversely, pre-placed anionic `Furosemide` remained kinetically trapped on `R469+` (`COM = 1.01 A`, `11.8` waters), bounding what short equilibrium MD can discriminate.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="./figures/fig4_dualstate_drug_competition_md_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="./figures/fig4_dualstate_drug_competition_md_light.svg">
    <img alt="Dual-State 9WTY/9WTX Drug Competition and 10 ns Explicit-Solvent MD Validation" src="./figures/fig4_dualstate_drug_competition_md_light.svg" width="840">
  </picture>
  <br>
  <em><b>Figure 4: Dual-State Drug Competition & Explicit-Solvent MD</b> (adaptive: <a href="./figures/fig4_dualstate_drug_competition_md_dark.svg">Dark</a> · <a href="./figures/fig4_dualstate_drug_competition_md_light.svg">Light</a>). Cross-state binding affinity (rho = 0.9126, 4/4 anions rejected) and 10 ns explicit-water dynamic retention showing Fexofenadine/Trigonelline/Fluoxetine anchoring versus Metformin water ejection.</em>
</p>

---

## 5. Wet-Lab Experimental Priority Table (1-Page Actionable Bench Panel)

All targets below are ordered for direct falsification in HEK293-hOCTN1 `[3H]`-ET / LC-MS uptake assays, `SLC22A4` minigene splicing reporters, and population cohort genotyping (such as the Singapore `PROMETHEUS` healthy-ageing ergothioneine study `NCT07451496` and `NCT04257201`).

### A. Coding Mutagenesis & Trafficking Panel (`HEK293-hOCTN1 [3H]-ET / LC-MS Uptake + Surface Biotinylation`)

| Priority | Variant (GRCh38 / ID) | Domain & Population Burden | 2-State Score / `n=3` MD Finding | Falsifiable Experimental Prediction |
| :---: | :--- | :--- | :--- | :--- |
| **P1** | **`p.Arg457Ser` (`R457S`)**<br>`ClinVar 3694779` (`VUS`) | TM10 cytoplasmic latch (`D165-R169-R457`) | Score `8.45`; `9WTY` MD (`n=3`): `D165-457` **`0.0%` (`6.38 A`)**, gate **`+1.54 A`** | Severe reduction in ET `Vmax` (resembling `D165G`) via destabilization of the outward-open cytoplasmic gate |
| **P2** | **`p.Gln207Arg` (`Q207R`)**<br>`chr5:132313736:A>G` (`rs1470613805`) | TM4 direct pocket (`d_ET = 3.36 A`) | Score `3.25`; `9WTX` MD (`n=3`): **`RMSD 4.58 +/- 0.06 A`**, `R469 23.0 +/- 18.7%` | Elevated ET `Km` / reduced uptake (`< 30%` WT, mirroring `Q207A 23.8%`) from electrostatic clash with ET quaternary amine |
| **P3** | **`p.Met344Lys` (`M344K`)**<br>`chr5:132331835:T>A` (`rs567645504`) | TM7 core; **`SAS AF = 0.66%` (`9` hom)**, `ClinVar Benign` | Score `5.90`; `9WTX` MD (`n=3`): **`2.02x` TM7 water flooding (`11.45` vs `5.67`)**, intact inward ET | Reduced surface trafficking or alternating-access turnover (allosteric defect despite intact static ET pocket) |
| **P4** | **`p.Met487Thr` (`M487T`)**<br>`chr5:132340580:T>C` (`rs557926964`) | TM11 CTD rocker; **`SAS AF = 1.08%` (`12` hom)**, `ClinVar Benign` | Score `3.10` (`CTD_Allosteric_Rocker`) | Hypomorphic South Asian allele paired with `M344K` (`1.74%` combined; `2.22%` total non-`L503F` SAS high-impact coding burden) |
| **P5** | **`p.Arg227His` (`R227H`)**<br>`chr5:132322211:G>A` (`rs143140136`) | ICL2 cytoplasmic latch; `AC = 1,211` (`3` hom), `ClinVar VUS` | Score `3.92` (`TwoState_SaltBridge_Latch`) | Moderate-to-severe turnover loss via ICL2 gating interface disruption |
| **P6** | **`p.Thr88Pro` (`T88P`)**<br>`chr5:132294878:A>C` (`rs765948801`) | ECD loop 1; **`FIN AF = 1.33%`** (`AC = 1,290`) | Score `2.52` (`TwoState_HBond_Network`) | ECD folding/glycosylation or surface-trafficking shift testable via surface biotinylation + uptake |
| **P7** | **`p.Asn32Ser` / `p.Phe357Ser` / `p.Ile502Thr`** | Pocket `N32`/`F357` (`VUS`/rare) & TM12 `L503`-neighbor `I502T` (`VUS`, `AC=40`) | Scores `2.43` / `4.06` / `3.99` | Direct pocket (`N32S`, `F357S`) and `L503F`-like allosteric (`I502T`) kinetic controls alongside `WT`, `I306T`, `L503F`, `R469A` |

### B. Splicing Minigene & Cohort Genotyping Panel (`PROMETHEUS NCT07451496` Stratification)

| Priority | Variant (GRCh38 / HGVS / rsID) | Population / ClinVar Context | `AlphaGenome` Quantitative Prediction | Falsifiable Experimental Assay |
| :---: | :--- | :--- | :--- | :--- |
| **S1** | **`chr5:132331855:G>A`**<br>`c.1046+5G>A` (`rs2304081`) | **`EAS AF = 28.93%` (`5,927` hom)**; `ClinVar Benign` | `AVI Phred = 24.66`, `SplJ = 2.67`, `SLC22A4 RNA = -0.203` | Exon 6 minigene RT-PCR + whole-blood `SLC22A4` isoform/ET-level stratification in East Asian `NCT07451496` participants |
| **S2** | **`chr5:132295010:G>A`**<br>`c.393+1G>A` (`rs1304248566`) | `AC = 5`; `ClinVar VUS` | `AVI Phred = 33.36`, `SplJ = 5.04`, `SLC22A4 RNA = -1.340` | Exon 1 donor-loss minigene positive control (severe intron-1 retention / NMD) |
| **S3** | **`chr5:132295009:G>A`**<br>`c.393G>A` (`rs751992452`) | `AC = 13`; synonymous, not in `ClinVar` | `AVI Phred = 30.90`, `SplJ = 4.04`, `SLC22A4 RNA = -1.149` | Tests hidden splice disruption at the terminal nucleotide of exon 1 despite zero amino-acid change |
| **S4** | **`chr5:132340554:G>A`**<br>`c.1445-11G>A` (`rs367641793`) | `AC = 60` (`AFR`-enriched); `ClinVar VUS` | `AVI Phred = 22.52`, **`SplJ = 7.72`**, `SplUsage = 0.78` | Exon 9 cryptic 3' acceptor activation minigene assay |
| **S5** | **`rs270601` (`chr5:132321304:T>C`) & `rs162887` (`chr5:132293472:A>G`)** | Common `5q31` `GTEx` eQTLs (`p ~ 1e-17`) | `TopGene = SLC22A4`, `DNase = 1.226` / `Phred = 13.50` | Luciferase / CRISPRi enhancer validation paired against `L503F` (`rs1050152`, LD passenger control) |

### C. Competitive `hOCTN1` Inhibition `IC50` & Explicit-Water Counter-Screen Panel (`HEK293-hOCTN1 + [3H]-ET`)

| Priority | Compound (Class / Charge at pH 7.4) | `9WTX` / `9WTY` Score (kcal/mol) | `10 ns` Explicit-Solvent MD Behavior | Experimental Role & Kinetic Test |
| :---: | :--- | :---: | :--- | :--- |
| **D1** | **`Fexofenadine`** (Antihistamine, zwitterion `0`) | **`-12.36` / `-10.37`** (`PB 22/22`) | **`11/11` pocket residues**, `R469 100%`, `4.15 H2O`, `COM 2.05 A` | Lead dual-state bipolar pocket blocker; test competitive `IC50` at intestinal/hepatic lumen concentrations (`1-100 uM`) |
| **D2** | **`Trigonelline`** (Coffee alkaloid, zwitterion `0`) | **`-9.10` / `-7.56`** (`PB 22/22`) | **`R469 100%`**, `F239 96.0%`, `Y211 94.5%`, `COM 1.95 A` | Lead dietary-ergothioneine competition control (distinguish substrate vs. competitive inhibitor) |
| **D3** | **`Fluoxetine`** (SSRI, cation `+1`) | **`-11.58` / `-7.99`** (`PB 22/22`) | **`E381 100%` (`2.70 A`)**, `F239/F441 99-100%`, `R469 0%` | Tests inward-selective `E381`/aromatic-cage inhibition mode (`+` `Duloxetine -9.94/-9.31`) |
| **D4** | **`Ciprofloxacin` & `Cetirizine`** (Zwitterions `0`) | **`-9.80/-10.04`** & **`-10.35/-9.75`** (`PB 22/22`) | Dual-state balanced `R469` + aromatic-cage poses (`9WTY` top-3) | High-lumen-exposure antimicrobial / antihistamine dual-state blockers |
| **D5** | **`Donepezil` & `Sitagliptin`** (Cations `+1`) | **`-9.55/-8.74`** & **`-9.15/-8.88`** (`PB 22/22`) | `Donepezil`: `3.33 A` cat-pi (`COM 1.82 A`); `Sitagliptin`: `d(E381) 2.77 A` on `9WTY` | Older-adult polypharmacy gene-by-drug interaction candidates |
| **D6** | **`Flubendazole`** (Benzimidazole, neutral `0`) | `-6.71` / `-6.37` (`~ Mebendazole`) | More mobile than `MBZ` (`RMSD_eq 5.29 A`, `13.9 H2O`) | SAR test alongside positive control `Mebendazole` (`KD = 2.48 nM`) |
| **D7** | **`Metformin` (`+1`) & `Furosemide` (`-1`)** | `-7.79/-7.31` & `-3.42/-3.56` | `Metformin` **water-ejected (`7.31 A`)**; `Furosemide` anion control | Explicit-water falsification counter-screens (predict weak/no competitive inhibition at physiologic uM levels) |

---

## Repository Structure

```text
.
├── verify.py                          # Central offline verifier (--atlas-v1 --bet2-dynamics --bet3-replicates, --corrupt rc=1)
├── PROOFER_v19_HOCTN1_DOSSIER.pdf     # 21-page illustrated monochrome scientific dossier (sha256: 64bfe1e36ee9...)
├── data/                              # Track 1-4 calibration cohorts & calibrated metrics
├── raw_snapshots/                     # Frozen offline PDB 9WTX/9WTY, UniProt, gnomAD v4, ClinVar, GTEx v10, ChEMBL 37 snapshots
├── atlas_v1/                          # Module A (741 missense), Module B (AlphaGenome), Module C (70 drugs/dietary)
├── bet2_dynamics/                     # Dual-state 9WTY/9WTX docking (n=26) + 16x10ns OpenMM MD + un-rotated final_pdbs/
├── bet3_replicates/                   # 8x10ns independent random-velocity replicates (rep2 s102, rep3 s103) + n=3 summary & final_pdbs/
├── figures/                           # Dual-theme Light/Dark SVG + 2400px PNG figures (Figs 1-4)
└── SHA256SUMS.txt                     # SHA-256 integrity manifest for all packaged artifacts
```

---

## Attribution & Primary Data Sources

- **Cryo-EM Structures & Mutagenesis:** RCSB `PDB 9WTX` & `PDB 9WTY` (released `2026-09-23`); *Nature Communications* 2026 (`DOI 10.1038/s41467-026-77727-2`, `PMID 42875455`, `PMCID PMC13669368`).
- **Genomics & Regulation:** `gnomAD v4` (`ENSG00000197208`), `ClinVar`, `GTEx v10`, `GENCODE v46`, and Google DeepMind **AlphaGenome** (`https://deepmind.google.com/science/alphagenome/atlas`).
- **Pharmacology & Clinical Context:** `ChEMBL 37` (`CHEMBL2073668`), `PubChem`, `ClinicalTrials.gov` (`NCT07451496`, `NCT04257201`).
- **Software Stack:** `AutoDock Vina 1.2.5` (`Vinardo`), `RDKit`, `Meeko`, `PoseBusters`, `OpenMM 8.1+`, `OpenFF Toolkit` / `Sage 2.2.0`, `AmberTools` (`AM1-BCC`).

Engineered and verified by **we\*** (`PROOFER` powered by Gemini + `@mizopl`) · https://github.com/mizopl/we-star
