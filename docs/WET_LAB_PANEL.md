# Experimental Priority Panel (`hOCTN1` / `SLC22A4`)

All targets below are computational hypotheses ordered for direct falsification in HEK293-hOCTN1 `[3H]`-ergothioneine (`[3H]`-ET) / LC-MS uptake assays, `SLC22A4` minigene splicing reporters, and population cohort genotyping (such as the Singapore `PROMETHEUS` healthy-ageing ergothioneine study `NCT07451496` and `NCT04257201`). None of these entries represent clinical, diagnostic, or supplement-dosing advice.

## A. Coding Mutagenesis & Trafficking Panel (`HEK293-hOCTN1 [3H]-ET / LC-MS Uptake + Surface Biotinylation`)

| Priority | Variant (GRCh38 / ID) | Domain & Population Burden | 2-State Score / `n = 3` MD Finding | Falsifiable Experimental Prediction |
| :---: | :--- | :--- | :--- | :--- |
| **P1** | **`p.Arg457Ser` (`R457S`)**<br>`ClinVar 3694779` (`VUS`) | TM10 cytoplasmic latch (`D165-R169-R457`) | Score `8.45`; `9WTY` MD (`n = 3`): `D165-457` **`0.0%` (`6.38 A`)**, gate **`+1.54 A`** (vs. `n = 1` WT `9WTY`) | Severe reduction in ET `Vmax` (resembling `D165G`) via destabilization of the outward-open cytoplasmic gate |
| **P2** | **`p.Gln207Arg` (`Q207R`)**<br>`chr5:132313736:A>G` (`rs1470613805`) | TM4 direct pocket (`d_ET = 3.36 A`) | Score `3.25`; `9WTX` MD (`n = 3`): **`RMSD 4.58 +/- 0.06 A`**, `R469 23.0 +/- 18.7%` (overlaps WT `45.8 +/- 42.8%`) | Elevated ET `Km` / reduced uptake (`< 30%` WT, mirroring `Q207A 23.8%`) from electrostatic clash with ET quaternary amine |
| **P3** | **`p.Met344Lys` (`M344K`)**<br>`chr5:132331835:T>A` (`rs567645504`) | TM7 core; **`SAS AF = 0.66%` (`9` hom)**, `ClinVar Benign` | Score `5.90`; `9WTX` MD (`n = 3`): **`2.02x` TM7 water flooding (`11.45` vs. `5.67`)**, intact inward ET (water-box MD; needs POPC confirmation) | Reduced surface trafficking or alternating-access turnover (allosteric defect despite intact static ET pocket) |
| **P4** | **`p.Met487Thr` (`M487T`)**<br>`chr5:132340580:T>C` (`rs557926964`) | TM11 CTD rocker; **`SAS AF = 1.08%` (`12` hom)**, `ClinVar Benign` | Score `3.10` (`CTD_Allosteric_Rocker`) | Hypomorphic South Asian allele paired with `M344K` (`1.74%` combined; `2.22%` total non-`L503F` SAS high-impact coding burden) |
| **P5** | **`p.Arg227His` (`R227H`)**<br>`chr5:132322211:G>A` (`rs143140136`) | ICL2 cytoplasmic latch; `AC = 1,211` (`3` hom), `ClinVar VUS` | Score `3.92` (`TwoState_SaltBridge_Latch`) | Moderate-to-severe turnover loss via ICL2 gating interface disruption |
| **P6** | **`p.Thr88Pro` (`T88P`)**<br>`chr5:132294878:A>C` (`rs765948801`) | ECD loop 1; **`FIN AF = 1.33%`** (`AC = 1,290`) | Score `2.52` (`TwoState_HBond_Network`) | ECD folding/glycosylation or surface-trafficking shift testable via surface biotinylation + uptake |
| **P7** | **`p.Asn32Ser` / `p.Phe357Ser` / `p.Ile502Thr`** | Pocket `N32`/`F357` (`VUS`/rare) & TM12 `L503`-neighbor `I502T` (`VUS`, `AC = 40`) | Scores `2.43` / `4.06` / `3.99` | Direct pocket (`N32S`, `F357S`) and `L503F`-like allosteric (`I502T`) kinetic controls alongside `WT`, `I306T`, `L503F`, `R469A` |

## B. Splicing Minigene & Cohort Genotyping Panel (`PROMETHEUS NCT07451496` Stratification)

| Priority | Variant (GRCh38 / HGVS / rsID) | Population / ClinVar Context | `AlphaGenome` Quantitative Prediction | Falsifiable Experimental Assay |
| :---: | :--- | :--- | :--- | :--- |
| **S1** | **`chr5:132331855:G>A`**<br>`c.1046+5G>A` (`rs2304081`) | **`EAS AF = 28.93%` (`5,927` hom)**; `ClinVar Benign` | `AVI Phred = 24.66`, `SplJ = 2.67`, `SLC22A4 RNA = -0.203` | Exon 6 minigene RT-PCR + whole-blood `SLC22A4` isoform/ET-level stratification in East Asian `NCT07451496` participants |
| **S2** | **`chr5:132295010:G>A`**<br>`c.393+1G>A` (`rs1304248566`) | `AC = 5`; `ClinVar VUS` | `AVI Phred = 33.36`, `SplJ = 5.04`, `SLC22A4 RNA = -1.340` | Exon 1 donor-loss minigene positive control (severe intron-1 retention / NMD) |
| **S3** | **`chr5:132295009:G>A`**<br>`c.393G>A` (`rs751992452`) | `AC = 13`; synonymous, not in `ClinVar` | `AVI Phred = 30.90`, `SplJ = 4.04`, `SLC22A4 RNA = -1.149` | Tests hidden splice disruption at the terminal nucleotide of exon 1 despite zero amino-acid change |
| **S4** | **`chr5:132340554:G>A`**<br>`c.1445-11G>A` (`rs367641793`) | `AC = 60` (`AFR`-enriched); `ClinVar VUS` | `AVI Phred = 22.52`, **`SplJ = 7.72`**, `SplUsage = 0.78` | Exon 9 cryptic 3' acceptor activation minigene assay |
| **S5** | **`rs270601` (`chr5:132321304:T>C`) & `rs162887` (`chr5:132293472:A>G`)** | Common `5q31` `GTEx` eQTLs (`p ~ 1e-17`) | `TopGene = SLC22A4`, `DNase = 1.226` / `Phred = 13.50` | Luciferase / CRISPRi enhancer validation paired against `L503F` (`rs1050152`, LD passenger control) |

## C. Competitive `hOCTN1` Inhibition `IC50` & Explicit-Water Counter-Screen Panel (`HEK293-hOCTN1 + [3H]-ET`)

| Priority | Compound (Class / Charge at pH 7.4) | `9WTX` / `9WTY` Score (kcal/mol) | `10 ns` Explicit-Solvent MD Behavior | Experimental Role & Kinetic Test |
| :---: | :--- | :---: | :--- | :--- |
| **D1** | **`Fexofenadine`** (Antihistamine, zwitterion `0`) | **`-12.36` / `-10.37`** (`PB 22/22`) | **`11/11` pocket residues**, `R469 100%`, `4.15 H2O`, `COM 2.05 A` | Lead dual-state bipolar pocket blocker; test competitive `IC50` at intestinal/hepatic lumen concentrations (`1-100 uM`) |
| **D2** | **`Trigonelline`** (Coffee alkaloid, zwitterion `0`) | **`-9.10` / `-7.56`** (`PB 22/22`) | **`R469 100%`**, `F239 96.0%`, `Y211 94.5%`, `COM 1.95 A` | Lead dietary-ergothioneine competition control (distinguish substrate vs. competitive inhibitor) |
| **D3** | **`Fluoxetine`** (SSRI, cation `+1`) | **`-11.58` / `-7.99`** (`PB 22/22`) | **`E381 100%` (`2.70 A`)**, `F239/F441 99-100%`, `R469 0%` | Tests inward-selective `E381`/aromatic-cage inhibition mode (`+` `Duloxetine -9.94/-9.31`) |
| **D4** | **`Ciprofloxacin` & `Cetirizine`** (Zwitterions `0`) | **`-9.80/-10.04`** & **`-10.35/-9.75`** (`PB 22/22`) | Dual-state balanced `R469` + aromatic-cage poses (`9WTY` top-3) | High-lumen-exposure antimicrobial / antihistamine dual-state blockers |
| **D5** | **`Donepezil` & `Sitagliptin`** (Cations `+1`) | **`-9.55/-8.74`** & **`-9.15/-8.88`** (`PB 22/22`) | `Donepezil`: `3.33 A` cat-pi (`COM 1.82 A`); `Sitagliptin`: `d(E381) 2.77 A` on `9WTY` | Older-adult polypharmacy gene-by-drug interaction candidates |
| **D6** | **`Flubendazole`** (Benzimidazole, neutral `0`) | `-6.71` / `-6.37` (`~ Mebendazole`) | More mobile than `MBZ` (`RMSD_eq 5.29 A`, `13.9 H2O`) | SAR test alongside positive control `Mebendazole` (`KD = 2.48 nM`) |
| **D7** | **`Metformin` (`+1`) & `Furosemide` (`-1`)** | `-7.79/-7.31` & `-3.42/-3.56` | `Metformin` **water-ejected (`7.31 A`)**; `Furosemide` anion control (kinetically trapped on `R469+` in `10 ns` equilibrium MD) | Explicit-water falsification counter-screens (predict weak/no competitive inhibition at physiologic uM levels) |
