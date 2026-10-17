# FINDING 051 - a PDB-wide residue-frame interaction prior does NOT recognise the crystal pose (G1 FAILED; programme stopped)

**Date:** 2026-10-17 | **Status:** measured, pre-registered in `docs/PREREG_pdb_interaction_prior.md` (committed `43dca41`, before any index existed) |
**Verdict:** **G1 failed on every criterion that applies to PXR and on two of three for CYP3A4. G1b, G2, G3 were not run, as the gates are sequential.** Nothing was tuned after a number existed.

## Plain-language result

We built the index the pre-registration describes: every organic ligand site in BioLiP2 (286k sites, 98.7k PDB entries), with every nearby side chain recorded in that residue's own backbone frame. A pose is scored by how often analogous atoms, from unrelated proteins, have sat in the same place relative to the same residue type and rotamer.

Handed the **true** crystal pose (in the crystal's own side-chain frame, the prior's best case) and asked to pick it out from non-clashing decoys, the prior ranks it at the **57th percentile** for PXR (needs 80th) and the **58th percentile** for CYP3A4 (needs 70th). Both are below the 99th percentile of the permuted-label null (0.640), i.e. indistinguishable from chance for a 176- and an 80-ligand median. On PXR a trivial contact-count + burial baseline does far better (0.727) than the prior. The pre-registered stop rule applies; the guidance / fine-tuning proposal is **not** warranted. It joins FINDING 010, 014, 030 and 048 as another knowledge-based prior that cannot recognise the right orientation.

## Gate G1 (decisive variant = family-excluded index)

Percentile of the crystal pose among its non-clashing decoys (ties 0.5), median over ligands with >= 1 decoy, 95% ligand-bootstrap CI.

| set | ligands (usable / total) | prior, family-excluded | prior, STRICT (+-3 y) | contact+burial baseline | prior - baseline | null mean / p99 / max (500 label permutations) | threshold | pass |
|---|---|---|---|---|---|---|---|---|
| A: PXR crystals | 176 / 184 | **0.571** [0.500, 0.619] | 0.577 [0.500, 0.620] | 0.727 [0.667, 0.763] | **-0.155** | 0.512 / 0.640 / 0.667 | >= 0.80 | **FAIL** (threshold, null, baseline) |
| B: CYP3A4 validation crystals | 80 / 87 | **0.577** [0.444, 0.742] | 0.528 [0.419, 0.767] | 0.279 [0.174, 0.500] | +0.298 | 0.388 / 0.640 / 0.667 | >= 0.70 | **FAIL** (threshold, null; baseline criterion met) |

* Fraction of ligands with crystal ranked above the median decoy: PXR 54.5%, CYP3A4 53.8%.
* Decoys: PXR median 14 per ligand (random rotations kept 18.5 on average, pool poses 6.1 after the 2.2 A clash filter from 10.6); CYP3A4 median 9.5 (random rotations kept only 6.3 on average; 13.2 of the 20 Boltz poses clash with the crystal's own side chains, consistent with FINDING 027/028). **8 PXR and 7 CYP3A4 ligands have zero non-clashing decoys and are unscorable** (reported, excluded). 57 PXR and 40 CYP3A4 ligands have < 10 decoys, so their percentiles are coarse.
* Post-hoc sensitivity (labelled; not a gate input), ligands with >= 10 decoys: PXR n=119 prior 0.625 vs baseline 0.750; CYP3A4 n=40 prior 0.497 vs baseline 0.506. Restricting to better-sampled ligands does not rescue the prior.
* Strict variant (drop every entry deposited within +-3 y of the query; PXR treated as 2025, CYP3A4 by its own PDB deposition year) moves PXR +0.006 and CYP3A4 -0.050: no sign of memorisation being the explanation either way.
* Ligand-code exclusion fired for 9 of 87 CYP3A4 queries (index rebuilt without that code); it never fires for PXR (ligand is `LIG`, no CCD code).

### Pipeline positive control (post-hoc, not a gate; `g1_control.json`)
Same queries, index with NO family exclusion: PXR 0.577 (vs 0.571 family-excluded), CYP3A4 0.657 (vs 0.577). Having the query family in the index lifts the CYP3A4 percentile by 0.08 and PXR by 0.006, so the scorer responds to relevant precedent but only weakly: with cluster weighting (weight 1/sites in the 30% cluster, 7,592 clusters) a family contributes only a handful of cluster-weights, so the family-excluded and leaky indices are close by construction. This is why the failure should not be read as "excluding the family killed the signal": even the leaky index does not reach 0.70/0.80.

## What was built (all fixed before outcomes)

| item | value |
|---|---|
| source | BioLiP2, `BioLiP.txt.gz`, server last-modified 2025-11-12 (downloaded 2026-10-15); 989,058 site rows, 153,608 entries |
| exclusions (sites) | nucleic-acid / peptide pseudo-ligands 274,485; crystallisation additives (list in `common.py`) 11,922; sugars (CCD type `*saccharide*`) 40,589; inorganic, < 8 or > 60 heavy atoms, or no CCD class table 326,964 -> **335,098 sites, 98,947 entries, 40,151 codes** |
| coordinates | RCSB mmCIF for all 98,947 entries (0 download failures); ligand instance located by BioLiP chain + residue number + code; deduplicated per ligand instance; contacts taken against all protein chains |
| index | **285,991 ligand instances, 98,667 entries, 17,477,807 (residue, atom) records, 7,592 receptor clusters at 30% identity** (mmseqs2 `easy-cluster --min-seq-id 0.3 -c 0.8 --cov-mode 1`); records weighted 1/(sites in cluster) |
| family lists | NR: PXR LBD (O75469 130-434) mmseqs hits >= 30% id / >= 50% query coverage / e <= 1e-3, plus UniProt Pfam PF00104/PF00105 -> 1,904 entries, 3,062 index sites removed. P450: CYP3A4 hits, plus PF00067 -> 1,405 entries, 4,710 index sites removed |
| representation | 12 ligand classes (topological, charge-agnostic, from CCD graphs for the index and RDKit graphs for queries via the same function); 9 chi1/chi2 bins (g+ 0-120, t 120-240, g- 240-360); N-CA-C frame; 0.5 A grid, +-8 A, Gaussian sigma 0.5 A; shrinkage to the all-residue class density |
| query poses | PXR: 184 crystals (ligand chain A, else B; protein = that chain), 13-model pool (15 minus `boltz1`, `decaf`, as FINDING 045/050) superposed on pocket CA, plus up to 200 random rotations; CYP3A4: 87 crystals, 20 Boltz poses, same rotations. Decoys kept only if closest protein (+ heme) contact >= 2.2 A |

## Literal-reading decisions (prereg silent or ambiguous; chosen before any outcome)
1. Pseudocount mass ALPHA = 20 weighted records; term floor = ln(0.01); outside the +-8 A box, or background density exactly 0, receives the floor ("no precedent").
2. Score = mean over ligand atoms (that contact >= 1 residue) of the mean term over that atom's contacted residues. A pose with no contacts scores the floor.
3. Contact definition: any side-chain heavy atom (CB onward, so Ala counts, Gly never) within 4.5 A of the ligand atom; residues lacking N/CA/C or the chi atoms are skipped.
4. Weighting: 1/(number of kept ligand instances in the receptor's 30% cluster). Cluster identity from the first BioLiP receptor chain of the site.
5. Family exclusion is entry-level (an entry with any chain in the family is dropped). Strict variant removes entries with deposition year in [y-3, y+3].
6. Baseline = z(contact-pair count) + z(fraction of ligand atoms with >= 12 protein heavy atoms within 6 A), z within a ligand's pose set; pass requires prior median percentile - baseline median percentile >= 0.05 on each set.
7. Null: 500 random permutations of the 19 non-Gly residue-type labels of the index; statistic = median percentile; 99th percentile of those 500.
8. Heme, nucleotides and other cofactors are NOT excluded from the index (prereg excludes only metals, additives, sugars). Smoothing is applied to a 0.5 A voxel histogram (no sub-voxel splatting).
9. PXR queries use ligand copy A (else B) and that chain's protein only; PXR deposition year taken as 2025.

## Caveats
* **Index composition (BioLiP2 is not a P450/NR-LBD-like set).** By EC class (cluster-weighted): unannotated 52%, transferase 18%, hydrolase 12%, oxidoreductase 10%. Cofactor-like ligands (ATP/ADP/NAD/FAD/FMN/heme/SAM/...) are 39% of sites unweighted and 33% weighted; heme alone 6.6% unweighted. Ligand-atom class share: aliphatic C 38%, aromatic C 21%, carboxylate O 10%, but amine N+ 0.6%, halogen 0.9%. The largest single 30% cluster holds 12,101 sites (weight 1/12,101 each). The index is therefore dominated by polar, nucleotide-type sites relative to hydrophobic lipophilic-drug pockets; the strict variant guards memorisation, not this bias. Median resolution 2.3 A; 17.7% of sites deposited 2023 or later.
* The failure is a test of THIS pre-registered representation; it does not prove no PDB-derived signal exists. It does show the cheap form (class-resolved residue-frame densities, 0.5 A, shrinkage to background) does not discriminate orientation even with the true side chains.
* Random-rotation decoys are mostly rotations that survive the clash filter in large open pockets, so for PXR the burial baseline is strong (0.727); for CYP3A4 the crystal ligand tends to be *less* buried than clash-free Boltz pool decoys (baseline 0.279), which is why the baseline criterion passes there.
* Percentiles are coarse where decoys are few (see counts); CIs are over ligands and are wide for CYP3A4 (0.44-0.74).
* PXR query ligand classes come from the manifest SMILES matched to the crystal by graph isomorphism; no PXR ligand failed the mapping, and 0 of 271 queries failed to build.

## Files
Code `scripts/pdb_prior/` (`common.py`, `s0_ccd.py`, `s0_sites.py`, `s1_flags.py`, `s1_family.sbatch`, `s2_extract.py/.sbatch`, `s3_queries.py`, `prior.py`, `s5_g1.py/.sbatch`, `s5b_control.py`, `s6_composition.py`). Derived tables `data/processed/pdb_prior/` (`g1.json`, per-ligand percentiles, composition, index size, site-filter log). Big files (BioLiP, 98,947 mmCIF, record shards, mmseqs output) on Explorer `/scratch/shenoy.am/pdbprior/`.

## Consequence
Per the pre-registration, a failed gate stops the programme. G1b (side-chain choice), G2 (selection) and G3 were not run and no ESM/OpenFold fine-tuning or guidance proposal is justified by this prior.
