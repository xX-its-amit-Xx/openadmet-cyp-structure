"""Part A: the rule catalogue. Writes rules.json, rules.csv, RULES_TABLE.md (joined to the gate results).

status vocabulary
  FORMAL        published; `source` names a paper whose text/abstract I actually opened in this session
                (`opened` says which: full text vs abstract only)
  IN-REPO       measured in this repository (finding number given), not a literature claim
  FOLK          informal chemist lore; no citation claimed
  RECOLLECTION  textbook-style memory I could not open; treat as unverified
"""
import json
import pandas as pd
from mcr_common import OUT

S1, S2, S3, S4, S5, S6, S7 = ("S1_typeII_Ndonor", "S2_typeI_substrate", "S3_macro_peptidomimetic", "S4_planar_polyaromatic",
                              "S5_steroid_lipophilic", "S6_charged_acidic", "S7_mech_based_inactivator")
ALL = "ALL"
SRC = {
    "W04": "Williams et al. 2004, Crystal structures of human cytochrome P450 3A4 bound to metyrapone and progesterone (PMID 15256616) - ABSTRACT opened via Europe PMC",
    "SP12": "Sevrioukova & Poulos 2012, Interaction of human cytochrome P4503A4 with ritonavir analogs (PMID 22410611) - ABSTRACT opened",
    "S22": "Sevrioukova 2022, Crystal Structure of CYP3A4 Complexed with Fluorol Identifies the Substrate Access Channel as a High-Affinity Ligand Binding Site, Int J Mol Sci (PMC9604483) - FULL TEXT opened",
    "OdM19": "Ortiz de Montellano 2019, Acetylenes: cytochrome P450 oxidation and mechanism-based enzyme inactivation, Drug Metab Rev (PMID 31203694) - ABSTRACT opened",
    "R10": "Rydberg, Gloriam, Olsen 2010, The SMARTCyp cytochrome P450 metabolism prediction server (PMID 20947523) - ABSTRACT opened; abstract names the server only, reactivity descriptors NOT verified",
    "G22": "Guengerich 2022, Inhibition of Cytochrome P450 Enzymes by Drugs (PMID 34475272) - ABSTRACT opened; general inhibition/reversibility only",
}

# gate: (gate rule prefix, strata whose hold-rate is the verdict)
R = [
 dict(id="R01", name="unhindered sp2 N donor coordinates the iron", status="IN-REPO+FOLK", source="FINDING_008/014 (coordination); the 'unhindered' qualifier is folk lore tested here",
      strata=[S1, S3], smarts_2d="aromatic [nX2] (2 heavy nbrs, 0 H, uncharged) in imidazole/triazole/pyridine/pyrimidine/thiazole (prior>=0.6) AND no non-ring substituent on either alpha atom (alpha_subst==0)",
      pose="N within 1.9-2.6 A of Fe (origin); in crystals 2.20 +/- 0.12 A (n=70)", gate="G01_donor_N",
      falsify="an alpha-substituted or no-candidate ligand with an atom <2.6 A from Fe; or an unhindered-candidate ligand whose nearest atom is >3 A", note="2D classifier: unhindered candidate => crystal Type II in 71/73 (97%); none/hindered => Type I in 13/14. Redundant with the shipped coordination term."),
 dict(id="R02", name="alpha-substituted (ortho-crowded) N donors do not coordinate", status="FOLK", source="chemist lore (2,6-disubstituted pyridine is a poor ligand); in-repo chem.py encodes a version",
      strata=[S1], smarts_2d="aromatic donor with >=1 heavy substituent on an alpha atom outside the donor ring",
      pose="no ligand atom <2.6 A from Fe when all candidates are hindered", gate="2D+donor_id",
      falsify="a hindered-only ligand that coordinates", note="Truth: hindered-only ligands coordinate 1/5 (donor_id.py), no-candidate 0/9. Small n. NB shipped coordinating_atoms().steric_neighbors counts BETA (meta) substituents as crowding, which is not ortho hindrance."),
 dict(id="R03", name="among several candidate N, the unhindered one is the donor", status="FOLK", source="chemist lore",
      strata=[S1, S3], smarts_2d="rank aromatic-N candidates by (alpha_subst asc, shipped prior desc)",
      pose="the N nearest the Fe is the rank-1 candidate", gate="donor_id",
      falsify="rank-1 candidate not the coordinating atom", note="Top-1 66/70 vs 63/70 for the shipped score; multi-candidate ligands 15/18 vs 12/18. Donor identity is constant within a ligand (FINDING 014), so this is a GENERATION/stratification rule, not a selector."),
 dict(id="R04", name="Fe-N bond length window", status="IN-REPO", source="FINDING_008 (p5/p50/p95 1.94/2.20/2.38 A, 116 entries)",
      strata=[S1, S3], smarts_2d="n/a", pose="d(Fe,N) in 1.9-2.6 A", gate="G01_donor_N", falsify="median outside 2.0-2.4 A", note="same measurement as R01 (merged in gate)"),
 dict(id="R05", name="donor lone pair is axial: N-Fe vector within 25 deg of the porphyrin normal", status="RECOLLECTION", source="Fe(III) low-spin type II geometry, textbook; unverified",
      strata=[S1, S3], smarts_2d="as R01", pose="angle(N-Fe, z) <= 25 deg", gate="G03_donor_axial", falsify="median tilt > 25 deg", note="steepest orientation-only constraint of the coordination family (null 0.23)"),
 dict(id="R06", name="lone-pair collinearity: Fe-N-ring-centroid angle >= 150 deg", status="RECOLLECTION", source="sp2 N lone pair bisects the ring; unverified",
      strata=[S1, S3], smarts_2d="as R01", pose="angle(Fe, N, centroid of donor ring) >= 150 deg", gate="G04_lone_pair", falsify="fraction of coordinating poses <60%", note="essentially a restatement of R01 (null 0.01)"),
 dict(id="R07", name="donor ring plane roughly contains the heme normal (ring ~perpendicular to porphyrin)", status="RECOLLECTION", source="axial imidazole/pyridine models; unverified",
      strata=[S1, S3], smarts_2d="as R01", pose="angle(ring normal, z) >= 60 deg", gate="G05_donor_ring_plane", falsify="ring normal within 60 deg of z in >40%", note="holds 87% but chance is 49%: weak sharpness"),
 dict(id="R08", name="donor strength order imidazole > triazole > pyridine > pyrimidine > thiazole > oxazole", status="FOLK", source="prior table in chem.py; not tested beyond coordination fact",
      strata=[S1], smarts_2d="chem.py _DONOR_PATTERNS", pose="stronger donor => shorter Fe-N", gate=None, falsify="no Fe-N vs donor-type trend", note="NOT TESTED here (n per class too small after the R01 filter)"),
 dict(id="R09", name="electron-poor donors (cyano/halo on the pyridine) coordinate more weakly", status="FOLK", source="chemist lore (pKa of the conjugate acid); unverified",
      strata=[S1], smarts_2d="pyridine N with EWG (C#N, F, Cl, Br, CF3) on the ring", pose="longer Fe-N or non-coordination", gate=None, falsify="no difference", note="NOT TESTED: validation has too few such pyridines. 3 of the 20 test ligands are 3-cyano-4-aminopyridines -> relevant"),
 dict(id="R10", name="nitrile and aliphatic amine are weak/rare heme donors", status="IN-REPO", source="FINDING_008 / crystals: nearest atom to Fe is N in 70/70 coordinating ligands and an aromatic-N candidate in 69/70",
      strata=[S2], smarts_2d="[NX1]#C ; basic amine", pose="coordination absent", gate=None, falsify="a nitrile/amine N at Fe in a CYP3A4 crystal", note="absence of counter-examples in 87 ligands"),
 dict(id="R11", name="the ligand sits on the distal face; essentially nothing on the proximal side", status="IN-REPO", source="FINDING_008 (0.7% of atoms proximal, 116 entries)",
      strata=[ALL], smarts_2d="n/a", pose=">=95% of heavy atoms with z > -1 A", gate="G07_", falsify="ligand with >5% atoms below the porphyrin", note="100% holds, but only 'sharp' against random orientation about Fe (null 0.35); poses are never on the proximal face anyway"),
 dict(id="R12", name="a labile C-H / S / N site sits 3-6.5 A from the iron for non-coordinating substrates", status="FOLK+RECOLLECTION", source="SMARTCyp-style reactivity reasoning (R10 abstract opened: server exists; descriptors unverified); the tier order is folk",
      strata=[S2], smarts_2d="tiers: T1 O-/N-dealkyl carbons, T2 benzylic/allylic, T2.5 thioether S, T3 activated aromatic CH, T3.5 tertiary amine N, T4 other sp3 C-H (mcr_common.py)", pose="min d(Fe, labile site) in [3.0, 6.5] A", gate="G08_labile",
      falsify="Type I crystal with no labile site in window", note="Crystal Type I (n=6 with sites): 4/6 vs null 0.08. Type II: 6% (the iron is occupied by N; rule contradicted). n too small in S2 (1)"),
 dict(id="R13", name="O-/N-dealkylation carbons are the best-placed sites", status="FOLK", source="chemist lore", strata=[S2], smarts_2d="T1 SMARTS", pose="T1 site 3-6.5 A from Fe", gate="G08b_dealkyl", falsify="T1 sites farther than other tiers", note="n=4 in total"),
 dict(id="R14", name="the carbon closest to the iron is a labile site", status="FOLK", source="chemist lore (the oxidised carbon is the one presented to the oxene)", strata=[S2], smarts_2d="T1-T3 sites", pose="argmin d(Fe, C) in labile set", gate="G09_Fe-nearest", falsify="nearest carbon is aromatic CH / quaternary", note="REFUTED on truth: 0/6 (nearest C is usually an aromatic CH adjacent to the donor)"),
 dict(id="R15", name="S-oxidation and tertiary-amine N-oxidation / epoxidation are also CYP3A4 routes", status="RECOLLECTION", source="textbook; unverified", strata=[S2, S7], smarts_2d="thioether S, tertiary alkylamine N, C=C", pose="same window as R12", gate=None, falsify="n/a", note="folded into R12 tiers; not separately testable"),
 dict(id="R16", name="CYP3A4 prefers lipophilic, larger substrates (roughly MW 300-900, cLogP 2-5)", status="FOLK", source="chemist lore; W04 abstract says the pocket is 'surprisingly small' with little ligand-induced change, which is not a size claim",
      strata=[ALL], smarts_2d="MW, Crippen cLogP, heavy atoms", pose="none (2D; constant within a ligand)", gate=None, falsify="n/a", note="cannot rank poses. Validation median MW 531 / cLogP 5.2 vs test 329 / 2.8: the test set sits at the bottom edge of the window"),
 dict(id="R17", name="basic amines are tolerated but not required by CYP3A4 (unlike CYP2D6's Asp301/Glu216 salt bridge)", status="RECOLLECTION", source="unverified", strata=[S6], smarts_2d="BASIC_AMINE SMARTS", pose="amine N far from Fe, near a carboxylate/backbone", gate="G12_ionisable", falsify="n/a", note="validation 15% basic, test 0%; only 2 ligands testable (G12 2/2)"),
 dict(id="R18", name="acids are disfavoured by CYP3A4 (CYP2C9 territory)", status="FOLK", source="chemist lore", strata=[S6], smarts_2d="ACID SMARTS", pose="acid group far from Fe", gate="G12_ionisable", falsify="n/a", note="0 acids in validation and in test: inert here"),
 dict(id="R19", name="planar polyaromatics (CYP1A-like) bind CYP3A4 only with polar groups engaging the channel (Thr224/Arg372)", status="FORMAL", source="S22", strata=[S4], smarts_2d="fused aromatic >=3 rings or >=3 aromatic rings with Fsp3<0.15", pose="polar group H-bond to Thr224 OG1 / Arg372; ring roughly parallel to the channel", gate="G15c_Hbond_Thr224", falsify="Thr224 contact absent in planar-ligand crystals", note="S4 empty in validation and test; Thr224 H-bond holds in 3.6% of all truth poses"),
 dict(id="R20", name="steroids are hydroxylated at C6 (6-beta) with the beta face to the iron", status="RECOLLECTION", source="textbook; the repo biology map cites progesterone (1W0F)", strata=[S5], smarts_2d="steroid 6-6-6-5 core", pose="C6 4-6 A from Fe", gate="G19_steroid", falsify="C6 >7 A from Fe", note="1 steroid in validation: cannot gate"),
 dict(id="R21", name="Ser119 H-bonds an acceptor/donor on the ligand", status="IN-REPO", source="FINDING_025 (as a selector: null/negative); design doc CYP3A4_EVOLUTION", strata=[S1, S3], smarts_2d="ligand N/O", pose="N/O within 3.5 A of Ser119 OG", gate="G15a_Hbond_Ser119", falsify="<50% of truth poses", note="holds 70% (null 0.28) - passes the gate, but 025 already showed it does not select"),
 dict(id="R22", name="Arg212 assists binding / H-bonds the ligand", status="FORMAL", source="SP12 (abstract: 'Arg212 assists binding of all investigated compounds')", strata=[S1, S3], smarts_2d="ligand N/O", pose="N/O within 3.5 A of Arg212 NE/NH1/NH2", gate="G15b_Hbond_Arg212", falsify="<60% of truth poses", note="holds 3.6%: the literature claim is about binding/affinity (and may be water- or CB-mediated), NOT a direct heavy-atom H-bond in crystals"),
 dict(id="R23", name="Thr224 and Arg372 anchor polar groups in the substrate channel", status="FORMAL", source="S22 (full text)", strata=[S1, S3], smarts_2d="ligand N/O", pose="N/O within 3.5 A of Thr224 OG1 / Arg372", gate="G15c_Hbond_Thr224", falsify="<60%", note="3.6% (Thr224); 2.4% (Glu374/Arg372)"),
 dict(id="R24", name="Arg105/Arg106 and Glu374 bind peripheral polar groups", status="FOLK", source="design doc; no verified citation", strata=[S1, S3], smarts_2d="ligand N/O", pose="N/O within 3.5 A of Arg105/106 NE/NH or Glu374 OE", gate="G15d_Hbond_Arg105", falsify="<60%", note="2.4% / 2.4%"),
 dict(id="R25", name="aromatic rings stack on the Phe cluster (Phe57/108/213/215/219/220/241/304)", status="FORMAL (peripheral site only)", source="W04 (abstract: peripheral site above a phenylalanine cluster)", strata=[S1, S3], smarts_2d="aromatic ring", pose="ring centroid 3.3-4.8 A and normals <=30 deg (or T-shaped <=5.6 A, >=60 deg) to any roof Phe", gate="G13_aromatic_ring_pi_contact",
      falsify="rate no higher than the any-Phe control", note="56% in S1 48%, S3 93%, but the any-Phe control is identical (56%): non-specific. Phe304 alone 31%"),
 dict(id="R26", name="a planar ring lies flat over the porphyrin", status="FOLK", source="chemist lore (pi-stacking over heme)", strata=[S4, S2], smarts_2d="aromatic ring", pose="ring normal within 30 deg of z, centroid 3-6.5 A above and <4 A lateral", gate="G16_aromatic_ring_stacked", falsify="<5% of truth poses", note="REFUTED: 2.5% overall"),
 dict(id="R27", name="end-on binding: the long axis runs up the channel (within 60 deg of the heme normal)", status="FOLK", source="chemist lore (length vs pocket depth)", strata=[S1, S3], smarts_2d="n/a", pose="angle(principal axis, z) <= 60 deg", gate="G10_long_axis", falsify="chance-level hold", note="holds 51% = chance (0.50): inert. Ligands bend/lie across the heme"),
 dict(id="R28", name="the pocket is a depth cap: no atom farther than ~16 A from the iron", status="FOLK", source="chemist lore (ligand length vs pocket depth)", strata=[S1, S3], smarts_2d="n/a", pose="max d(Fe, atom) <= 16 A", gate="G11_dmax", falsify="large ligands exceeding 16 A", note="S1 median dmax 14.2 A (holds 89%, null 0.97: not constraining); S3 median 18.5 A, holds 24%: large ligands exit the cavity into the channel/F-G region -> CONTRADICTED for S3"),
 dict(id="R29", name="the end bearing the donor (Type II) or the labile site (Type I) points at the iron", status="FOLK", source="chemist lore", strata=[S1, S2], smarts_2d="R01 / R12", pose="see R01 / R12", gate="G01_/G08_", falsify="see R01 / R12", note="restates R01 and R12"),
 dict(id="R30", name="crystallised ligands are biased toward inhibitors (azoles, ritonavir analogs)", status="IN-REPO", source="FINDING_033 (83% Type II in validation); this run: validation median MW 531, 72/87 crystal Type II", strata=[ALL], smarts_2d="n/a", pose="n/a", gate=None, falsify="n/a", note="makes every crystal-derived prior a Type II prior; test set is 45-50% non-coordinating"),
 dict(id="R31", name="methylenedioxyphenyl forms a carbene-Fe complex (mechanism-based inhibition)", status="RECOLLECTION", source="textbook; W/G22 abstract is only general", strata=[S7], smarts_2d="c1cc2OCOc2cc1", pose="OCH2O carbon 3-6.5 A from Fe", gate="G17_MBI", falsify="n/a", note="0 MDP in validation or test"),
 dict(id="R32", name="terminal alkynes oxidise to ketenes and can alkylate the heme N", status="FORMAL", source="OdM19 (abstract)", strata=[S7], smarts_2d="[CX2;H1]#[CX2]", pose="terminal C 3-6.5 A from Fe", gate="G17_MBI", falsify="n/a", note="0 terminal alkynes in validation or test"),
 dict(id="R33", name="furans and thiophenes are bioactivated (epoxide/S-oxide) and can inactivate", status="RECOLLECTION", source="textbook; unverified", strata=[S7], smarts_2d="c1ccoc1 ; c1ccsc1", pose="ring atoms 3-6.5 A from Fe", gate="G17_MBI", falsify="n/a", note="validation 1 (G17 1/1), test 1 thiophene (OCNT-2535422)"),
 dict(id="R34", name="secondary/tertiary alkylamines form nitroso metabolic-intermediate complexes", status="RECOLLECTION", source="textbook (macrolides); unverified", strata=[S7], smarts_2d="MBI['alkylamine_nitroso'] (weak flag)", pose="amine N-alkyl carbon near Fe", gate=None, falsify="n/a", note="validation 7% weak flag, test 0%"),
 dict(id="R35", name="large flexible peptidomimetics anchor with one N donor and make peripheral contacts", status="FORMAL (single system)", source="SP12 (abstract: peripheral binding of ritonavir limits heme coordination rate)", strata=[S3], smarts_2d="MW>=600 or ring>=12 or >=3 amides & >=35 heavy", pose="donor at Fe (R01) AND atoms >16 A from Fe (R28)", gate="G01_donor_N", falsify="S3 ligands without coordination", note="S3 coordinate 79% (11/14 with donor); extent median 18.5 A"),
 dict(id="R36", name="a second ligand copy can occupy the active-site / peripheral cavity (cooperativity)", status="FORMAL (peripheral site)+IN-REPO", source="W04 abstract (peripheral site); FINDING_031 (second copy lands in active site on 12/15, refuted as a pose lever)", strata=[S1, S2], smarts_2d="n/a", pose="second same-heme ligand copy within ~7 A of the first", gate=None, falsify="n/a",
      note="validation entries with a second same-heme copy: 2V0M (KLN), 4K9T (1RD), 4K9U (5AW), 8SO1 (CFF) = 4/87 (4.6%)"),
]


def load_gate():
    g = pd.read_csv(OUT / "gate_summary.csv")
    return g[g.scheme == "stratum"]


def verdict(rate, n, null):
    if n < 5:
        return "UNTESTABLE (n<5)"
    if rate < 0.60:
        return "FAILS (<60% of truth poses)"
    return "PASSES, non-specific (lift<0.15)" if rate - null < 0.15 else "PASSES"


def main():
    g = load_gate()
    out = []
    for r in R:
        r = dict(r)
        res = []
        if r["gate"]:
            for st in r["strata"]:
                m = g[(g.group == st) & g.rule.str.startswith(r["gate"])]
                for _, x in m.iterrows():
                    res.append(dict(stratum=st, rule=x.rule, n=int(x.n), holds=int(x.n_holds), rate=x.rate, null=x.null,
                                    prev_x_sharp=x.prevalence_x_sharpness, verdict=verdict(x.rate, x.n, x.null)))
        r["gate_results"] = res
        r["best_verdict"] = "; ".join(f"{y['stratum'].split('_')[0]}: {y['verdict']}" for y in res) if res else "NOT GATED (2D / no pose predicate / no data)"
        out.append(r)
    json.dump(out, open(OUT / "rules.json", "w"), indent=1)
    flat = []
    for r in out:
        base = {k: r[k] for k in ("id", "name", "status", "source", "smarts_2d", "pose", "falsify", "note")}
        base["strata"] = ";".join(r["strata"])
        if r["gate_results"]:
            for x in r["gate_results"]:
                flat.append({**base, **{"gate_" + k: v for k, v in x.items()}})
        else:
            flat.append({**base, "gate_verdict": r["best_verdict"]})
    pd.DataFrame(flat).to_csv(OUT / "rules.csv", index=False)
    lines = ["| id | rule | status | strata | pose consequence | truth-pose hold (own stratum) | verdict |", "|---|---|---|---|---|---|---|"]
    for r in out:
        if r["gate_results"]:
            x = r["gate_results"][0]
            h = "; ".join(f"{y['stratum'].split('_')[0]}: {y['holds']}/{y['n']} ({y['rate']:.0%}, chance {y['null']:.0%})" for y in r["gate_results"])
            v = r["best_verdict"]
        else:
            h, v = "-", r["best_verdict"]
        lines.append(f"| {r['id']} | {r['name']} | {r['status']} | {','.join(s.split('_')[0] for s in r['strata'])} | {r['pose']} | {h} | {v} |")
    open(OUT / "RULES_TABLE.md", "w", encoding="utf8").write("\n".join(lines) + "\n")
    print(len(out), "rules")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
