| id | rule | status | strata | pose consequence | truth-pose hold (own stratum) | verdict |
|---|---|---|---|---|---|---|
| R01 | unhindered sp2 N donor coordinates the iron | IN-REPO+FOLK | S1,S3 | N within 1.9-2.6 A of Fe (origin); in crystals 2.20 +/- 0.12 A (n=70) | S1: 52/62 (84%, chance 2%); S3: 11/14 (79%, chance 1%) | S1: PASSES; S3: PASSES |
| R02 | alpha-substituted (ortho-crowded) N donors do not coordinate | FOLK | S1 | no ligand atom <2.6 A from Fe when all candidates are hindered | - | NOT GATED (2D / no pose predicate / no data) |
| R03 | among several candidate N, the unhindered one is the donor | FOLK | S1,S3 | the N nearest the Fe is the rank-1 candidate | - | NOT GATED (2D / no pose predicate / no data) |
| R04 | Fe-N bond length window | IN-REPO | S1,S3 | d(Fe,N) in 1.9-2.6 A | S1: 52/62 (84%, chance 2%); S3: 11/14 (79%, chance 1%) | S1: PASSES; S3: PASSES |
| R05 | donor lone pair is axial: N-Fe vector within 25 deg of the porphyrin normal | RECOLLECTION | S1,S3 | angle(N-Fe, z) <= 25 deg | S1: 55/62 (89%, chance 23%); S3: 11/14 (79%, chance 23%) | S1: PASSES; S3: PASSES |
| R06 | lone-pair collinearity: Fe-N-ring-centroid angle >= 150 deg | RECOLLECTION | S1,S3 | angle(Fe, N, centroid of donor ring) >= 150 deg | S1: 50/62 (81%, chance 1%); S3: 11/14 (79%, chance 1%) | S1: PASSES; S3: PASSES |
| R07 | donor ring plane roughly contains the heme normal (ring ~perpendicular to porphyrin) | RECOLLECTION | S1,S3 | angle(ring normal, z) >= 60 deg | S1: 54/62 (87%, chance 49%); S3: 13/14 (93%, chance 48%) | S1: PASSES; S3: PASSES |
| R08 | donor strength order imidazole > triazole > pyridine > pyrimidine > thiazole > oxazole | FOLK | S1 | stronger donor => shorter Fe-N | - | NOT GATED (2D / no pose predicate / no data) |
| R09 | electron-poor donors (cyano/halo on the pyridine) coordinate more weakly | FOLK | S1 | longer Fe-N or non-coordination | - | NOT GATED (2D / no pose predicate / no data) |
| R10 | nitrile and aliphatic amine are weak/rare heme donors | IN-REPO | S2 | coordination absent | - | NOT GATED (2D / no pose predicate / no data) |
| R11 | the ligand sits on the distal face; essentially nothing on the proximal side | IN-REPO | ALL | >=95% of heavy atoms with z > -1 A | ALL: 83/83 (100%, chance 35%) | ALL: PASSES |
| R12 | a labile C-H / S / N site sits 3-6.5 A from the iron for non-coordinating substrates | FOLK+RECOLLECTION | S2 | min d(Fe, labile site) in [3.0, 6.5] A | S2: 1/1 (100%, chance 9%) | S2: UNTESTABLE (n<5) |
| R13 | O-/N-dealkylation carbons are the best-placed sites | FOLK | S2 | T1 site 3-6.5 A from Fe | - | NOT GATED (2D / no pose predicate / no data) |
| R14 | the carbon closest to the iron is a labile site | FOLK | S2 | argmin d(Fe, C) in labile set | S2: 0/1 (0%, chance 0%) | S2: UNTESTABLE (n<5) |
| R15 | S-oxidation and tertiary-amine N-oxidation / epoxidation are also CYP3A4 routes | RECOLLECTION | S2,S7 | same window as R12 | - | NOT GATED (2D / no pose predicate / no data) |
| R16 | CYP3A4 prefers lipophilic, larger substrates (roughly MW 300-900, cLogP 2-5) | FOLK | ALL | none (2D; constant within a ligand) | - | NOT GATED (2D / no pose predicate / no data) |
| R17 | basic amines are tolerated but not required by CYP3A4 (unlike CYP2D6's Asp301/Glu216 salt bridge) | RECOLLECTION | S6 | amine N far from Fe, near a carboxylate/backbone | - | NOT GATED (2D / no pose predicate / no data) |
| R18 | acids are disfavoured by CYP3A4 (CYP2C9 territory) | FOLK | S6 | acid group far from Fe | - | NOT GATED (2D / no pose predicate / no data) |
| R19 | planar polyaromatics (CYP1A-like) bind CYP3A4 only with polar groups engaging the channel (Thr224/Arg372) | FORMAL | S4 | polar group H-bond to Thr224 OG1 / Arg372; ring roughly parallel to the channel | - | NOT GATED (2D / no pose predicate / no data) |
| R20 | steroids are hydroxylated at C6 (6-beta) with the beta face to the iron | RECOLLECTION | S5 | C6 4-6 A from Fe | - | NOT GATED (2D / no pose predicate / no data) |
| R21 | Ser119 H-bonds an acceptor/donor on the ligand | IN-REPO | S1,S3 | N/O within 3.5 A of Ser119 OG | S1: 42/62 (68%, chance 31%); S3: 13/17 (76%, chance 20%) | S1: PASSES; S3: PASSES |
| R22 | Arg212 assists binding / H-bonds the ligand | FORMAL | S1,S3 | N/O within 3.5 A of Arg212 NE/NH1/NH2 | S1: 2/62 (3%, chance 7%); S3: 0/17 (0%, chance 2%) | S1: FAILS (<60% of truth poses); S3: FAILS (<60% of truth poses) |
| R23 | Thr224 and Arg372 anchor polar groups in the substrate channel | FORMAL | S1,S3 | N/O within 3.5 A of Thr224 OG1 / Arg372 | S1: 2/62 (3%, chance 0%); S3: 1/17 (6%, chance 1%) | S1: FAILS (<60% of truth poses); S3: FAILS (<60% of truth poses) |
| R24 | Arg105/Arg106 and Glu374 bind peripheral polar groups | FOLK | S1,S3 | N/O within 3.5 A of Arg105/106 NE/NH or Glu374 OE | S1: 2/62 (3%, chance 19%); S3: 0/17 (0%, chance 28%) | S1: FAILS (<60% of truth poses); S3: FAILS (<60% of truth poses) |
| R25 | aromatic rings stack on the Phe cluster (Phe57/108/213/215/219/220/241/304) | FORMAL (peripheral site only) | S1,S3 | ring centroid 3.3-4.8 A and normals <=30 deg (or T-shaped <=5.6 A, >=60 deg) to any roof Phe | S1: 30/62 (48%, chance 58%); S3: 14/15 (93%, chance 67%) | S1: FAILS (<60% of truth poses); S3: PASSES |
| R26 | a planar ring lies flat over the porphyrin | FOLK | S4,S2 | ring normal within 30 deg of z, centroid 3-6.5 A above and <4 A lateral | S2: 0/2 (0%, chance 2%) | S2: UNTESTABLE (n<5) |
| R27 | end-on binding: the long axis runs up the channel (within 60 deg of the heme normal) | FOLK | S1,S3 | angle(principal axis, z) <= 60 deg | S1: 29/62 (47%, chance 50%); S3: 12/17 (71%, chance 50%) | S1: FAILS (<60% of truth poses); S3: PASSES |
| R28 | the pocket is a depth cap: no atom farther than ~16 A from the iron | FOLK | S1,S3 | max d(Fe, atom) <= 16 A | S1: 55/62 (89%, chance 97%); S3: 4/17 (24%, chance 48%) | S1: PASSES, non-specific (lift<0.15); S3: FAILS (<60% of truth poses) |
| R29 | the end bearing the donor (Type II) or the labile site (Type I) points at the iron | FOLK | S1,S2 | see R01 / R12 | - | NOT GATED (2D / no pose predicate / no data) |
| R30 | crystallised ligands are biased toward inhibitors (azoles, ritonavir analogs) | IN-REPO | ALL | n/a | - | NOT GATED (2D / no pose predicate / no data) |
| R31 | methylenedioxyphenyl forms a carbene-Fe complex (mechanism-based inhibition) | RECOLLECTION | S7 | OCH2O carbon 3-6.5 A from Fe | S7: 1/1 (100%, chance 45%) | S7: UNTESTABLE (n<5) |
| R32 | terminal alkynes oxidise to ketenes and can alkylate the heme N | FORMAL | S7 | terminal C 3-6.5 A from Fe | S7: 1/1 (100%, chance 45%) | S7: UNTESTABLE (n<5) |
| R33 | furans and thiophenes are bioactivated (epoxide/S-oxide) and can inactivate | RECOLLECTION | S7 | ring atoms 3-6.5 A from Fe | S7: 1/1 (100%, chance 45%) | S7: UNTESTABLE (n<5) |
| R34 | secondary/tertiary alkylamines form nitroso metabolic-intermediate complexes | RECOLLECTION | S7 | amine N-alkyl carbon near Fe | - | NOT GATED (2D / no pose predicate / no data) |
| R35 | large flexible peptidomimetics anchor with one N donor and make peripheral contacts | FORMAL (single system) | S3 | donor at Fe (R01) AND atoms >16 A from Fe (R28) | S3: 11/14 (79%, chance 1%) | S3: PASSES |
| R36 | a second ligand copy can occupy the active-site / peripheral cavity (cooperativity) | FORMAL (peripheral site)+IN-REPO | S1,S2 | second same-heme ligand copy within ~7 A of the first | - | NOT GATED (2D / no pose predicate / no data) |
