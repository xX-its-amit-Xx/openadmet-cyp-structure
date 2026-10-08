#!/bin/bash
# usage: build_amber.sh <inputs_dir> <builddir>   (AMBER/24 module: tleap, parmed)
# Heme: Giammona/Case/Bayly all-atom heme PREP+FRCMOD from the AMBER Parameter Database (amber.manchester.ac.uk/cof)
# -- NOT Shahrokh 2012.  Fe-S442 and N-Fe-S enforced by restraints (see make_restraints.py).
set -e
IN=$1; B=$2; mkdir -p $B; cd $B
module load AMBER/24; source /shared/EL9/explorer/AMBER/24/amber.sh
python3 $IN/prep_complex.py $IN/1TQN.pdb .
# strip prose comment lines (before MASS) so LEaP does not parse them as keywords; parameters untouched
(echo "Giammona heme (frcmod.hemall, prose header removed)"; sed -n "/^MASS/,\$p" $IN/frcmod.hemall) > frcmod.hemall.clean
HEADER="source leaprc.protein.ff14SB
source leaprc.water.tip3p
loadamberparams frcmod.hemall.clean
loadamberprep $IN/heme_all.in
mol = loadpdb complex_noH.pdb"
printf "%s\nsolvateoct mol TIP3PBOX 12.0\ncharge mol\ncheck mol\nquit\n" "$HEADER" > p1.in
tleap -f p1.in > p1.log 2>&1 || true
NW=$(grep -o "Added [0-9]* residues" p1.log | head -1 | awk '{print $2}')
Q=$(grep "Total unperturbed charge" p1.log | tail -1 | awk '{print $NF}')
echo "pass1 charge=$Q waters=$NW"
read NPOS NNEG < <(python3 - <<PY
nw=$NW; q=round(float("$Q")); ns=round(nw*0.15/55.5)
print(*((ns-q, ns) if q<0 else (ns, ns+q)))
PY
)
printf "%s\nsolvateoct mol TIP3PBOX 12.0\naddIonsRand mol Na+ $NPOS\naddIonsRand mol Cl- $NNEG\ncharge mol\ncheck mol\nsaveamberparm mol system.prmtop system.inpcrd\nsavepdb mol system_leap.pdb\nquit\n" "$HEADER" > p2.in
tleap -f p2.in > p2.log 2>&1
tail -25 p2.log
cat > hmr.in <<H
parm system.prmtop
HMassRepartition
outparm system_hmr.prmtop system.inpcrd
H
parmed -n -O -i hmr.in > hmr.log 2>&1 || parmed -O -i hmr.in > hmr.log 2>&1
ls -la system*.prmtop system.inpcrd
