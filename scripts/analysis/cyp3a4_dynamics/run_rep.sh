#!/bin/bash
# usage: run_rep.sh <builddir> <rundir> <seed> <target_ns> ; called inside an sbatch GPU job. Resumable (5 ns segments).
PMEMD=${PMEMD:-pmemd.cuda}; B=$1; R=$2; SEED=$3; TARGET=$4; END_BY=${5:-0}   # END_BY: epoch seconds after which no new segment starts
module load AMBER/24 cuda/12.3.0; source /shared/EL9/explorer/AMBER/24/amber.sh
mkdir -p $R; cd $R
NSOL=$(python3 -c "import json;print(json.load(open('$B/info.json'))['nsolute_atoms'])")
PRM=$B/system_hmr.prmtop
RES="restraintmask='!(:WAT,Na+,Cl-)&!@H=',"
cp $B/disang.rst .
log(){ echo "$(date +%T) $*" >> progress.log; }
if [ ! -f equil.done ]; then
cat > min.in <<M
min
 &cntrl
  imin=1, maxcyc=6000, ncyc=3000, ntb=1, cut=9.0, ntr=1, restraint_wt=10.0, $RES nmropt=1, ntpr=500,
 /
 &wt type='END' /
DISANG=disang.rst
M
cat > heat.in <<M
heat NVT
 &cntrl
  imin=0, irest=0, ntx=1, ig=$SEED, nstlim=50000, dt=0.002, ntc=2, ntf=2, ntb=1, cut=9.0,
  ntt=3, gamma_ln=2.0, tempi=10.0, temp0=300.0, ntr=1, restraint_wt=10.0, $RES nmropt=1, ntpr=5000, ntwx=0, ntwr=50000,
 /
 &wt type='TEMP0', istep1=0, istep2=40000, value1=10.0, value2=300.0 /
 &wt type='END' /
DISANG=disang.rst
M
mkeq(){ # name wt nstlim
cat > $1.in <<M
NPT eq $1
 &cntrl
  imin=0, irest=1, ntx=5, ig=$SEED, nstlim=$3, dt=0.002, ntc=2, ntf=2, ntb=2, ntp=1, barostat=2, pres0=1.0, taup=2.0,
  cut=9.0, ntt=3, gamma_ln=2.0, temp0=300.0, ntr=1, restraint_wt=$2, $RES nmropt=1, ntpr=5000, ntwx=0, ntwr=50000,
 /
 &wt type='END' /
DISANG=disang.rst
M
}
mkeq eq1 10.0 100000; mkeq eq2 2.0 150000; mkeq eq3 0.5 150000; mkeq eq4 0.1 150000
[ "$TEST" = 1 ] && sed -i -E "s/maxcyc=6000/maxcyc=20/; s/ncyc=3000/ncyc=10/; s/nstlim=[0-9]+/nstlim=20/; s/ntwr=[0-9]+/ntwr=20/; s/barostat=2/barostat=2, mcbarint=10/" min.in heat.in eq?.in
log minimise; $PMEMD -O -i min.in -p $PRM -c $B/system.inpcrd -ref $B/system.inpcrd -o min.out -r min.rst7 || exit 1
log heat; $PMEMD -O -i heat.in -p $PRM -c min.rst7 -ref min.rst7 -o heat.out -r heat.rst7 || exit 1
prev=heat.rst7
for e in eq1 eq2 eq3 eq4; do
  log $e; $PMEMD -O -i $e.in -p $PRM -c $prev -ref min.rst7 -o $e.out -r $e.rst7 || exit 1; prev=$e.rst7
done
cp $prev equil.rst7; touch equil.done; log "equilibration done (1.0 ns total)"
fi
cat > prod.in <<M
production segment
 &cntrl
  imin=0, irest=1, ntx=5, ig=SEEDX, nstlim=1250000, dt=0.004, ntc=2, ntf=2, ntb=2, ntp=1, barostat=2, pres0=1.0, taup=2.0,
  cut=9.0, ntt=3, gamma_ln=1.0, temp0=300.0, ntr=0, nmropt=1, ntpr=25000, ntwx=5000, ntwr=250000, ntwprt=$NSOL, ioutfm=1, iwrap=0,
 /
 &wt type='END' /
DISANG=disang.rst
M
[ "$TEST" = 1 ] && sed -i -E "s/nstlim=[0-9]+/nstlim=20/; s/barostat=2/barostat=2, mcbarint=10/; s/ntwr=[0-9]+/ntwr=20/; s/ntpr=[0-9]+/ntpr=10/; s/ntwx=[0-9]+/ntwx=10/" prod.in
NSEG=$(python3 -c "print(int(round($TARGET/5.0)))")
for ((s=0;s<NSEG;s++)); do
  T=$(printf "%03d" $s)
  [ -f seg_$T.done ] && continue
  if [ "$END_BY" -gt 0 ] && [ $(date +%s) -gt $END_BY ]; then log "time guard: stopping before segment $s"; exit 0; fi
  if [ $s -eq 0 ]; then C=equil.rst7; else C=seg_$(printf "%03d" $((s-1))).rst7; fi
  # re-image the heme next to Cys442 in the restart (see fix_image.py); harmless if already consistent
  module load python/3.13.5 2>/dev/null; /scratch/shenoy.am/cyp3a4_dynamics/venv/bin/python /scratch/shenoy.am/cyp3a4_dynamics/inputs/fix_image.py $C $B >> progress.log 2>&1
  sed "s/SEEDX/$((SEED*1000+s))/" prod.in > prod_$T.in
  t0=$(date +%s)
  $PMEMD -O -i prod_$T.in -p $PRM -c $C -o seg_$T.out -r seg_$T.rst7 -x seg_$T.nc -inf seg_$T.info || { log "segment $s FAILED"; exit 1; }
  touch seg_$T.done
  dt=$(( $(date +%s) - t0 )); log "segment $s done ($(( (s+1)*5 )) ns) in ${dt}s -> $(( 5*86400/dt )) ns/day"
done
log "ALL DONE"; touch finished
