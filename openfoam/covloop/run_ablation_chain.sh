#!/bin/bash
# COVLOOP after iteration 6 (queued behind covloop-iter6-25, approved 2026-12-06):
# (0) coverage C, C_data, C_ref (scripts/36) for iter0, iter3, iter4b, iter6, iter6n0;
# (1) nested-data ablation at one recipe (seeded-only, elem recipe, w-hrr 20, w-nox 0 if ens_iter6n0 passes Case B 2 ms else 2):
#     D3 = iter1-3, D4 = iter1-4, D6 = iter1-4+6 (iter5 had no sampling; D6 reuses the iter6 nox0/nox2 models of that recipe);
# (2) capacity: D6 with 12 experts (instead of 6; top-2 routing, so inference cost per cell unchanged);
# each 4-seed mean ensemble: Case B 2 ms gate (+10 ms leg if pass), Case A 25 ms leg (frozen wall); per seed: G0c and Case B 2 ms.
R=/home/ubuntu/runs/covloop; P=/home/ubuntu/pc_moe_nox/.venv/bin/python; W=/home/ubuntu/covloop-wt; T=$R/tools
cd $R; LOG=logs/ablation.walltime; mkdir -p ablation7 coverage
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
FM="flowRatePatch(name=wall-fff-fluid-exhaust),flowRatePatch(name=outlet-lab)"; NM="outletNOx_wall-fff-fluid-exhaust,outletNOx_outlet-lab"
echo "waiting for covloop-iter6-25 $(date -Is)" >> $LOG
while systemctl --user is-active -q covloop-iter6-25; do sleep 60; done
echo "start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
members() { local d=$1; shift; local o=""; for s in "$@"; do o="$o${o:+,}$R/$d$s"; done; echo $o; }
# ---------------- (0) coverage
NB=$R/nobudget
for c in caseB_moe_iter3elem_10ms; do $P -I $W/openfoam/covloop/shadow_to_npz.py $R/$c/shadow.npz $R/$c/processor*/shadowDI.csv > $R/$c/shadow.txt 2>&1; done
taskset -c 0-15 bash $T/nobudget_prep.sh caseB_moe_6_ens_iter6_2ms 0.051 0.052 > logs/cov_prep_iter6B.log 2>&1
taskset -c 0-15 bash $T/nobudget_prep.sh caseB_moe_6_ens_iter6n0_2ms 0.051 0.052 > logs/cov_prep_iter6n0B.log 2>&1
REFS="--ref B:$NB/caseB_smoke50_ref/0.05:$NB/caseB_smoke50_ref/0.05/V --ref A:$R/caseA_arc22_ctrl_fix_full/0.31:$R/caseA_diag/0.3075/V:2e-5"
LB() { echo "--leg $1:$NB/$2/0.052,$NB/$2/0.0555,$NB/$2/0.0585:$NB/$2/0.06/V:$R/$2/shadow.npz"; }
LA() { echo "--leg $1:$R/${2}_full/0.31,$R/${2}_full/0.3175,$R/${2}_full/0.32:$R/caseA_diag/0.3075/V:$R/$2/shadow.npz"; }
LB2() { echo "--leg $1:$NB/$2/0.051,$NB/$2/0.052:$NB/$2/0.052/V:$R/$2/shadow.npz"; }
cov() { local lab=$1; shift; taskset -c 0-15 $P -I $W/scripts/36_coverage_eval.py --label $lab "$@" --np 16 --cache-dir coverage --out coverage/$lab.json > logs/coverage_$lab.log 2>&1; echo "coverage $lab rc=$? $(date -Is)" >> $LOG; }
cov iter0 --model $(members iter0/train_r 0 1) $REFS
cov iter3 --model $R/iter3/elem $REFS $(LB B10 caseB_moe_iter3elem_10ms)
cov iter4b --model $(members iter4b/seed_s 0 1 2 3) $REFS $(LB B10 caseB_moe_4b_ens_s0123_10ms) $(LA A25 caseA25_moe_ens_s0123)
cov iter6 --model $(members iter6/noxb_s 0 1 2 3) $REFS $(LB2 B2 caseB_moe_6_ens_iter6_2ms) $(LA A25 caseA25_moe_ens_iter6)
cov iter6n0 --model $(members iter6/nox0_s 0 1 2 3) $REFS $(LB2 B2 caseB_moe_6_ens_iter6n0_2ms) $(LA A25 caseA25_moe_ens_iter6n0)
# ---------------- recipe choice
if grep -q "gate B ens_iter6n0: .*GATE PASS" logs/iter6_25.walltime; then WN=0; D6=nox0; else WN=2; D6=nox2; fi
echo "recipe: w-hrr 20, w-nox $WN (D6 = iter6/${D6}_s0-3) $(date -Is)" >> $LOG
nsum() { $P -c "import numpy as np,sys; print(sum(len(np.load(f)['T']) for f in sys.argv[1:]))" "$@"; }
S3="iter1/pairs_seeded.npz iter2/pairs_seeded.npz iter3/pairs_seeded.npz"; S4="$S3 iter4/pairs_seeded.npz"; S6="$S4 iter6/pairs_seeded.npz"
train() { # out seed cores threads experts files...
  local out=$1 seed=$2 cores=$3 th=$4 ex=$5; shift 5; local NS=$(nsum "$@")
  echo "train $out start $(date -Is) (seeded $NS, experts $ex)" >> $LOG
  taskset -c $cores $P -I $W/scripts/27_train_moe.py $out general/pairs.npz "$@" --segments general/segments.npz --seed $seed --threads $th \
    --experts $ex --dt-min 1e-6 --dt-max 1e-3 --subset $NS --subset-from-first --epochs-expert 15 --epochs-joint 20 \
    --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox $WN > logs/$(echo $out | tr / _).log 2>&1
  echo "train $out rc=$? $(date -Is)" >> $LOG
}
for s in 0 1 2 3; do train ablation7/D3_s$s $s $((2*s))-$((2*s+1)) 2 6 $S3 & done
for s in 0 1 2 3; do train ablation7/D4_s$s $s $((8+2*s))-$((9+2*s)) 2 6 $S4 & done
wait
for s in 0 1 2 3; do train ablation7/D6x12_s$s $s $((4*s))-$((4*s+3)) 4 12 $S6 & done
wait
for s in 0 1 2 3; do ln -sfn $R/iter6/${D6}_s$s ablation7/D6_s$s; done
mkens() { local n=$1; mkdir -p ablation7/$n; cp ablation7/${n}_s0/chemmanifold_tests.txt ablation7/$n/
  { echo "chemmanifold_ensemble 1"; echo "# COVLOOP ablation7 $n (4-seed mean)"; echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4";
    for s in 0 1 2 3; do echo "member $R/ablation7/${n}_s$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done; } > ablation7/$n/chemmanifold_model.txt; }
for n in D3 D4 D6 D6x12; do mkens $n; done
taskset -c 0-15 $P -I $W/scripts/33_moe_onestep_cells.py $(for n in D3 D4 D6 D6x12; do for s in 0 1 2 3; do echo -n "ablation7/${n}_s$s "; done; done) \
  --cells ablate/cells_B_test.npz ablate/cells_A_test.npz iter3/test_projleg_shadow.npz --np 16 --out ablation7/g0c.json > logs/ablation7_g0c.log 2>&1
echo "g0c done $(date -Is)" >> $LOG
gateB() { # name model_dir cores
  local C=caseB_moe_7_${1}_2ms
  taskset -c $3 bash $T/run_leg.sh $2 $C 0.052 0.0001 > logs/$C.runleg 2>&1
  $P -I $T/leg_gate.py $R/$C > $R/$C/gate.txt 2>&1; local g=$?
  $P -I $W/openfoam/covloop/shadow_to_npz.py $R/$C/shadow.npz $R/$C/processor*/shadowDI.csv > $R/$C/shadow.txt 2>&1
  echo "gate B $1: $(tail -1 $R/$C/gate.txt) | $(grep 'NO (T0' $R/$C/shadow.txt) $(date -Is)" >> $LOG; return $g
}
legB10() { local C=caseB_moe_7_${1}_10ms
  taskset -c $3 bash $T/run_leg.sh $2 $C 0.06 0.0005 > logs/$C.runleg 2>&1
  $P -I $W/openfoam/covloop/shadow_to_npz.py $R/$C/shadow.npz $R/$C/processor*/shadowDI.csv > $R/$C/shadow.txt 2>&1
  echo "10ms $1 done $(date -Is) | $(head -1 $R/$C/shadow.txt) | $(grep 'NO (T0' $R/$C/shadow.txt)" >> $LOG; }
legA() { local C=caseA25_moe_7_$1
  FIXWALL=1 bash $T/run_legA.sh $2 $C 0.325 0.0025 $3 > logs/$C.runleg 2>&1; local rc=$?
  $P -I $W/openfoam/covloop/shadow_to_npz.py $R/$C/shadow.npz $R/$C/processor*/shadowDI.csv > $R/$C/shadow.txt 2>&1
  echo "leg25 $1 rc=$rc $(date -Is) | $(head -1 $R/$C/shadow.txt) | $(grep 'NO (T0' $R/$C/shadow.txt)" >> $LOG; }
# per-seed Case B 2 ms legs (spread), 2 at a time
for n in D3 D4 D6 D6x12; do
  gateB ${n}_s0 $R/ablation7/${n}_s0 0-7 & gateB ${n}_s1 $R/ablation7/${n}_s1 8-15 & wait
  gateB ${n}_s2 $R/ablation7/${n}_s2 0-7 & gateB ${n}_s3 $R/ablation7/${n}_s3 8-15 & wait
done
# ensembles: Case B 2 ms (+10 ms) on 0-7 and Case A 25 ms on 8-15
for n in D3 D4 D6 D6x12; do
  ( gateB $n $R/ablation7/$n 0-7 && legB10 $n $R/ablation7/$n 0-7 ) &
  legA $n $R/ablation7/$n 8-15 &
  wait
done
echo "chain done $(date -Is)" >> $LOG
