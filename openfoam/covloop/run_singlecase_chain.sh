#!/bin/bash
# COVLOOP single-case test (approved by Javier 10 Dec 11:19 CET): does one network for both flames hurt?
# 1) case-pure iter1/iter2 pairs: scripts/28 rerun on the iter1/iter2 starts_used split by case (same settings, --seed 0);
# 2) recipe = D6 (seeded-only, elem, w-hrr 20, w-nox 0, 6 experts, 15+20 epochs), seeds 0-3:
#    B-only = iter1B+iter2B+iter3+iter4, A-only = iter1A+iter2A+iter6, Bsub = B-only subsampled to the A-only size;
#    reference D6 = ablation7/D6 (iter1-4+6, mixed, already trained and scored);
# 3) per set: P_ref B/A (scripts/36), G0c, per-seed Case B 2 ms, ensemble Case B 2 ms (+10 ms if pass) and Case A 25 ms + NO budget.
R=/home/ubuntu/runs/covloop; P=/home/ubuntu/pc_moe_nox/.venv/bin/python; W=/home/ubuntu/covloop-wt; T=$R/tools
cd $R; LOG=logs/singlecase.walltime; S=singlecase
SP="H2 H O O2 OH H2O HO2 H2O2 CH4 CH3 CO CO2 CH2O CH3OH C2H2 C2H4 C2H6 N2 NO NO2 N2O HCN"
FM="flowRatePatch(name=wall-fff-fluid-exhaust),flowRatePatch(name=outlet-lab)"; NM="outletNOx_wall-fff-fluid-exhaust,outletNOx_outlet-lab"
echo "start $(date -Is) $(cd $W; git rev-parse --short HEAD)" >> $LOG
# ---- 1) case-pure iter1/iter2 pairs
hs() { # name starts per_start
  taskset -c 0-15 $P -I $W/scripts/28_hole_sampling.py $S/$1 $S/$2 --general general/pairs.npz --max-starts 15000 --per-start $3 \
    --dt-min 1e-6 --dt-max 1e-3 --np 16 --seed 0 > logs/singlecase_hs_$1.log 2>&1
  echo "holes $1 rc=$? $(head -2 logs/singlecase_hs_$1.log | tr '\n' ' ') $(date -Is)" >> $LOG
  $P -c "import numpy as np; d=dict(np.load('$S/$1/pairs_seeded.npz',allow_pickle=True)); d['case']=np.array(['$1'[-1]]*len(d['T'])); np.savez('$S/$1/pairs_seeded.npz',**d)"
}
hs iter1A iter1A_starts.npz 12; hs iter1B iter1B_starts.npz 12; hs iter2A iter2A_starts.npz 24; hs iter2B iter2B_starts.npz 24
$P - >> $LOG 2>&1 <<PY
import numpy as np
n=lambda f: len(np.load(f)['T'])
for it,orig in (("iter1",74502),("iter2",179168)):
    a,b=n(f"$S/{it}A/pairs_seeded.npz"),n(f"$S/{it}B/pairs_seeded.npz")
    print(f"pair check {it}: A {a} + B {b} = {a+b} vs original {orig} ({100*(a+b-orig)/orig:+.1f} %)")
PY
B="$S/iter1B/pairs_seeded.npz $S/iter2B/pairs_seeded.npz iter3/pairs_seeded.npz iter4/pairs_seeded.npz"
A="$S/iter1A/pairs_seeded.npz $S/iter2A/pairs_seeded.npz iter6/pairs_seeded.npz"
nsum() { $P -c "import numpy as np,sys; print(sum(len(np.load(f)['T']) for f in sys.argv[1:]))" "$@"; }
NA=$(nsum $A); NB=$(nsum $B)
$P - <<PY
import numpy as np
fs="$B".split(); rng=np.random.default_rng(7)
D=[dict(np.load(f,allow_pickle=True)) for f in fs]; N=sum(len(d['T']) for d in D)
k=np.sort(rng.choice(N, $NA, replace=False))
out={key: np.concatenate([np.asarray(d[key]) for d in D])[k] for key in ("T","Y","dt","dY","family")}
np.savez("$S/Bsub_pairs.npz", species=D[0]["species"], origin="physics-seeded", **out)
PY
echo "sets: A-only $NA pairs, B-only $NB pairs, Bsub $NA pairs (B-only subsampled, rng 7), D6 reference 2184110 $(date -Is)" >> $LOG
train() { # out seed cores threads files...
  local out=$1 seed=$2 cores=$3 th=$4; shift 4; local NS=$(nsum "$@")
  echo "train $out start $(date -Is) (seeded $NS)" >> $LOG
  taskset -c $cores $P -I $W/scripts/27_train_moe.py $out general/pairs.npz "$@" --segments general/segments.npz --seed $seed --threads $th \
    --experts 6 --dt-min 1e-6 --dt-max 1e-3 --subset $NS --subset-from-first --epochs-expert 15 --epochs-joint 20 \
    --w-rate 1 --w-state 0.05 --state-mode rel --w-hrr 20 --w-elem 10 --w-nox 0 > logs/$(echo $out | tr / _).log 2>&1
  echo "train $out rc=$? $(date -Is)" >> $LOG
}
for s in 0 1 2 3; do train $S/A_s$s $s $((2*s))-$((2*s+1)) 2 $A & done
for s in 0 1 2 3; do train $S/B_s$s $s $((8+2*s))-$((9+2*s)) 2 $B & done
wait
for s in 0 1 2 3; do train $S/Bsub_s$s $s $((4*s))-$((4*s+3)) 4 $S/Bsub_pairs.npz & done
wait
mkens() { local n=$1; mkdir -p $S/$n; cp $S/${n}_s0/chemmanifold_tests.txt $S/$n/
  { echo "chemmanifold_ensemble 1"; echo "# COVLOOP single-case $n (4-seed mean)"; echo "blend mean"; echo "n_species 22"; echo "species $SP"; echo "members 4";
    for s in 0 1 2 3; do echo "member $R/$S/${n}_s$s/chemmanifold_model.txt -1e30 1e30 0 -1e30 1e30 0"; done; } > $S/$n/chemmanifold_model.txt; }
for n in A B Bsub; do mkens $n; done
mem() { echo $R/$S/${1}_s0,$R/$S/${1}_s1,$R/$S/${1}_s2,$R/$S/${1}_s3; }
NB2=$R/nobudget; REFS="--ref B:$NB2/caseB_smoke50_ref/0.05:$NB2/caseB_smoke50_ref/0.05/V --ref A:$R/caseA_arc22_ctrl_fix_full/0.31:$R/caseA_diag/0.3075/V:2e-5"
for n in A B Bsub; do taskset -c 0-15 $P -I $W/scripts/36_coverage_eval.py --label sc_$n --model $(mem $n) $REFS --np 16 --cache-dir coverage --out coverage/sc_${n}_Pref.json > logs/coverage_sc_$n.log 2>&1; done
taskset -c 0-15 $P -I $W/scripts/33_moe_onestep_cells.py $(for n in A B Bsub; do for s in 0 1 2 3; do echo -n "$S/${n}_s$s "; done; done) \
  --cells ablate/cells_B_test.npz ablate/cells_A_test.npz iter3/test_projleg_shadow.npz --np 16 --out $S/g0c.json > logs/singlecase_g0c.log 2>&1
echo "P_ref + g0c done $(date -Is)" >> $LOG
gateB() { # name model_dir cores
  bash $T/diskguard.sh $LOG 3; local C=caseB_moe_8_${1}_2ms
  taskset -c $3 bash $T/run_leg.sh $2 $C 0.052 0.0001 > logs/$C.runleg 2>&1
  $P -I $T/leg_gate.py $R/$C > $R/$C/gate.txt 2>&1; local g=$?
  $P -I $W/openfoam/covloop/shadow_to_npz.py $R/$C/shadow.npz $R/$C/processor*/shadowDI.csv > $R/$C/shadow.txt 2>&1
  echo "gate B $1: $(tail -1 $R/$C/gate.txt) | $(grep 'NO (T0' $R/$C/shadow.txt) $(date -Is)" >> $LOG
  bash $T/cleanleg.sh $C >> $LOG 2>&1; return $g; }
legB10() { bash $T/diskguard.sh $LOG 3; local C=caseB_moe_8_${1}_10ms
  taskset -c $3 bash $T/run_leg.sh $2 $C 0.06 0.0005 > logs/$C.runleg 2>&1
  $P -I $W/openfoam/covloop/shadow_to_npz.py $R/$C/shadow.npz $R/$C/processor*/shadowDI.csv > $R/$C/shadow.txt 2>&1
  echo "10ms $1 done $(date -Is) | $(head -1 $R/$C/shadow.txt) | $(grep 'NO (T0' $R/$C/shadow.txt)" >> $LOG
  bash $T/cleanleg.sh $C >> $LOG 2>&1; }
legA() { # name model_dir cores members
  bash $T/diskguard.sh $LOG 3; local C=caseA25_moe_8_$1
  FIXWALL=1 bash $T/run_legA.sh $2 $C 0.325 0.0025 $3 > logs/$C.runleg 2>&1; local rc=$?
  $P -I $W/openfoam/covloop/shadow_to_npz.py $R/$C/shadow.npz $R/$C/processor*/shadowDI.csv > $R/$C/shadow.txt 2>&1
  echo "leg25 $1 rc=$rc $(date -Is) | $(head -1 $R/$C/shadow.txt) | $(grep 'NO (T0' $R/$C/shadow.txt)" >> $LOG
  taskset -c $3 bash $T/prepA.sh $C 0.305 0.31 0.315 0.32 0.325 > logs/scoreprep_$C.log 2>&1
  taskset -c $3 bash $T/prepA_full.sh $C 0.31 0.3125 0.3175 0.32 > logs/nobudgetA_prep_$C.log 2>&1
  taskset -c $3 $P -I $W/scripts/34_no_budget.py $R/${C}_full $4 --leg $R/$C --V $R/caseA_diag/0.3075/V --depth 0.013888889 \
    --flow-mon "$FM" --nox-mon "$NM" --no-col 2 --times 0.31 0.3125 0.3175 0.32 --pairs --np 8 --out $R/nobudget/$C.json > logs/nobudget_$C.log 2>&1
  echo "nobudgetA $C rc=$? $(date -Is)" >> $LOG
  bash $T/cleanleg.sh $C >> $LOG 2>&1; }
for n in A B Bsub; do
  gateB ${n}_s0 $R/$S/${n}_s0 0-7 & gateB ${n}_s1 $R/$S/${n}_s1 8-15 & wait
  gateB ${n}_s2 $R/$S/${n}_s2 0-7 & gateB ${n}_s3 $R/$S/${n}_s3 8-15 & wait
done
for n in A B Bsub; do
  ( gateB $n $R/$S/$n 0-7 && legB10 $n $R/$S/$n 0-7 ) &
  legA $n $R/$S/$n 8-15 $(mem $n) &
  wait
done
echo "chain done $(date -Is)" >> $LOG
