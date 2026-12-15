#!/bin/bash
# E10b end-of-run chain (called by openfoam/e10b/run_e10b.sh after "driver done"): score (scripts/50_e10b_score.py ->
# results/e10b), append the RESULT rows to docs/experiments/LOG.md section "E10b" (last section), commit, merge the
# remote branch, push to claude/project-thread-aow9v4, and write /home/ubuntu/runs/e10b/FINISHED (the watcher that
# sends the final report waits for it). Idempotent: does nothing if FINISHED exists.
W=/home/ubuntu/e6-wt; X=/home/ubuntu/runs/e10b; P=/home/ubuntu/pc_moe_nox/.venv/bin/python; BR=claude/project-thread-aow9v4
[ -f $X/FINISHED ] && exit 0
cd $W || exit 1
echo "finish start $(date -Is)"
$P -I scripts/50_e10b_score.py results/e10b > $X/logs/score.out 2>&1; echo "score rc=$?"
cp $X/progress.tsv results/e10b/progress.tsv 2>/dev/null
sed -i "/^| E10b-[abc] RESULT |/d" docs/experiments/LOG.md   # 15 Dec: rescoring replaces earlier automatic rows
if true; then
  $P -I - <<'PY'
import csv
rows = list(csv.DictReader(open("results/e10b/e10b_verdicts.csv")))
with open("docs/experiments/LOG.md", "a") as fh:
    for r in rows:
        v = r["verdict"]; v = "Reported." if v == "reported" else f"**{v[0].upper() + v[1:]}** (scripts/50_e10b_score.py, automatic)."
        fh.write(f"| {r['id']} RESULT | | {r['numbers'].replace('|', 'abs')}. results/e10b. | {v} |\n")
PY
fi
git add -f results/e10b docs/experiments/LOG.md
git commit -q -m "E10b results: Case A pairs added to full D6 (b0123), automatic scoring (scripts/50_e10b_score.py, results/e10b)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"; echo "commit rc=$? $(git rev-parse --short HEAD)"
ok=1
for k in 1 2 3 4; do
  git fetch -q origin $BR && git merge -q --no-edit FETCH_HEAD && git push -q origin HEAD:$BR && { ok=0; break; }
  sleep $((15 * k))
done
echo "push rc=$ok $(git rev-parse --short HEAD) $(date -Is)"
echo "push_rc=$ok head=$(git rev-parse --short HEAD) $(date -Is)" > $X/FINISHED
