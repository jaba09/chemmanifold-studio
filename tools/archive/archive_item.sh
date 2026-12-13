#!/bin/bash
# usage: archive_item.sh AREA DIR [--keep-local]
# Stream DIR as tar.zst to sim1box:AREA/NAME.tar.zst (per-file sha256 taken while reading), stream it back and verify
# the archive sha256 and every member's sha256/size. Only if all pass: record in MANIFEST, upload lists, then prune DIR
# locally: remove every file >= 5 MB and everything under processor*/ or numeric time dirs; keep small files (logs,
# scores, configs) and write ARCHIVED_IN_DROPBOX.txt. Any failure: nothing deleted, exit 1.
set -uo pipefail
AREA=$1; D=$(readlink -f "$2"); NAME=$(basename "$D"); KEEP=${3:-}
R=$HOME/.local/bin/rclone; A=$HOME/archive; M=$A/MANIFEST.tsv; T=$A/tmp/$NAME; REM=sim1box:$AREA/$NAME.tar.zst
mkdir -p $T $A/lists; log() { echo "$(date '+%F %T') [$NAME] $*" | tee -a $A/archive.log; }
[ -d "$D" ] || { log "SKIP not a dir"; exit 1; }
# in use? (cwd, open files, cmdlines)
U=$(python3 -I $A/inuse.py "$D"); [ -n "$U" ] && { log "SKIP in use: $U"; exit 1; }
free=$(df -BM --output=avail / | tail -1 | tr -dc 0-9); [ "$free" -lt 3584 ] && { log "SKIP free ${free}M < 3.5G"; exit 1; }
SB=$(du -sb "$D" | cut -f1)
log "upload start ($SB bytes) -> $REM"
t0=$(date +%s)
nice -n19 ionice -c3 python3 -I $A/tar_hash.py "$D" $T/list $T/sha256 | nice -n19 zstd -q -T2 -3 \
  | tee >(sha256sum | cut -c1-64 > $T/up.sha) >(wc -c > $T/up.size) | $R rcat "$REM" || { log "FAIL upload"; exit 1; }
t1=$(date +%s); sleep 3
log "uploaded $(cat $T/up.size) bytes in $((t1-t0)) s; verifying"
$R cat "$REM" | tee >(sha256sum | cut -c1-64 > $T/dn.sha) | zstd -dc \
  | nice -n19 python3 -I $A/verify_tar.py $T/sha256 $T/list > $T/verify.txt 2>&1; vrc=$?; sleep 3
t2=$(date +%s); RS=$($R size --json "$REM" | python3 -c 'import json,sys;print(json.load(sys.stdin)["bytes"])')
NF=$(wc -l < $T/sha256); NL=$(grep -c . $T/list)
log "verify rc=$vrc $(head -1 $T/verify.txt); remote size $RS; up/down sha $(cat $T/up.sha | cut -c1-12)/$(cat $T/dn.sha | cut -c1-12) ($((t2-t1)) s)"
if [ $vrc != 0 ] || [ "$(cat $T/up.sha)" != "$(cat $T/dn.sha)" ] || [ "$RS" != "$(cat $T/up.size)" ]; then
  log "FAIL verify: local kept"; exit 1; fi
cp $T/list $A/lists/$NAME.list; cp $T/sha256 $A/lists/$NAME.sha256; gzip -f $A/lists/$NAME.list $A/lists/$NAME.sha256
[ -f $M ] || echo -e "date\tsource_path\tsource_bytes\tfiles\tarchive\tarchive_bytes\tarchive_sha256\tremote\tverified\tlocal_status" > $M
st="pruned (model files kept; other files >=5MB, processor*/, time dirs removed; small files kept)"; [ "$KEEP" = --keep-local ] && st="local kept"
echo -e "$(date -Is)\t$D\t$SB\t$NF\t$NAME.tar.zst\t$(cat $T/up.size)\t$(cat $T/up.sha)\t$REM\tdownload sha256 + per-file sha256 OK ($NF/$NF)\t$st" >> $M
$R copy $M sim1box: && $R copy $A/lists/$NAME.list.gz sim1box:lists/ && $R copy $A/lists/$NAME.sha256.gz sim1box:lists/ || { log "FAIL manifest upload: local kept"; exit 1; }
if [ "$KEEP" != --keep-local ]; then
  python3 -I $A/prune.py "$D" | tee -a $A/archive.log
  echo "Full copy archived $(date -Is) to Dropbox $REM (Apps/sim1-archive-javier/$AREA/). Large files, processor*/ and time dirs removed here; restore: rclone cat $REM | zstd -dc | tar -C $(dirname "$D") -xf -  (file list: ~/archive/lists/$NAME.list.gz)" > "$D/ARCHIVED_IN_DROPBOX.txt"
fi
log "DONE local now $(du -sb "$D" | cut -f1) bytes; free $(df -h --output=avail / | tail -1)"
rm -rf $T
