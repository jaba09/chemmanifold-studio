#!/bin/bash
# usage: run_queue.sh QUEUE_FILE   (lines: AREA<TAB>DIR); skips DIRs already in MANIFEST; stops if free < 3.5 GB
A=$HOME/archive
while IFS=$'\t' read -r area dir; do
  [ -z "$area" ] || [[ $area == \#* ]] && continue
  grep -qF "$(readlink -f $dir)"$'\t' $A/MANIFEST.tsv 2>/dev/null && { echo "skip (done) $dir"; continue; }
  bash $A/archive_item.sh "$area" "$dir" < /dev/null; echo "rc=$? $dir"
done < "$1"
echo "QUEUE DONE $(date -Is)"
