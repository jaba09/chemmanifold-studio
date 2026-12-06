#!/bin/bash
# usage: diskguard.sh LOG [MIN_GB] -> blocks while free space on / is below MIN_GB (default 3), logging once per pause
LOG=${1:?}; MIN=${2:-3}; said=0
while [ "$(df -BG --output=avail / | tail -1 | tr -dc 0-9)" -lt "$MIN" ]; do
  [ $said = 0 ] && echo "diskguard: paused, free < ${MIN} GB $(date -Is)" >> "$LOG"; said=1; sleep 300
done
[ $said = 1 ] && echo "diskguard: resumed $(date -Is)" >> "$LOG"; exit 0
