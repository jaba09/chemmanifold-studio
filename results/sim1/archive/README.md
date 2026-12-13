# sim1 -> Dropbox archive (13 Dec 2026)

Finished, unused run folders were archived to Javier's Dropbox (App folder `Apps/sim1-archive-javier/`, rclone remote `sim1box:`) and then trimmed on sim1.

- `MANIFEST.tsv`: one row per archived folder (source path, bytes, file count, archive sha256, remote path, check result). Copy at `sim1box:MANIFEST.tsv`.
- Per-file lists and sha256 of every source: `~/archive/lists/` on sim1 and `sim1box:lists/`.
- Procedure (`tools/archive/archive_item.sh`): tar streamed through zstd -3 into Dropbox while each file is hashed; the archive is streamed back and its sha256 plus every member's sha256 and size are compared with the source. Only after a full pass is the local folder trimmed (`prune.py`): files >= 5 MB, `processor*/` and time dirs removed; small files (logs, scores, configs) and model files kept, plus `ARCHIVED_IN_DROPBOX.txt`.
- Restore: `rclone cat sim1box:<area>/<name>.tar.zst | zstd -dc | tar -C <parent dir> -xf -`
- `disk_cleanup_12dec.txt`: the lossless gzip pass of 12 Dec (gunzip before reuse).
