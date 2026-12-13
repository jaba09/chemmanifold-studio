#!/usr/bin/env python3
"""Stream a tar from stdin, hash every regular member, compare with a `sha256sum` list (paths relative to tar root).
usage: zstd -dc X.tar.zst | python3 -I verify_tar.py SOURCE.sha256 SOURCE.list
Exit 0 only if every source file is present with the same sha256, sizes match, and no extra files exist."""
import hashlib, sys, tarfile

want = {}
for line in open(sys.argv[1]):
    h, p = line.rstrip("\n").split("  ", 1)
    want[p] = h
sizes = {}
for line in open(sys.argv[2]):
    y, s, p = line.rstrip("\n").split("\t", 2)
    if y == "f":
        sizes[p] = int(s)
got, bad, extra, nbytes = {}, [], [], 0
with tarfile.open(fileobj=sys.stdin.buffer, mode="r|") as tf:
    for m in tf:
        if not m.isfile():
            continue
        f = tf.extractfile(m); h = hashlib.sha256()
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
        got[m.name] = h.hexdigest(); nbytes += m.size
        if m.name not in want:
            extra.append(m.name)
        elif got[m.name] != want[m.name] or m.size != sizes.get(m.name):
            bad.append(m.name)
missing = sorted(set(want) - set(got))
print(f"members {len(got)} / source {len(want)}, bytes {nbytes}, mismatched {len(bad)}, missing {len(missing)}, extra {len(extra)}")
for p in (bad + missing + extra)[:20]:
    print("  !", p)
sys.exit(0 if not (bad or missing or extra) and len(got) == len(want) else 1)
