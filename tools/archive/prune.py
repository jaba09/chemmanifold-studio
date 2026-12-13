#!/usr/bin/env python3
# usage: prune.py DIR -> keep model files; remove other files >=5MB and all files under processor*/ or numeric time dirs; drop empty dirs
import os, re, sys
d = sys.argv[1]; num = re.compile(r"^[0-9][0-9.eE+-]*$"); proc = re.compile(r"^processor[0-9]+$"); n = b = 0
model = re.compile(r"(model|\.pt$|\.pth$|\.onnx$|\.joblib$|\.pkl$|\.ckpt$)", re.I)  # model files are always kept
for root, dirs, files in os.walk(d):
    parts = os.path.relpath(root, d).split(os.sep)
    bulk = any(num.match(p) or proc.match(p) for p in parts if p != ".")
    for f in files:
        p = os.path.join(root, f)
        if os.path.islink(p) or model.search(f): continue
        s = os.path.getsize(p)
        if bulk or s >= 5 * 2**20:
            os.remove(p); n += 1; b += s
for root, dirs, files in os.walk(d, topdown=False):
    if root != d and not os.listdir(root): os.rmdir(root)
print(f"pruned {n} files, {b} bytes")
