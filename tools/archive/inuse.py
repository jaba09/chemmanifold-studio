#!/usr/bin/env python3
"""print processes using DIR (cwd, open fd, or DIR in cmdline), ignoring archive tooling itself"""
import os, sys
d = os.path.abspath(sys.argv[1])
def inside(p): return p == d or p.startswith(d + "/")
me = {os.getpid(), os.getppid()}
for pid in filter(str.isdigit, os.listdir("/proc")):
    if int(pid) in me: continue
    try:
        cmd = open(f"/proc/{pid}/cmdline", "rb").read().replace(b"\0", b" ").decode(errors="replace")
        if "archive_item.sh" in cmd or "inuse.py" in cmd: continue
        hits = []
        if inside(os.readlink(f"/proc/{pid}/cwd")): hits.append("cwd")
        for fd in os.listdir(f"/proc/{pid}/fd"):
            try:
                if inside(os.readlink(f"/proc/{pid}/fd/{fd}")): hits.append("fd"); break
            except OSError: pass
        if any(inside(a) for a in cmd.split()): hits.append("cmdline")
        if hits: print(pid, ",".join(hits), cmd[:80])
    except (OSError, PermissionError): pass
