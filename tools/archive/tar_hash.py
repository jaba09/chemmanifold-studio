#!/usr/bin/env python3
"""Write an uncompressed tar of DIR to stdout (member names relative to DIR's parent, like `tar -C parent -cf - name`),
hashing each regular file while it is read (one read of the source).
usage: tar_hash.py DIR LIST_OUT SHA_OUT     LIST: type<TAB>size<TAB>path (f/d/l)   SHA: sha256sum format."""
import hashlib, os, sys, tarfile

src = os.path.abspath(sys.argv[1]); parent = os.path.dirname(src)
lst = open(sys.argv[2], "w"); sha = open(sys.argv[3], "w")


class HashReader:
    def __init__(self, f): self.f, self.h = f, hashlib.sha256()
    def read(self, n=-1):
        b = self.f.read(n); self.h.update(b); return b


def entries():
    for root, dirs, files in os.walk(src):
        dirs.sort()
        yield root
        for n in sorted(files):
            yield os.path.join(root, n)


with tarfile.open(fileobj=sys.stdout.buffer, mode="w|", format=tarfile.PAX_FORMAT) as tf:
    for p in entries():
        arc = os.path.relpath(p, parent)
        ti = tf.gettarinfo(p, arcname=arc)
        if ti.isreg():
            with open(p, "rb") as f:
                hr = HashReader(f); tf.addfile(ti, hr)
            lst.write(f"f\t{ti.size}\t{arc}\n"); sha.write(f"{hr.h.hexdigest()}  {arc}\n")
        elif ti.isdir():
            tf.addfile(ti); lst.write(f"d\t0\t{arc}\n")
        elif ti.issym():
            tf.addfile(ti); lst.write(f"l\t0\t{arc}\n")
        else:
            sys.exit(f"unsupported file type: {p}")
lst.close(); sha.close()
