import sys, tarfile, io, numpy as np
def prof(c):
    t = tarfile.open(c + '/postProcessing.tgz')
    ms = [m for m in t.getmembers() if '/profiles/' in m.name and m.name.endswith('.xy')]
    last = max(ms, key=lambda m: float(m.name.split('/')[-2]))
    return float(last.name.split('/')[-2]), np.loadtxt(io.BytesIO(t.extractfile(last).read()))
rows = []
for tag in ('p07', 'p10', 'p13', 'mix'):
    out = [tag]
    for c in (f'/home/ubuntu/runs/bench1d/arc22_{tag}', f's4/bench/ens_resfilm_{tag}', f's7/bench/ens_resfilm_noxsub_{tag}') + tuple(sys.argv[1:]):
        c = c.replace('TAG', tag)
        try:
            t, d = prof(c)
            out.append(f'{d[-1,3]:.3e} (max {d[:,3].max():.3e}, t {t})')
        except Exception as e:
            out.append('n/a')
    print(' | '.join(out))
