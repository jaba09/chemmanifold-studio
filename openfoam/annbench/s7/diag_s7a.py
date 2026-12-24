import sys, json, numpy as np, torch
sys.path.insert(0, '/home/ubuntu/annbench-eh-wt')
from chemmanifold import annbench as ab, noxsub as nsm
from chemmanifold.moe import RolloutThermo, project_elements
from chemmanifold.general_sampling import SKEL
torch.set_num_threads(2)
H = dict(np.load('/home/ubuntu/runs/annbench/s3/split/heldout.npz', allow_pickle=True)); sp = [str(s) for s in H['species']]
hot = H['T'] > 1500; T0, Y0, dt, dY = H['T'][hot], H['Y'][hot], H['dt'][hot], H['dY'][hot]
th = RolloutThermo(sp, SKEL); A = th.proj.A.numpy(); C = nsm.CNoxSub('/home/ubuntu/runs/annbench/s7/libarc_noxsub.so')
iNO, iNO2 = sp.index('NO'), sp.index('NO2'); F = 30.006/46.005; q = lambda Y: Y[:, iNO] + F*Y[:, iNO2]
h0 = th.nasa.enthalpy(torch.as_tensor(Y0), torch.as_tensor(T0)); Yr = Y0 + dY; Tr = th.nasa(torch.as_tensor(Yr), h0, torch.as_tensor(T0)).numpy()
M = '/home/ubuntu/runs/annbench/s3/models/resfilm_s100'
ms = [ab.load_any(M + str(i)) for i in range(4)]
R = np.mean([m.rate(T0, Y0, dt) for m in ms], 0); Yb = project_elements(Y0, Y0 + dt[:, None]*R, A); Tb = th.nasa(torch.as_tensor(Yb), h0, torch.as_tensor(T0)).numpy()
out = {}
for name, Y1, T1 in (('noxsub', Yb, Tb), ('upper', Yr, Tr)):
    Yn = np.array([C.apply(Y0[i], T0[i], Y1[i], T1[i], dt[i])[0] for i in range(len(T0))]); out[name] = q(Yn) - q(Y0)
out['base'] = q(Yb) - q(Y0); out['ref'] = q(Yr) - q(Y0)
np.savez_compressed('/home/ubuntu/runs/annbench/s7/offline_s7a_pairs.npz', T0=T0, dt=dt, **out)
ref = out['ref']
for lo, hi in [(1e-6, 1e-5), (1e-5, 1e-4), (1e-4, 1.1e-3)]:
    b = (dt >= lo) & (dt < hi)
    print(f'dt {lo:.0e}-{hi:.0e} n {b.sum()} sum_ref {ref[b].sum():.3e} ' + ' '.join(f'{k} {out[k][b].sum()/ref[b].sum():.3f}' for k in ('base', 'noxsub', 'upper')))
for lo, hi in [(1500, 1800), (1800, 2100), (2100, 9999)]:
    b = (T0 >= lo) & (T0 < hi)
    print(f'T {lo}-{hi}: ref pos sum {ref[b & (ref>0)].sum():.3e} neg sum {ref[b & (ref<0)].sum():.3e}; ' + ' '.join(f'{k} pos {out[k][b & (out[k]>0)].sum():.3e} neg {out[k][b & (out[k]<0)].sum():.3e}' for k in ('base','noxsub','upper')))
o = np.argsort(-np.abs(out['upper'] - ref))[:10]
for i in o: print('worst upper', f'T {T0[i]:.0f} dt {dt[i]:.1e} ref {ref[i]:.3e} upper {out["upper"][i]:.3e} noxsub {out["noxsub"][i]:.3e}')
