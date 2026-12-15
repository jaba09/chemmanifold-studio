import sys, numpy as np, torch
sys.path.insert(0, '/home/ubuntu/annbench-eh-wt')
from chemmanifold import noxsub as nsm
from chemmanifold.general_sampling import ARC, label_arc
from chemmanifold.moe import RolloutThermo
from chemmanifold.general_sampling import SKEL
H = dict(np.load('/home/ubuntu/runs/annbench/s3/split/heldout.npz', allow_pickle=True)); sp=[str(s) for s in H['species']]
P = np.load('/home/ubuntu/runs/annbench/s7/offline_s7a_pairs.npz')
hot = np.where(H['T'] > 1500)[0]
T0, Y0, dt, dY = H['T'][hot], H['Y'][hot], H['dt'][hot], H['dY'][hot]
arc = ARC(); C = nsm.CNoxSub('/home/ubuntu/runs/annbench/s7/libarc_noxsub.so')
iNO, iNO2 = sp.index('NO'), sp.index('NO2'); F=30.006/46.005
small = np.where(dt < 1e-5)[0]
o = small[np.argsort(-np.abs(P['upper'][small]-P['ref'][small]))[:8]]
import inspect; print(inspect.signature(label_arc))
for i in o:
    _, Yl, _ = label_arc(arc, T0[i], Y0[i], dt[i]); Yl = Yl[0]
    dq_l = (Yl[iNO]-Y0[i,iNO]) + F*(Yl[iNO2]-Y0[i,iNO2])
    print(f'T {T0[i]:.0f} dt {dt[i]:.1e} ref {P["ref"][i]:.3e} relabel {dq_l:.3e} upper {P["upper"][i]:.3e} base {P["base"][i]:.3e} NO0 {Y0[i,iNO]:.2e} NO2_0 {Y0[i,iNO2]:.2e} N2O {Y0[i,sp.index("N2O")]:.2e} HCN {Y0[i,sp.index("HCN")]:.2e}')
