"""Charge-relaxation energy lambda of a bare-dimer site (29 Nov).
lambda- = E(q=-1 @ neutral geometry) - E(q=-1 @ own geometry); lambda0 = E(q=0 @ charged geometry) - E(q=0 @ own);
lambda = mean, as for the single DB (cc.py). One pinned jellium window from the neutral geometry; spin seeds as in
the bare-dimer relaxations (q0: broken-symmetry +-0.5 lets it go open-shell if lower; q-: doublet).
Usage: gpaw python lam_bare.py -> runs/lam_bare.json"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ase.io import read
from gpaw.mpi import world
from relax import make_calc
HERE = os.path.dirname(os.path.abspath(__file__))
REF = read(os.path.join(HERE, 'slab_4x4x6_L.extxyz')); I, K = (int(x) for x in REF.info['target_dimer'])
MIX = {'backend': 'pulay', 'method': 'sum', 'beta': 0.02, 'nmaxold': 8, 'weight': 50}
G = {'q0': read('runs/bare_buck_q0.extxyz'), 'qm': read('runs/bare_buck_qm.extxyz')}
zj = (max(g.positions[:, 2].max() for g in G.values()) + 5.0, G['q0'].cell[2, 2] - 2.0)
E = {}
for q, qn in ((0, 'q0'), (-1, 'qm')):
    for gn, g in G.items():
        a = g.copy(); m = np.zeros(len(a))
        if q == 0: m[I], m[K] = 0.5, -0.5
        else: m[I] = m[K] = 0.5
        a.set_initial_magnetic_moments(m)
        a.calc = make_calc(a, 'dzp', q, txt=f'runs/lam_bare_{qn}_at_{gn}.txt', zjell=zj, mixer=MIX, maxiter=500)
        E[f'{qn}@{gn}'] = float(a.get_potential_energy()); a.calc = None
lm, l0 = E['qm@q0'] - E['qm@qm'], E['q0@qm'] - E['q0@q0']
out = dict(E=E, lambda_minus=lm, lambda_zero=l0, lambda_mean=0.5*(lm + l0), jellium=list(zj),
           dz_q0=float(G['q0'].positions[I, 2] - G['q0'].positions[K, 2]), dz_qm=float(G['qm'].positions[I, 2] - G['qm'].positions[K, 2]))
if world.rank == 0:
    json.dump(out, open('runs/lam_bare.json', 'w'), indent=1); print(out, flush=True)
