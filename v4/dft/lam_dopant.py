"""Tier-3 higher-lambda candidate: bare dimer above a substitutional dopant in the second layer (B or P).
A dopant bonded to a dimer atom can switch bonding with the charge of the site (DX-like rebonding), the classic
mechanism for lambda ~ 1-2 eV in bulk semiconductors.

The dopant replaces Si 73 (bonded to dimer atom 89 of the bare dimer in runs/bare_buck_q0.extxyz).
Charge states of the complex: total charge q in {+1, 0, -1}; with B the neutral complex already holds B- + DB+
character, with P it holds P+ + DB-. For each species the two transitions that add/remove one electron around the
neutral complex are tested: lambda(q0 <-> q) = mean of the two cross relaxation energies, all on one jellium window.
Two relaxation starts for each charged state (as relaxed from neutral, and with the dopant-dimer bond stretched by
0.4 A) to catch a rebonded minimum.

Usage: gpaw python lam_dopant.py relax B|P Q START(near|broken)
       gpaw python lam_dopant.py point B|P Q START     (needs relaxed q and neutral 'near')
Writes runs/dop_<X>_<q>_<start>.{json,extxyz,traj,log,txt} and runs/dop_<X>_<q>_<start>_pts.json"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ase.io import read, write
from ase.optimize import BFGS
from gpaw.mpi import world
from relax import make_calc
MIX = {'backend': 'pulay', 'method': 'sum', 'beta': 0.02, 'nmaxold': 8, 'weight': 50}
I, K, DOP = 89, 93, 73
G0 = read('runs/bare_buck_q0.extxyz')
ZJ = (G0.positions[:, 2].max() + 5.0, G0.cell[2, 2] - 2.0)
QN = {1: 'qp', 0: 'q0', -1: 'qm'}


def build(X, start):
    a = G0.copy(); s = a.get_chemical_symbols(); s[DOP] = X; a.set_chemical_symbols(s)
    if start == 'broken':                                   # stretch the dopant - dimer-atom bond
        v = a.positions[I] - a.positions[DOP]; a.positions[DOP] -= 0.4*v/np.linalg.norm(v)
    return a


def moments(a, q):
    m = np.zeros(len(a))
    if q != 0: m[I] = m[K] = 0.25; m[DOP] = 0.5
    else: m[I], m[K] = 0.5, -0.5
    a.set_initial_magnetic_moments(m); return a


def relax(X, q, start):
    tag = f'dop_{X}_{QN[q]}_{start}'; trj = f'runs/{tag}.traj'
    a = moments(build(X, start), q)
    if q != 0 and os.path.exists(f'runs/dop_{X}_q0_near.extxyz') and start == 'near':
        a.positions = read(f'runs/dop_{X}_q0_near.extxyz').positions
    if os.path.exists(trj) and os.path.getsize(trj) > 0: a.positions = read(trj, -1).positions
    a.calc = make_calc(a, 'dzp', q, txt=f'runs/{tag}.txt', zjell=ZJ, mixer=MIX, maxiter=500)
    opt = BFGS(a, trajectory=trj, logfile=f'runs/{tag}.log', append_trajectory=True); opt.run(fmax=0.03, steps=300)
    e = a.get_potential_energy(); f = a.get_forces(); write(f'runs/{tag}.extxyz', a)
    if world.rank == 0:
        json.dump(dict(species=X, charge=q, start=start, energy_eV=e, fmax=float(np.linalg.norm(f, axis=1).max()),
                       steps=opt.nsteps, magmom=float(a.calc.get_magnetic_moment()) if q else 0.0,
                       d_dop_dimer=float(a.get_distance(DOP, I, mic=True)), dz=float(a.positions[I, 2] - a.positions[K, 2])),
                  open(f'runs/{tag}.json', 'w'), indent=1)


def point(X, q, start):
    tag = f'dop_{X}_{QN[q]}_{start}'
    Gq, Gn = read(f'runs/{tag}.extxyz'), read(f'runs/dop_{X}_q0_near.extxyz')
    near = f'runs/dop_{X}_{QN[q]}_near'
    if start != 'near' and os.path.exists(near + '_pts.json'):         # same minimum as the near start: no new lambda
        dmax = float(np.abs(Gq.positions - read(near + '.extxyz').positions).max())
        if dmax < 0.05:
            if world.rank == 0:
                json.dump(dict(species=X, charge=q, start=start, duplicate_of=os.path.basename(near), max_disp_A=dmax,
                               lambda_mean=json.load(open(near + '_pts.json'))['lambda_mean'],
                               note='relaxed to the near minimum; single points skipped'),
                          open(f'runs/{tag}_pts.json', 'w'), indent=1)
            return
    eq = json.load(open(f'runs/{tag}.json'))['energy_eV']; e0 = json.load(open(f'runs/dop_{X}_q0_near.json'))['energy_eV']
    def E(g, qq, txt):
        a = moments(g.copy(), qq); a.calc = make_calc(a, 'dzp', qq, txt=txt, zjell=ZJ, mixer=MIX, maxiter=500)
        return float(a.get_potential_energy())
    eq_at0 = E(Gn, q, f'runs/{tag}_q_at_0.txt'); bound = False
    try:
        e0_atq = E(Gq, 0, f'runs/{tag}_0_at_q.txt')
    except Exception:                    # flat charged-state dimer: the neutral there is near-diradical and the spin SCF
        # can oscillate (P -1, 1 Dec). Spin-paired energy is >= the true one, so lambda_neutral is an UPPER bound.
        a = Gq.copy(); a.set_initial_magnetic_moments(np.zeros(len(a)))
        a.calc = make_calc(a, 'dzp', 0, txt=f'runs/{tag}_0_at_q_sp.txt', zjell=ZJ, mixer=MIX, maxiter=500, spinpol=False)
        e0_atq = float(a.get_potential_energy()); bound = True
    out = dict(species=X, charge=q, start=start, lambda_charged_side=eq_at0 - eq, lambda_neutral_side=e0_atq - e0,
               lambda_mean=0.5*(eq_at0 - eq + e0_atq - e0), E_q=eq, E_0=e0, neutral_side_upper_bound=bound)
    if world.rank == 0: json.dump(out, open(f'runs/{tag}_pts.json', 'w'), indent=1)


if __name__ == '__main__':
    mode, X, q, start = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    (relax if mode == 'relax' else point)(X, q, start)
