"""Screen bare-dimer charge states for a larger charge-relaxation energy (higher-lambda search, 29 Nov 2026).

The R8 analysis (opt/decode_cost.py) needs a storage state with lambda >~ 1.5 eV, or a total emission barrier
>~ 0.8 eV. The bare dimer's 0/- transition gives 0.36 eV. Candidates on the same site and slab:
  qp   +1  (hole bit; single-DB +/0 gave 0.31 eV, so probably small)
  qmm  -2  (two electrons fill the pi* of the buckled dimer; the dimer may flatten or open: possible
            negative-U, large relaxation)
For each charge q: relax from the neutral bare dimer (runs/bare_buck_q0.extxyz), then single points
E(q @ neutral geometry) and E(0 @ q geometry) with one pinned jellium window, as lam_bare.py.
lambda(0/q) = mean of the two relaxation energies; for q = -2 also the adiabatic
U = E(-2) + E(0) - 2E(-1) using runs/bare_buck_qm.json, and the per-electron lambda.

Usage: gpaw python lam_screen.py relax qmm|qmm_bs|qp
       gpaw python lam_screen.py point qmm|qmm_bs|qp       (needs the relaxed geometry)
Writes runs/lamscr_<tag>.{json,extxyz,traj,log,txt} and runs/lamscr_<tag>_pts.json"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ase.io import read, write
from ase.optimize import BFGS
from gpaw.mpi import world
from relax import make_calc
HERE = os.path.dirname(os.path.abspath(__file__))
REF = read(os.path.join(HERE, 'slab_4x4x6_L.extxyz')); I, K = (int(x) for x in REF.info['target_dimer'])
MIX = {'backend': 'pulay', 'method': 'sum', 'beta': 0.02, 'nmaxold': 8, 'weight': 50}
Q = {'qp': 1, 'qmm': -2, 'qmm_bs': -2, 'qm': -1}
G0 = read('runs/bare_buck_q0.extxyz')
ZJ = (G0.positions[:, 2].max() + 5.0, G0.cell[2, 2] - 2.0)       # one jellium window for every run here


def seed(a, tag):
    m = np.zeros(len(a))
    if tag in ('qp', 'qm'): m[I] = m[K] = 0.5                      # doublet
    elif tag == 'qmm_bs': m[I], m[K] = 0.5, -0.5                   # broken-symmetry singlet: one electron per atom
    elif tag == 'q0': m[I], m[K] = 0.5, -0.5                       # as lam_bare.py: may close
    # qmm: closed-shell start (both electrons in pi*)
    a.set_initial_magnetic_moments(m); return a


def energy(a, q, tag, txt):
    a = seed(a.copy(), tag)
    a.calc = make_calc(a, 'dzp', q, txt=txt, zjell=ZJ, mixer=MIX, maxiter=500)
    e = float(a.get_potential_energy()); mag = float(a.calc.get_magnetic_moment()) if q else 0.0
    a.calc = None; return e, mag


if __name__ == '__main__':
    mode, tag = sys.argv[1], sys.argv[2]; q = Q[tag]
    if mode == 'relax':
        at = seed(G0.copy(), tag)
        if tag == 'qm':                                            # -1 on THIS jellium window, from its own minimum
            at.positions = read('runs/bare_buck_qm.extxyz').positions
        if tag.startswith('qmm'):                                  # nudge toward a flatter dimer
            at.positions[I, 2] -= 0.15; at.positions[K, 2] += 0.15
        trj = f'runs/lamscr_{tag}.traj'
        if os.path.exists(trj) and os.path.getsize(trj) > 0:
            at.positions = read(trj, -1).positions
        at.calc = make_calc(at, 'dzp', q, txt=f'runs/lamscr_{tag}.txt', zjell=ZJ, mixer=MIX, maxiter=500)
        opt = BFGS(at, trajectory=trj, logfile=f'runs/lamscr_{tag}.log', append_trajectory=True)
        opt.run(fmax=0.03, steps=300)
        e = at.get_potential_energy(); f = at.get_forces(); mag = float(at.calc.get_magnetic_moment())
        write(f'runs/lamscr_{tag}.extxyz', at)
        if world.rank == 0:
            json.dump(dict(charge=q, energy_eV=e, fmax=float(np.linalg.norm(f, axis=1).max()), steps=opt.nsteps,
                           magmom=mag, dz=float(at.positions[I, 2] - at.positions[K, 2]),
                           d_dimer=float(at.get_distance(I, K, mic=True)), jellium=list(ZJ)),
                      open(f'runs/lamscr_{tag}.json', 'w'), indent=1)
    elif mode == 'pair':                                           # -/2- transition and U, all on one window
        Gm, Gmm = read('runs/lamscr_qm.extxyz'), read('runs/lamscr_qmm.extxyz')
        em = json.load(open('runs/lamscr_qm.json'))['energy_eV']; emm = json.load(open('runs/lamscr_qmm.json'))['energy_eV']
        e00 = json.load(open('runs/lamscr_qmm_pts.json'))['E_0_at_0']
        emm_atm, _ = energy(Gm, -2, 'qmm', 'runs/lamscr_pair_qmm_at_qm.txt')
        em_atmm, _ = energy(Gmm, -1, 'qm', 'runs/lamscr_pair_qm_at_qmm.txt')
        out = dict(E_m=em, E_mm=emm, E_0=e00, E_mm_at_m=emm_atm, E_m_at_mm=em_atmm,
                   lambda_mm_side=emm_atm - emm, lambda_m_side=em_atmm - em,
                   lambda_mean_m_mm=0.5*(emm_atm - emm + em_atmm - em), U_eV=emm + e00 - 2*em,
                   note='all on the lam_screen jellium window; U<0 means negative-U (pair state stable)')
        if world.rank == 0: json.dump(out, open('runs/lamscr_pair.json', 'w'), indent=1)
    else:
        Gq = read(f'runs/lamscr_{tag}.extxyz')
        e_q_q = json.load(open(f'runs/lamscr_{tag}.json'))['energy_eV']
        e_q_at0, m1 = energy(G0, q, tag, f'runs/lamscr_{tag}_q_at_0.txt')
        e_0_atq, _ = energy(Gq, 0, 'q0', f'runs/lamscr_{tag}_0_at_q.txt')
        e_00, _ = energy(G0, 0, 'q0', f'runs/lamscr_{tag}_0_at_0.txt')   # same jellium-free reference, recomputed
        lam_q, lam_0 = e_q_at0 - e_q_q, e_0_atq - e_00
        out = dict(charge=q, E_q_at_q=e_q_q, E_q_at_0=e_q_at0, E_0_at_q=e_0_atq, E_0_at_0=e_00,
                   lambda_charged_side=lam_q, lambda_neutral_side=lam_0, lambda_mean=0.5*(lam_q + lam_0),
                   magmom_q_at_0=m1)
        if q == -2:
            qm = json.load(open('runs/bare_buck_qm.json'))
            out['U_adiabatic_eV_note'] = 'E(-1) from bare_buck_qm uses its own jellium window; check before quoting'
            out['U_adiabatic_eV'] = e_q_q + e_00 - 2*qm['energy_eV']
            out['lambda_per_electron'] = out['lambda_mean']/2
        if world.rank == 0:
            json.dump(out, open(f'runs/lamscr_{tag}_pts.json', 'w'), indent=1)
