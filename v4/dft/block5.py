"""Five-dimer Fusion Block (review R8, Major 1/3): lambda of the whole Block, on-site repulsion U, and whether a
charged Block has a delocalized minimum (two-state Block) besides the localized one.

Block 'far' geometry (opt/side_flip.py): bare dimers at (0,0), (+-a,0) in the target row and (0,b), (a,b) in the
next row, centred on the target dimer of slab_4x4x6_L. NOTE: the 4x4 cell has four dimers per row and two rows,
so Block images are 15.4 A apart; this is a first estimate of Block-scale relaxation, not an isolated Block.

Usage: gpaw python block5.py relax START CHARGE     START: sym (all dimers alike) | loc (charge seeded on centre)
       gpaw python block5.py point GEOM_TAG CHARGE   single point of CHARGE at runs/block5_<GEOM_TAG>.extxyz
Writes runs/block5_<start>_<q>.{json,extxyz,traj,log,txt} or runs/block5_pt_<q>_at_<tag>.json"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ase.io import read, write
from ase.optimize import BFGS
from gpaw.mpi import world
from relax import make_calc
MIX = {'backend': 'pulay', 'method': 'sum', 'beta': 0.02, 'nmaxold': 8, 'weight': 50}
QN = {0: 'q0', -1: 'qm', -2: 'qmm'}
# Even electron counts (q = 0, -2) are run spin-paired: every closed-shell state computed so far (bare dimer q0, q2-,
# all B states) has magmom 0, and the broken-symmetry spin seed made the neutral Block SCF oscillate (91 iterations
# without converging, 29 Nov). Odd counts (q = -1) stay spin-polarized.
SP = lambda q: q % 2 != 0
# Odd counts: total moment fixed at 1 (doublet). Free-moment SCF of loc q- drifted (magmom -0.17..-0.29) and did
# not converge in 500 iterations (1 Dec). Seeds sum to 1 in every odd case.
# 2nd attempt (1 Dec 17:20): with the moment fixed the q- SCF still sloshed (density error 1e-2.2..1e-3.5 for 150
# iterations): odd counts use 0.1 eV smearing (energies are extrapolated to zero width) and spin-difference mixing.
OCC = lambda q: dict(occupations={'name': 'fermi-dirac', 'width': 0.1, 'fixmagmom': True}) if SP(q) else {}
MIXQ = lambda q: dict(MIX, method='difference') if SP(q) else MIX
def unspin(at, q):
    if not SP(q): at.set_initial_magnetic_moments(np.zeros(len(at)))
    return at


def build():
    at = read('slab_4x4x6_L.extxyz'); I, K = (int(x) for x in at.info['target_dimer'])
    cell = at.cell.lengths(); zt = at.positions[[I, K], 2].max()
    si = [n for n, s in enumerate(at.get_chemical_symbols()) if s == 'Si' and at.positions[n, 2] > zt - 1.2]
    # pair top-layer Si into dimers (nearest top Si partner within 2.6 A)
    pairs, used = [], set()
    for n in si:
        if n in used: continue
        d = [(at.get_distance(n, m, mic=True), m) for m in si if m != n and m not in used]
        dm, m = min(d)
        if dm < 2.7: pairs.append(tuple(sorted((n, m)))); used |= {n, m}
    c0 = 0.5*(at.positions[I] + at.positions[K])
    a, b = cell[0]/4, cell[1]/2                       # 3.84 A along the row (x), 7.68 A between rows (y)
    want = [(0, 0), (a, 0), (-a, 0), (0, b), (a, b)]
    def cen(p): return 0.5*(at.positions[p[0]] + at.positions[p[1]])
    def dmin(v, L): return (v + L/2) % L - L/2
    blk = []
    for wx, wy in want:
        best = min(pairs, key=lambda p: np.hypot(dmin(cen(p)[0] - c0[0] - wx, cell[0]), dmin(cen(p)[1] - c0[1] - wy, cell[1])))
        blk.append(best)
    assert len(set(blk)) == 5, blk
    sis = [x for p in blk for x in p]
    hs = [n for n, s in enumerate(at.get_chemical_symbols()) if s == 'H' and
          min(at.get_distance(n, x, mic=True) for x in sis) < 1.8]
    keep = [n for n in range(len(at)) if n not in hs]
    idx = {old: new for new, old in enumerate(keep)}
    at = at[keep]
    blk = [(idx[p[0]], idx[p[1]]) for p in blk]
    return at, blk


def seed(at, blk, start, q):
    """Alternating buckling along the row (c(4x2)-like) and spin seeds."""
    at = at.copy(); m = np.zeros(len(at))
    for j, (u, v) in enumerate(blk):
        s = 0.35 if j in (0, 3) else -0.35               # centre and its cross-row partner up, row neighbours down
        if start == 'loc' and j == 0 and q != 0: s = 0.20  # charged centre: smaller buckling (bare_buck_qm 0.42 A)
        hi, lo = (u, v) if at.positions[u, 2] >= at.positions[v, 2] else (v, u)
        at.positions[hi, 2] += s/2; at.positions[lo, 2] -= s/2
    if q == 0:
        for j, (u, v) in enumerate(blk): m[u], m[v] = 0.5*(-1)**j, -0.5*(-1)**j   # broken symmetry, may close
    elif q == -1:
        if start == 'loc': m[blk[0][0]] = m[blk[0][1]] = 0.5
        else:
            for u, v in blk: m[u] = m[v] = 0.1
    else:   # two electrons, broken-symmetry singlet on the two row neighbours (farthest apart in the row)
        (u1, v1), (u2, v2) = blk[1], blk[2]
        m[u1] = m[v1] = 0.5; m[u2] = m[v2] = -0.5
    at.set_initial_magnetic_moments(m)
    return at


def summary(at, blk):
    return dict(dz=[float(at.positions[u, 2] - at.positions[v, 2]) for u, v in blk],
                d_dimer=[float(at.get_distance(u, v, mic=True)) for u, v in blk])


if __name__ == '__main__':
    mode = sys.argv[1]
    base, blk = build()
    zj = (base.positions[:, 2].max() + 5.0, base.cell[2, 2] - 2.0)    # one pinned jellium window for every run
    if mode == 'relax':
        start, q = sys.argv[2], int(sys.argv[3]); tag = f'{start}_{QN[q]}'
        at = seed(base, blk, start, q)
        trj = f'runs/block5_{tag}.traj'
        if os.path.exists(trj) and os.path.getsize(trj) > 0:
            last = read(trj, -1); at.positions = last.positions          # restart from the last BFGS step
        unspin(at, q)
        at.calc = make_calc(at, 'dzp', q, txt=f'runs/block5_{tag}.txt', zjell=zj, mixer=MIXQ(q), maxiter=500,
                            spinpol=SP(q), **OCC(q))
        opt = BFGS(at, trajectory=f'runs/block5_{tag}.traj', logfile=f'runs/block5_{tag}.log', append_trajectory=True)
        opt.run(fmax=0.03, steps=300)
        e = at.get_potential_energy(); f = at.get_forces()
        mag = float(at.calc.get_magnetic_moment()) if SP(q) else 0.0
        mm = at.calc.get_magnetic_moments() if SP(q) else np.zeros(len(at))
        write(f'runs/block5_{tag}.extxyz', at)
        if world.rank == 0:
            json.dump(dict(energy_eV=e, fmax=float(np.linalg.norm(f, axis=1).max()), steps=opt.nsteps, magmom=mag,
                           site_moments=[float(mm[u] + mm[v]) for u, v in blk], blocks=blk, jellium=list(zj),
                           **summary(at, blk)), open(f'runs/block5_{tag}.json', 'w'), indent=1)
    else:
        gtag, q = sys.argv[2], int(sys.argv[3])
        at = read(f'runs/block5_{gtag}.extxyz')
        m = np.zeros(len(at))
        if q == -1:
            for u, v in blk: m[u] = m[v] = 0.1
        elif q == 0:
            for j, (u, v) in enumerate(blk): m[u], m[v] = 0.5*(-1)**j, -0.5*(-1)**j
        at.set_initial_magnetic_moments(m); unspin(at, q)
        at.calc = make_calc(at, 'dzp', q, txt=f'runs/block5_pt_{QN[q]}_at_{gtag}.txt', zjell=zj, mixer=MIXQ(q), maxiter=500,
                            spinpol=SP(q), **OCC(q))
        e = at.get_potential_energy()
        if world.rank == 0:
            json.dump(dict(energy_eV=e, magmom=float(at.calc.get_magnetic_moment()) if SP(q) else 0.0, jellium=list(zj)),
                      open(f'runs/block5_pt_{QN[q]}_at_{gtag}.json', 'w'), indent=1)
