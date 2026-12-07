#!/usr/bin/env python3
"""M2-Air-optimized (4 P-cores) GPAW DFT calculation of a bare Si-Si dimer on
Si-terminated 3C-SiC(001)-2x1:H (4-layer 2x2 slab, ~50 atoms, LCAO DZP PBE).

Computes:
  1. Neutral bare-dimer relaxation (q = 0) -> bond length & buckling dz_0
  2. Charged bare-dimer relaxation (q = -1, pinned jellium + dipole) -> dz_m
  3. Cross single points (q0@qm, qm@q0) -> first-principles lambda_chg, lambda_neut, lambda_mean

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  ~/mamba/envs/fea-dft/bin/mpiexec -n 4 ~/mamba/envs/fea-dft/bin/gpaw python sic_bare.py
"""
import json, os, time
import numpy as np
from ase import Atoms
from ase.constraints import FixAtoms
from ase.io import read, write
from ase.optimize import BFGS
from gpaw import GPAW, FermiDirac, Mixer, MixerDif
from gpaw.jellium import JelliumSlab
from gpaw.mpi import world

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, 'runs')
os.makedirs(RUNS, exist_ok=True)

def build_3c_sic_001_bare():
    """Build a Si-terminated 3C-SiC(001)-2x1:H slab (2x2 surface cell = 4 dimers, 4 layers Si/C)
    with both H atoms removed from dimer 0 to form one bare Si-Si dimer."""
    a0 = 4.3596  # experimental 3C-SiC cubic lattice constant (A)
    asurf = a0 / np.sqrt(2.0)  # 3.0827 A along [110] and [-110]
    dz_layer = a0 / 4.0        # 1.0899 A between Si and C planes

    # 2x2 cell of 2x1 reconstruction: Lx = 2*asurf (2 dimers along row), Ly = 4*asurf (2 dimer rows)
    # Actually 2x1 has period 2*asurf across dimer (y) and asurf along row (x).
    # So a 2x2 supercell of 2x1 has 2 dimers along x (Lx = 2*asurf = 6.165 A) and 2 rows along y (Ly = 4*asurf = 12.33 A) -> 4 dimers total.
    # Wait: even more compact & symmetric: 2 dimers along x (6.165 A), 2 dimers along y (2*2*asurf? No, 1 row is 2*asurf wide = 6.165 A, so 2 rows = 12.33 A).
    # Let's build 2x2 dimers (Lx = 2*asurf = 6.165 A, Ly = 2*2*asurf = 12.331 A) with 4 atomic layers (C-Si-C-Si, top = Si).
    Lx = 2.0 * asurf
    Ly = 4.0 * asurf
    z_vac = 12.0
    z0 = z_vac

    syms, pos = [], []
    # Zincblende (001) stacking in (110)/(-110) basis:
    # Layer 0 (bottom, C): (ix, iy) on grid (asurf, asurf)
    # Layer 1 (Si): shifted by (0, asurf/2)
    # Layer 2 (C):  shifted by (asurf/2, asurf/2)
    # Layer 3 (top, Si): shifted by (asurf/2, 0)
    shifts = [
        ('C',  0.0,         0.0,         0),
        ('Si', 0.0,         0.5 * asurf, 1),
        ('C',  0.5 * asurf, 0.5 * asurf, 2),
        ('Si', 0.5 * asurf, 0.0,         3),
    ]
    top_si_idx = []
    bot_c_idx = []
    for sym, sx, sy, iz in shifts:
        z = z0 + iz * dz_layer
        for ix in range(2):
            for iy in range(4):
                idx = len(syms)
                syms.append(sym)
                pos.append([ix * asurf + sx, iy * asurf + sy, z])
                if iz == 3:
                    top_si_idx.append((ix, iy, idx))
                elif iz == 0:
                    bot_c_idx.append((ix, iy, idx))

    # Passivate bottom C layer with 2 H atoms per C (dihydride, pointing down along +/- x)
    d_ch = 1.09
    for ix, iy, idx in bot_c_idx:
        x, y, z = pos[idx]
        syms.extend(['H', 'H'])
        pos.append([x - 0.55, y, z - 0.94])
        pos.append([x + 0.55, y, z - 0.94])

    # Pair top Si atoms into dimers along y: (iy=0,1) and (iy=2,3) for each ix=0,1
    # Dimerize them slightly (move towards each other by 0.35 A -> ~2.38 A initial Si-Si dimer)
    # Add monohydride H on all dimers EXCEPT the target bare dimer (ix=0, iy=0,1)
    d_sih = 1.49
    target_dimer = None
    for ix in range(2):
        for pair in ((0, 1), (2, 3)):
            i1 = [idx for (x0, y0, idx) in top_si_idx if x0 == ix and y0 == pair[0]][0]
            i2 = [idx for (x0, y0, idx) in top_si_idx if x0 == ix and y0 == pair[1]][0]
            pos[i1][1] += 0.35
            pos[i2][1] -= 0.35
            if ix == 0 and pair == (0, 1):
                target_dimer = (i1, i2)
                # Slight initial buckling on bare dimer
                pos[i1][2] += 0.15
                pos[i2][2] -= 0.15
            else:
                # Passivate with H
                syms.extend(['H', 'H'])
                pos.append([pos[i1][0], pos[i1][1] - 0.25, pos[i1][2] + d_sih])
                pos.append([pos[i2][0], pos[i2][1] + 0.25, pos[i2][2] + d_sih])

    Lz = z0 + 3 * dz_layer + d_sih + z_vac
    at = Atoms(syms, positions=pos, cell=[Lx, Ly, Lz], pbc=[True, True, False])
    # Fix bottom C layer + bottom H atoms
    fix_idx = [i for i, p in enumerate(at.positions) if p[2] < z0 + 0.5 * dz_layer]
    at.set_constraint(FixAtoms(indices=fix_idx))
    return at, target_dimer

def make_calc(charge, zjell, txt, spinpol, basis='dzp'):
    bg = JelliumSlab(-charge, z1=zjell[0], z2=zjell[1]) if charge != 0 else None
    mix = MixerDif(0.05, 5, 50) if spinpol else Mixer(0.05, 5, 50)
    kw = dict(
        mode='lcao', basis=basis, xc='PBE', h=0.2,
        kpts=(1, 1, 1),
        occupations=FermiDirac(0.05),
        spinpol=spinpol,
        poissonsolver={'dipolelayer': 'xy'},
        mixer=mix,
        maxiter=150,
        txt=txt,
    )
    if bg is not None:
        kw['background_charge'] = bg
    return GPAW(**kw)

def main():
    t0 = time.time()
    q0_path = os.path.join(RUNS, 'sic_bare_q0.extxyz')
    _, (i1, i2) = build_3c_sic_001_bare()
    a0 = read(q0_path)
    a0.set_pbc([True, True, False])
    zj = (float(a0.positions[:, 2].max()) + 4.5, float(a0.cell[2, 2]) - 1.5)
    if world.rank == 0:
        print(f"Resuming 3C-SiC(001)-2x1:H from {q0_path} ({len(a0)} atoms, pbc=TTF), jellium={zj}", flush=True)

    # 1. Single point of converged q=0
    a0.calc = make_calc(0, zj, os.path.join(RUNS, 'sic_bare_q0_sp.txt'), spinpol=False, basis='dzp')
    e00 = float(a0.get_potential_energy())
    dz0 = float(a0.positions[i1, 2] - a0.positions[i2, 2])
    d0 = float(a0.get_distance(i1, i2, mic=True))
    if world.rank == 0:
        print(f"q=0 done in {time.time()-t0:.1f}s: E={e00:.4f} eV, d={d0:.3f} A, dz={dz0:.3f} A", flush=True)

    # 2. Charged relaxation (q = -1, spin-polarized, starting from converged q=0 geometry)
    am = a0.copy()
    m = np.zeros(len(am)); m[i1] = 0.5; m[i2] = 0.5
    am.set_initial_magnetic_moments(m)
    am.calc = make_calc(-1, zj, os.path.join(RUNS, 'sic_bare_qm.txt'), spinpol=True, basis='dzp')
    optm = BFGS(am, trajectory=os.path.join(RUNS, 'sic_bare_qm.traj'),
                logfile=os.path.join(RUNS, 'sic_bare_qm.log'))
    optm.run(fmax=0.04, steps=40)
    emm = float(am.get_potential_energy())
    mag_mm = float(am.calc.get_magnetic_moment())
    dzm = float(am.positions[i1, 2] - am.positions[i2, 2])
    dm = float(am.get_distance(i1, i2, mic=True))
    write(os.path.join(RUNS, 'sic_bare_qm.extxyz'), am)
    if world.rank == 0:
        print(f"q=-1 done in {time.time()-t0:.1f}s: E={emm:.4f} eV, d={dm:.3f} A, dz={dzm:.3f} A, M={mag_mm:.3f}", flush=True)

    # 3. Cross single point: q=-1 at neutral geometry
    am0 = a0.copy()
    am0.set_initial_magnetic_moments(m)
    am0.calc = make_calc(-1, zj, os.path.join(RUNS, 'sic_bare_qm_at_q0.txt'), spinpol=True)
    em0 = float(am0.get_potential_energy())
    mag_m0 = float(am0.calc.get_magnetic_moment())

    # 4. Cross single point: q=0 at charged geometry
    a0m = am.copy()
    a0m.set_initial_magnetic_moments(np.zeros(len(a0m)))
    a0m.calc = make_calc(0, zj, os.path.join(RUNS, 'sic_bare_q0_at_qm.txt'), spinpol=False)
    e0m = float(a0m.get_potential_energy())

    lam_chg = em0 - emm
    lam_neut = e0m - e00
    lam_mean = 0.5 * (lam_chg + lam_neut)
    dQ2 = float((a0.get_masses()[:, None] * (am.positions - a0.positions)**2).sum())

    res = dict(
        material='3C-SiC(001)-2x1:H', n_atoms=len(at), target_dimer=[i1, i2],
        jellium=list(zj),
        E={'q0@q0': e00, 'q0@qm': e0m, 'qm@q0': em0, 'qm@qm': emm},
        d_dimer_q0=d0, d_dimer_qm=dm, dz_q0=dz0, dz_qm=dzm,
        magmom_qm_at_qm=mag_mm, magmom_qm_at_q0=mag_m0,
        lambda_charged_side=lam_chg, lambda_neutral_side=lam_neut,
        lambda_mean=lam_mean, dQ2_amuA2=dQ2, wall_s=time.time() - t0
    )
    if world.rank == 0:
        with open(os.path.join(RUNS, 'sic_bare.json'), 'w') as f:
            json.dump(res, f, indent=1)
        print("=== 3C-SiC(001):H BARE-DIMER DFT RESULT ===", flush=True)
        print(json.dumps(res, indent=1), flush=True)

if __name__ == '__main__':
    main()
