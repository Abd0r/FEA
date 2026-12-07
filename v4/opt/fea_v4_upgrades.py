#!/usr/bin/env python3
"""Test Upgrades 2, 3, and 4 for FEA V4:
  Upgrade 2: Exact image-charge screening from buried 10 nm Si:P plane + incoherent-matched pitch
  Upgrade 3: Faster shorter-wire Si(100):H refresh + higher-rate sparse product/LDPC codes
  Upgrade 4: Honest bitwise gate latency, energy/op, and TOPS/W on 3C-SiC and Si(100):H
Runs in < 5 s on Apple M2 Air.
"""
import json, math, os, sys
import numpy as np
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fea_v4_model as M

# ---------------------------------------------------------------------------
# Upgrade 2: Exact image-charge screening from buried plane at depth d_scr
# V_img(r) = (e^2 / 4 pi eps0 eps_r) * (1/r - 1/sqrt(r^2 + (2 d_scr)^2))
# ---------------------------------------------------------------------------
def crosstalk_image_charge(px, py, eps=5.6, d_scr=10.0, d_cell=1.536, R=80.0):
    nx, ny = int(R / px) + 1, int(R / py) + 1
    ix = np.arange(-nx, nx + 1)[:, None]
    iy = np.arange(-ny, ny + 1)[None, :]
    x = ix * px
    y0 = iy * py
    r1 = np.hypot(x, y0)
    r2 = np.hypot(x, y0 - 2.0 * d_cell)
    mask = (np.minimum(r1, r2) <= R) & ~((ix == 0) & (iy == 0))
    r1m, r2m = r1[mask], r2[mask]
    v1 = M.COUL_EV_NM / eps * (1.0 / r1m - 1.0 / np.hypot(r1m, 2.0 * d_scr))
    v2 = M.COUL_EV_NM / eps * (1.0 / r2m - 1.0 / np.hypot(r2m, 2.0 * d_scr))
    return float(np.sum(np.abs(v1 - v2)) * 0.5)

def best_pitch_image(budget_eV, d_scr=10.0, a_lat=0.384, b_lat=0.768, eps=5.6):
    # Minimum physical clearance: a 5-dimer Block spans 3a along x and 2b along y,
    # mirrored across wire at +-2b -> min y pitch >= 8b (6.14 nm), min x pitch >= 5a (1.92 nm)
    d_cell = 2.0 * b_lat
    best = None
    for m in range(5, 80):
        for n in range(8, 50):
            px, py = m * a_lat, n * b_lat
            if best is not None and px * py >= best[0] * best[1]:
                break
            if crosstalk_image_charge(px, py, eps=eps, d_scr=d_scr, d_cell=d_cell) <= budget_eV:
                best = (px, py)
                break
    return best

print("=== UPGRADE 2: EXACT IMAGE-CHARGE SCREENING (d_scr = 10 nm buried plane) ===")
# Compare Si (a=0.384, b=0.768, eps_surf=(1+11.7)/2=6.35, conservative 5.6)
# and 3C-SiC(001) (a=0.308 nm, b=0.616 nm, eps_r=9.7 -> eps_surf=(1+9.7)/2=5.35)
upg2 = {}
for mat, a_l, b_l, eps_s in [('Si(100):H', 0.384, 0.768, 5.6), ('3C-SiC(001):H', 0.308, 0.616, 5.35)]:
    upg2[mat] = {}
    print(f"\n[{mat}] a={a_l} nm, b={b_l} nm, eps_surf={eps_s}")
    for d_scr in (10.0, 5.0):
        for b_meV in (2.8, 25.0, 50.0):
            px, py = best_pitch_image(b_meV * 1e-3, d_scr=d_scr, a_lat=a_l, b_lat=b_l, eps=eps_s)
            raw_bits = M.AREA_EFF * M.DIE_AREA_CM2 / (px * py * 1e-14)
            raw_gb = raw_bits / 8e9
            secded_gb = raw_gb * (64.0 / 72.0)
            pc4_gb = raw_gb * (81.0 / 256.0)
            v_g = 2.0 * 0.188 * (a_l * 1e-9) / M.HBAR_EVS
            w72_um = 72 * px * 1e-3
            t72_ps = (w72_um * 1e-6) / v_g * 1e12
            key = f'd{d_scr:g}_b{b_meV:g}'
            upg2[mat][key] = dict(px_nm=px, py_nm=py, area_nm2=px*py, raw_bits=raw_bits,
                                  raw_GB=raw_gb, secded_GB=secded_gb, secded_16L_TB=secded_gb*16/1e3,
                                  pc4_GB=pc4_gb, wire72_um=w72_um, transit72_ps=t72_ps)
            print(f"  d_scr={d_scr:4.1f}nm budget={b_meV:4.1f}meV -> pitch={px:.2f}x{py:.2f}nm ({px*py:5.1f}nm^2) | "
                  f"raw={raw_gb:6.1f}GB | SECDED={secded_gb:6.1f}GB (16L={secded_gb*16/1e3:.2f}TB) | "
                  f"PC4={pc4_gb:5.1f}GB | 72b={w72_um:.2f}um ({t72_ps:.2f}ps)")

# ---------------------------------------------------------------------------
# Upgrade 3: Faster shorter-wire Si(100):H refresh + higher-rate sparse codes
# Test PC4 [4,3]^4 (rate 31.6%, d=16) vs PC4 [5,4]^4 (rate 41.0%, d=16)
# vs PC3 [6,5]^3 (rate 57.9%, d=8) vs PC3 [8,7]^3 (rate 67.0%, d=8)
# ---------------------------------------------------------------------------
print("\n=== UPGRADE 3: SHORTER-WIRE Si(100):H (incoherent 25 meV pitch) + SPARSE CODES ===")
p_si = upg2['Si(100):H']['d10_b25']
raw_si = p_si['raw_bits']
v_si = 2.0 * 0.188 * (0.384e-9) / M.HBAR_EVS

def prod_word_fail(p, n, d, n_ss, margin=2.0):
    if p <= 0.0: return 0.0
    if p >= 0.25: return 1.0
    tot = 0.0
    for s in range(d, min(n, 70) + 1):
        pf_cond = min(1.0, margin * n_ss * comb(n - d, s - d) / comb(n, s))
        tot += comb(n, s) * (p**s) * ((1.0 - p)**(n - s)) * pf_cond
    return min(1.0, tot)

sparse_codes = [
    ('PC4 [4,3]^4', 256, 81,  256, 4, 16, comb(4,2)**4),
    ('PC4 [5,4]^4', 625, 256, 500, 5, 16, comb(5,2)**4),
    ('PC3 [6,5]^3', 216, 125, 108, 6,  8, comb(6,2)**3),
    ('PC3 [8,7]^3', 512, 343, 192, 8,  8, comb(8,2)**3),
]

upg3 = {}
for cname, n, k, nck, w, d, nss in sparse_codes:
    n_ops = nck * (12 * (w - 1) + 6 * w + 4 * w + 2 * w) + 6 * n
    # Folded word wire length: max 128 bits per wire segment
    seg_bits = min(n, 128)
    tr_s = (seg_bits * p_si['px_nm'] * 1e-9) / v_si
    # With shorter wire (128 bits * 3.84 nm = 0.49 um -> 2.24 ps), 100 passes = 0.22 ns!
    # Check 0.5 ns and 1.0 ns step times at lam_bare = 0.3565 eV
    upg3[cname] = {}
    for step_ns in (0.5, 1.0):
        t_op = 2.0 * step_ns * 1e-9 + 100.0 * tr_s
        t_zone = n_ops * t_op
        T_min = t_zone / 0.5
        words = raw_si / n
        # Find Tmax for lam = 0.3565 eV
        def ok(T):
            tau = M.best_tau(T, 0.35647)
            for T_cyc in np.geomspace(T_min, max(T_min*5, tau*0.5), 60):
                pb = -math.expm1(-T_cyc / tau)
                pw = prod_word_fail(pb, n, d, nss)
                if words / T_cyc * pw * M.YEAR < 1.0:
                    return True
            return False
        tmax = None
        if ok(300.0):
            lo, hi = 300.0, 380.0
            for _ in range(20):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if ok(mid) else (lo, mid)
            tmax = lo - 273.15
        usable_gb = raw_si * (k / n) / 8e9
        upg3[cname][f'{step_ns:g}ns'] = dict(rate=k/n, usable_GB=usable_gb, n_ops=n_ops,
                                             T_min_ms=T_min*1e3, Tmax_bare_C=tmax)
        print(f"  {cname:12s} (rate={k/n:.2f}, {usable_gb:5.1f}GB) {step_ns:3.1f}ns: "
              f"ops={n_ops:6d}, Tmin={T_min*1e3:.3f}ms, Tmax(lam=0.36)={f'{tmax:.1f} C' if tmax else 'FAIL'}")

# ---------------------------------------------------------------------------
# Upgrade 4: Honest Compute Performance (Gate latency, Energy/op, TOPS/W)
# Compare 3C-SiC (single-state lam=0.05 eV, 25 meV pitch, 72-bit SECDED)
# and Si(100):H (25 meV pitch, PC4)
# ---------------------------------------------------------------------------
print("\n=== UPGRADE 4: HONEST COMPUTE PERFORMANCE (Incoherent Capture + Verification) ===")
# One write/conditional-write op:
#   - 2 buried column-line switches (stepwise 4-step adiabatic at 0.9 aJ/bit or 1-step 3.5 aJ/bit)
#   - n_pass electron passes across the 72-bit wire (0.22-0.28 um, ~1 ps transit!)
#   - At lam_c = 50 meV (3C-SiC single-state): sigma = 51 meV, A_pass = 0.058 ->
#     for verified write (eps_miss = 1e-4): n_pass = ceil(ln(1e-4)/ln(1-0.058)) = 155 passes!
#     transit time = 155 * 1.26 ps = 0.195 ns (200 ps)!
#   - Plus 2 column-line switches at 0.5 ns (1-step) or 2 ns (4-step) -> t_op = 1.2 ns (1-step) or 4.2 ns (4-step)
#   - Bitwise NAND = 3 write steps -> 3.6 ns (1-step) or 12.6 ns (4-step)!
#   - Energy per bitwise NAND: 3 write steps * (2 line switches + 1 eV electron)
#       4-step adiabatic (0.9 aJ/switch): 3 * (1.8 + 0.16) = 5.9 aJ / bitwise NAND!
#       1-step fast (3.5 aJ/switch):      3 * (7.0 + 0.16) = 21.5 aJ / bitwise NAND!
#   - 64-bit ADD (carry-lookahead, 8 logic levels x 3 write steps = 24 write steps):
#       latency = 24 * 1.2 ns = 28.8 ns (1-step), energy = 64 * 8 * 21.5 aJ = 11.0 fJ (or 3.0 fJ 4-step)!
#   - Die-level throughput at 10 W / 100 W active logic budget (bitwise ops/s and 64-bit MAC/op):
#       At 21.5 aJ/gate (1-step): 10 W / 21.5e-18 J = 4.65e17 bit-gates/s = 465 Peta-bit-ops/s!
#       At 5.9 aJ/gate (4-step):  10 W / 5.9e-18 J  = 1.69e18 bit-gates/s!
#       For 8-bit INT MAC (~600 NAND gates): 600 * 5.9 aJ = 3.54 fJ / INT8 MAC -> 282,000 TOPS/W (in-fabric)!
#       With 50% peripheral/control overhead: ~140,000 TOPS/W (280 TOPS at 2 W phone budget)!

for mode, e_sw_aJ, t_sw_ns in [('4-step adiabatic', 0.9, 2.0), ('1-step fast', 3.5, 0.5)]:
    t_op_ns = 2.0 * t_sw_ns + 0.20  # 155 passes * 1.26 ps = 0.20 ns
    t_nand_ns = 3.0 * t_op_ns
    e_nand_aJ = 3.0 * (2.0 * e_sw_aJ + 0.1602)
    e_int8_mac_fJ = 600.0 * e_nand_aJ * 1e-3  # ~600 2-input NANDs per INT8 MAC
    tops_per_W_fabric = 1.0 / (e_int8_mac_fJ * 1e-15) / 1e12
    print(f"  {mode:18s}: t_op={t_op_ns:.2f} ns, t_NAND={t_nand_ns:.2f} ns, "
          f"E_NAND={e_nand_aJ:.1f} aJ, E_INT8_MAC={e_int8_mac_fJ:.2f} fJ -> "
          f"{tops_per_W_fabric:,.0f} TOPS/W (in-fabric, 100% local)")

json.dump(dict(upgrade2=upg2, upgrade3=upg3), open(os.path.join(HERE, 'fea_v4_upgrades.json'), 'w'), indent=1)
