#!/usr/bin/env python3
"""FEA V4: First-principles, self-consistent physics, refresh-ECC, wider-gap substrate,
and coupled electro-thermal whole-chip model.

Designed for Apple M2 Air (vectorized NumPy, < 3 s wall time).
Outputs: opt/fea_v4_results.json
"""
import json, math, os
import numpy as np
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
DFT_RUNS = os.path.join(HERE, '..', 'dft', 'runs')

# Physical constants
kB = 8.617333262e-5          # eV/K
HBAR_EVS = 6.582119569e-16   # eV*s
HBAR_SI = 1.054571817e-34    # J*s
ME_SI = 9.1093837015e-31     # kg
Q_SI = 1.602176634e-19       # C (J/eV)
AMU_SI = 1.66053907e-27      # kg
COUL_EV_NM = 1.4399645478    # e^2 / (4 pi eps0) in eV*nm
YEAR = 365.25 * 86400.0      # s

# ---------------------------------------------------------------------------
# 1. Semiconductor temperature dependences (Varshni 1967; Sze & Ng 2007)
# ---------------------------------------------------------------------------
def si_eg(T):
    return 1.1695 - 4.73e-4 * T**2 / (T + 636.0)

def si_nc(T):
    return 2.86e19 * (T / 300.0)**1.5

def si_nv(T):
    return 3.10e19 * (T / 300.0)**1.5

def si_ni(T, eg_override=None):
    eg = si_eg(T) if eg_override is None else eg_override
    return math.sqrt(si_nc(T) * si_nv(T)) * math.exp(-eg / (2.0 * kB * T))

def si_vth(T):
    return 2.3e7 * math.sqrt(T / 300.0)  # cm/s

def tunnel_kappa_inv_nm(barrier_eV, m_eff=0.26):
    return math.sqrt(2.0 * m_eff * ME_SI * max(barrier_eV, 1e-6) * Q_SI) / HBAR_SI * 1e-9

# ---------------------------------------------------------------------------
# 2. Retention model (all 5 channels: e_n, c_n, e_p, c_p, tunnel)
# ---------------------------------------------------------------------------
def ecap_marcus(lam, depth, conservative_inverted=False):
    if lam <= 0.0:
        return 0.0
    if conservative_inverted and lam < depth:
        return 0.0
    return (lam - depth)**2 / (4.0 * lam)

def retention_rates(T, lam, depth=None, eg_override=None,
                    opt_relax=True, opt_carrier_free=True, opt_spacer=True,
                    d_nm=10.0, sigma_cm2=1e-15, n_doped=1e18,
                    conservative_inverted=False):
    eg = si_eg(T) if eg_override is None else eg_override
    dE = 0.5 * eg if depth is None else depth
    kT = kB * T
    vth = si_vth(T)
    Nc = si_nc(T)
    Nv = si_nv(T)
    ni = si_ni(T, eg_override=eg_override)
    n_s = ni if opt_carrier_free else n_doped
    p_s = (ni * ni) / n_s

    if opt_relax and lam > 0.0:
        ec_n = ecap_marcus(lam, dE, conservative_inverted=conservative_inverted)
        ec_p = ecap_marcus(lam, eg - dE, conservative_inverted=conservative_inverted)
        nu_n = sigma_cm2 * vth * Nc
        nu_p = sigma_cm2 * vth * Nv
    else:
        ec_n = 0.0
        ec_p = 0.0
        nu_n = 1e13
        nu_p = 1e13

    e_n = nu_n * math.exp(-(dE + ec_n) / kT)
    c_n = sigma_cm2 * math.exp(-ec_n / kT) * vth * n_s
    e_p = nu_p * math.exp(-(eg - dE + ec_p) / kT)
    c_p = sigma_cm2 * math.exp(-ec_p / kT) * vth * p_s
    d_use = d_nm if opt_spacer else 2.0
    g_t = 1e13 * math.exp(-2.0 * tunnel_kappa_inv_nm(min(dE, eg - dE)) * d_use)

    r10 = e_n + c_p + g_t
    r01 = c_n + e_p + g_t
    tau = 1.0 / max(r10, r01)
    return dict(tau_s=tau, r10=r10, r01=r01, e_n=e_n, c_n=c_n, e_p=e_p, c_p=c_p, g_t=g_t,
                eg=eg, dE=dE, ec_n=ec_n, ec_p=ec_p)

def best_tau(T, lam, eg_override=None, conservative_inverted=False):
    eg = si_eg(T) if eg_override is None else eg_override
    return retention_rates(T, lam, depth=0.5 * eg, eg_override=eg_override,
                           conservative_inverted=conservative_inverted)['tau_s']

# ---------------------------------------------------------------------------
# 3. Crosstalk pitch & die geometry (70% area efficiency, sites vs DBs)
# ---------------------------------------------------------------------------
A_LAT = 0.384   # nm along dimer row
B_LAT = 0.768   # nm between dimer rows
D_CELL = 2 * B_LAT  # 1.536 nm rail-to-wire
DIE_AREA_CM2 = 0.5
AREA_SHARES = dict(edge_ring_and_tanks=0.17, fzc_and_ends=0.10, spares=0.03)
AREA_EFF = 1.0 - sum(AREA_SHARES.values())  # 0.70

def v_screened(r_nm, eps=5.6, lam_tf=5.0):
    return COUL_EV_NM / (eps * r_nm) * math.exp(-r_nm / lam_tf)

def crosstalk_shift(px, py, eps=5.6, lam_tf=5.0, R=60.0):
    nx, ny = int(R / px) + 1, int(R / py) + 1
    ix = np.arange(-nx, nx + 1)[:, None]
    iy = np.arange(-ny, ny + 1)[None, :]
    x = ix * px
    y0 = iy * py
    r1 = np.hypot(x, y0)
    r2 = np.hypot(x, y0 - 2.0 * D_CELL)
    mask = (np.minimum(r1, r2) <= R) & ~((ix == 0) & (iy == 0))
    r1m, r2m = r1[mask], r2[mask]
    v1 = COUL_EV_NM / (eps * r1m) * np.exp(-r1m / lam_tf)
    v2 = COUL_EV_NM / (eps * r2m) * np.exp(-r2m / lam_tf)
    return float(np.sum(np.abs(v1 - v2)) * 0.5)

def find_best_pitch(lam_tf=5.0, budget_eV=2.8e-3):
    best = None
    for m in range(3, 80):
        for n in range(6, 50):
            px, py = m * A_LAT, n * B_LAT
            if best is not None and px * py >= best[0] * best[1]:
                break
            if crosstalk_shift(px, py, lam_tf=lam_tf) <= budget_eV:
                best = (px, py)
                break
    return best

# ---------------------------------------------------------------------------
# 4. Wire scattering & thermal Franck-Condon broadening (unified t = 188 meV)
# ---------------------------------------------------------------------------
def side_coupled_scat(E0_arr, gam, tw, t_wire):
    v = 2.0 * t_wire
    V = tw**2 / (-E0_arr + 1j * gam)
    t_amp = 1j * v / (1j * v - V)
    T = np.abs(t_amp)**2
    R = np.abs(t_amp - 1.0)**2
    A = 1.0 - T - R
    return T, R, A

def broadening_analysis(lam_bare, t_wire_eV=0.188, dQ2_amuA2=8.793, n_bits_word=120, pitch_x_nm=7.68):
    n_blocks = 2 * n_bits_word
    hw_eV = HBAR_SI * math.sqrt(2.0 * lam_bare * Q_SI / (dQ2_amuA2 * AMU_SI * 1e-20)) / Q_SI
    S_hr = lam_bare / hw_eV
    v_group = 2.0 * t_wire_eV * (A_LAT * 1e-9) / HBAR_EVS
    wire_um = n_bits_word * pitch_x_nm * 1e-3
    transit_ps = (wire_um * 1e-6) / v_group * 1e12
    site_fs = (A_LAT * 1e-9) / v_group * 1e15
    lat_period_fs = 2.0 * math.pi * HBAR_EVS / hw_eV * 1e15

    # Thermal spread at 300 K and 358.15 K
    spreads = {}
    for T in (300.0, 358.15):
        kT = kB * T
        coth = 1.0 / math.tanh(hw_eV / (2.0 * kT))
        sig_q = math.sqrt(lam_bare * hw_eV * coth)
        sig_cl = math.sqrt(2.0 * lam_bare * kT)
        Z_zpl = math.exp(-S_hr * coth)
        spreads[f'T{T:.0f}'] = dict(sigma_meV=sig_q * 1e3, sigma_classical_meV=sig_cl * 1e3, Z_zpl=Z_zpl)

    sig300 = spreads['T300']['sigma_meV'] * 1e-3
    D_hold = 1.0
    loss_tol = 1e-3
    G_max = 2.0 * D_hold * math.sqrt(loss_tol / (n_blocks - 1))
    tw = math.sqrt(G_max * t_wire_eV)

    # Check coherent logic reflection at 300 K
    d_grid = np.linspace(-8.0 * sig300, 8.0 * sig300, 16001)
    p_grid = np.exp(-0.5 * (d_grid / sig300)**2)
    p_grid /= np.trapezoid(p_grid, d_grid)
    gam_logic = HBAR_EVS / (2.0 * 0.23e-6)
    R_coh_300K = float(np.trapezoid(side_coupled_scat(d_grid, gam_logic, tw, t_wire_eV)[1] * p_grid, d_grid))

    # Incoherent capture at tau = 0.1 ps
    gam_w = HBAR_EVS / (2.0 * 0.1e-12)
    A_inc_bare = float(np.trapezoid(side_coupled_scat(d_grid, gam_w, tw, t_wire_eV)[2] * p_grid, d_grid))
    A_hold_per_pass = A_inc_bare * math.exp(-0.5 * (D_hold / sig300)**2)

    # Two-state capture window: compare strict (1e-12/1e-9) vs verification-assisted (1e-4/1e-6)
    windows = {}
    for label, eps_miss, eps_wrong in [('strict', 1e-12, 1e-9), ('verified', 1e-4, 1e-6)]:
        # Find max lam_c where dE = 0.4 eV satisfies wrong-capture <= eps_wrong
        # Using classical sigma_c = sqrt(2 lam_c kT)
        rows = []
        for lam_c in np.linspace(0.01, 0.36, 71):
            sc = math.sqrt(2.0 * lam_c * kB * 300.0)
            dg = np.linspace(-8.0 * sc, 8.0 * sc, 4001)
            pg = np.exp(-0.5 * (dg / sc)**2)
            pg /= np.trapezoid(pg, dg)
            A0 = float(np.trapezoid(side_coupled_scat(dg, gam_w, tw, t_wire_eV)[2] * pg, dg))
            n_pass = math.ceil(math.log(eps_miss) / math.log(1.0 - A0))
            dE_need = sc * math.sqrt(2.0 * math.log(n_pass * A0 / eps_wrong))
            rows.append((float(lam_c), float(sc * 1e3), A0, n_pass, dE_need))
        lam_c_max_0p4 = max((r[0] for r in rows if r[4] <= 0.40), default=0.0)
        lam_c_max_0p5 = max((r[0] for r in rows if r[4] <= 0.50), default=0.0)
        at_55 = min(rows, key=lambda r: abs(r[0] - 0.055))
        windows[label] = dict(eps_miss=eps_miss, eps_wrong=eps_wrong,
                              lam_c_max_for_0p4eV_meV=lam_c_max_0p4 * 1e3,
                              lam_c_max_for_0p5eV_meV=lam_c_max_0p5 * 1e3,
                              at_55meV=dict(sigma_meV=at_55[1], A0=at_55[2], passes=at_55[3], dE_need_eV=at_55[4]))

    return dict(hw_eff_meV=hw_eV * 1e3, S_hr=S_hr, t_wire_meV=t_wire_eV * 1e3,
                v_group_m_s=v_group, wire_um=wire_um, transit_ps=transit_ps,
                site_crossing_fs=site_fs, lattice_period_fs=lat_period_fs,
                Gamma_max_meV=G_max * 1e3, tw_meV=tw * 1e3,
                spreads=spreads, R_coherent_logic_300K=R_coh_300K,
                A_incoherent_bare=A_inc_bare, A_hold_per_pass=A_hold_per_pass,
                two_state_windows=windows)

# ---------------------------------------------------------------------------
# 5. In-fabric refresh codes: BCH(120,64) vs PC4 [4,3]^4 peeling
#    Fixes Claude's monotonic bisection bug and tests realistic RC step times!
# ---------------------------------------------------------------------------
def exact_random_erasure_fail(n_minus_k, s):
    if s > n_minus_k:
        return 1.0
    prod = 1.0
    for i in range(s):
        prod *= (1.0 - 2.0**(i - n_minus_k))
    return 1.0 - prod

def bch_word_fail(p, n=120, smax=16):
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    tot = 0.0
    for s in range(smax + 1, n + 1):
        tot += comb(n, s) * (p**s) * ((1.0 - p)**(n - s))
    return min(1.0, tot)

def pc4_word_fail(p, n=256, d=16, n_ss=1296, margin=2.0):
    """Analytic stopping-set + high-weight tail bound for PC4 [4,3]^4 (1 peeling sweep).
    Validated against Monte Carlo in opt/refresh_codes.py: minimal stopping sets are 2^4 boxes
    (N_ss = C(4,2)^4 = 1296), with x2 margin for non-box stopping sets."""
    if p <= 0.0:
        return 0.0
    if p >= 0.25:
        return 1.0
    # Sum over s >= d using stopping-set union bound capped at 1
    tot = 0.0
    for s in range(d, min(n, 80) + 1):
        pf_cond = min(1.0, margin * n_ss * comb(n - d, s - d) / comb(n, s))
        tot += comb(n, s) * (p**s) * ((1.0 - p)**(n - s)) * pf_cond
    # Tail above 80 erasures
    if n * p > 40:
        for s in range(81, n + 1):
            tot += comb(n, s) * (p**s) * ((1.0 - p)**(n - s))
    return min(1.0, tot)

def eval_refresh_code(code_name, lam_s, T, step_s, raw_bits, transit_s,
                      eg_override=None, duty_max=0.5, line_steps=1,
                      e_line_1step_J=3.5e-18, n_passes_op=200,
                      conservative_inverted=False):
    tau = best_tau(T, lam_s, eg_override=eg_override, conservative_inverted=conservative_inverted)
    t_op = 2.0 * line_steps * step_s + n_passes_op * transit_s
    e_op = 2.0 * (e_line_1step_J / line_steps) + Q_SI  # 1 eV per electron transfer

    if code_name == 'BCH(120,64)':
        n_bits, k_bits = 120, 64
        n_ops = int((56 * 60 + 56 * 16**2 // 2) * 12 + 4 * 120)  # 126,816
        pf_fn = lambda p: bch_word_fail(p, 120, 16)
    elif code_name == 'PC4 [4,3]^4':
        n_bits, k_bits = 256, 81
        n_ops = 256 * (12 * 3 + 6 * 4 + 4 * 4 + 2 * 4) + 6 * 256  # 23,040
        pf_fn = lambda p: pc4_word_fail(p)
    else:
        raise ValueError(code_name)

    words = raw_bits / n_bits
    t_zone = n_ops * t_op
    T_min = t_zone / duty_max

    # Search T_cyc on log grid from T_min to min(T_min*1e6, tau*2)
    T_hi = max(T_min * 10.0, min(T_min * 1e6, tau * 2.0))
    Ts = np.geomspace(T_min, T_hi, 120)
    best = None
    longest_pass = None
    for T_cyc in Ts:
        p_bit = -math.expm1(-T_cyc / tau)
        p_word = pf_fn(p_bit)
        fy = words / T_cyc * p_word * YEAR
        rec = dict(T_cyc_s=float(T_cyc), p_bit=float(p_bit), p_word=float(p_word),
                   fails_per_year=float(fy), duty=float(t_zone / T_cyc),
                   power_W=float(words * n_ops * e_op / T_cyc))
        if best is None or fy < best['fails_per_year']:
            best = rec
        if fy < 1.0:
            longest_pass = rec

    chosen = longest_pass if longest_pass is not None else best
    return dict(code=code_name, n_bits=n_bits, k_bits=k_bits, n_ops=n_ops,
                usable_GB=raw_bits * (k_bits / n_bits) / 8e9,
                tau_s=tau, t_zone_s=t_zone, T_min_s=T_min,
                passes=(longest_pass is not None), **chosen)

def max_chip_T_for_code(code_name, lam_s, step_s, raw_bits, transit_s, eg_override=None,
                        T_cap=450.0, conservative_inverted=False):
    ok300 = eval_refresh_code(code_name, lam_s, 300.0, step_s, raw_bits, transit_s,
                              eg_override=eg_override, conservative_inverted=conservative_inverted)['passes']
    if not ok300:
        return None
    if eval_refresh_code(code_name, lam_s, T_cap, step_s, raw_bits, transit_s,
                         eg_override=eg_override, conservative_inverted=conservative_inverted)['passes']:
        return T_cap - 273.15
    lo, hi = 300.0, T_cap
    for _ in range(22):
        mid = 0.5 * (lo + hi)
        if eval_refresh_code(code_name, lam_s, mid, step_s, raw_bits, transit_s,
                             eg_override=eg_override, conservative_inverted=conservative_inverted)['passes']:
            lo = mid
        else:
            hi = mid
    return lo - 273.15

# ---------------------------------------------------------------------------
# 5b. Coupled electro-thermal whole-chip simulation (PC4 [4,3]^4, 16 Zone groups)
# ---------------------------------------------------------------------------
WORKLOADS = [
    # name, hours, live_frac, io_GB_s
    ('sleep',        8, 0.30, 0.05),
    ('office/web',   6, 0.50, 2.0),
    ('video call',   2, 0.55, 5.0),
    ('compile',      2, 0.65, 20.0),
    ('gaming',       3, 0.75, 40.0),
    ('AI inference', 3, 0.90, 400.0),
]
MACHINES = {
    'phone':   dict(R_th=8.0,  P_fixed=0.3, amb_C=[28, 33, 33, 33, 35, 40]),
    'laptop':  dict(R_th=1.2,  P_fixed=1.5, amb_C=[25, 33, 33, 35, 35, 35]),
    'desktop': dict(R_th=0.35, P_fixed=3.0, amb_C=[22, 25, 25, 27, 27, 27]),
}

def solve_chip_state(T_amb_C, live_frac, P_non_ref, R_th, lam_s, step_s, raw_bits, transit_s,
                     adaptive=True, eg_override=None, conservative_inverted=False):
    """Fixed-point coupled electro-thermal solve over 16 thermal Zone groups (spread: 2 K + 60% of rise)."""
    n_groups = 16
    fracs = np.linspace(-0.5, 0.5, n_groups)
    T_chip = T_amb_C + R_th * P_non_ref
    for _ in range(25):
        rise = max(0.0, T_chip - T_amb_C)
        spread = 2.0 + 0.6 * rise
        T_groups = T_chip + fracs * spread
        T_hot = float(T_groups[-1])
        if adaptive:
            P_ref = 0.0
            for Tg in T_groups:
                r = eval_refresh_code('PC4 [4,3]^4', lam_s, Tg + 273.15, step_s, raw_bits, transit_s,
                                      eg_override=eg_override, conservative_inverted=conservative_inverted)
                if not r['passes']:
                    return dict(stable=False, T_chip_C=T_chip, T_hot_C=T_hot)
                P_ref += (live_frac / n_groups) * r['power_W']
        else:
            r = eval_refresh_code('PC4 [4,3]^4', lam_s, T_hot + 273.15, step_s, raw_bits, transit_s,
                                  eg_override=eg_override, conservative_inverted=conservative_inverted)
            if not r['passes']:
                return dict(stable=False, T_chip_C=T_chip, T_hot_C=T_hot)
            P_ref = r['power_W']
        T_new = T_amb_C + R_th * (P_non_ref + P_ref)
        if abs(T_new - T_chip) < 0.02:
            return dict(stable=True, T_chip_C=T_new, T_hot_C=T_new + 0.5 * (2.0 + 0.6 * max(0.0, T_new - T_amb_C)),
                        P_ref_W=P_ref, P_total_W=P_non_ref + P_ref)
        if T_new > 200.0:
            return dict(stable=False, T_chip_C=T_new, T_hot_C=T_hot)
        T_chip = 0.5 * T_chip + 0.5 * T_new
    return dict(stable=False, T_chip_C=T_chip, T_hot_C=T_chip)

def max_gaming_ambient(machine_name, lam_s, step_s, raw_bits, transit_s, adaptive=True,
                       eg_override=None, conservative_inverted=False, amb_cap=120.0):
    m = MACHINES[machine_name]
    # Gaming: live_frac = 0.75, io = 40 GB/s -> edge I/O at 5 pJ/bit = 40e9*8*5e-12 = 1.6 W (scaled for phone: 0.16 W)
    io_scale = 0.1 if machine_name == 'phone' else 1.0
    P_non_ref = m['P_fixed'] + io_scale * 40.0 * 8.0 * 5e-3  # W (40 GB/s * 8 * 5 pJ = 1.6 W)
    if machine_name == 'phone':
        P_non_ref = 0.46  # matches R7 phone peak edge power
    elif machine_name == 'laptop':
        P_non_ref = 1.66
    else:
        P_non_ref = 3.16
    r0 = solve_chip_state(0.0, 0.75, P_non_ref, m['R_th'], lam_s, step_s, raw_bits, transit_s,
                          adaptive=adaptive, eg_override=eg_override, conservative_inverted=conservative_inverted)
    if not r0['stable']:
        return dict(max_amb_C=None, T_hot_at_limit_C=None)
    rhi = solve_chip_state(amb_cap, 0.75, P_non_ref, m['R_th'], lam_s, step_s, raw_bits, transit_s,
                           adaptive=adaptive, eg_override=eg_override, conservative_inverted=conservative_inverted)
    if rhi['stable']:
        return dict(max_amb_C=amb_cap, T_hot_at_limit_C=rhi['T_hot_C'])
    lo, hi = 0.0, amb_cap
    best_r = r0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        rm = solve_chip_state(mid, 0.75, P_non_ref, m['R_th'], lam_s, step_s, raw_bits, transit_s,
                              adaptive=adaptive, eg_override=eg_override, conservative_inverted=conservative_inverted)
        if rm['stable']:
            lo, best_r = mid, rm
        else:
            hi = mid
    return dict(max_amb_C=lo, T_hot_at_limit_C=best_r['T_hot_C'])

# ---------------------------------------------------------------------------
# 6. Main computation & JSON export
# ---------------------------------------------------------------------------
def main():
    out = {}

    # Load raw DFT JSONs
    def load_dft(fname):
        with open(os.path.join(DFT_RUNS, fname)) as f:
            return json.load(f)

    lam_bare_j = load_dft('lam_bare.json')
    hop_up = load_dft('hop_q0_up.json')
    hop_dn = load_dft('hop_q0_down.json')
    htst_hop = load_dft('htst_hopq0up_d03.json')
    flip_q0 = load_dft('flip_neb_q0.json')
    flip_qm = load_dft('flip_neb_qm.json')
    flip_ch = load_dft('flip_charges.json')
    conv = load_dft('conv.json')
    qmm_pts = load_dft('lamscr_qmm_pts.json')
    b_qm = load_dft('dop_B_qm_near_pts.json')
    b_qp = load_dft('dop_B_qp_near_pts.json')
    p_qm = load_dft('dop_P_qm_near_pts.json')

    lam_bare = lam_bare_j['lambda_mean']  # 0.3565 eV

    # Pitch & die capacity (70% area efficiency)
    pitches = {}
    for ltf in (2.0, 5.0, 10.0):
        px, py = find_best_pitch(ltf)
        arr_bits = DIE_AREA_CM2 / (px * py * 1e-14)
        eff_bits = AREA_EFF * arr_bits
        pitches[f'lam{ltf:.0f}'] = dict(px_nm=px, py_nm=py, array_bits=arr_bits,
                                        raw_bits=eff_bits, raw_GB=eff_bits / 8e9)
    P5 = pitches['lam5']
    raw_bits = P5['raw_bits']
    out['die'] = dict(area_cm2=DIE_AREA_CM2, area_shares=AREA_SHARES, area_eff=AREA_EFF,
                      pitches=pitches,
                      bare_dimer_sites=raw_bits * 10.0,
                      block_dbs=raw_bits * 20.0)

    # Bare-dimer stability with both HTST prefactors and g = 2 multiplicity
    Ef = min(hop_up['Ea_fwd'], hop_dn['Ea_fwd'])
    Eb = min(hop_up['Ea_bwd'], hop_dn['Ea_bwd'])
    dE_hop = min(hop_up['dE'], hop_dn['dE'])
    nf, nb = htst_hop['nu_Hz'], htst_hop['nu_rev_Hz']
    g_in = 2
    def bare_frac(T, t):
        kf = g_in * nf * math.exp(-Ef / (kB * T))
        kb = nb * math.exp(-Eb / (kB * T))
        return kf / (kf + kb) * (1.0 - math.exp(-(kf + kb) * t))
    def bare_T_lim(F, t):
        lo, hi = 250.0, 800.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if bare_frac(mid, t) < F else (lo, mid)
        return lo - 273.15

    out['bare_stability'] = dict(
        Ea_fwd=Ef, Ea_bwd=Eb, dE=dE_hop, nu_fwd=nf, nu_bwd=nb, g_in=g_in,
        f_eq_300K=bare_frac(300.0, 1e20),
        f_eq_85C=bare_frac(358.15, 1e20),
        f_10yr_85C=bare_frac(358.15, 10.0 * YEAR),
        damaged_sites_85C=bare_frac(358.15, 10.0 * YEAR) * raw_bits * 10.0,
        chip_T_lim_10yr_1e4_C=bare_T_lim(1e-4, 10.0 * YEAR),
        anneal_1h_1e6_C=bare_T_lim(1e-6, 3600.0),
        anneal_1h_1e4_C=bare_T_lim(1e-4, 3600.0),
        flip_q0_eV=flip_q0['Ea'], flip_qm_eV=flip_qm['Ea'],
        offset_occupied=flip_ch['offset_occupied'],
        conv=conv
    )

    # Broadening & capture (unified t = 188 meV)
    br120 = broadening_analysis(lam_bare, t_wire_eV=0.188, n_bits_word=120, pitch_x_nm=P5['px_nm'])
    br256 = broadening_analysis(lam_bare, t_wire_eV=0.188, n_bits_word=256, pitch_x_nm=P5['px_nm'])
    out['broadening_120'] = br120
    out['broadening_256'] = br256

    # Retention table at 300.0 K and 358.15 K (with hole capture!)
    ret_steps = {}
    for label, kw in [
        ('none', dict(opt_relax=False, opt_carrier_free=False, opt_spacer=False)),
        ('1', dict(opt_relax=True, opt_carrier_free=False, opt_spacer=False)),
        ('2', dict(opt_relax=False, opt_carrier_free=True, opt_spacer=False)),
        ('3', dict(opt_relax=False, opt_carrier_free=False, opt_spacer=True)),
        ('2+3', dict(opt_relax=False, opt_carrier_free=True, opt_spacer=True)),
        ('1+2+3', dict(opt_relax=True, opt_carrier_free=True, opt_spacer=True, depth=0.35)),
        ('1+2+3+4', dict(opt_relax=True, opt_carrier_free=True, opt_spacer=True, depth=None)),
    ]:
        ret_steps[label] = {
            'lam036': retention_rates(300.0, lam_bare, **kw)['tau_s'],
            'lam100': retention_rates(300.0, 1.0, **kw)['tau_s'],
            'lam150': retention_rates(300.0, 1.5, **kw)['tau_s'],
        }
    out['retention'] = dict(
        lam_bare_eV=lam_bare,
        tau_300K_bare_s=best_tau(300.0, lam_bare),
        tau_85C_bare_s=best_tau(358.15, lam_bare),
        tau_300K_1p0_s=best_tau(300.0, 1.0),
        tau_300K_1p5_s=best_tau(300.0, 1.5),
        steps_300K=ret_steps
    )

    # Exact random-code erasure check at n-k=56, s=48
    out['erasure_check'] = dict(
        n_minus_k=56, s=48,
        exact_random_code=exact_random_erasure_fail(56, 48),
        approx_2_neg_r_minus_s=2.0**(-(56 - 48))
    )

    # Refresh code sweep across step times AND lambda (NO monotonic bisection bug!)
    # Explicitly test lam = 0.3565 eV (DFT bare dimer)!
    transit_120 = br120['transit_ps'] * 1e-12
    transit_256 = br256['transit_ps'] * 1e-12
    refresh_sweep = {}
    for code, tr in [('BCH(120,64)', transit_120), ('PC4 [4,3]^4', transit_256)]:
        refresh_sweep[code] = {}
        for step_ns in (0.5, 1.0, 2.0, 5.0, 10.0):
            step_s = step_ns * 1e-9
            r_bare = eval_refresh_code(code, lam_bare, 300.0, step_s, raw_bits, tr)
            t_bare = max_chip_T_for_code(code, lam_bare, step_s, raw_bits, tr)
            # Find upper branch minimum lambda >= 0.56 eV that passes at 300 K
            lam_grid = np.linspace(0.56, 2.50, 98)
            lam_upper = None
            for lv in lam_grid:
                if eval_refresh_code(code, float(lv), 300.0, step_s, raw_bits, tr)['passes']:
                    lam_upper = float(lv)
                    break
            t_1p5 = max_chip_T_for_code(code, 1.5, step_s, raw_bits, tr)
            t_2p0 = max_chip_T_for_code(code, 2.0, step_s, raw_bits, tr)
            refresh_sweep[code][f'{step_ns:g}ns'] = dict(
                bare_300K=r_bare, bare_Tmax_C=t_bare,
                lam_upper_min_300K_eV=lam_upper,
                Tmax_lam1p5_C=t_1p5, Tmax_lam2p0_C=t_2p0
            )
    out['refresh_codes'] = refresh_sweep

    # DFT candidate summary table
    out['dft_candidates'] = [
        dict(name='Bare dimer (0/-)', lam_eV=lam_bare, lam_charged=lam_bare_j['lambda_minus'],
             lam_neutral=lam_bare_j['lambda_zero'], U_eV=None, note='M=0.81 uB at neutral geom'),
        dict(name='Bare dimer (0/2-)', lam_eV=qmm_pts['lambda_mean'], lam_charged=qmm_pts['lambda_charged_side'],
             lam_neutral=qmm_pts['lambda_neutral_side'], U_eV=qmm_pts['U_adiabatic_eV'], note='U=+5.99 eV, not negative-U'),
        dict(name='Subsurface B (0/-)', lam_eV=b_qm['lambda_mean'], lam_charged=b_qm['lambda_charged_side'],
             lam_neutral=b_qm['lambda_neutral_side'], U_eV=None, note='Single minimum, no DX rebonding'),
        dict(name='Subsurface B (+/0)', lam_eV=b_qp['lambda_mean'], lam_charged=b_qp['lambda_charged_side'],
             lam_neutral=b_qp['lambda_neutral_side'], U_eV=None, note='Single minimum, no DX rebonding'),
        dict(name='Subsurface P (0/-)', lam_eV=p_qm['lambda_mean'], lam_charged=p_qm['lambda_charged_side'],
             lam_neutral=p_qm['lambda_neutral_side'], U_eV=None, note='No rebonding; neutral SP range 0.41-0.48 eV'),
    ]

    # Wider-gap substrate (Eg, lambda) viability map!
    # Uses conservative_inverted=True (E_cap = 0 for lam < Eg/2) so small-lambda points never
    # receive an unphysical classical Marcus inverted-regime boost!
    substrates = [
        ('Si', 1.12),
        ('3C-SiC', 2.36),
        ('4H-SiC', 3.26),
        ('Diamond', 5.47),
    ]
    wg_summary = {}
    for sname, eg_val in substrates:
        wg_summary[sname] = {}
        for lam_val in (0.05, 0.10, 0.36, 1.00):
            tau300 = best_tau(300.0, lam_val, eg_override=eg_val, conservative_inverted=True)
            sig300_meV = math.sqrt(2.0 * lam_val * kB * 300.0) * 1e3
            r10 = eval_refresh_code('PC4 [4,3]^4', lam_val, 300.0, 10e-9, raw_bits, transit_256,
                                    eg_override=eg_val, conservative_inverted=True)
            tmax10 = max_chip_T_for_code('PC4 [4,3]^4', lam_val, 10e-9, raw_bits, transit_256,
                                         eg_override=eg_val, T_cap=423.15, conservative_inverted=True)
            wg_summary[sname][f'lam{lam_val:.2f}'] = dict(
                Eg_eV=eg_val, lam_eV=lam_val, tau_300K_s=tau300, sigma_300K_meV=sig300_meV,
                passes_300K_10ns=r10['passes'], power_300K_W=r10['power_W'],
                T_cyc_300K_s=r10['T_cyc_s'], Tmax_C_10ns=tmax10
            )
    out['wider_gap'] = wg_summary

    # 2D grid for (Eg, lam) phase diagram figure (conservative_inverted=True)
    eg_grid = np.linspace(1.12, 3.40, 20)
    lam_grid_2d = np.geomspace(0.02, 2.0, 20)
    tmax_grid = np.full((len(eg_grid), len(lam_grid_2d)), np.nan)
    for i, egv in enumerate(eg_grid):
        for j, lv in enumerate(lam_grid_2d):
            tm = max_chip_T_for_code('PC4 [4,3]^4', float(lv), 10e-9, raw_bits, transit_256,
                                     eg_override=float(egv), T_cap=423.15, conservative_inverted=True)
            tmax_grid[i, j] = -1.0 if tm is None else tm
    out['wider_gap_grid'] = dict(eg_eV=eg_grid.tolist(), lam_eV=lam_grid_2d.tolist(),
                                 Tmax_C=tmax_grid.tolist())

    # Coupled electro-thermal whole-chip simulation (PC4 [4,3]^4, 1 ns step)
    chip_sim = dict(workloads=WORKLOADS, machines=MACHINES, daily={}, gaming_limits={})
    # Daily refresh power for phone & desktop at lam=1.5 eV (Si)
    for mname in ('phone', 'desktop'):
        m = MACHINES[mname]
        chip_sim['daily'][mname] = {}
        for mode_name, ad in (('fixed', False), ('adaptive', True)):
            rows = []
            for idx, (wname, hrs, lf, iogb) in enumerate(WORKLOADS):
                io_scale = 0.05 if mname == 'phone' else 0.1
                P_nr = m['P_fixed'] + min(1.5, io_scale * iogb * 8.0 * 5e-3)
                st = solve_chip_state(m['amb_C'][idx], lf, P_nr, m['R_th'], 1.5, 1e-9,
                                      raw_bits, transit_256, adaptive=ad)
                rows.append(dict(workload=wname, hours=hrs, live_frac=lf, amb_C=m['amb_C'][idx], **st))
            chip_sim['daily'][mname][mode_name] = rows

    # Gaming thermal margin across (phone, laptop, desktop) for Si lam=1.5, 2.0 and 3C-SiC lam=0.05
    for case_key, lam_v, eg_v, ci in [
        ('Si_lam1p5', 1.5, None, False),
        ('Si_lam2p0', 2.0, None, False),
        ('SiC3C_lam0p05', 0.05, 2.36, True),
    ]:
        chip_sim['gaming_limits'][case_key] = {}
        for mname in ('phone', 'laptop', 'desktop'):
            chip_sim['gaming_limits'][case_key][mname] = {
                'fixed': max_gaming_ambient(mname, lam_v, 1e-9, raw_bits, transit_256,
                                            adaptive=False, eg_override=eg_v, conservative_inverted=ci),
                'adaptive': max_gaming_ambient(mname, lam_v, 1e-9, raw_bits, transit_256,
                                               adaptive=True, eg_override=eg_v, conservative_inverted=ci),
            }
    out['chip_sim'] = chip_sim

    out_path = os.path.join(HERE, 'fea_v4_results.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=1)

    # Print executive summary
    print("=== FEA V4 INDEPENDENT FIRST-PRINCIPLES SUMMARY ===")
    print(f"Die: 0.5 cm^2, 70% eff -> {raw_bits:.3e} raw bits ({raw_bits/8e9:.2f} GB), "
          f"{raw_bits*10:.3e} sites, {raw_bits*20:.3e} Block DBs")
    print(f"Bare-dimer stability (g=2): Ef={Ef:.3f}, dE={dE_hop:.3f}, Eb={Eb:.3f} eV | "
          f"f_85C={out['bare_stability']['f_eq_85C']:.2e}, T_lim(10yr,1e-4)={out['bare_stability']['chip_T_lim_10yr_1e4_C']:.1f} C")
    print(f"Broadening (t=188 meV, 120b): sigma_300K={br120['spreads']['T300']['sigma_meV']:.1f} meV, "
          f"R_coh={br120['R_coherent_logic_300K']:.4f}, A_inc={br120['A_incoherent_bare']:.4f}")
    print(f"Two-state lam_c_max (0.4 eV sep): strict={br120['two_state_windows']['strict']['lam_c_max_for_0p4eV_meV']:.1f} meV, "
          f"verified={br120['two_state_windows']['verified']['lam_c_max_for_0p4eV_meV']:.1f} meV")
    print(f"Retention (300.0 K, with hole capture): bare={out['retention']['tau_300K_bare_s']*1e3:.2f} ms "
          f"(cons={best_tau(300.0, lam_bare, conservative_inverted=True)*1e3:.2f} ms), "
          f"85C={out['retention']['tau_85C_bare_s']*1e6:.1f} us")
    print("\n--- Wider-Gap Substrates (PC4 [4,3]^4, 10 ns step, lam=0.05 eV, CONSERVATIVE Ecap=0!) ---")
    for sname, _ in substrates:
        w = wg_summary[sname]['lam0.05']
        print(f"  {sname:8s} (Eg={w['Eg_eV']:.2f} eV): tau_300K={w['tau_300K_s']:.2e}s, "
              f"sigma={w['sigma_300K_meV']:.1f}meV, pass={w['passes_300K_10ns']}, "
              f"P={w['power_300K_W']:.2e}W, Tmax={w['Tmax_C_10ns']}")
    print("\n--- Coupled Whole-Chip Gaming Ambient Limits (PC4 [4,3]^4, 1 ns step) ---")
    for ck, md in chip_sim['gaming_limits'].items():
        print(f"  {ck}:", {m: (round(v['fixed']['max_amb_C'], 1) if v['fixed']['max_amb_C'] else None,
                              round(v['adaptive']['max_amb_C'], 1) if v['adaptive']['max_amb_C'] else None)
                            for m, v in md.items()})

if __name__ == '__main__':
    main()
