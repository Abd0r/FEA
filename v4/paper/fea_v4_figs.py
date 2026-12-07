#!/usr/bin/env python3
"""Publication-grade figures for FEA-V4 (Main Figs. 1-5 and SI Figs. S1-S2).
Uses a cohesive, colorblind-safe Okabe-Ito / Nature Portfolio palette with
perceptually uniform colormaps, paired light/dark hue tints, subtle grids,
white-edged markers, and generous typography spacing.
"""
import json, math, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyBboxPatch

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = os.path.join(HERE, '..', 'opt')
DFT = os.path.join(HERE, '..', 'dft', 'runs')
OUT = os.path.join(HERE, 'figures')
os.makedirs(OUT, exist_ok=True)

sys.path.insert(0, OPT)
import fea_v4_model as M

V4 = json.load(open(os.path.join(OPT, 'fea_v4_results.json')))
UPG = json.load(open(os.path.join(OPT, 'fea_v4_upgrades.json')))
R7 = json.load(open(os.path.join(HERE, 'numbers_r7.json')))

# Cohesive Okabe-Ito / Nature Portfolio colorblind-safe palette
NAVY      = '#005A8D'   # Primary cobalt/navy
NAVY_LT   = '#A6CEE3'   # Light tint of navy
VERMILION = '#D55E00'   # High-contrast warm vermilion
VERM_LT   = '#FDBE85'   # Light tint of vermilion
TEAL      = '#009E73'   # Emerald teal (viable / pass)
TEAL_LT   = '#A1D99B'   # Light tint of teal
PLUM      = '#6A3D9A'   # Royal plum (wire / 3C-SiC)
PLUM_LT   = '#CAB2D6'   # Light tint of plum
AMBER     = '#E69F00'   # Warm amber (DB+ / accent)
SLATE     = '#4A5568'   # Neutral dark slate
SLATE_LT  = '#E2E8F0'   # Soft neutral fill
INK       = '#1A202C'   # Crisp dark ink for text/axes

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['DejaVu Sans', 'Helvetica', 'Arial'],
    'font.size': 8.5,
    'axes.titlesize': 9.4,
    'axes.titleweight': 'bold',
    'axes.labelsize': 8.6,
    'axes.edgecolor': '#2D3748',
    'axes.linewidth': 0.85,
    'xtick.color': INK,
    'ytick.color': INK,
    'text.color': INK,
    'legend.fontsize': 7.4,
    'figure.dpi': 200,
    'savefig.bbox': 'tight',
    'savefig.pad_inches': 0.06,
    'axes.spines.top': False,
    'axes.spines.right': False,
})

def panel_tag(ax, label):
    ax.text(-0.14, 1.06, label, transform=ax.transAxes,
            fontweight='bold', fontsize=11.5, color=INK)

def subtle_grid(ax, axis='y'):
    ax.grid(True, axis=axis, color='#CBD5E0', linestyle='--', linewidth=0.5, alpha=0.55, zorder=0)
    ax.set_axisbelow(True)

# ---------------------------------------------------------------------------
# Fig 1: FEA V4 Architecture & Area Budget
# ---------------------------------------------------------------------------
def fig1():
    fig, ax = plt.subplots(1, 3, figsize=(11.4, 3.6), gridspec_kw=dict(width_ratios=[0.98, 1.38, 1.08]))
    a = ax[0]; d = 1.536; ar, br = 0.384, 0.768
    for y in np.arange(-2.3, 2.31, br):
        a.plot([-2.1, 2.1], [y, y], color='#EDF2F7', lw=6.5, solid_capstyle='round', zorder=0)
    # Bare-dimer wire in plum
    a.plot([-2.1, 2.1], [0, 0], color=PLUM_LT, lw=4.0, zorder=1)
    for xw in np.arange(-1.92, 1.93, ar):
        for dy in (-0.068, 0.068):
            a.add_patch(Circle((xw, dy), 0.056, fc=PLUM, ec='white', lw=0.4, zorder=2))
    a.text(-2.05, 0.25, 'wire (bare-dimer row)', color=PLUM, fontsize=7.2, fontweight='bold')
    for s, filled in ((+1, True), (-1, False)):
        pts = [(0, s*d), (-ar, s*d), (ar, s*d), (0, s*(d + br)), (ar, s*(d + br))]
        for (x, y) in pts:
            for dy in (-0.075, 0.075):
                a.add_patch(Circle((x, y + dy), 0.073,
                                   fc=VERMILION if filled else 'white',
                                   ec=VERMILION, lw=1.05, zorder=3))
        a.text(0.68, s*d - 0.11, (r'$s$ (rail $+$)' if s > 0 else r'$\bar{s}$ (rail $-$)'),
               fontsize=8.2, fontweight='bold' if filled else 'normal', color=INK)
    a.annotate('', xy=(-1.12, d), xytext=(-1.12, 0),
               arrowprops=dict(arrowstyle='<->', color=SLATE, lw=0.95))
    a.text(-2.08, d/2 - 0.06, '1.54 nm', fontsize=7.5, color=SLATE, fontweight='bold')
    a.add_patch(Circle((-1.95, -2.60), 0.075, fc=VERMILION, ec=VERMILION))
    a.text(-1.76, -2.67, 'occupied site', fontsize=7.0)
    a.add_patch(Circle((0.05, -2.60), 0.075, fc='white', ec=VERMILION, lw=1.05))
    a.text(0.24, -2.67, 'empty site', fontsize=7.0)
    a.text(-2.05, 2.66, 'site = bare dimer (two DBs)', fontsize=7.0, color=SLATE)
    a.set_xlim(-2.18, 2.28); a.set_ylim(-2.90, 2.95); a.set_aspect('equal'); a.axis('off')
    a.set_title('One dual-rail bit'); panel_tag(a, 'a')

    b = ax[1]
    b.add_patch(FancyBboxPatch((0, 0), 10.2, 6.0, boxstyle='round,pad=0.05,rounding_size=0.18',
                               fc='#FAFAFC', ec=SLATE, lw=1.0))
    for i in range(6):
        y = 0.62 + i * 0.85
        b.plot([1.65, 9.65], [y, y], color=PLUM, lw=1.7, alpha=0.85)
        for x in np.arange(2.22, 9.6, 0.78):
            b.add_patch(Circle((x, y + 0.21), 0.115, fc=VERMILION, ec='white', lw=0.4))
            b.add_patch(Circle((x, y - 0.21), 0.115, fc='white', ec=VERMILION, lw=0.95))
        b.add_patch(Circle((1.35, y), 0.175, fc=TEAL, ec='white', lw=0.5))
        b.add_patch(Circle((9.85, y), 0.175, fc=NAVY, ec='white', lw=0.5))
    b.add_patch(FancyBboxPatch((0.22, 0.24), 0.78, 5.48, boxstyle='round,pad=0.02,rounding_size=0.12',
                               fc=NAVY_LT, ec=NAVY, lw=0.8, alpha=0.65))
    b.text(0.45, 2.30, 'FZC', rotation=90, fontsize=8.2, color=NAVY, fontweight='bold')
    b.text(0.95, 5.76, 'source', color=TEAL, fontsize=7.4, fontweight='bold')
    b.text(9.35, 5.76, 'sink', color=NAVY, fontsize=7.4, fontweight='bold')
    b.text(1.4, -0.68, r'SECDED (72b) / PC4 $[5,4]^4$ / BCH Words, bit-serial', fontsize=7.2, color=SLATE)
    b.text(4.5, 6.22, 'filled = occupied rail; open = empty rail', fontsize=6.8, color=VERMILION)
    b.set_xlim(-0.2, 10.6); b.set_ylim(-0.90, 6.55); b.set_aspect('equal'); b.axis('off')
    b.set_title('Zone: Word wires and FZC'); panel_tag(b, 'b')

    c = ax[2]
    c.add_patch(FancyBboxPatch((0, 0), 10, 10, boxstyle='round,pad=0.05,rounding_size=0.25',
                               fc='#EDF2F7', ec=SLATE, lw=1.2))
    c.add_patch(Rectangle((0.75, 0.75), 8.5, 8.5, fc='white', ec=SLATE, lw=0.75, ls='--'))
    kinds = [('memory + logic (70%)', VERMILION), ('in-memory AI', PLUM), ('probabilistic (outlook)', TEAL)]
    rng = np.random.default_rng(7)
    for i in range(6):
        for j in range(6):
            k = 0 if (i + j) % 3 else (1 if i < 3 else 2)
            if k == 2 and rng.random() < 0.5:
                k = 0
            c.add_patch(FancyBboxPatch((1.05 + i*1.33, 1.05 + j*1.33), 1.10, 1.10,
                                       boxstyle='round,pad=0.02,rounding_size=0.12',
                                       fc=kinds[k][1], ec='white', lw=0.5, alpha=0.80))
    for k, (lab, col) in enumerate(kinds):
        c.add_patch(FancyBboxPatch((10.55, 7.6 - k*1.85), 0.68, 0.68,
                                   boxstyle='round,pad=0.02,rounding_size=0.1',
                                   fc=col, ec='white', lw=0.5, alpha=0.85))
        c.text(11.45, 7.78 - k*1.85, lab, fontsize=7.3)
    c.text(10.55, 1.05, 'edge ring (17%):\ndrivers, tank caps,\npower & I/O\nFZC 10%, spares 3%',
           fontsize=7.0, color=SLATE)
    c.set_xlim(-0.2, 18.6); c.set_ylim(-0.3, 10.3); c.set_aspect('equal'); c.axis('off')
    c.set_title(r'0.5 cm$^2$ die: area budget'); panel_tag(c, 'c')
    fig.tight_layout(w_pad=0.6)
    fig.savefig(f'{OUT}/v4_fig1_architecture.pdf')
    plt.close(fig)

# ---------------------------------------------------------------------------
# Fig 2: Atomic-pattern stability (DFT + HTST, g=2 multiplicity)
# ---------------------------------------------------------------------------
def fig2():
    fig, ax = plt.subplots(1, 3, figsize=(11.4, 3.3))
    a = ax[0]; subtle_grid(a)
    for lab, col, mk, name in [
        ('DB0', NAVY,      'o', r'DB$^0$ ($E_a=1.40$ eV)'),
        ('DB+', AMBER,     's', r'DB$^+$ ($E_a=1.11$ eV)'),
        ('DB-', VERMILION, '^', r'DB$^-$ ($E_a=1.38$ eV)'),
    ]:
        es = [p['dE'] for p in R7['dft'][lab]['profile']]
        xs = np.linspace(0, 1, len(es))
        a.plot(xs, es, f'{mk}-', color=col, ms=5.0, mec='white', mew=0.6, lw=1.9, label=name)
    a.set_xlabel('reaction coordinate (H across dimer)')
    a.set_ylabel('energy (eV)')
    a.set_title('Intra-dimer H hop (single DB)')
    a.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='lower center', fontsize=7.0)
    a.set_ylim(-0.28, 1.62)
    panel_tag(a, 'a')

    b = ax[1]; subtle_grid(b)
    hu = json.load(open(os.path.join(DFT, 'hop_q0_up.json')))
    hd = json.load(open(os.path.join(DFT, 'hop_q0_down.json')))
    for d, col, ls, mk, lab in [(hu, NAVY, '-', 'o', 'onto up atom'), (hd, TEAL, '--', 's', 'onto down atom')]:
        es = d['energies']; xs = np.linspace(0, 1, len(es))
        b.plot(xs, [e - es[0] for e in es], mk, ls=ls, color=col, ms=4.8, mec='white', mew=0.6, lw=1.9, label=lab)
    b.annotate('in\n1.683 eV', xy=(0.5, 1.683), xytext=(0.58, 1.46), fontsize=7.6, fontweight='bold', color=NAVY)
    b.annotate('back\n1.357 eV', xy=(0.75, 0.85), xytext=(0.71, 1.08), fontsize=7.6, fontweight='bold', color=TEAL)
    b.set_xlabel(r'reaction coordinate (neighbour $\to$ bare dimer)')
    b.set_ylabel('energy (eV)')
    b.set_title('H hop into bare dimer (neutral)')
    b.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='lower right', fontsize=7.2)
    b.set_ylim(-0.08, 1.90)
    panel_tag(b, 'b')

    c = ax[2]; subtle_grid(c)
    Ts_C = np.linspace(-20, 160, 181)
    bs = V4['bare_stability']
    Ef, Eb, nf, nb, g = bs['Ea_fwd'], bs['Ea_bwd'], bs['nu_fwd'], bs['nu_bwd'], bs['g_in']
    f_eq, f_10, f_sdb = [], [], []
    Ea0 = R7['dft']['DB0']['Ea']; nu0 = R7['htst']['DB0']
    for tc in Ts_C:
        T = tc + 273.15
        kf = g * nf * math.exp(-Ef / (M.kB * T))
        kb = nb * math.exp(-Eb / (M.kB * T))
        f_eq.append(kf / (kf + kb))
        f_10.append(kf / (kf + kb) * (1.0 - math.exp(-(kf + kb) * 10.0 * M.YEAR)))
        k0 = nu0 * math.exp(-Ea0 / (M.kB * T))
        f_sdb.append(1.0 - math.exp(-k0 * 10.0 * M.YEAR))
    c.semilogy(Ts_C, f_eq, color=NAVY, lw=2.0, label='bare dimer, eq. ($g=2$)')
    c.semilogy(Ts_C, f_10, '--', color=TEAL, lw=1.7, label='bare dimer, 10 yr')
    c.semilogy(Ts_C, f_sdb, color=VERMILION, lw=1.9, label='single DB: flipped in 10 yr')
    c.axhline(1e-4, color=SLATE, ls=':', lw=0.9)
    c.axvline(bs['chip_T_lim_10yr_1e4_C'], color=SLATE, ls=':', lw=0.9)
    c.text(bs['chip_T_lim_10yr_1e4_C'] + 3, 2e-2, f"{bs['chip_T_lim_10yr_1e4_C']:.0f} °C",
           fontsize=7.6, fontweight='bold', color=SLATE)
    c.set_ylim(1e-9, 2.5)
    c.set_xlabel('chip temperature (°C)')
    c.set_ylabel('fraction of sites')
    c.set_title('Pattern stability ($g=2$)')
    c.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='lower right', fontsize=6.8)
    panel_tag(c, 'c')

    fig.tight_layout(w_pad=1.2)
    fig.savefig(f'{OUT}/v4_fig2_stability.pdf')
    plt.close(fig)

# ---------------------------------------------------------------------------
# Fig 3: Retention & Crosstalk
# ---------------------------------------------------------------------------
def fig3():
    fig, ax = plt.subplots(1, 3, figsize=(11.4, 3.4))
    a = ax[0]; subtle_grid(a)
    labels = ['none', '1', '2', '3', '2+3', '1+2+3', '1+2+3+4']
    x = np.arange(len(labels)); w = 0.37
    y10 = [V4['retention']['steps_300K'][k]['lam100'] for k in labels]
    y15 = [V4['retention']['steps_300K'][k]['lam150'] for k in labels]
    b1 = a.bar(x - w/2, y10, w, color=NAVY, ec='white', lw=0.4, label=r'$\lambda = 1.0$ eV')
    b2 = a.bar(x + w/2, y15, w, color=TEAL, ec='white', lw=0.4, label=r'$\lambda = 1.5$ eV')
    a.set_yscale('log')
    a.set_ylim(1e-13, 12.0)
    for bar in list(b1) + list(b2):
        h = bar.get_height()
        if h > 1e-12:
            exp = int(math.floor(math.log10(h)))
            a.text(bar.get_x() + bar.get_width()/2, h * 1.45, f'$10^{{{exp}}}$',
                   ha='center', va='bottom', fontsize=5.8, rotation=90, color=INK)
    a.set_xticks(x); a.set_xticklabels(labels, rotation=28, ha='right', fontsize=7.5)
    a.set_ylabel('bit lifetime at 300 K (s)')
    a.set_title('Measures 1–4 at 300 K')
    a.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='upper left')
    panel_tag(a, 'a')

    b = ax[1]; subtle_grid(b)
    lams = np.linspace(0.20, 2.20, 120)
    for T, col, lab in [(300.0, NAVY, '27 °C'), (323.15, AMBER, '50 °C'), (358.15, VERMILION, '85 °C')]:
        taus = [M.best_tau(T, lv, conservative_inverted=False) for lv in lams]
        b.semilogy(lams, taus, color=col, lw=1.9, label=lab)
    taus_c = [M.best_tau(300.0, lv, conservative_inverted=True) for lv in lams]
    b.semilogy(lams, taus_c, ':', color=NAVY, lw=1.4, label=r'27 °C ($E_{\mathrm{cap}}=0$ if $\lambda<\Delta$)')
    b.axvline(V4['retention']['lam_bare_eV'], color=VERMILION, ls='--', lw=1.0, alpha=0.8)
    b.text(V4['retention']['lam_bare_eV'] + 0.04, 18, f"DFT: {V4['retention']['lam_bare_eV']:.2f} eV",
           fontsize=7.2, fontweight='bold', color=VERMILION)
    b.axvspan(1.12, 1.58, color=TEAL_LT, alpha=0.30)
    b.text(1.35, 32, 'low-refresh\nregime', ha='center', fontsize=7.0, color=TEAL, fontweight='bold')
    b.set_ylim(3e-5, 2.5e2)
    b.set_xlabel(r'relaxation energy $\lambda$ (eV)')
    b.set_ylabel('bit lifetime (s)')
    b.set_title(r'Lifetime vs $\lambda$ (with hole capture)')
    b.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='lower right', fontsize=6.7)
    panel_tag(b, 'b')

    c = ax[2]; subtle_grid(c)
    eps_arr = np.linspace(4.0, 12.0, 81)
    tilt = R7['tilt']
    rn, rf = tilt['r_near_nm'], tilt['r_far_nm']
    mod = [(M.v_screened(rn, ep, 5.0) - M.v_screened(rf, ep, 5.0)) * 1e3 for ep in eps_arr]
    c.plot(eps_arr, mod, color=NAVY, lw=2.0, label='screened point charges')
    c.axhline(tilt['dE_DFT_charge_part']*1e3, color=VERMILION, lw=1.8, label='DFT charge-dependent (113 meV)')
    c.axhline(tilt['dE_DFT']*1e3, color=VERMILION, ls='--', lw=1.2, alpha=0.8, label='DFT two DB$^-$ total (81 meV)')
    c.axhline(tilt['dE_DFT_neutral']*1e3, color=SLATE, ls=':', lw=1.2, label='DFT two DB$^0$ spin ($-32$ meV)')
    c.axvline(5.6, color=SLATE, ls=':', lw=0.9)
    c.text(5.78, 162, r'$\varepsilon_r=5.6$', fontsize=7.3, fontweight='bold', color=SLATE)
    c.set_xlabel(r'$\varepsilon_r$ of point-charge model')
    c.set_ylabel('bit-state tilt (meV)')
    c.set_title('Neighbour charge: DFT vs model')
    c.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='upper right', fontsize=6.5)
    panel_tag(c, 'c')

    fig.tight_layout(w_pad=1.2)
    fig.savefig(f'{OUT}/v4_fig3_retention_crosstalk.pdf')
    plt.close(fig)

# ---------------------------------------------------------------------------
# Fig 4: Room-Temperature Viability Boundaries (with contour lines!)
# ---------------------------------------------------------------------------
def fig4():
    fig, ax = plt.subplots(1, 3, figsize=(11.6, 3.45))

    a = ax[0]; subtle_grid(a)
    lams_meV = np.linspace(10, 360, 80)
    sig_meV = np.sqrt(2.0 * (lams_meV * 1e-3) * M.kB * 300.0) * 1e3
    dE_strict = sig_meV * math.sqrt(2.0 * math.log(300.0 / 1e-9)) * 1e-3
    dE_verif = sig_meV * math.sqrt(2.0 * math.log(120.0 / 1e-6)) * 1e-3
    a.axvspan(10, 95, color=TEAL_LT, alpha=0.35, zorder=0)
    a.plot(lams_meV, dE_strict, color=VERMILION, lw=1.9, label=r'strict ($\varepsilon=10^{-9}$)')
    a.plot(lams_meV, dE_verif, color=NAVY, lw=1.9, label=r'verified ($\varepsilon=10^{-6}$)')
    a.axhline(0.40, color=TEAL, ls='--', lw=1.3, label='0.4 eV Coulomb separation')
    a.axvline(356.5, color=SLATE, ls=':', lw=1.0)
    a.text(275, 0.14, 'bare dimer\n356 meV', fontsize=6.9, color=SLATE, fontweight='bold')
    a.set_xlabel(r'capture relaxation energy $\lambda_c$ (meV)')
    a.set_ylabel(r'required separation $\Delta E$ (eV)')
    a.set_title('Thermal broadening at 300 K')
    a.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='upper left', fontsize=6.9)
    a.set_ylim(0, 1.18)
    panel_tag(a, 'a')

    b = ax[1]; subtle_grid(b)
    steps = [0.5, 1.0, 2.0, 5.0, 10.0]
    bch_l = [V4['refresh_codes']['BCH(120,64)'][f'{s:g}ns']['lam_upper_min_300K_eV'] for s in steps]
    pc4_l = [V4['refresh_codes']['PC4 [4,3]^4'][f'{s:g}ns']['lam_upper_min_300K_eV'] for s in steps]
    b.plot(steps, bch_l, 's-', color=VERMILION, lw=1.9, ms=5.2, mec='white', mew=0.6, label='BCH(120,64) elim. (127k ops)')
    b.plot(steps, pc4_l, 'o-', color=NAVY, lw=1.9, ms=5.2, mec='white', mew=0.6, label=r'PC4 $[4,3]^4$ peel (23k ops)')
    b.axhline(0.356, color=TEAL, ls='--', lw=1.2, label='DFT bare dimer (0.36 eV)')
    b.plot([0.5, 1.0], [0.356, 0.356], '*', color=TEAL, ms=10.5, mec=INK, mew=0.45, zorder=5,
           label='bare dimer passes (PC4)')
    b.set_xscale('log')
    b.set_xticks(steps); b.set_xticklabels([f'{s:g}' for s in steps])
    b.set_xlabel('control-line step time (ns)')
    b.set_ylabel(r'minimum upper-branch $\lambda_s$ (eV)')
    b.set_title('In-fabric refresh code threshold')
    b.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='upper left', fontsize=6.3)
    b.set_ylim(0.18, 2.05)
    panel_tag(b, 'b')

    c = ax[2]
    g = V4['wider_gap_grid']
    EG = np.array(g['eg_eV'])
    LM = np.array(g['lam_eV'])
    TM = np.array(g['Tmax_C'])
    TM_plot = np.where(TM < 0, np.nan, TM)
    c.set_facecolor('#F1F5F9')
    im = c.pcolormesh(LM, EG, TM_plot, shading='auto', cmap='cividis', vmin=27, vmax=150)
    # Add subtle crisp white contour lines at 50 C and 110 C
    LM2, EG2 = np.meshgrid(LM, EG)
    cs = c.contour(LM2, EG2, np.where(TM < 0, 0, TM), levels=[50, 110], colors='white', linewidths=0.9, linestyles='--')
    c.clabel(cs, fmt='%d°C', fontsize=6.8, inline=True)
    c.set_xscale('log')
    c.plot(0.356, 1.12, 'o', color=VERMILION, ms=6.8, mec='white', mew=0.9, label='Si bare dimer (PBE)')
    c.plot(0.05, 2.36, '^', color=AMBER, ms=7.8, mec=INK, mew=0.7, label='3C-SiC (single-state)')
    c.plot(0.05, 3.26, 'D', color=TEAL, ms=6.8, mec='white', mew=0.9, label='4H-SiC (single-state)')
    cbar = fig.colorbar(im, ax=c, pad=0.025)
    cbar.set_label(r'max chip $T$ (°C)', fontsize=7.6)
    c.set_xlabel(r'relaxation energy $\lambda$ (eV)')
    c.set_ylabel(r'substrate band gap $E_g$ (eV)')
    c.set_title(r'Viability map ($E_{\mathrm{cap}}=0$ if $\lambda<\Delta$)')
    c.legend(frameon=True, loc='upper right', fontsize=6.4, facecolor='white', framealpha=0.93, edgecolor='#CBD5E0')
    panel_tag(c, 'c')

    fig.tight_layout(w_pad=1.0)
    fig.savefig(f'{OUT}/v4_fig4_broadening_viability.pdf')
    plt.close(fig)

# ---------------------------------------------------------------------------
# Fig 5: Whole-chip electro-thermal simulation & image-charge capacity
# ---------------------------------------------------------------------------
def fig5():
    fig, ax = plt.subplots(1, 3, figsize=(11.6, 3.55))

    a = ax[0]; subtle_grid(a)
    w_names = [r['workload'] for r in V4['chip_sim']['daily']['phone']['adaptive']]
    x = np.arange(len(w_names)); w = 0.20
    p_ph_fix = [r['P_ref_W']*1e3 for r in V4['chip_sim']['daily']['phone']['fixed']]
    p_ph_ad  = [r['P_ref_W']*1e3 for r in V4['chip_sim']['daily']['phone']['adaptive']]
    p_dk_fix = [r['P_ref_W']*1e3 for r in V4['chip_sim']['daily']['desktop']['fixed']]
    p_dk_ad  = [r['P_ref_W']*1e3 for r in V4['chip_sim']['daily']['desktop']['adaptive']]
    a.bar(x - 1.5*w, p_ph_fix, w, color=VERM_LT, ec=VERMILION, lw=0.65, label='phone fixed')
    a.bar(x - 0.5*w, p_ph_ad,  w, color=VERMILION, ec='white', lw=0.35, label='phone adaptive')
    a.bar(x + 0.5*w, p_dk_fix, w, color=NAVY_LT, ec=NAVY, lw=0.65, label='desktop fixed')
    a.bar(x + 1.5*w, p_dk_ad,  w, color=NAVY, ec='white', lw=0.35, label='desktop adaptive')
    a.set_xticks(x); a.set_xticklabels(w_names, rotation=28, ha='right', fontsize=7.3)
    a.set_ylabel('refresh power (mW)')
    a.set_title(r'Daily refresh ($\lambda=1.5$ eV, PC4)')
    a.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='upper left', fontsize=6.9)
    panel_tag(a, 'a')

    b = ax[1]; subtle_grid(b)
    machines = ['phone', 'laptop', 'desktop']
    xm = np.arange(len(machines)); wb = 0.13
    gl = V4['chip_sim']['gaming_limits']
    cases = [
        ('Si_lam1p5',     NAVY_LT, NAVY, r'Si $\lambda=1.5$'),
        ('Si_lam2p0',     TEAL_LT, TEAL, r'Si $\lambda=2.0$'),
        ('SiC3C_lam0p05', PLUM_LT, PLUM, r'3C-SiC $\lambda=0.05$'),
    ]
    for ci, (ck, clight, cdark, lab) in enumerate(cases):
        vf = [gl[ck][m]['fixed']['max_amb_C'] or 0 for m in machines]
        va = [gl[ck][m]['adaptive']['max_amb_C'] or 0 for m in machines]
        off = (ci - 1) * 2.1 * wb
        b.bar(xm + off - wb/2, vf, wb, color=clight, ec=cdark, lw=0.65, label=f'{lab} (fixed)')
        b.bar(xm + off + wb/2, va, wb, color=cdark, ec='white', lw=0.35, label=f'{lab} (adapt.)')
    b.axhline(110.2, color=VERMILION, ls='--', lw=1.25, label='110 °C pattern limit')
    b.axhline(25.0, color=SLATE, ls=':', lw=0.85)
    b.text(2.38, 27, '25 °C', fontsize=6.9, color=SLATE, fontweight='bold')
    b.set_xticks(xm); b.set_xticklabels(machines)
    b.set_ylabel('max gaming ambient (°C)')
    b.set_ylim(0, 166)
    b.set_title('Thermal margin (PC4, 1 ns)')
    b.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='upper left', ncol=2, fontsize=6.1)
    panel_tag(b, 'b')

    c = ax[2]; subtle_grid(c)
    layers = np.array([1, 2, 4, 8, 16])
    sic50 = UPG['upgrade2']['3C-SiC(001):H']['d10_b50']['secded_GB']
    sic25 = UPG['upgrade2']['3C-SiC(001):H']['d10_b25']['secded_GB']
    si_pc54 = UPG['upgrade3']['PC4 [5,4]^4']['1ns']['usable_GB']
    si_pc43 = V4['refresh_codes']['PC4 [4,3]^4']['1ns']['bare_300K']['usable_GB']
    c.loglog(layers, layers * sic50, 'o-', color=PLUM, lw=2.0, ms=5.0, mec='white', mew=0.6,
             label='3C-SiC SECDED (50 meV, 1.44 TB)')
    c.loglog(layers, layers * sic25, 's-', color=NAVY, lw=1.8, ms=4.8, mec='white', mew=0.6,
             label='3C-SiC SECDED (25 meV, 0.89 TB)')
    c.loglog(layers, layers * si_pc54, '^-', color=VERMILION, lw=1.8, ms=5.0, mec='white', mew=0.6,
             label=r'Si PC4 $[5,4]^4$ (25 meV, 0.35 TB)')
    c.loglog(layers, layers * si_pc43, 'd--', color=SLATE, lw=1.4, ms=4.2, mec='white', mew=0.5,
             label=r'Si PC4 $[4,3]^4$ (2.8 meV, 0.18 TB)')
    c.set_xticks(layers); c.set_xticklabels([f'$2^{{{i}}}$' for i in range(5)])
    c.set_xlabel(r'stacked FEA layers (0.5 cm$^2$ die)')
    c.set_ylabel('usable memory (GB, 70% area)')
    c.set_title('Capacity: image-charge pitch')
    c.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='upper left', fontsize=6.4)
    panel_tag(c, 'c')

    fig.tight_layout(w_pad=1.0)
    fig.savefig(f'{OUT}/v4_fig5_chip.pdf')
    plt.close(fig)

# ---------------------------------------------------------------------------
# SI Fig S1 & S2 (matching Okabe-Ito palette)
# ---------------------------------------------------------------------------
def fig_si1():
    fig, ax = plt.subplots(1, 2, figsize=(9.4, 3.4))
    t_wire = 0.188
    G_max = V4['broadening_120']['Gamma_max_meV'] * 1e-3
    tw = math.sqrt(G_max * t_wire)
    gam_w = M.HBAR_EVS / (2.0 * 0.1e-12)

    a = ax[0]; subtle_grid(a)
    E0 = np.linspace(-0.4, 0.4, 801)
    _, _, A = M.side_coupled_scat(E0, gam_w, tw, t_wire)
    a.plot(E0*1e3, A, color=NAVY, lw=1.8, label='static capture $A(E_0)$')
    for lam_c, col, lab in [(0.055, TEAL, r'thermal avg ($\lambda_c=55$ meV)'),
                            (0.356, VERMILION, r'thermal avg ($\lambda=356$ meV)')]:
        sig = math.sqrt(2.0 * lam_c * M.kB * 300.0)
        d = np.linspace(-6*sig, 6*sig, 1001)
        p = np.exp(-0.5*(d/sig)**2); p /= np.trapezoid(p, d)
        A_avg = [float(np.trapezoid(M.side_coupled_scat(e0 + d, gam_w, tw, t_wire)[2]*p, d)) for e0 in E0[::8]]
        a.plot(E0[::8]*1e3, A_avg, color=col, lw=1.9, label=lab)
    a.set_xlabel('mean detuning $E_0 - E$ (meV)')
    a.set_ylabel('per-pass capture probability')
    a.set_title(r'Capture on bare-dimer wire ($t=188$ meV)')
    a.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', fontsize=7.2)
    panel_tag(a, 'a')

    b = ax[1]; subtle_grid(b)
    det_eV = np.linspace(0.05, 1.2, 120)
    for lam_c, col, lab in [(0.055, TEAL, r'$\lambda_c=55$ meV'),
                            (0.095, NAVY, r'$\lambda_c=95$ meV'),
                            (0.356, VERMILION, r'$\lambda=356$ meV (bare dimer)')]:
        sig = math.sqrt(2.0 * lam_c * M.kB * 300.0)
        leak = 0.05 * np.exp(-0.5 * (det_eV / sig)**2)
        b.semilogy(det_eV, np.maximum(leak, 1e-18), color=col, lw=1.9, label=lab)
    b.axhline(1e-9, color=SLATE, ls=':', lw=0.9)
    b.axvline(0.4, color=SLATE, ls='--', lw=0.9)
    b.text(0.43, 3e-7, '0.4 eV sep.', fontsize=7.3, fontweight='bold', color=SLATE)
    b.set_ylim(1e-17, 1e-1)
    b.set_xlabel(r'energy separation $\Delta E$ (eV)')
    b.set_ylabel('wrong-capture probability / pass')
    b.set_title('Gaussian tail discrimination at 300 K')
    b.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='lower left', fontsize=7.2)
    panel_tag(b, 'b')

    fig.tight_layout(w_pad=1.2)
    fig.savefig(f'{OUT}/v4_figS1_incoherent_capture.pdf')
    plt.close(fig)

def fig_si2():
    fig, ax = plt.subplots(1, 2, figsize=(9.4, 3.4))
    a = ax[0]; subtle_grid(a)
    ps = np.geomspace(1e-4, 0.15, 120)
    pbch = [M.bch_word_fail(p, 120, 16) for p in ps]
    ppc4 = [M.pc4_word_fail(p) for p in ps]
    a.loglog(ps, pbch, color=VERMILION, lw=1.9, label=r'BCH(120,64) bounded $s\leq 16$')
    a.loglog(ps, ppc4, color=NAVY, lw=1.9, label=r'PC4 $[4,3]^4$ 1-sweep peel ($d=16$)')
    a.axhline(1e-20, color=SLATE, ls=':', lw=0.9)
    a.set_ylim(1e-26, 1.0)
    a.set_xlabel(r'bit erasure probability per refresh cycle $p_{\mathrm{bit}}$')
    a.set_ylabel(r'word failure probability $P_{\mathrm{word}}$')
    a.set_title('Word failure vs erasure rate')
    a.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='lower right', fontsize=7.2)
    panel_tag(a, 'a')

    b = ax[1]; subtle_grid(b)
    ss = np.arange(40, 57)
    exact = [M.exact_random_erasure_fail(56, int(s)) for s in ss]
    approx = [2.0**(-(56 - int(s))) for s in ss]
    b.semilogy(ss, exact, 'o-', color=NAVY, ms=4.5, mec='white', mew=0.5, lw=1.8, label=r'exact $1-\prod(1-2^{i-r})$')
    b.semilogy(ss, approx, '--', color=AMBER, lw=1.7, label=r'$2^{-(n-k-s)}$')
    b.plot(48, 5.7e-3, '*', color=VERMILION, ms=10, mec=INK, mew=0.45, label=r'BCH MC at $s=48$ ($1.5\sigma$)')
    b.set_xlabel(r'erasure count $s$ ($n-k=56$)')
    b.set_ylabel('rank-deficiency probability')
    b.set_title('Random-code erasure bound check')
    b.legend(frameon=True, facecolor='white', framealpha=0.92, edgecolor='none', loc='upper left', fontsize=7.2)
    panel_tag(b, 'b')

    fig.tight_layout(w_pad=1.2)
    fig.savefig(f'{OUT}/v4_figS2_codes.pdf')
    plt.close(fig)

if __name__ == '__main__':
    fig1(); fig2(); fig3(); fig4(); fig5(); fig_si1(); fig_si2()
    print('Generated all 7 color-theory-upgraded V4 figures in', OUT)
