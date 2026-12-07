# FEA V4 — First-Principles Simulation & Device-Contract Suite

This directory contains the reproducible Python simulation scripts, JSON outputs, GPAW DFT 3C-SiC bare-dimer setup/structure, and figure/macro generation scripts for **FEA V4** (building on the Si(100):H GPAW DFT calculations in `../r7/dft/`).

## Contents

- `opt/fea_v4_model.py` → `opt/fea_v4_results.json`
  Unified first-principles model: bare-dimer wire dispersion ($t = 188\text{ meV}$), 70% die area efficiency, 5-channel Henry–Lang/Marcus retention (including valence-band hole capture and conservative $E_{\mathrm{cap}}=0$ inverted-regime bound), BCH(120,64) vs. $\mathrm{PC4}\,[4,3]^4$ sparse peeling refresh, wider-gap $(E_g, \lambda)$ phase diagram, Franck–Condon thermal broadening, and 16-Zone-group 24-h electro-thermal simulation.
- `opt/fea_v4_upgrades.py` → `opt/fea_v4_upgrades.json`
  Exact $10\text{ nm}$ image-charge crosstalk screening + incoherent-matched pitch ($25\text{–}50\text{ meV}$), $\mathrm{PC4}\,[5,4]^4$ Si(100):H retention ceiling, 3C-SiC SECDED(72,64) density and 16-layer stacking, and dual-rail incoherent NAND / INT8 MAC energy-delay budgets.
- `dft/sic_bare.py` & `dft/runs/sic_bare_q0.extxyz`
  54-atom 3C-SiC(001)-$2\times 1$:H bare-dimer GPAW PBE relaxation (`sz(dzp)` → `dzp`), yielding a flat neutral bare dimer ($\Delta z = 0.000\,\text{\AA}$, $d = 3.145\,\text{\AA}$) and $1.96\text{ eV}$ PBE slab gap.
- `paper/make_macros_v4.py` & `paper/fea_v4_figs.py`
  Auto-generates all 104 numerical macros and all 7 publication figures (Figs. 1–5, Figs. S1–S2) directly from `opt/fea_v4_results.json` and `opt/fea_v4_upgrades.json`.

## Quick Reproduction

```bash
python3 opt/fea_v4_model.py
python3 opt/fea_v4_upgrades.py
python3 paper/make_macros_v4.py
python3 paper/fea_v4_figs.py
```
