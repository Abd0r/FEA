# FEA — Free Electron Absorption

> **Current revision: V4 (`v4.0.0`)** — [`v4/`](v4/). *Free Electron Absorption: room-temperature viability and device contract for atomic-scale transistor-free computing.*
> A first-principles viability study (GPAW DFT, CI-NEB, HTST, Henry–Lang/Marcus retention, sparse-code refresh, whole-chip electro-thermal simulation) that turns the FEA concept into a quantitative **device contract**. All results are simulations; nothing here has been fabricated or measured.

**Code archive:** [10.5281/zenodo.24948304](https://doi.org/10.5281/zenodo.24948304) (v4.0.0) · concept DOI (always newest): [10.5281/zenodo.21902251](https://doi.org/10.5281/zenodo.21902251) · [Releases](https://github.com/Abd0r/FEA/releases)

---

## What V4 shows

Electrons travel along bare-dimer dangling-bond wires on hydrogen-terminated Si(100) (or wider-gap H-terminated semiconductors such as 3C-SiC); Blocks capture single electrons incoherently, and storage is kept alive by in-fabric error-correcting refresh. V4 replaces the earlier coherent-capture picture, which cannot survive Franck–Condon broadening at 300 K.

| Topic | Result (all simulated) |
|---|---|
| Pattern stability (DFT + HTST) | Single DBs on half-passivated dimers flip 15–32×/yr at 82 °C. **Bare-dimer sites** have no side to flip; the neighbouring-H damage hop is uphill (1.683 eV in, 0.326 eV uphill, 1.357 eV back) and self-heals: <10⁻⁴ damaged over 10 yr up to **110 °C** (neutral, g = 2) |
| Bare-dimer wire | π* hopping t = 188 meV (DFT); 0.27–0.35 µm (3C-SiC) to 0.92–1.97 µm (Si) wires, 1.5–9 ps transit |
| Thermal broadening | σ = 139 meV at 300 K on Si → coherent logic retired; incoherent capture + destructive read/write-back; capture-state contract λ_c ≤ 60–95 meV |
| Storage reorganisation energy | DFT bare dimer λ = 0.36 eV (PBE) |
| Refresh codes | PC4 [4,3]⁴ peeling needs 23,040 ops/Word vs 126,816 for BCH(120,64) (5.5× fewer); closes 300 K retention at λ = 0.36 eV for 0.5–1 ns steps (ceiling 28.8–32.1 °C; PC4 [5,4]⁴: 49.7–57.1 °C) |
| Wider-gap route | 3C-SiC at λ = 0.05 eV: τ ≈ 4.8×10⁷ s at 300 K under a conservative E_cap = 0 bound; 3C-SiC(001):H bare dimer relaxes flat, PBE slab gap 1.96 eV |
| Density | Pitch 7.68 × 16.1 nm (2.8 meV budget); 5.38 × 15.36 nm Si and 3.70–4.93 × 11.70–14.17 nm 3C-SiC with 10 nm image-charge screening; 70 % array area efficiency; 0.89–1.44 TB in 16 stacked 3C-SiC layers |
| Logic energy | 3-step dual-rail NAND: 5.9 aJ / 12.6 ns (adiabatic) or 21.5 aJ / 3.6 ns (fast); 283 / 78 TOPS/W for local INT8 MAC |
| Whole chip | 16-zone-group 24 h electro-thermal solver; Si gaming-ambient margin up to 69 °C (phone), 77 °C (laptop), 78 °C (desktop) at λ_s = 1.5 eV |

## Reproduce V4

```bash
cd v4
python3 opt/fea_v4_model.py        # -> opt/fea_v4_results.json
python3 opt/fea_v4_upgrades.py     # -> opt/fea_v4_upgrades.json
python3 paper/make_macros_v4.py    # all numerical macros
python3 paper/fea_v4_figs.py       # all figures
```

DFT (GPAW 26.x, LCAO-DZP, PBE, ASE 3.29; pin to 4 MPI ranks with `OMP_NUM_THREADS=1`):

- [`r7/dft/`](r7/dft/) — Si(100)-2×1:H slab, CI-NEB hops, HTST prefactors, wire band, bare-dimer λ
- [`v4/dft/`](v4/dft/) — five-motif λ/U screening (`lam_screen.py`, `lam_dopant.py`, `block5.py`) and the 3C-SiC bare dimer (`sic_bare.py`); relaxed structures and JSON results in `v4/dft/runs/`

See [`v4/README.md`](v4/README.md) for a file-by-file description.

## Device contract (what still has to be true)

| Requirement | Status |
|---|---|
| Bare-dimer pattern stable (P1–P3) | DFT + HTST (neutral); charged-site hop **open** |
| Incoherent capture state (I1) | Derived; capture state **open** on Si |
| Storage retention (R1) | DFT (PBE) λ = 0.36 eV; wider-gap route derived |
| Intrinsic/depleted substrate, 10 nm spacer, (0/−) near mid-gap (R2–R4) | Derived; **open** |
| Wire transport (W1) | DFT band; 300 K phonon scattering / polaron trapping **open** |
| Crosstalk pitch (X1) | Derived; DFT-validated within 16 % |
| Buried control lines (L1) | Derived requirement; 3D electrostatics **open** |
| Fabrication (F1) | Roadmap (parallel MEMS-STM lithography) |

## Limitations

- PBE underestimates the Si gap and delocalises charge; HSE06 single points, larger supercells, the charged bare-dimer H hop and the full five-dimer Block λ and U are the next DFT calculations.
- 300 K electron–phonon scattering along the wire and the 3D buried-gate lever arm are taken as contract conditions, not computed.
- Wide thermal margins on Si(100):H require a two-state Block that no screened site has yet achieved; the SiC route is derived, not built.
- Wafer-scale atomic lithography is a roadmap item. A single bare-dimer Block and short wire are testable with one STM tip.
- No independent group has reproduced these calculations.

---

## Earlier revisions (kept for provenance)

| Revision | Location | Notes |
|---|---|---|
| R7 | [`r7/`](r7/) | Bare-dimer sites, DFT pattern stability, whole-chip simulation with adaptive refresh (`cd r7 && pip install -r requirements.txt && make check`) |
| v3 / v2 / v1 | [`simulations/`](simulations/) | C++17 consistency-gate suite (`make check`, 29 targets). It checks arithmetic and cross-module consistency, **not** device physics. Its headline numbers (e.g. 2.34 TB, 9.54 GHz, 52 ms retention) are **superseded and withdrawn** by V4 |
| v1 paper | [`Paper/FEA-architecture.pdf`](Paper/FEA-architecture.pdf), [10.5281/zenodo.19559255](https://doi.org/10.5281/zenodo.19559255) | April 2026, historical |

## Citation

```bibtex
@software{ali2026fea_v4,
  author    = {Ali, Syed Abdur Rehman},
  title     = {FEA v4.0.0: first-principles viability and device-contract simulation suite},
  year      = 2026,
  publisher = {Zenodo},
  version   = {v4.0.0},
  doi       = {10.5281/zenodo.24948304},
  url       = {https://doi.org/10.5281/zenodo.24948304},
}
```

## License

Code: MIT — see [LICENSE](LICENSE).

Syed Abdur Rehman Ali · Independent Researcher · [ORCID 0009-0004-6611-2918](https://orcid.org/0009-0004-6611-2918)
