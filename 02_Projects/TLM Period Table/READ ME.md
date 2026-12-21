# TLM Periodic Table — Relativistic Spectra & Soliton Resonance Atlas

An interactive, zero-dependency scientific web application that visualizes all **118 elements of the periodic table** through the lens of the **Topological Lagrangian Model (TLM)**—unifying zero-parameter relativistic atomic spectroscopy (`Dirac–Fock + RMBPT(2)`) with live 1D Sine-Gordon soliton mass-gap resonance and 3D topological knot geometry.

![Zero Free Parameters](https://img.shields.io/badge/Free%20Parameters-0-00ffaa?style=flat-square)
![10-Line D2 MARE](https://img.shields.io/badge/10--Line%20D2%20MARE-3.09%25-00f2ff?style=flat-square)
![19-Line Fine Structure MARE](https://img.shields.io/badge/19--Line%20D1%2BD2%20MARE-3.14%25-ffd166?style=flat-square)
![Soliton Mass Gap Error](https://img.shields.io/badge/Soliton%20Mass--Gap%20Error-2.19%25-ff00ff?style=flat-square)
![License: MIT](https://img.shields.io/badge/License-MIT-blue?style=flat-square)

---

## Overview

This atlas serves as the interactive visualization companion to the TLM v2.2.0 zero-parameter spectral and resonance audits (`Atomic Spectra.py`, `Atomic Resonance.py`, and *Calculations on Particles as Topological Vorticity*). Rather than relying on per-element empirical fitting, the underlying calculations derive optical resonance lines, fine-structure doublet splittings ($\Delta\lambda$), emergent core screening radii ($R_{90}$), and soliton mass-gap oscillations strictly from integer nuclear charge $Z$, ionic charge $Z_{\text{ion}}$, and the fine-structure constant $\alpha^{-1} = 137.035999084$.

---

## Key Features

* **Interactive 118-Element Periodic Table:** Full 18-column layout plus Lanthanides and Actinides, with instant search (by name, symbol, or atomic number $Z$) and a dedicated filter to highlight the **10 zero-parameter `DF + RMBPT(2)` audited ions**.
* **4 Live Scientific Color-Coding Modes:**
  * **Optical Emission:** Maps each element's dominant valence transition wavelength ($\lambda$) to its physical RGB spectral color (220–980 nm).
  * **Core Radius ($R_{90}$):** Visualizes emergent self-consistent inner-shell flux cancellation radii across the periodic table.
  * **Spin-Orbit Splitting ($\Delta\lambda$):** Highlights relativistic fine-structure doublet widening across heavy nuclei.
  * **Nuclear Winding ($D_{\text{eff}}$):** Displays the TLM trefoil nuclear binding efficiency and effective bulk dimension.
* **4-Panel Synchronized Element Inspector:**
  1. **Optical Spectrum & Fine-Structure Audit:** Dual-spectrum NIST Reality vs. TLM `DF + RMBPT(2)` comparison for the 10 audited ions (with `D1`/`D2` fine-structure tables), and relativistic screening estimates for all remaining elements.
  2. **Live 1D Sine-Gordon Soliton Resonator (PDE + DFT):** Real-time finite-difference integration of the damped Sine-Gordon kink ($\partial_\tau^2\psi - c^2\partial_x^2\psi + \lambda\sin\psi + \gamma\partial_\tau\psi = 0$) with live Fourier power spectrum, analytical mass-gap marker ($f_c = \sqrt{\lambda}/2\pi$), canonical vs. element-coupled stiffness toggle, re-perturbation trigger, and **Web Audio API sonification**.
  3. **Interactive 3D Topological Knot & Orbital Harmonics:** Drag-to-rotate 3D canvas rendering each element's $(2, q)$ nuclear torus knot, phase-locked valence orbital lobes ($s, p, d, f$), and emergent $R_{90}$ screening sphere.
  4. **Radial Flux-Cancellation & $R_{90}(Z)$ Trend:** Displays enclosed core charge $Q_{\text{enc}}(r)/N_{\text{core}}$, shell density $r^2\rho(r)$, and a full $Z = 1\text{–}118$ sparkline illustrating physical $3d$/$4d$ shell contractions.

---

## Quick Start

`tlm_periodic_atlas.html` is a **single, self-contained HTML/CSS/JS file** with zero external dependencies, build steps, or CDNs.

### Run Locally
1. Clone or download this repository:
   ```bash
   git clone https://github.com/cgimarelli/A-Topological-Lagrangian-Model-for-Field-Based-Unification.git
   ```
2. Open `tlm_periodic_atlas.html` directly in any modern web browser (Chrome, Firefox, Edge, Safari).

### Host on GitHub Pages
1. Place `tlm_periodic_atlas.html` in your repository (or rename to `index.html` inside a `/docs` or `/atlas` folder).
2. Enable **Settings → Pages** in GitHub and point to your branch/folder.

---

## Zero-Parameter Benchmark Summary

### 1. Relativistic Atomic Spectra (`DF + RMBPT(2)`, $l_{\max} = 4$, $M = 26$)

| Ion | $R_{90}$ ($a_0$) | $D_2$ Real (nm) | DF Pred (nm) | **RMBPT(2) Pred (nm)** | **Rel. Err** | $D_1$ Real (nm) | **RMBPT(2) $D_1$ (nm)** | $\Delta\lambda$ Real / Pred (nm) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Mg II** | 1.100 | 279.6 | 291.4 | **288.5** | `+3.2%` | 280.3 | **288.9** | 0.7 / 0.4 |
| **Ca II** | 1.593 | 393.4 | 428.1 | **400.3** | `+1.7%` | 396.8 | **402.7** | 3.4 / 2.5 |
| **Sr II** | 1.548 | 407.8 | 456.8 | **418.5** | `+2.6%` | 421.6 | **431.0** | 13.8 / 12.5 |
| **Ba II** | 1.593 | 455.4 | 526.0 | **467.3** | `+2.6%` | 493.4 | **503.7** | 38.0 / 36.4 |
| **Na I** | 1.268 | 589.0 | 635.1 | **626.3** | `+6.3%` | 589.6 | **626.5** | 0.6 / 0.2 |
| **H I** | 0.000 | 656.3 | 656.4 | **656.4** | `+0.0%` | 656.3 | **656.1** | 0.0 / -0.3 |
| **Li I** | 1.069 | 670.8 | 676.9 | **677.8** | `+1.0%` | 670.8 | **677.7** | 0.0 / -0.2 |
| **K I** | 1.785 | 766.5 | 885.5 | **794.2** | `+3.6%` | 769.9 | **796.5** | 3.4 / 2.3 |
| **Rb I** | 1.686 | 780.0 | 936.2 | **818.4** | `+4.9%` | 794.8 | **832.0** | 14.8 / 13.5 |
| **Cs I** | 1.686 | 852.1 | 1066.7 | **893.3** | `+4.8%` | 894.3 | **934.3** | 42.2 / 41.0 |

* **10-Line $D_2$ MARE:** `11.00%` (Dirac–Fock) $\rightarrow$ **`3.09%`** (`DF + RMBPT(2)`)
* **19-Line $D_1 + D_2$ MARE:** **`3.14%`** (Zero free parameters)

### 2. 1D Damped Sine-Gordon Soliton Mass-Gap Audit ($\lambda = 2.0, \gamma = 0.01$)

* **Analytical Continuum Mass Gap:** $f_c = \sqrt{\lambda}/(2\pi) = 0.2251$ ($\omega_c = 1.4142\text{ rad}/\tau$)
* **Dominant Numerical Ringing Mode:** $f_0 = 0.2300$ ($\omega_0 = 1.4451\text{ rad}/\tau$)
* **Relative Error:** **`2.19%`** `[PASS]`

---

## Citation

If you use this visualization or the accompanying zero-parameter Python solvers in your work, please cite:

```bibtex
@misc{Gimarelli2025Unification,
  author = {C. R. Gimarelli},
  title  = {A Topological Lagrangian Model for Field-Based Unification},
  year   = {2025},
  doi    = {10.22541/au.176780739.99887258/v1},
  url    = {https://github.com/cgimarelli/A-Topological-Lagrangian-Model-for-Field-Based-Unification}
}
```

---

## License

This project is released under the **MIT License**. See the repository `LICENSE` file for details. 
