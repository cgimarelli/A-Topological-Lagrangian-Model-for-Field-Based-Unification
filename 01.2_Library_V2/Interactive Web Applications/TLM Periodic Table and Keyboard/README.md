# TLM Periodic Table and Keyboard

[![Live App](https://img.shields.io/badge/Live_App-TLM_Periodic_Table_%26_Keyboard-6d28d9?style=flat-square)](https://tlmperiodictableandkeyboard.vercel.app/)
[![Zenodo](https://img.shields.io/badge/Zenodo-Record_18056725-1e40af?style=flat-square)](https://zenodo.org/records/18056725)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0001--0674--4751-a6ce39?style=flat-square)](https://orcid.org/0009-0001-0674-4751)
[![License: MIT](https://img.shields.io/badge/License-MIT-success?style=flat-square)](../../LICENSE)
[![AI Policy: No Claude](https://img.shields.io/badge/Restriction-No_Claude-1e40af?style=flat-square)](../../LICENSE-NO-CLAUDE)

An interactive 118-element relativistic spectroscopy atlas, 41-octave acoustic synthesizer, and live soliton resonance workbench for **A Topological Lagrangian Model for Field-Based Unification v2**.

## Overview

Packaged as a self-contained single-file HTML, Canvas, and Web Audio web application (`TLM_Periodic_Table_and_Keyboard.html`), the **TLM Periodic Table and Keyboard** lets visitors explore all 118 elements (`Z = 1–118`), hear each element's optical fine-structure doublet downshifted 41 octaves into audible pitch, and inspect live numerical diagnostics across four synchronized panels.

## Layouts, Heatmaps & Audio Synthesizer

* **Periodic Table View:** Complete 18-column periodic table plus Lanthanides and Actinides, highlighting the 10 audited `4π-DF + RMBPT(2)` NIST ASD v5.11 benchmark ions (`H I`, `Li I`, `Na I`, `Mg II`, `K I`, `Ca II`, `Rb I`, `Sr II`, `Cs I`, and `Ba II`) with `★` markers.
* **Keyboard (Octave Order) View:** Three interactive keyboard arrangements with URL deep-link state (`?view=`, `?kb=`, `?mode=`, `?z=`):
  * **Piano Accurate:** 13-key Concert Octave 4 (`C4–C5`) piano layout assigning the closest-tuned element to each semitone.
  * **All 118 Elements (Octave Order):** Full scrollable synthesizer rack sorted by optical-to-audio frequency with quick octave jumps (`Oct 3`–`Oct 7`).
  * **Audited 10 Only (Synth):** Focused rack displaying the ten audited benchmark ions in ascending pitch order.
* **41-Octave Web Audio Synthesizer:** Translates each element's optical `D₂` and `D₁` lines into audible doublet chords paired with a gapped Sine–Gordon harmonic transient. Includes three selectable timbres (`Harmonic Bell`, `Warm Synth`, `Pure Doublet`), `Sound ON/OFF`, `Replay`, `Play Audited Scale`, and a `Play Ode to Joy` sequencer (`C Maj` 30-note theme and `F Maj` 62-note full arrangement).
* **4 Live Heatmaps & Search:** Switch tile and key coloring across **Optical D₂ Color**, **Fine-Structure Δλ**, **Core Radius R₉₀**, and **Knot Winding q**, with live search by name, symbol, or atomic number `Z`.

## 2×2 Live Analysis Dashboard

1. **Native TLM 4π-DF + RMBPT(2) Dual-Spectrum Audit:** Compares NIST ASD v5.11 vacuum spectral lines against TLM predictions (`1.09%` D₂ and `1.08%` 19-line MARE under the Low-E Thomson Hartree ruler, alongside Bare UV comparisons) with per-element transition tables.
2. **Live 1D Gapped Sine–Gordon Soliton PDE & DFT Resonator:** Integrates the 1D damped Sine–Gordon PDE in real time inside the browser (Velocity–Verlet solver with 4th-order spatial Laplacian) and computes the open-vacuum Fourier spectrum against the analytical mass gap (`0.15915 c/R_stable`, `79.26 MeV`), with an interactive **Perturb Soliton** button.
3. **Interactive 3D Topological Knot (2, q) & Orbital Harmonics:** Drag-to-orbit and touch-to-orbit 3D canvas rendering each element's `(2, q)` torus-knot core, `s/p/d/f` standing-wave orbital lobes, and emergent `R₉₀` sphere, with an **Auto-Rotate** toggle.
4. **Radial Flux Cancellation & Periodic R₉₀(Z) Trend:** Plots enclosed radial screening `Q_enc(r)/Z`, shell density, emergent `R₉₀` marker, and the full `Z = 1–118` `R₉₀(Z)` trend highlighting 3d-shell contraction (`K → Rb`, `Ca → Sr`).

## Running Locally

Open `TLM_Periodic_Table_and_Keyboard.html` directly in any modern browser.

## Links & License

* **Live Application:** [tlmperiodictableandkeyboard.vercel.app](https://tlmperiodictableandkeyboard.vercel.app/)
* **Author:** C. R. Gimarelli ([ORCID: 0009-0001-0674-4751](https://orcid.org/0009-0001-0674-4751))
* **Zenodo Archive:** [Record 18056725](https://zenodo.org/records/18056725)
* **License:** Released under the MIT License (see repository `LICENSE` and `LICENSE-NO-CLAUDE`).
